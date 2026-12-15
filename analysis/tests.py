from types import SimpleNamespace
from unittest.mock import patch

from django.core.cache import cache
from django.core.exceptions import ValidationError
from django.core.files.uploadedfile import SimpleUploadedFile
from django.test import Client, TestCase
from django.urls import reverse

from analysis.engine.alignment import VariantAlignmentCaller
from analysis.engine.biophysics import BiophysicalEngine
from analysis.engine.integrations import (
    AlphaGenomeClient,
    ClinVarClient,
    EnsemblClient,
    GnomADClient,
    HumanProteinAtlasClient,
    InterProClient,
    QuickGOClient,
    StringClient,
    UniProtClient,
)
from analysis.engine.narrative import NarrativeComposer
from analysis.models import AnalysisProject, AnalysisResult
from analysis.services.ingest import IngestService
from analysis.services.scanner import OrganismScanner, ScanResult
from analysis.services.structure import StructurePayload, StructureService
from analysis.services.translation import ORFTranslator
from analysis.tasks import run_analysis_pipeline
from core.models import User

SAMPLE_PDB = """HEADER    TEST PROTEIN
ATOM      1  CA  MET A   1      10.000  10.000  10.000  1.00 94.50           C
ATOM      2  CA  ALA A   2      13.800  10.000  10.000  1.00 92.10           C
ATOM      3  CA  ARG A   3      17.000  12.000  10.000  1.00 88.00           C
ATOM      4  CA  GLY A   4      20.000  12.000  13.000  1.00 76.20           C
ATOM      5  CA  VAL A   5      23.000  10.000  14.000  1.00 61.00           C
END
"""


class IngestServiceTests(TestCase):
    def test_pasted_fasta_strips_header_and_sets_title(self):
        payload = IngestService.process(
            {"raw_text": ">my_gene Insulin CDS\nATGGCCCTGTGGATGCGCCTCCTGCCCCTG\n"}
        )
        self.assertEqual(payload.input_type, "FASTA")
        self.assertEqual(payload.sequence_type, "DNA")
        self.assertEqual(payload.normalized_input, "ATGGCCCTGTGGATGCGCCTCCTGCCCCTG")
        self.assertIn("my_gene", payload.title)

    def test_rna_normalizes_u_to_t(self):
        payload = IngestService.process({"raw_text": "AUGGCCCUGUGGAUGCGCCUCCUG"})
        self.assertEqual(payload.sequence_type, "RNA")
        self.assertEqual(payload.normalized_input, "ATGGCCCTGTGGATGCGCCTCCTG")

    def test_protein_auto_detection(self):
        payload = IngestService.process({"raw_text": "MEEPQSDPSVEPPLSQETFSDLWKLLPENN"})
        self.assertEqual(payload.input_type, "PROTEIN")
        self.assertEqual(payload.sequence_type, "PROTEIN")

    def test_real_vcf_parsing(self):
        vcf_bytes = (
            b"##fileformat=VCFv4.2\n"
            b"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
            b"17\t7674220\trs11540652\tC\tT\t99\tPASS\tGENE=TP53\n"
            b"chr7\t140753336\trs113488022\tA\tT\t99\tPASS\tGENE=BRAF\n"
        )
        upload = SimpleUploadedFile("clinical.vcf", vcf_bytes, content_type="text/plain")
        payload = IngestService.process({"sequence_file": upload})
        self.assertEqual(payload.input_type, "VCF")
        self.assertEqual(payload.sequence_type, "VARIANT")
        self.assertEqual(len(payload.metadata["variants"]), 2)
        self.assertEqual(payload.metadata["primary_variant"]["variant_str"], "chr17:7674220:C>T")

    def test_variant_notations_genomic_rsid_hgvs_and_protein_change(self):
        p1 = IngestService.process({"raw_text": "chr17:7674220:C>T"})
        self.assertEqual(p1.input_type, "VARIANT")
        self.assertEqual(p1.metadata["primary_variant"]["variant_str"], "chr17:7674220:C>T")

        p2 = IngestService.process({"raw_text": "rs28934576"})
        self.assertEqual(p2.metadata["primary_variant"]["rsid"], "rs28934576")

        p3 = IngestService.process({"raw_text": "NM_000546.6:c.743G>A"})
        self.assertEqual(p3.metadata["primary_variant"]["notation_type"], "hgvs")

        p4 = IngestService.process({"raw_text": "TP53 p.R248Q"})
        self.assertEqual(p4.metadata["primary_variant"]["gene"], "TP53")
        self.assertEqual(p4.metadata["primary_variant"]["old_aa"], "R")
        self.assertEqual(p4.metadata["primary_variant"]["new_aa"], "Q")
        self.assertEqual(p4.metadata["primary_variant"]["pos"], 248)

    def test_identifier_uniprot_and_gene_symbol(self):
        p1 = IngestService.process({"raw_text": "P04637"})
        self.assertEqual(p1.input_type, "IDENTIFIER")
        self.assertEqual(p1.metadata["identifier_type"], "uniprot")

        p2 = IngestService.process({"raw_text": "TP53"})
        self.assertEqual(p2.input_type, "IDENTIFIER")
        self.assertEqual(p2.metadata["identifier_type"], "gene_symbol")

    def test_non_utf8_file_raises_validation_error(self):
        bad_file = SimpleUploadedFile("bad.fasta", b"\xff\xfe\x00\x01")
        with self.assertRaises(ValidationError):
            IngestService.process({"sequence_file": bad_file})


class TranslationAlignmentAndBiophysicsTests(TestCase):
    def test_six_frame_orf_and_dna_restriction_sites(self):
        # Frame +1 CDS containing an EcoRI site (GAATTC)
        cds = "ATGGCCGAATTCCTGTGGATGCGCCTCCTGCCCCTGCTGGCGCTGCTGGCCCTCTAG"
        dna_stats = ORFTranslator.analyze_dna(cds)
        self.assertGreater(dna_stats["gc_pct"], 50.0)
        enzymes = {s["enzyme"] for s in dna_stats["restriction_sites"]}
        self.assertIn("EcoRI", enzymes)

        table_id, _ = ORFTranslator.select_genetic_code(organism="Escherichia coli")
        self.assertEqual(table_id, 11)

        orf = ORFTranslator.find_best_orf(cds, genetic_code=1)
        self.assertEqual(orf.frame, 1)
        self.assertTrue(orf.protein_sequence.startswith("MAEF"))
        self.assertTrue(orf.has_start_codon)

    def test_pairwise_alignment_auto_calls_missense_mutation(self):
        ref = "MALWMRLLPLLALLALWGPDPAAAFVNQHLCGSHLVEALYLVCGERGFFYTPKTRREAED"
        qry = ref[:20] + "C" + ref[21:]  # P21C missense
        res = VariantAlignmentCaller.align_and_call(qry, ref, gene_symbol="INS")
        self.assertEqual(res["status"], "aligned")
        self.assertEqual(res["mutation_count"], 1)
        self.assertEqual(res["mutations"][0]["position"], 21)
        self.assertEqual(res["mutations"][0]["old_aa"], "P")
        self.assertEqual(res["mutations"][0]["new_aa"], "C")

    def test_biophysics_deltas_protparam_and_3d_burial(self):
        deltas = BiophysicalEngine.calculate_deltas("R", "Q", position=248)
        self.assertIsNotNone(deltas)
        self.assertEqual(deltas["charge_delta"], -1.0)
        self.assertIsNotNone(deltas["grantham_distance"])
        self.assertIsNotNone(deltas["blosum62"])

        nonsense = BiophysicalEngine.calculate_deltas("W", "*", position=53)
        self.assertEqual(nonsense["grantham_tier"], "Truncating (Nonsense)")

        prof = BiophysicalEngine.analyze_protein_profile(
            "MALWMRLLPLLALLALWGPDPAAAFVNQHLCGSHLVEALYLVCGERGFFYTPKT"
        )
        self.assertGreater(prof["molecular_weight_kda"], 4.0)
        self.assertIn("isoelectric_point", prof)

        ctx = BiophysicalEngine.analyze_3d_residue_context(SAMPLE_PDB, residue_pos=3)
        self.assertIsNotNone(ctx)
        self.assertEqual(ctx["local_plddt"], 88.0)
        self.assertEqual(ctx["burial_class"], "Solvent-Exposed Surface")


class ScannerAndIntegrationClientsTests(TestCase):
    def setUp(self):
        cache.clear()

    @patch("analysis.services.scanner.NCBIWWW.qblast")
    @patch("analysis.services.scanner.NCBIXML.read")
    def test_scanner_zero_hits_no_unbound_local_error(self, mock_xml_read, mock_qblast):
        mock_handle = SimpleNamespace(close=lambda: None)
        mock_qblast.return_value = mock_handle
        mock_xml_read.return_value = SimpleNamespace(alignments=[])

        res = OrganismScanner.identify_sequence("ATGGCCCTGTGGATGCGCCTCCTGCCCCTG")
        self.assertFalse(res.failed)
        self.assertEqual(res.organism, "Unknown")
        self.assertEqual(res.gene_name, "Unknown Gene")

    def test_scanner_hardened_title_extraction(self):
        self.assertEqual(
            OrganismScanner._extract_organism_name("ref|XM_123| PREDICTED: Homo sapiens HLA class I (HLA-A), mRNA"),
            "Homo sapiens",
        )
        self.assertEqual(
            OrganismScanner._extract_gene_name("ref|XM_123| PREDICTED: Homo sapiens (DNA) HLA class I (HLA-A), mRNA"),
            "HLA-A",
        )
        self.assertEqual(
            OrganismScanner._extract_gene_name("gb|CP001| Escherichia coli beta-galactosidase (lacZ), complete cds"),
            "lacZ",
        )

    def test_alphagenome_atlas_urls_obey_assay_group_and_splicing_rules(self):
        res = AlphaGenomeClient.analyze(
            variant_str="chr17:7674220:C>T",
            gene_symbol="TP53",
            biosample="K562",
        )
        self.assertEqual(res["status"], "atlas_links_ready")
        self.assertTrue(res["research_use_only"])
        v_url = res["links"]["atlas_variant_url"]
        self.assertIn("SCORER_MODALITY%3ARNA-seq", v_url)
        self.assertIn("SCORER_MODALITY%3ADNase", v_url)
        self.assertIn("BIOSAMPLE_NAME%3AK562", v_url)
        self.assertIn("track-predictions", res["links"]["track_predictions_rna_url"])
        self.assertIn("SPLICE_JUNCTIONS", res["links"]["track_predictions_splicing_url"])

    @patch("analysis.engine.integrations.quickgo.cached_get_json")
    def test_quickgo_client_groups_aspects(self, mock_get):
        mock_get.side_effect = [
            {
                "results": [
                    {"goId": "GO:0006915", "goAspect": "biological_process", "evidenceCode": "ECO:0000314", "goEvidence": "IDA", "qualifier": "involved_in"},
                    {"goId": "GO:0003677", "goAspect": "molecular_function", "evidenceCode": "ECO:0000314", "goEvidence": "IDA", "qualifier": "enables"},
                    {"goId": "GO:0005634", "goAspect": "cellular_component", "evidenceCode": "ECO:0000314", "goEvidence": "IDA", "qualifier": "located_in"},
                ]
            },
            {
                "results": [
                    {"id": "GO:0006915", "name": "apoptotic process", "definition": {"text": "Programmed cell death."}},
                    {"id": "GO:0003677", "name": "DNA binding", "definition": {"text": "Binding to DNA."}},
                    {"id": "GO:0005634", "name": "nucleus", "definition": {"text": "Nuclear compartment."}},
                ]
            },
        ]
        res = QuickGOClient.fetch_go_annotations("P04637", taxon_id=9606)
        self.assertEqual(res["status"], "ok")
        self.assertEqual(res["biological_process"][0]["name"], "apoptotic process")
        self.assertTrue(res["biological_process"][0]["is_experimental"])

    @patch("analysis.engine.integrations.hpa.cached_get_text")
    @patch("analysis.engine.integrations.hpa.cached_get_json")
    def test_hpa_client_parses_subcellular_and_xml_ihc(self, mock_json, mock_text):
        mock_json.return_value = [
            {
                "Gene": "TP53",
                "Ensembl": "ENSG00000141510",
                "Gene description": "Tumor protein p53",
                "Subcellular main location": ["Nucleoplasm"],
                "Subcellular additional location": ["Cytosol"],
                "Protein class": ["Transcription factors"],
                "RNA tissue specificity": "Low tissue specificity",
            }
        ]
        mock_text.return_value = """
        <proteinAtlas><entry>
          <tissueExpression technology="IHC">
            <verification description="High consistency">Enhanced</verification>
            <data><tissue organ="Gastrointestinal tract">colon</tissue><level>high</level></data>
            <data><tissue organ="Liver">liver</tissue><level>not detected</level></data>
          </tissueExpression>
        </entry></proteinAtlas>
        """
        res = HumanProteinAtlasClient.fetch_atlas_data(gene_symbol="TP53")
        self.assertEqual(res["status"], "ok")
        self.assertEqual(res["subcellular_main"], ["Nucleoplasm"])
        self.assertEqual(res["ihc_tissues"][0]["tissue"], "colon")
        self.assertEqual(res["ihc_tissues"][0]["level"], "High")
        self.assertEqual(res["ihc_detected_count"], 1)
        self.assertEqual(res["rna_protein_agreement"]["reliability"], "Enhanced")

    @patch("analysis.engine.integrations.interpro.cached_get_json")
    def test_interpro_domain_overlap(self, mock_get):
        mock_get.return_value = {
            "results": [
                {
                    "metadata": {"accession": "IPR011615", "name": "p53 DNA-binding domain", "type": "domain"},
                    "proteins": [{"protein_length": 393, "entry_protein_locations": [{"fragments": [{"start": 102, "end": 292}]}]}],
                }
            ]
        }
        res = InterProClient.fetch_domains("P04637")
        self.assertEqual(res["status"], "ok")
        overlaps = InterProClient.map_residue_to_domains(res["domains"], 248)
        self.assertEqual(len(overlaps), 1)
        self.assertEqual(overlaps[0]["accession"], "IPR011615")

    @patch("analysis.services.structure.cached_get_text")
    @patch("analysis.services.structure.cached_get_json")
    def test_structure_waterfall_prefers_afdb(self, mock_json, mock_text):
        mock_json.return_value = [
            {
                "entryId": "AF-P04637-F1",
                "latestVersion": 6,
                "pdbUrl": "https://alphafold.ebi.ac.uk/files/AF-P04637-F1-model_v6.pdb",
            }
        ]
        mock_text.return_value = SAMPLE_PDB
        payload = StructureService.resolve_structure(uniprot_id="P04637")
        self.assertEqual(payload.source, "AlphaFold DB v6")
        self.assertTrue(payload.is_predicted)
        self.assertIsNotNone(payload.mean_plddt)

    def test_narrative_composer_does_not_break_on_abbreviations(self):
        text = "Catalyzes hydrolysis (e.g. EC 2.7.11.1 substrates) in cells. Regulates cell cycle arrest. Extra third sentence."
        summary = NarrativeComposer._first_sentences(text, count=2)
        self.assertIn("EC 2.7.11.1", summary)
        self.assertIn("Regulates cell cycle arrest.", summary)
        self.assertNotIn("Extra third sentence", summary)


class PipelineSecurityAndAPITests(TestCase):
    def setUp(self):
        cache.clear()
        self.user_a = User.objects.create_user(email="alice@lab.org", password="Password123!")
        self.user_b = User.objects.create_user(email="bob@lab.org", password="Password123!")

    @patch("analysis.tasks.OrganismScanner.identify_sequence")
    def test_pipeline_failure_propagation_never_overwrites_failed_with_completed(self, mock_scan):
        mock_scan.return_value = ScanResult(failed=True, error="NCBI BLAST timed out.")
        proj = AnalysisProject.objects.create(
            user=self.user_a,
            title="Timeout Test",
            input_type="TEXT",
            sequence_type="DNA",
            input_sequence="ATGGCCCTGTGGATGCGCCTCCTGCCCCTG",
            status="PENDING",
        )
        run_analysis_pipeline(str(proj.id))
        proj.refresh_from_db()
        self.assertEqual(proj.status, "FAILED")
        self.assertIn("timed out", proj.error_message)

    @patch.object(StructureService, "resolve_structure")
    @patch.object(StringClient, "fetch_interactions")
    @patch.object(GnomADClient, "fetch_gene_constraint")
    @patch.object(InterProClient, "fetch_domains")
    @patch.object(HumanProteinAtlasClient, "fetch_atlas_data")
    @patch.object(QuickGOClient, "fetch_go_annotations")
    @patch.object(ClinVarClient, "fetch_variant_data")
    @patch.object(UniProtClient, "fetch_protein_data")
    @patch.object(EnsemblClient, "run_vep")
    @patch.object(EnsemblClient, "lookup_gene")
    def test_end_to_end_human_variant_pipeline_and_exports(
        self,
        mock_ens,
        mock_vep,
        mock_up,
        mock_cv,
        mock_qgo,
        mock_hpa,
        mock_ipr,
        mock_gnomad,
        mock_str,
        mock_struct,
    ):
        mock_vep.return_value = None
        mock_ens.return_value = {
            "ensembl_id": "ENSG00000141510",
            "gene_symbol": "TP53",
            "genomic_interval": "chr17:7661779-7687538",
        }
        mock_up.return_value = {
            "uniprot_id": "P04637",
            "protein_name": "Cellular tumor antigen p53",
            "gene_symbol": "TP53",
            "organism": "Homo sapiens",
            "taxon_id": 9606,
            "canonical_sequence": "MEEPQSDPSVEPPLSQETFSDLWKLLPENNVLSPLPSQAM",
            "function": "Acts as a tumor suppressor in many tumor types.",
            "ensembl_gene_id": "ENSG00000141510",
            "pdb_entries": [],
        }
        mock_cv.return_value = {"status": "ok", "significance": "Pathogenic", "stars": 3, "disease": "Li-Fraumeni syndrome", "url": "https://www.ncbi.nlm.nih.gov/clinvar/variation/12356/"}
        mock_qgo.return_value = {"status": "ok", "evidence_scope": "Experimental", "biological_process": [{"go_id": "GO:0006915", "name": "apoptotic process", "is_experimental": True, "evidence_code": "IDA"}], "molecular_function": [], "cellular_component": []}
        mock_hpa.return_value = {"status": "ok", "gene_symbol": "TP53", "ensembl_id": "ENSG00000141510", "subcellular_main": ["Nucleoplasm"], "ihc_tissues": [{"tissue": "colon", "level": "High"}], "ihc_detected_count": 1, "ihc_total_tissues": 1}
        mock_ipr.return_value = {"status": "ok", "protein_length": 393, "domains": [{"accession": "IPR011615", "name": "p53 DNA-binding", "type": "domain", "start": 102, "end": 292}]}
        mock_gnomad.return_value = {"status": "ok", "pli": 0.99, "loeuf": 0.24, "interpretation": "Strongly LoF-intolerant"}
        mock_str.return_value = {"status": "ok", "query_gene": "TP53", "taxon_id": 9606, "partners": [{"partner": "MDM2", "score": 0.999, "experimental": 0.99, "database": 0.9, "textmining": 0.99}]}
        mock_struct.return_value = StructurePayload(pdb_data=SAMPLE_PDB, source="AlphaFold DB v4", accession="AF-P04637-F1", mean_plddt=82.4)

        client = Client()
        client.force_login(self.user_a)
        resp = client.post(
            reverse("analyze"),
            data={"raw_text": "TP53 p.R3Q", "input_mode": "variant"},
            content_type="application/json",
        )
        self.assertEqual(resp.status_code, 201)
        pid = resp.json()["id"]

        # Owner can read full dossier
        status_resp = client.get(reverse("status", args=[pid]))
        self.assertEqual(status_resp.status_code, 200)
        body = status_resp.json()
        self.assertEqual(body["status"], "COMPLETED")
        self.assertEqual(body["gene_symbol"], "TP53")
        self.assertEqual(body["uniprot_id"], "P04637")
        self.assertEqual(body["structure_source"], "AlphaFold DB v4")
        self.assertIn("Pathogenic", body["report"]["narrative_plain"])
        self.assertEqual(body["report"]["data"]["quickgo"]["status"], "ok")
        self.assertEqual(body["report"]["data"]["hpa"]["status"], "ok")
        self.assertEqual(body["report"]["data"]["alphagenome"]["status"], "atlas_links_ready")

        # IDOR protection: User B & anonymous are denied private project!
        client_b = Client()
        client_b.force_login(self.user_b)
        self.assertEqual(client_b.get(reverse("status", args=[pid])).status_code, 403)
        self.assertEqual(Client().get(reverse("status", args=[pid])).status_code, 403)

        # Owner enables public sharing -> anonymous can read, still cannot delete
        patch_resp = client.patch(
            reverse("api_project_detail", args=[pid]),
            data={"is_public": True},
            content_type="application/json",
        )
        self.assertEqual(patch_resp.status_code, 200)
        self.assertEqual(Client().get(reverse("status", args=[pid])).status_code, 200)
        self.assertEqual(client_b.delete(reverse("api_project_detail", args=[pid])).status_code, 403)

        # Exports (json, md, pdb, fasta, csv)
        for fmt in ("json", "md", "pdb", "fasta", "csv"):
            exp = client.get(reverse("api_project_export", args=[pid, fmt]))
            self.assertEqual(exp.status_code, 200, f"Export {fmt} failed")

        # SHA-256 deduplication cache hit on repeat submission
        resp2 = client.post(
            reverse("analyze"),
            data={"raw_text": "TP53 p.R3Q", "input_mode": "variant"},
            content_type="application/json",
        )
        self.assertEqual(resp2.status_code, 201)
        self.assertTrue(resp2.json()["cache_hit"])

    def test_health_docs_and_robots_endpoints(self):
        client = Client()
        self.assertEqual(client.get(reverse("api_health")).status_code, 200)
        api_docs_resp = client.get(reverse("api-docs"))
        self.assertEqual(api_docs_resp.status_code, 200)
        self.assertIn("generosetta-logo.svg", api_docs_resp.content.decode("utf-8"))
        self.assertEqual(client.get(reverse("robots_txt")).status_code, 200)

        fav_resp = client.get(reverse("favicon_ico"))
        self.assertEqual(fav_resp.status_code, 200)
        self.assertEqual(fav_resp["Content-Type"], "image/x-icon")
        self.assertTrue(fav_resp.content.startswith(b"\x00\x00\x01\x00"))

        docs_resp = client.get(reverse("docs"))
        self.assertEqual(docs_resp.status_code, 200)
        html = docs_resp.content.decode("utf-8")
        self.assertIn('href="/favicon.ico"', html)
        self.assertIn("generosetta-logo.svg", html)
        self.assertIn("favicon-32x32.png", html)
        self.assertIn("apple-touch-icon.png", html)
        for anchor in (
            'id="what-is-generosetta"',
            'id="quickstart"',
            'id="supported-inputs"',
            'id="how-it-works"',
            'id="reading-your-results"',
            'id="accounts-and-privacy"',
            'id="rest-api"',
            'id="data-sources"',
        ):
            self.assertIn(anchor, html)
        self.assertIn("/api/docs/", html)
        self.assertIn("https://binarybase.systems", html)
        self.assertIn("EcoRI", html)
        self.assertIn("15/hour", html)
        self.assertNotIn("—", html)

    def test_guest_session_authorization(self):
        proj = AnalysisProject.objects.create(
            user=None,
            title="Guest Job",
            input_type="TEXT",
            sequence_type="DNA",
            input_sequence="ATGGCCCTGTGGATGCGCCTCCTGCCCCTG",
            status="COMPLETED",
        )
        AnalysisResult.objects.create(project=proj, organism="Homo sapiens", report={"text": "ok", "data": {}})

        # Unrelated anonymous client gets 403
        self.assertEqual(Client().get(reverse("status", args=[proj.id])).status_code, 403)

        # Guest with project in own session gets 200
        guest_client = Client()
        sess = guest_client.session
        sess["guest_project_ids"] = [str(proj.id)]
        sess.save()
        self.assertEqual(guest_client.get(reverse("status", args=[proj.id])).status_code, 200)

    def test_complete_opengraph_and_twitter_metadata_across_routes(self):
        client = Client()
        routes = [
            ("/", "img/og/home.png", "From Raw Sequence to Biological Story"),
            ("/docs/", "img/og/docs.png", "Docs &amp; Field Guide"),
            ("/api/docs/", "img/og/api-docs.png", "Interactive REST API"),
            ("/accounts/login/", "img/og/login.png", "Sign In to GeneRosetta"),
            ("/accounts/signup/", "img/og/signup.png", "Create Your GeneRosetta Research Workspace"),
        ]
        required_tags = (
            '<meta name="description"',
            '<link rel="canonical"',
            'property="og:type" content="website"',
            'property="og:site_name" content="GeneRosetta"',
            'property="og:locale" content="en_US"',
            'property="og:url" content="https://generosetta.binarybase.systems',
            'property="og:title"',
            'property="og:description"',
            'property="og:logo" content="https://generosetta.binarybase.systems/static/img/favicon-192x192.png"',
            'property="og:image" content="https://generosetta.binarybase.systems/static/',
            'property="og:image:secure_url" content="https://generosetta.binarybase.systems/static/',
            'property="og:image:type" content="image/png"',
            'property="og:image:width" content="1200"',
            'property="og:image:height" content="630"',
            'property="og:image:alt"',
            'name="twitter:card" content="summary_large_image"',
            'name="twitter:domain" content="generosetta.binarybase.systems"',
            'name="twitter:url" content="https://generosetta.binarybase.systems',
            'name="twitter:title"',
            'name="twitter:description"',
            'name="twitter:image" content="https://generosetta.binarybase.systems/static/',
            'name="twitter:image:alt"',
        )
        for path, expected_img, expected_title in routes:
            resp = client.get(path)
            self.assertEqual(resp.status_code, 200, f"Route {path} failed")
            html = resp.content.decode("utf-8")
            self.assertIn(expected_img, html, f"Missing Satori image {expected_img} on {path}")
            self.assertIn(expected_title, html, f"Missing title snippet {expected_title} on {path}")
            for tag in required_tags:
                self.assertIn(tag, html, f"Missing {tag} on {path}")
            self.assertNotIn("—", html, f"Unexpected em-dash found on {path}")

        # Public shared project dossier gets dynamic per-project OG title & description
        pub_proj = AnalysisProject.objects.create(
            user=self.user_a,
            title="TP53 R248Q Dossier",
            input_type="TEXT",
            sequence_type="DNA",
            input_sequence="ATGGCCCTGTGGATGCGCCTCCTGCCCCTG",
            status="COMPLETED",
            is_public=True,
        )
        AnalysisResult.objects.create(
            project=pub_proj,
            organism="Homo sapiens",
            gene_symbol="TP53",
            uniprot_id="P04637",
            report={"text": "ok", "data": {}},
        )
        pub_resp = client.get(reverse("project_detail", args=[pub_proj.id]))
        self.assertEqual(pub_resp.status_code, 200)
        pub_html = pub_resp.content.decode("utf-8")
        self.assertIn("TP53 R248Q Dossier", pub_html)
        self.assertIn("img/og/projects.png", pub_html)
        self.assertIn('property="og:image:width" content="1200"', pub_html)

    def test_pubmed_cleaner_minus_strand_vep_avi_meta_and_password_reset_page(self):
        from analysis.engine.integrations.alphagenome import AVI_FEATURE_META
        from analysis.engine.integrations.ensembl import EnsemblClient
        from analysis.engine.integrations.uniprot import clean_uniprot_citations

        raw_fn = (
            "Acts as a tumor suppressor (PubMed:11025664, PubMed:12524540). "
            "Induces apoptosis (PubMed:11025664, PubMed:17317671)."
        )
        cleaned, pmids = clean_uniprot_citations(raw_fn)
        self.assertNotIn("PubMed:", cleaned)
        self.assertEqual(cleaned, "Acts as a tumor suppressor. Induces apoptosis.")
        self.assertEqual(pmids, ["11025664", "12524540", "17317671"])

        self.assertEqual(len(AVI_FEATURE_META), 18)

        # Minus-strand Ensembl VEP HGVS result normalizes to GRCh38 forward (+) strand
        with patch("analysis.engine.integrations.ensembl.cached_get_json") as mock_vep:
            mock_vep.return_value = [
                {
                    "input": "TP53:p.Arg248Gln",
                    "seq_region_name": "17",
                    "start": 7674220,
                    "strand": -1,
                    "allele_string": "G/A",
                    "most_severe_consequence": "missense_variant",
                    "transcript_consequences": [
                        {
                            "gene_symbol": "TP53",
                            "gene_id": "ENSG00000141510",
                            "canonical": 1,
                            "amino_acids": "R/Q",
                            "protein_start": 248,
                        }
                    ],
                }
            ]
            vep = EnsemblClient.run_vep({"hgvs": "TP53:p.Arg248Gln"})
            self.assertEqual(vep["resolved_variant_str"], "chr17:7674220:C>T")

        # Password reset page clearly states SMTP is disabled and offers Guest Mode / Google
        client = Client()
        reset_resp = client.get(reverse("account_reset_password"))
        self.assertEqual(reset_resp.status_code, 200)
        reset_html = reset_resp.content.decode("utf-8")
        self.assertIn("Password Reset Emails Are Disabled", reset_html)
        self.assertIn("Continue as Guest", reset_html)
        self.assertIn("hello@binarybase.systems", reset_html)
        self.assertNotIn("—", reset_html)


class Phase2HardeningRegressionTests(TestCase):
    def setUp(self):
        cache.clear()
        self.user_a = User.objects.create_user(email="hardener_a@lab.org", password="Password123!")
        self.user_b = User.objects.create_user(email="hardener_b@lab.org", password="Password123!")

    @patch("analysis.engine.integrations.clinvar.Entrez.esummary")
    @patch("analysis.engine.integrations.clinvar.Entrez.esearch")
    @patch("analysis.engine.integrations.clinvar.Entrez.read")
    def test_clinvar_exact_variant_verification_rejects_wrong_allele(self, mock_read, mock_esearch, mock_esummary):
        mock_esearch.return_value = SimpleNamespace(close=lambda: None)
        mock_esummary.return_value = SimpleNamespace(close=lambda: None)
        # First query returns a wrong deletion AND the true R248Q expert-panel record
        mock_read.side_effect = [
            {"IdList": ["1477472", "12356"]},
            {
                "DocumentSummarySet": {
                    "DocumentSummary": [
                        {
                            "uid": "1477472",
                            "accession": "VCV001477472",
                            "title": "NM_000546.6(TP53):c.741_743del (p.Asn247_Arg248del)",
                            "genes": [{"symbol": "TP53"}],
                            "germline_classification": {
                                "description": "Likely pathogenic",
                                "review_status": "criteria provided, single submitter",
                            },
                        },
                        {
                            "uid": "12356",
                            "accession": "VCV000012356",
                            "title": "NM_000546.6(TP53):c.743G>A (p.Arg248Gln)",
                            "genes": [{"symbol": "TP53"}],
                            "germline_classification": {
                                "description": "Pathogenic",
                                "review_status": "reviewed by expert panel",
                                "trait_set": [{"trait_name": "Li-Fraumeni syndrome"}],
                            },
                        },
                    ]
                }
            },
        ]
        res = ClinVarClient.fetch_variant_data("TP53", variant_code="p.R248Q", rsid="rs11540652")
        self.assertEqual(res["status"], "ok")
        self.assertEqual(res["accession"], "VCV000012356")
        self.assertEqual(res["stars"], 3)
        self.assertEqual(res["significance"], "Pathogenic")
        # Ensure exact indexed field query was used, never [Text Word]
        called_term = mock_esearch.call_args.kwargs["term"]
        self.assertIn('[Variant Name]', called_term)
        self.assertNotIn('[Text Word]', called_term)

    @patch("analysis.engine.integrations.hpa.cached_get_text")
    @patch("analysis.engine.integrations.hpa.cached_get_json")
    def test_hpa_parses_consensus_xml_rna_ntpm_and_requests_rnatsm(self, mock_json, mock_text):
        mock_json.return_value = [
            {
                "Gene": "TP53",
                "Ensembl": "ENSG00000141510",
                "Gene description": "Tumor protein p53",
                "Subcellular main location": ["Nucleoplasm"],
                "RNA tissue specificity": "Low tissue specificity",
            }
        ]
        mock_text.return_value = """
        <proteinAtlas><entry>
          <rnaExpression assayType="consensusTissue">
            <data>
              <tissue organ="Connective">Adipose tissue</tissue>
              <level type="normalizedRNAExpression" unitRNA="nTPM" expRNA="18.2" />
            </data>
            <data>
              <tissue organ="Immune">Bone marrow</tissue>
              <level type="normalizedRNAExpression" unitRNA="nTPM" expRNA="42.7" />
            </data>
          </rnaExpression>
        </entry></proteinAtlas>
        """
        res = HumanProteinAtlasClient.fetch_atlas_data(gene_symbol="TP53")
        self.assertEqual(res["status"], "ok")
        self.assertEqual(len(res["top_rna_tissues"]), 2)
        self.assertEqual(res["top_rna_tissues"][0]["tissue"], "Bone marrow")
        self.assertEqual(res["top_rna_tissues"][0]["ntpm"], 42.7)
        self.assertIn("rnatsm", mock_json.call_args.kwargs["params"]["columns"])

    def test_alphagenome_grch37_guard_skips_live_avi_and_variant_links(self):
        with patch.object(AlphaGenomeClient, "_query_live_avi") as mock_avi:
            res = AlphaGenomeClient.analyze(
                variant_str="chr17:7577538:C>T",
                gene_symbol="TP53",
                genome_build="GRCh37",
            )
            mock_avi.assert_not_called()
        self.assertEqual(res["status"], "grch38_required")
        self.assertEqual(res["links"], {})
        self.assertIn("GRCh38", res["message"])

    @patch("analysis.engine.integrations.gnomad.cached_post_json")
    def test_gnomad_distinguishes_outage_from_genuine_absent_and_fixes_grch37_url(self, mock_post):
        # 1. API outage (resp is None) -> error, global_af=None
        mock_post.return_value = None
        err_res = GnomADClient.fetch_variant_frequency("chr17:7674220:C>T")
        self.assertEqual(err_res["status"], "error")
        self.assertIsNone(err_res["global_af"])
        self.assertIn("unavailable", err_res["rarity"].lower())

        # 2. Non-"Variant not found" GraphQL error -> error
        mock_post.return_value = {"data": None, "errors": [{"message": "Rate limit exceeded"}]}
        gql_err = GnomADClient.fetch_variant_frequency("chr17:7674220:C>T")
        self.assertEqual(gql_err["status"], "error")
        self.assertIsNone(gql_err["global_af"])

        # 3. Genuine "Variant not found" -> absent, global_af=0.0
        mock_post.return_value = {"data": {"variant": None}, "errors": [{"message": "Variant not found"}]}
        abs_res = GnomADClient.fetch_variant_frequency("chr17:7674220:C>T")
        self.assertEqual(abs_res["status"], "absent")
        self.assertEqual(abs_res["global_af"], 0.0)

        # 4. GRCh37 gene constraint URL uses gnomad_r2_1
        mock_post.return_value = {
            "data": {"gene": {"gene_id": "ENSG00000141510", "symbol": "TP53", "gnomad_constraint": {"pli": 0.99, "oe_lof_upper": 0.42}}}
        }
        gene_res = GnomADClient.fetch_gene_constraint("TP53", genome_build="GRCh37")
        self.assertIn("dataset=gnomad_r2_1", gene_res["url"])

    def test_bsai_reverse_complement_and_table1_atg_priority(self):
        # Non-palindromic BsaI (GGTCTC / revcomp GAGACC)
        stats = ORFTranslator.analyze_dna("AAAAAAGAGACCAAAAA")
        bsai = [r for r in stats["restriction_sites"] if r["enzyme"] == "BsaI"]
        self.assertEqual(len(bsai), 1)
        self.assertEqual(bsai[0]["positions"], [7])

        # Table 1 should prioritize real ATG over upstream TTG when >=55% preserved
        dna = "TAATTGGCCGCCATGGCCGCCGCCGCCGCCGCCGCCGCCGCCGCCTAA"
        orf = ORFTranslator.find_best_orf(dna, genetic_code=1)
        self.assertTrue(orf.protein_sequence.startswith("M"))
        self.assertTrue(orf.has_start_codon)

    def test_rcsb_pdb_bfactor_not_mislabeled_as_plddt_and_afdb_url_allowlist(self):
        crystal_pdb = """HEADER    CRYSTAL STRUCTURE
ATOM      1  CA AMET A   1      10.000  10.000  10.000  0.60 18.40           C
ATOM      2  CA BMET A   1      10.200  10.100  10.000  0.40 99.00           C
ATOM      3  CA  ALA A   2      13.800  10.000  10.000  1.00 22.10           C
ENDMDL
MODEL        2
ATOM      1  CA  MET A   1      50.000  50.000  50.000  1.00 80.00           C
ENDMDL
"""
        ctx = BiophysicalEngine.analyze_3d_residue_context(crystal_pdb, residue_pos=1, is_predicted=False)
        self.assertIsNotNone(ctx)
        self.assertIsNone(ctx["local_plddt"])
        self.assertEqual(ctx["local_bfactor"], 18.4)
        self.assertEqual(ctx["confidence_band"], "Experimental PDB")
        self.assertFalse(ctx["is_predicted"])

        # AFDB allowlist rejects non-alphafold hosts
        with patch("analysis.services.structure.cached_get_json") as mock_meta, patch(
            "analysis.services.structure.cached_get_text"
        ) as mock_pdb:
            mock_meta.return_value = [{"entryId": "AF-P04637-F1", "pdbUrl": "https://evil.example.com/p.pdb"}]
            payload = StructureService._fetch_alphafold_db("P04637")
            self.assertIsNone(payload.pdb_data)
            mock_pdb.assert_not_called()

    @patch("analysis.engine.integrations.string_db.cached_get_json")
    def test_string_synonym_query_does_not_return_self_as_partner(self, mock_get):
        mock_get.return_value = [
            {"stringId_A": "9606.ENSP00000269305", "preferredName_A": "TP53", "stringId_B": "9606.ENSP00000212015", "preferredName_B": "SIRT1", "score": 0.999},
            {"stringId_A": "9606.ENSP00000269305", "preferredName_A": "TP53", "stringId_B": "9606.ENSP00000258149", "preferredName_B": "MDM2", "score": 0.999},
        ]
        res = StringClient.fetch_interactions("P53", taxon_id=9606)
        self.assertEqual(res["status"], "ok")
        names = [p["partner"] for p in res["partners"]]
        self.assertEqual(set(names), {"SIRT1", "MDM2"})
        self.assertNotIn("TP53", names)
        self.assertIn("9606.ENSP00000269305", res["portal_url"])

    @patch("analysis.engine.integrations.ensembl.cached_get_json")
    def test_ensembl_species_ensa_and_multiallelic_vep(self, mock_get):
        # ENSA gene must use /lookup/symbol/, not /lookup/id/, and normalize Ensembl's "human" species to Homo sapiens (9606)
        mock_get.return_value = {"id": "ENSG00000143420", "display_name": "ENSA", "species": "human", "seq_region_name": "1", "start": 150620000, "end": 150630000, "strand": 1}
        res_ensa = EnsemblClient.lookup_gene("ENSA")
        self.assertEqual(res_ensa["ensembl_id"], "ENSG00000143420")
        self.assertEqual(res_ensa["organism"], "Homo sapiens")
        self.assertEqual(res_ensa["taxon_id"], 9606)
        self.assertIn("/Homo_sapiens/Gene/Summary", res_ensa["url"])
        self.assertIn("/lookup/symbol/", mock_get.call_args[0][0])

        # Non-human Ensembl ID preserves real species & organism
        mock_get.return_value = {"id": "ENSMUSG00000059552", "display_name": "Trp53", "species": "mus_musculus", "seq_region_name": "11", "start": 69580359, "end": 69591873, "strand": 1}
        res_mouse = EnsemblClient.lookup_gene("ENSMUSG00000059552")
        self.assertEqual(res_mouse["organism"], "Mus musculus")
        self.assertEqual(res_mouse["taxon_id"], 10090)
        self.assertIn("Mus_musculus", res_mouse["url"])

        # Multi-allelic rsID uses chosen["variant_allele"] and preserves 0.0 AlphaMissense score
        mock_get.return_value = [
            {
                "input": "rs28934576",
                "seq_region_name": "17",
                "start": 7673802,
                "strand": 1,
                "allele_string": "C/A/G/T",
                "most_severe_consequence": "missense_variant",
                "transcript_consequences": [
                    {
                        "gene_symbol": "TP53",
                        "gene_id": "ENSG00000141510",
                        "mane_select": "NM_000546.6",
                        "variant_allele": "T",
                        "alphamissense": {"am_pathogenicity": 0.0, "am_class": "likely_benign"},
                    }
                ],
            }
        ]
        vep = EnsemblClient.run_vep({"rsid": "rs28934576"})
        self.assertEqual(vep["resolved_variant_str"], "chr17:7673802:C>T")
        self.assertEqual(vep["alphamissense_score"], 0.0)

    @patch.object(StructureService, "resolve_structure")
    @patch.object(StringClient, "fetch_interactions")
    @patch.object(GnomADClient, "fetch_gene_constraint")
    @patch.object(InterProClient, "fetch_domains")
    @patch.object(HumanProteinAtlasClient, "fetch_atlas_data")
    @patch.object(QuickGOClient, "fetch_go_annotations")
    @patch.object(EnsemblClient, "lookup_gene")
    @patch.object(UniProtClient, "fetch_by_refseq")
    def test_refseq_identifier_pipeline_resolves_cleanly(
        self, mock_refseq, mock_ens, mock_qgo, mock_hpa, mock_ipr, mock_gnomad, mock_str, mock_struct
    ):
        mock_refseq.return_value = {
            "uniprot_id": "P04637",
            "protein_name": "Cellular tumor antigen p53",
            "gene_symbol": "TP53",
            "organism": "Homo sapiens",
            "taxon_id": 9606,
            "canonical_sequence": "MEEPQSDPSVEPPLSQETFSDLWKLLPENN",
            "function": "Tumor suppressor.",
            "ensembl_gene_id": "ENSG00000141510",
            "pdb_entries": [],
        }
        mock_ens.return_value = {"ensembl_id": "ENSG00000141510", "gene_symbol": "TP53", "genomic_interval": "chr17:7661779-7687538"}
        mock_qgo.return_value = {"status": "ok", "biological_process": [], "molecular_function": [], "cellular_component": []}
        mock_hpa.return_value = {"status": "ok", "subcellular_main": ["Nucleoplasm"], "ihc_tissues": [], "top_rna_tissues": []}
        mock_ipr.return_value = {"status": "ok", "domains": []}
        mock_gnomad.return_value = {"status": "ok", "pli": 0.99, "loeuf": 0.42}
        mock_str.return_value = {"status": "ok", "partners": []}
        mock_struct.return_value = StructurePayload(pdb_data=SAMPLE_PDB, source="AlphaFold DB v6", accession="AF-P04637-F1", mean_plddt=82.4)

        payload = IngestService.process({"raw_text": "NM_000546.6"})
        self.assertEqual(payload.metadata["identifier_type"], "refseq")
        proj = AnalysisProject.objects.create(
            user=self.user_a,
            title=payload.title,
            input_type=payload.input_type,
            sequence_type=payload.sequence_type,
            input_sequence=payload.normalized_input,
            sequence_hash=payload.sequence_hash,
            input_metadata=payload.metadata,
        )
        run_analysis_pipeline(str(proj.id))
        proj.refresh_from_db()
        self.assertEqual(proj.status, "COMPLETED")
        self.assertEqual(proj.result.uniprot_id, "P04637")
        self.assertEqual(proj.result.gene_symbol, "TP53")

    def test_caller_scoped_dedup_csv_formula_neutralization_and_throttles(self):
        from analysis.views import (
            APITokenView,
            ExportAnonThrottle,
            ExportUserThrottle,
            ProjectExportView,
            ProjectStatusView,
            StatusAnonThrottle,
            StatusUserThrottle,
            TokenUserThrottle,
            _csv_safe,
            _sanitize_slug,
        )

        # Verify scoped throttle classes are attached with expected scopes & fallback rates
        self.assertEqual(ProjectStatusView.throttle_classes, [StatusAnonThrottle, StatusUserThrottle])
        self.assertEqual(ProjectExportView.throttle_classes, [ExportAnonThrottle, ExportUserThrottle])
        self.assertEqual(APITokenView.throttle_classes, [TokenUserThrottle])
        self.assertEqual(StatusAnonThrottle().get_rate(), "600/hour")
        self.assertEqual(StatusUserThrottle().get_rate(), "2400/hour")
        self.assertEqual(ExportAnonThrottle().get_rate(), "60/hour")
        self.assertEqual(ExportUserThrottle().get_rate(), "300/hour")
        self.assertEqual(TokenUserThrottle().get_rate(), "20/hour")

        # Verify CSV formula neutralization & slug sanitization
        self.assertEqual(_csv_safe("=HYPERLINK(1)"), "'=HYPERLINK(1)")
        self.assertEqual(_csv_safe("+CMD()"), "'+CMD()")
        self.assertEqual(_csv_safe("-2+3"), "'-2+3")
        self.assertEqual(_csv_safe("@SUM(A1)"), "'@SUM(A1)")
        self.assertEqual(_csv_safe(-1.0), -1.0)
        self.assertEqual(_sanitize_slug('TP53"; evil\r\n.csv'), "TP53___evil__.csv")

        # Verify caller-scoped deduplication: User A's completed project must NOT leak to User B
        payload = IngestService.process({"raw_text": "P04637", "tissue_context": "SecretTissue"})
        proj_a = AnalysisProject.objects.create(
            user=self.user_a,
            title="User A Secret",
            input_type=payload.input_type,
            sequence_type=payload.sequence_type,
            input_sequence=payload.normalized_input,
            sequence_hash=payload.sequence_hash,
            input_metadata=payload.metadata,
            status="COMPLETED",
        )
        AnalysisResult.objects.create(
            project=proj_a,
            organism="Homo sapiens",
            gene_symbol="TP53",
            report={"text": "secret", "data": {}},
        )

        # Different tissue_context produces a different hash
        payload_diff_tissue = IngestService.process({"raw_text": "P04637", "tissue_context": "Liver"})
        self.assertNotEqual(payload.sequence_hash, payload_diff_tissue.sequence_hash)

        # User B submitting same input + tissue must NOT hit User A's cache
        client_b = Client()
        client_b.force_login(self.user_b)
        with patch("analysis.views.run_analysis_pipeline.delay") as mock_delay:
            mock_delay.return_value = SimpleNamespace(id="fake-task-id")
            resp_b = client_b.post(
                reverse("analyze"),
                data={"raw_text": "P04637", "tissue_context": "SecretTissue"},
                content_type="application/json",
            )
            self.assertEqual(resp_b.status_code, 201)
            self.assertFalse(resp_b.json()["cache_hit"])
            mock_delay.assert_called_once()

        # Non-coding variant FASTA export returns 404 instead of raw coordinates
        nc_proj = AnalysisProject.objects.create(
            user=self.user_a,
            title="Non-coding Variant",
            input_type="VARIANT",
            sequence_type="VARIANT",
            input_sequence="chr9:128225994:G>A",
            status="COMPLETED",
        )
        AnalysisResult.objects.create(
            project=nc_proj,
            organism="Homo sapiens",
            gene_symbol="",
            translated_sequence="",
            report={"text": "ok", "data": {}},
        )
        client_a = Client()
        client_a.force_login(self.user_a)
        fasta_resp = client_a.get(reverse("api_project_export", args=[nc_proj.id, "fasta"]))
        self.assertEqual(fasta_resp.status_code, 404)

        # APITokenView sets Cache-Control: no-store, private
        tok_resp = client_a.get(reverse("api_token"))
        self.assertEqual(tok_resp.status_code, 200)
        self.assertIn("no-store", tok_resp["Cache-Control"])

    def test_ingest_security_and_narrative_edge_cases(self):
        # Null byte rejected
        with self.assertRaises(ValidationError):
            IngestService.process({"raw_text": "ATGGCC\x00CTGTGGATGCGCCTCCTG"})
        # ref == alt rejected
        with self.assertRaises(ValidationError):
            IngestService.process({"raw_text": "chr17:7674220:C>C"})
        # Over-length DNA rejected (>50,000 nt)
        with self.assertRaises(ValidationError):
            IngestService.process({"raw_text": "A" * 50_001, "input_mode": "dna"})
        # ENSG without underscore accepted in HGVS
        p_ensg = IngestService.process({"raw_text": "ENSG00000141510:g.7674220C>T"})
        self.assertEqual(p_ensg.input_type, "VARIANT")
        # Case-insensitive AA shorthand
        p_case = IngestService.process({"raw_text": "TP53 p.r248q"})
        self.assertEqual(p_case.metadata["primary_variant"]["old_aa"], "R")
        self.assertEqual(p_case.metadata["primary_variant"]["new_aa"], "Q")

        # Narrative: no duplicate electrostatic sentence, no cavity on nonsense, <0.01% formatting
        bio_rq = BiophysicalEngine.calculate_deltas("R", "Q", position=248)
        narr_rq = NarrativeComposer.generate_reports({"organism": "Homo sapiens", "gene_symbol": "TP53", "biophysics": bio_rq})
        self.assertEqual(narr_rq["plain"].lower().count("electrostatic"), 1)

        bio_stop = BiophysicalEngine.calculate_deltas("W", "*", position=53)
        narr_stop = NarrativeComposer.generate_reports({
            "organism": "Homo sapiens",
            "gene_symbol": "TP53",
            "biophysics": bio_stop,
            "alphagenome": {"status": "ok", "avi_scores": {"phred_score": 45.0, "top_percentile": 0.003}},
        })
        self.assertNotIn("cavity", narr_stop["plain"].lower())
        self.assertIn("<0.01%", narr_stop["plain"])
        self.assertIn("<0.01%", narr_stop["technical"])
