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
            b"17\t7674220\trs28934576\tC\tT\t99\tPASS\tGENE=TP53\n"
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
        mock_json.return_value = [{"entryId": "AF-P04637-F1", "pdbUrl": "https://alphafold.ebi.ac.uk/files/AF-P04637-F1.pdb"}]
        mock_text.return_value = SAMPLE_PDB
        payload = StructureService.resolve_structure(uniprot_id="P04637")
        self.assertEqual(payload.source, "AlphaFold DB v4")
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
