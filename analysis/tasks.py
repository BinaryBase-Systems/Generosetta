import logging
import time
from datetime import datetime, timezone
from typing import Any

from celery import shared_task
from django.utils import timezone as dj_timezone

from .engine.alignment import VariantAlignmentCaller
from .engine.biophysics import BiophysicalEngine
from .engine.integrations import EnsemblClient, UniProtClient
from .engine.narrative import NarrativeComposer
from .engine.router import get_strategy
from .models import AnalysisProject, AnalysisResult
from .services.scanner import OrganismScanner, ScanResult
from .services.structure import StructureService
from .services.translation import ORFTranslator

logger = logging.getLogger(__name__)


def _update_stage(project_id, stage: str, pct: int, status: str = "PROCESSING") -> None:
    AnalysisProject.objects.filter(id=project_id).update(
        status=status,
        current_stage=stage,
        progress_pct=min(max(int(pct), 0), 100),
    )


def _mark_failed(project_id, error_message: str) -> None:
    logger.error("Pipeline FAILED for project %s: %s", project_id, error_message)
    AnalysisProject.objects.filter(id=project_id).update(
        status="FAILED",
        current_stage="Failed",
        error_message=error_message[:1500],
    )


@shared_task(
    bind=True,
    max_retries=2,
    default_retry_delay=8,
    soft_time_limit=240,
    time_limit=300,
)
def run_analysis_pipeline(self, project_id):
    """
    End-to-end GeneRosetta 2.0 bioinformatics pipeline supporting:
      - DNA / RNA / Protein FASTA & raw sequences (BLAST + Entrez + 6-frame ORF + Reference Alignment)
      - Real VCF & direct variant notations (Ensembl VEP + AlphaMissense + ClinVar + gnomAD + AlphaGenome)
      - Direct Gene Symbols / UniProt / Ensembl / RefSeq accessions (sub-second resolution)
      - Parallel enrichment (UniProt, QuickGO, Human Protein Atlas, InterPro, gnomAD, ClinVar, STRING, AlphaGenome)
      - 3-tier 3D structure waterfall (AlphaFold DB v4 -> RCSB PDB -> ESMFold) + 3D residue burial analysis
    """
    t0 = time.monotonic()
    logger.info("Pipeline Started: Project %s", project_id)

    try:
        project = AnalysisProject.objects.get(id=project_id)
    except AnalysisProject.DoesNotExist:
        logger.error("Project %s not found; aborting task.", project_id)
        return

    try:
        _update_stage(project_id, "Initializing analysis pipeline", 10)
        meta = project.input_metadata or {}
        genome_build = meta.get("genome_build", "GRCh38")
        genetic_code_override = int(meta.get("genetic_code") or 0)
        tissue_context = meta.get("tissue_context", "")

        organism = "Unknown"
        gene_symbol = "Unknown Gene"
        taxon_id: int | None = None
        uniprot_id = ""
        ensembl_id = ""
        genomic_interval = ""

        scan_dict: dict[str, Any] = {}
        dna_stats: dict[str, Any] = {}
        orf_dict: dict[str, Any] = {}
        alignment_dict: dict[str, Any] = {}
        uniprot_data: dict[str, Any] | None = None
        ensembl_gene_data: dict[str, Any] | None = None
        vep_data: dict[str, Any] | None = None
        vcf_vep_summary: list[dict[str, Any]] = []

        protein_sequence = ""
        detected_mutations: list[dict[str, Any]] = []
        primary_old_aa: str | None = None
        primary_new_aa: str | None = None
        primary_pos: int | None = None
        primary_variant_code: str | None = None
        primary_hgvs_c: str | None = None
        resolved_variant_str: str | None = None
        rsid: str | None = None
        orf_has_stop: bool = False

        # =====================================================================
        # BRANCH A: VCF / DIRECT VARIANT INPUT (Instant VEP + UniProt path)
        # =====================================================================
        if project.input_type in ("VCF", "VARIANT"):
            _update_stage(project_id, "Resolving genomic & protein variant via Ensembl VEP", 25)
            primary_var = meta.get("primary_variant") or {}
            all_variants = meta.get("variants") or ([primary_var] if primary_var else [])
            organism = "Homo sapiens"
            taxon_id = 9606

            if primary_var.get("notation_type") == "protein_change":
                # Shorthand like "TP53 p.R248Q"
                gene_symbol = primary_var.get("gene", "Unknown Gene")
                primary_old_aa = primary_var.get("old_aa")
                primary_new_aa = primary_var.get("new_aa")
                primary_pos = primary_var.get("pos")
                primary_variant_code = primary_var.get("variant_code")
                detected_mutations = [
                    {
                        "type": "nonsense" if primary_new_aa == "*" else "missense",
                        "position": primary_pos,
                        "old_aa": primary_old_aa,
                        "new_aa": primary_new_aa,
                        "hgvs_p": primary_variant_code,
                        "short_p": primary_variant_code,
                        "gene": gene_symbol,
                    }
                ]
                # Attempt Ensembl VEP resolution from 3-letter HGVS protein change
                # so protein shorthand also unlocks GRCh38 coords, AlphaMissense, gnomAD AF, and live AlphaGenome AVI
                aa1_to_aa3 = {
                    "A": "Ala", "R": "Arg", "N": "Asn", "D": "Asp", "C": "Cys",
                    "E": "Glu", "Q": "Gln", "G": "Gly", "H": "His", "I": "Ile",
                    "L": "Leu", "K": "Lys", "M": "Met", "F": "Phe", "P": "Pro",
                    "S": "Ser", "T": "Thr", "W": "Trp", "Y": "Tyr", "V": "Val",
                    "*": "Ter",
                }
                if (
                    gene_symbol
                    and gene_symbol != "Unknown Gene"
                    and primary_old_aa in aa1_to_aa3
                    and primary_new_aa in aa1_to_aa3
                    and primary_pos
                ):
                    hgvs_p3 = f"{gene_symbol}:p.{aa1_to_aa3[primary_old_aa]}{primary_pos}{aa1_to_aa3[primary_new_aa]}"
                    vep_data = EnsemblClient.run_vep({"hgvs": hgvs_p3}, species="human", genome_build=genome_build)
                    if vep_data:
                        resolved_variant_str = vep_data.get("resolved_variant_str") or resolved_variant_str
                        rsid = vep_data.get("rsid") or rsid
                        ensembl_id = vep_data.get("ensembl_gene_id") or ensembl_id
                        vep_hgvsp = (vep_data.get("hgvsp") or "").split(":")[-1]
                        vep_hgvsc = (vep_data.get("hgvsc") or "").split(":")[-1]
                        if vep_hgvsp:
                            primary_variant_code = vep_hgvsp
                            detected_mutations[0]["hgvs_p"] = vep_hgvsp
                        if vep_hgvsc:
                            primary_hgvs_c = vep_hgvsc

                ensembl_gene_data = EnsemblClient.lookup_gene(gene_symbol, genome_build=genome_build)
                if ensembl_gene_data:
                    ensembl_id = ensembl_gene_data.get("ensembl_id", "") or ensembl_id
                    genomic_interval = ensembl_gene_data.get("genomic_interval", "")
                uniprot_data = UniProtClient.fetch_protein_data("Homo sapiens", gene_symbol, taxon_id=9606)
                if isinstance(uniprot_data, dict):
                    uniprot_id = uniprot_data.get("uniprot_id", "")
                    protein_sequence = uniprot_data.get("canonical_sequence", "")
                    ensembl_id = ensembl_id or uniprot_data.get("ensembl_gene_id", "")
            else:
                # Genomic coordinate, VCF, rsID, or transcript HGVS
                vep_data = EnsemblClient.run_vep(primary_var, species="human", genome_build=genome_build)
                resolved_variant_str = (
                    (vep_data or {}).get("resolved_variant_str")
                    or primary_var.get("variant_str")
                )
                rsid = (vep_data or {}).get("rsid") or primary_var.get("rsid")
                if vep_data:
                    gene_symbol = vep_data.get("gene_symbol") or "Unknown Gene"
                    ensembl_id = vep_data.get("ensembl_gene_id") or ""
                    primary_old_aa = vep_data.get("old_aa")
                    primary_new_aa = vep_data.get("new_aa")
                    primary_pos = vep_data.get("protein_position")
                    primary_hgvs_c = (vep_data.get("hgvsc") or "").split(":")[-1] or None
                    primary_variant_code = (
                        (vep_data.get("hgvsp") or "").split(":")[-1]
                        or primary_hgvs_c
                        or resolved_variant_str
                    )
                    if primary_old_aa and primary_new_aa and primary_pos:
                        conseq_low = str(vep_data.get("most_severe_consequence") or "").lower()
                        if "frameshift" in conseq_low:
                            mut_type = "frameshift"
                        elif primary_new_aa == "*" or "stop_gained" in conseq_low:
                            mut_type = "nonsense"
                        elif "deletion" in conseq_low or primary_new_aa == "-":
                            mut_type = "deletion"
                        elif "insertion" in conseq_low or primary_old_aa == "-":
                            mut_type = "insertion"
                        elif "synonymous" in conseq_low:
                            mut_type = "synonymous"
                        else:
                            mut_type = "missense"
                        detected_mutations = [
                            {
                                "type": mut_type,
                                "position": primary_pos,
                                "old_aa": primary_old_aa,
                                "new_aa": primary_new_aa,
                                "hgvs_p": primary_variant_code,
                                "short_p": f"p.{primary_old_aa}{primary_pos}{primary_new_aa}",
                                "gene": gene_symbol,
                            }
                        ]
                elif not resolved_variant_str:
                    _mark_failed(
                        project_id,
                        f"Could not resolve variant '{project.input_sequence}' via Ensembl VEP ({genome_build}).",
                    )
                    return

                # Fetch gene & UniProt context
                if ensembl_id or (gene_symbol and gene_symbol != "Unknown Gene"):
                    ensembl_gene_data = EnsemblClient.lookup_gene(
                        ensembl_id or gene_symbol, genome_build=genome_build
                    )
                    if ensembl_gene_data:
                        ensembl_id = ensembl_id or ensembl_gene_data.get("ensembl_id", "")
                        genomic_interval = ensembl_gene_data.get("genomic_interval", "")
                    uniprot_data = UniProtClient.fetch_protein_data(
                        "Homo sapiens", gene_symbol, taxon_id=9606
                    )
                    if isinstance(uniprot_data, dict):
                        uniprot_id = uniprot_data.get("uniprot_id", "")
                        protein_sequence = uniprot_data.get("canonical_sequence", "")

                # Annotate additional VCF records (up to 6 total) for batch callset summary
                if vep_data:
                    vcf_vep_summary.append(vep_data)
                for extra_var in all_variants[1:6]:
                    extra_vep = EnsemblClient.run_vep(extra_var, species="human", genome_build=genome_build)
                    if extra_vep:
                        vcf_vep_summary.append(extra_vep)

        # =====================================================================
        # BRANCH B: DIRECT GENE SYMBOL / ACCESSION LOOKUP (Instant path)
        # =====================================================================
        elif project.input_type == "IDENTIFIER":
            _update_stage(project_id, "Resolving gene / database accession", 25)
            ident = meta.get("identifier") or project.input_sequence
            id_type = meta.get("identifier_type", "gene_symbol")

            if id_type == "uniprot":
                uniprot_data = UniProtClient.fetch_by_accession(ident)
                if uniprot_data:
                    uniprot_id = uniprot_data.get("uniprot_id", "")
                    gene_symbol = uniprot_data.get("gene_symbol") or ident
                    organism = uniprot_data.get("organism") or "Unknown"
                    taxon_id = uniprot_data.get("taxon_id")
                    ensembl_id = uniprot_data.get("ensembl_gene_id", "")
                    protein_sequence = uniprot_data.get("canonical_sequence", "")
            elif id_type == "ensembl":
                ensembl_gene_data = EnsemblClient.lookup_gene(ident, genome_build=genome_build)
                if ensembl_gene_data:
                    ensembl_id = ensembl_gene_data.get("ensembl_id", "")
                    gene_symbol = ensembl_gene_data.get("gene_symbol") or ident
                    genomic_interval = ensembl_gene_data.get("genomic_interval", "")
                    organism = ensembl_gene_data.get("organism") or "Unknown"
                    taxon_id = ensembl_gene_data.get("taxon_id")
                    uniprot_data = UniProtClient.fetch_protein_data(organism, gene_symbol, taxon_id=taxon_id)
                    if isinstance(uniprot_data, dict) and uniprot_data.get("uniprot_id"):
                        uniprot_id = uniprot_data.get("uniprot_id", "")
                        protein_sequence = uniprot_data.get("canonical_sequence", "")
                        organism = uniprot_data.get("organism") or organism
                        taxon_id = taxon_id or uniprot_data.get("taxon_id")
            elif id_type == "refseq":
                uniprot_data = UniProtClient.fetch_by_refseq(ident)
                if isinstance(uniprot_data, dict) and uniprot_data.get("uniprot_id"):
                    uniprot_id = uniprot_data.get("uniprot_id", "")
                    gene_symbol = uniprot_data.get("gene_symbol") or ident
                    organism = uniprot_data.get("organism") or "Unknown"
                    taxon_id = uniprot_data.get("taxon_id")
                    ensembl_id = uniprot_data.get("ensembl_gene_id", "")
                    protein_sequence = uniprot_data.get("canonical_sequence", "")
                    if taxon_id == 9606 and (ensembl_id or gene_symbol):
                        ensembl_gene_data = EnsemblClient.lookup_gene(
                            ensembl_id or gene_symbol, genome_build=genome_build
                        )
                        if ensembl_gene_data:
                            ensembl_id = ensembl_id or ensembl_gene_data.get("ensembl_id", "")
                            genomic_interval = ensembl_gene_data.get("genomic_interval", "")
                else:
                    ensembl_gene_data = EnsemblClient.lookup_refseq_xref(ident, genome_build=genome_build)
                    if ensembl_gene_data:
                        ensembl_id = ensembl_gene_data.get("ensembl_id", "")
                        gene_symbol = ensembl_gene_data.get("gene_symbol") or ident
                        genomic_interval = ensembl_gene_data.get("genomic_interval", "")
                        organism = ensembl_gene_data.get("organism") or "Homo sapiens"
                        taxon_id = ensembl_gene_data.get("taxon_id") or 9606
                        uniprot_data = UniProtClient.fetch_protein_data(organism, gene_symbol, taxon_id=taxon_id)
                        if isinstance(uniprot_data, dict) and uniprot_data.get("uniprot_id"):
                            uniprot_id = uniprot_data.get("uniprot_id", "")
                            protein_sequence = uniprot_data.get("canonical_sequence", "")
            else:
                # Gene symbol: try Human Ensembl + UniProt first, then universal UniProt
                ensembl_gene_data = EnsemblClient.lookup_gene(ident, genome_build=genome_build)
                if ensembl_gene_data:
                    ensembl_id = ensembl_gene_data.get("ensembl_id", "")
                    gene_symbol = ensembl_gene_data.get("gene_symbol") or ident
                    genomic_interval = ensembl_gene_data.get("genomic_interval", "")
                    organism = ensembl_gene_data.get("organism") or "Homo sapiens"
                    taxon_id = ensembl_gene_data.get("taxon_id") or 9606
                    uniprot_data = UniProtClient.fetch_protein_data(organism, gene_symbol, taxon_id=taxon_id)
                else:
                    uniprot_data = UniProtClient.fetch_protein_data(None, ident)
                    if isinstance(uniprot_data, dict) and uniprot_data.get("uniprot_id"):
                        gene_symbol = uniprot_data.get("gene_symbol") or ident
                        organism = uniprot_data.get("organism") or "Unknown"
                        taxon_id = uniprot_data.get("taxon_id")
                        ensembl_id = uniprot_data.get("ensembl_gene_id", "")

                if isinstance(uniprot_data, dict) and uniprot_data.get("uniprot_id"):
                    uniprot_id = uniprot_data.get("uniprot_id", "")
                    protein_sequence = uniprot_data.get("canonical_sequence", "")

            if not uniprot_id and not ensembl_id:
                _mark_failed(
                    project_id,
                    f"Identifier '{ident}' could not be resolved in UniProt or Ensembl. Verify the symbol or accession.",
                )
                return

        # =====================================================================
        # BRANCH C: RAW / FASTA DNA, RNA, OR PROTEIN SEQUENCE
        # =====================================================================
        else:
            _update_stage(project_id, "Fingerprinting organism & gene via NCBI BLAST", 25)
            scan: ScanResult = OrganismScanner.identify_sequence(
                project.input_sequence,
                sequence_type=project.sequence_type,
            )

            # CRITICAL FIX: Never ignore scanner failure & overwrite FAILED with COMPLETED
            if scan.failed:
                _mark_failed(project_id, scan.error or "NCBI BLAST organism identification failed.")
                return

            organism = scan.organism
            gene_symbol = scan.gene_name
            taxon_id = scan.taxon_id
            scan_dict = scan.to_dict()

            _update_stage(project_id, "Analyzing reading frames & aligning against reference", 45)
            if project.sequence_type == "PROTEIN":
                protein_sequence = project.input_sequence
            else:
                dna_stats = ORFTranslator.analyze_dna(project.input_sequence)
                table_id, table_name = ORFTranslator.select_genetic_code(
                    organism=organism,
                    gene_name=gene_symbol,
                    override=genetic_code_override,
                )
                orf_res = ORFTranslator.find_best_orf(
                    project.input_sequence,
                    genetic_code=table_id,
                    genetic_code_name=table_name,
                    preferred_frame=scan.hsp_frame if scan.blast_program in ("blastx", "tblastn") else None,
                )
                protein_sequence = orf_res.protein_sequence
                orf_has_stop = orf_res.has_stop_codon
                orf_dict = orf_res.to_dict()

            # Fetch canonical UniProt entry & auto-detect mutations by pairwise alignment!
            if gene_symbol and gene_symbol != "Unknown Gene":
                uniprot_data = UniProtClient.fetch_protein_data(organism, gene_symbol, taxon_id=taxon_id)
                if isinstance(uniprot_data, dict) and uniprot_data.get("uniprot_id"):
                    uniprot_id = uniprot_data.get("uniprot_id", "")
                    taxon_id = taxon_id or uniprot_data.get("taxon_id")
                    ensembl_id = uniprot_data.get("ensembl_gene_id", "")

                    canonical_seq = uniprot_data.get("canonical_sequence", "")
                    if canonical_seq and protein_sequence:
                        alignment_dict = VariantAlignmentCaller.align_and_call(
                            protein_sequence,
                            canonical_seq,
                            gene_symbol=gene_symbol,
                            has_stop_codon=orf_has_stop,
                        )
                        detected_mutations = alignment_dict.get("mutations") or []
                        if detected_mutations:
                            m0 = detected_mutations[0]
                            primary_old_aa = m0.get("old_aa")
                            primary_new_aa = m0.get("new_aa")
                            primary_pos = m0.get("position")
                            primary_variant_code = m0.get("hgvs_p") or m0.get("short_p")

            if (taxon_id == 9606 or "homo sapiens" in organism.lower()) and gene_symbol != "Unknown Gene":
                ensembl_gene_data = EnsemblClient.lookup_gene(
                    ensembl_id or gene_symbol, genome_build=genome_build
                )
                if ensembl_gene_data:
                    ensembl_id = ensembl_id or ensembl_gene_data.get("ensembl_id", "")
                    genomic_interval = ensembl_gene_data.get("genomic_interval", "")

        # =====================================================================
        # STAGE 4: MULTI-DATABASE BIOLOGICAL ENRICHMENT (CONCURRENT)
        # =====================================================================
        _update_stage(
            project_id,
            "Enriching biology (UniProt · QuickGO · HPA · ClinVar · gnomAD · InterPro · STRING · AlphaGenome)",
            65,
        )
        strategy = get_strategy(organism, taxon_id=taxon_id)
        strategy_context = {
            "organism": organism,
            "taxon_id": taxon_id,
            "gene": gene_symbol,
            "uniprot_id": uniprot_id,
            "uniprot_data": uniprot_data,
            "ensembl_id": ensembl_id,
            "genome_build": genome_build,
            "genomic_interval": genomic_interval,
            "tissue_context": tissue_context,
            "old_aa": primary_old_aa,
            "new_aa": primary_new_aa,
            "position": primary_pos,
            "variant_code": primary_variant_code,
            "hgvs_c": primary_hgvs_c,
            "resolved_variant_str": resolved_variant_str,
            "rsid": rsid,
            "mutations": detected_mutations,
        }
        strategy_result = strategy.execute(strategy_context)

        # Backfill IDs if strategy resolved UniProt/HPA
        func_out = strategy_result.get("functional") or {}
        if isinstance(func_out, dict):
            uniprot_id = uniprot_id or func_out.get("uniprot_id", "")
            taxon_id = taxon_id or func_out.get("taxon_id")
            ensembl_id = ensembl_id or func_out.get("ensembl_gene_id", "")
            if not protein_sequence:
                protein_sequence = func_out.get("canonical_sequence", "")
        hpa_out = strategy_result.get("hpa") or {}
        if isinstance(hpa_out, dict) and not ensembl_id:
            ensembl_id = hpa_out.get("ensembl_id", "")

        # =====================================================================
        # STAGE 5: 3D STRUCTURE WATERFALL & STRUCTURAL CONTEXT
        # =====================================================================
        _update_stage(project_id, "Resolving 3D protein structure (AlphaFold DB / RCSB PDB / ESMFold)", 85)
        pdb_entries = func_out.get("pdb_entries") if isinstance(func_out, dict) else None
        struct_payload = StructureService.resolve_structure(
            protein_sequence=protein_sequence,
            uniprot_id=uniprot_id or None,
            pdb_entries=pdb_entries,
        )

        # Compute whole-protein physicochemical profile & 3D residue burial for detected mutations
        protein_profile = BiophysicalEngine.analyze_protein_profile(protein_sequence)
        enriched_mutations = strategy_result.get("mutations") or []
        if struct_payload.pdb_data and enriched_mutations:
            for mut in enriched_mutations:
                pos = mut.get("position")
                if pos:
                    mut["structure_context"] = BiophysicalEngine.analyze_3d_residue_context(
                        struct_payload.pdb_data,
                        pos,
                        plddt_scale=struct_payload.plddt_scale,
                        is_predicted=struct_payload.is_predicted,
                    )

        # =====================================================================
        # STAGE 6: SYNTHESIZE DUAL-MODE NARRATIVES & SAVE PROVENANCE
        # =====================================================================
        _update_stage(project_id, "Synthesizing natural-language & technical reports", 95)

        # Trim huge canonical_sequence from stored JSON functional blob (stored once on translated_sequence)
        func_clean = dict(func_out) if isinstance(func_out, dict) else {}
        func_clean.pop("canonical_sequence", None)

        dossier: dict[str, Any] = {
            "organism": organism,
            "taxon_id": taxon_id,
            "gene_symbol": gene_symbol,
            "uniprot_id": uniprot_id,
            "ensembl_id": ensembl_id,
            "strategy_used": strategy_result.get("strategy_used"),
            "scan": scan_dict,
            "dna_stats": dna_stats,
            "orf": orf_dict,
            "protein_profile": protein_profile,
            "alignment": alignment_dict,
            "vep": vep_data,
            "vcf_vep_summary": vcf_vep_summary,
            "biophysics": strategy_result.get("biophysics"),
            "mutations": enriched_mutations,
            "clinical": strategy_result.get("clinical"),
            "functional": func_clean,
            "ensembl_gene": ensembl_gene_data,
            "quickgo": strategy_result.get("quickgo"),
            "hpa": strategy_result.get("hpa"),
            "interpro": strategy_result.get("interpro"),
            "gnomad": strategy_result.get("gnomad"),
            "string_ppi": strategy_result.get("string_ppi"),
            "alphagenome": strategy_result.get("alphagenome"),
            "structure": struct_payload.to_meta(),
        }

        narratives = NarrativeComposer.generate_reports(dossier)
        elapsed_sec = round(time.monotonic() - t0, 2)

        provenance = {
            "pipeline_version": "GeneRosetta 2.0",
            "completed_utc": datetime.now(timezone.utc).isoformat(),
            "elapsed_seconds": elapsed_sec,
            "genome_build": genome_build,
            "sources_consulted": [
                src
                for src, active in [
                    ("NCBI BLAST / Entrez", bool(scan_dict)),
                    ("UniProtKB", bool(uniprot_id)),
                    ("EMBL-EBI QuickGO", (strategy_result.get("quickgo") or {}).get("status") == "ok"),
                    ("Human Protein Atlas", (strategy_result.get("hpa") or {}).get("status") == "ok"),
                    ("Ensembl REST / VEP", bool(vep_data or ensembl_gene_data)),
                    ("NCBI ClinVar", (strategy_result.get("clinical") or {}).get("status") == "ok"),
                    ("gnomAD v4", bool(((strategy_result.get("gnomad") or {}).get("constraint") or {}).get("status") == "ok")),
                    ("EMBL-EBI InterPro", (strategy_result.get("interpro") or {}).get("status") == "ok"),
                    ("STRING PPI", (strategy_result.get("string_ppi") or {}).get("status") == "ok"),
                    ("AlphaGenome (Research Use Only)", (strategy_result.get("alphagenome") or {}).get("status") in {"ok", "atlas_links_ready"}),
                    (struct_payload.source, bool(struct_payload.pdb_data)),
                ]
                if active
            ],
        }

        result, _ = AnalysisResult.objects.get_or_create(project=project)
        result.organism = organism
        result.gene_symbol = "" if gene_symbol == "Unknown Gene" else gene_symbol
        result.taxon_id = taxon_id
        result.uniprot_id = uniprot_id
        result.ensembl_id = ensembl_id
        result.translated_sequence = protein_sequence
        result.structure_source = struct_payload.source
        result.pdb_data = struct_payload.pdb_data
        result.provenance = provenance
        result.report = {
            "text": narratives["plain"],  # Backward-compatible key
            "narrative_plain": narratives["plain"],
            "narrative_technical": narratives["technical"],
            "data": dossier,
        }
        result.save()

        # Enrich generic title if user didn't supply a custom one
        updated_title = project.title
        if not updated_title or updated_title.startswith(("DNA Sequence", "RNA Sequence", "PROTEIN Sequence")):
            if result.gene_symbol and organism and organism != "Unknown":
                updated_title = f"{result.gene_symbol} ({organism})"[:200]
            elif organism and organism != "Unknown":
                updated_title = organism[:200]

        AnalysisProject.objects.filter(id=project_id).update(
            title=updated_title,
            status="COMPLETED",
            current_stage="Completed",
            progress_pct=100,
            error_message="",
            completed_at=dj_timezone.now(),
        )
        logger.info("Pipeline Finished Successfully for Project %s in %.2fs", project_id, elapsed_sec)

    except Exception as exc:
        logger.exception("Pipeline Failed for Project %s: %s", project_id, exc)
        _mark_failed(
            project_id,
            "An unexpected error occurred while running the analysis pipeline. Please verify your input and try again.",
        )
