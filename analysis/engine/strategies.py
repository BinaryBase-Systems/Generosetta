import logging
from abc import ABC, abstractmethod
from concurrent.futures import ThreadPoolExecutor, as_completed
from typing import Any, Callable

from .biophysics import BiophysicalEngine
from .integrations import (
    AlphaGenomeClient,
    ClinVarClient,
    GnomADClient,
    HumanProteinAtlasClient,
    InterProClient,
    QuickGOClient,
    StringClient,
    UniProtClient,
)

logger = logging.getLogger(__name__)


def _run_parallel(tasks: dict[str, Callable[[], Any]], max_workers: int = 6) -> dict[str, Any]:
    """Executes independent external API calls concurrently with per-call fault isolation."""
    results: dict[str, Any] = {}
    if not tasks:
        return results

    with ThreadPoolExecutor(max_workers=min(max_workers, len(tasks))) as pool:
        future_map = {pool.submit(fn): name for name, fn in tasks.items()}
        for fut in as_completed(future_map):
            name = future_map[fut]
            try:
                results[name] = fut.result()
            except Exception as exc:
                logger.warning("Integration '%s' failed gracefully: %s", name, exc)
                results[name] = {"status": "error", "error": str(exc)}
    return results


def _enrich_mutations_with_biophysics_and_domains(
    mutations: list[dict[str, Any]],
    domains: list[dict[str, Any]],
) -> list[dict[str, Any]]:
    enriched: list[dict[str, Any]] = []
    for mut in mutations[:12]:
        old_aa = mut.get("old_aa")
        new_aa = mut.get("new_aa")
        pos = mut.get("position")
        deltas = BiophysicalEngine.calculate_deltas(old_aa, new_aa, position=pos) if old_aa and new_aa else None
        overlapping = InterProClient.map_residue_to_domains(domains, pos)
        enriched.append(
            {
                **mut,
                "biophysics": deltas,
                "overlapping_domains": [
                    {"accession": d["accession"], "name": d["name"], "start": d["start"], "end": d["end"]}
                    for d in overlapping[:4]
                ],
            }
        )
    return enriched


class AnalysisStrategy(ABC):
    @abstractmethod
    def execute(self, context: dict[str, Any]) -> dict[str, Any]:
        pass


class HumanStrategy(AnalysisStrategy):
    """
    Full clinical + functional + regulatory + spatial multi-database dossier for Homo sapiens (TaxID 9606).
    Integrates: UniProt, QuickGO, Human Protein Atlas, InterPro, gnomAD, ClinVar, STRING, AlphaGenome, Biophysics.
    """

    def execute(self, context: dict[str, Any]) -> dict[str, Any]:
        gene = context.get("gene")
        uniprot_data = context.get("uniprot_data")
        uniprot_id = context.get("uniprot_id") or (uniprot_data or {}).get("uniprot_id") or ""
        ensembl_id = context.get("ensembl_id") or (uniprot_data or {}).get("ensembl_gene_id") or ""
        genome_build = context.get("genome_build", "GRCh38")
        tissue_context = context.get("tissue_context", "")
        genomic_interval = context.get("genomic_interval", "")
        resolved_variant_str = context.get("resolved_variant_str")
        rsid = context.get("rsid")
        variant_code = context.get("variant_code")
        hgvs_c = context.get("hgvs_c")
        mutations = context.get("mutations") or []

        if not uniprot_data and gene and not str(gene).lower().startswith("unknown"):
            uniprot_data = UniProtClient.fetch_protein_data("Homo sapiens", gene, taxon_id=9606)
            if isinstance(uniprot_data, dict):
                uniprot_id = uniprot_id or uniprot_data.get("uniprot_id", "")
                ensembl_id = ensembl_id or uniprot_data.get("ensembl_gene_id", "")

        # Primary mutation biophysics (backward-compatible single dict + full list)
        primary_physics = BiophysicalEngine.calculate_deltas(
            context.get("old_aa"),
            context.get("new_aa"),
            position=context.get("position"),
        )

        # Parallel fan-out across scientific databases
        fanout: dict[str, Callable[[], Any]] = {
            "quickgo": lambda: QuickGOClient.fetch_go_annotations(uniprot_id, taxon_id=9606),
            "hpa": lambda: HumanProteinAtlasClient.fetch_atlas_data(gene_symbol=gene, ensembl_id=ensembl_id),
            "interpro": lambda: InterProClient.fetch_domains(uniprot_id),
            "gnomad_constraint": lambda: GnomADClient.fetch_gene_constraint(gene, genome_build=genome_build),
            "string_ppi": lambda: StringClient.fetch_interactions(gene, taxon_id=9606),
            "alphagenome": lambda: AlphaGenomeClient.analyze(
                variant_str=resolved_variant_str,
                gene_symbol=gene,
                genomic_interval=genomic_interval,
                biosample=tissue_context,
                genome_build=genome_build,
            ),
        }

        if variant_code or rsid or hgvs_c:
            fanout["clinvar"] = lambda: ClinVarClient.fetch_variant_data(
                gene, variant_code=variant_code, rsid=rsid, hgvs_c=hgvs_c
            )
        if resolved_variant_str and ">" in resolved_variant_str:
            fanout["gnomad_variant"] = lambda: GnomADClient.fetch_variant_frequency(
                resolved_variant_str, genome_build=genome_build
            )

        ext = _run_parallel(fanout, max_workers=6)
        domains = (ext.get("interpro") or {}).get("domains") or []
        enriched_mutations = _enrich_mutations_with_biophysics_and_domains(mutations, domains)

        return {
            "strategy_used": "HumanMultiOmics",
            "biophysics": primary_physics,
            "mutations": enriched_mutations,
            "clinical": ext.get("clinvar"),
            "functional": uniprot_data,
            "quickgo": ext.get("quickgo"),
            "hpa": ext.get("hpa"),
            "interpro": ext.get("interpro"),
            "gnomad": {
                "constraint": ext.get("gnomad_constraint"),
                "variant": ext.get("gnomad_variant"),
            },
            "string_ppi": ext.get("string_ppi"),
            "alphagenome": ext.get("alphagenome"),
        }


class UniversalStrategy(AnalysisStrategy):
    """
    Species-agnostic functional, domain, ontology, and PPI strategy for bacteria,
    viruses, yeast, plants, and model animals.
    Integrates: UniProt, QuickGO, InterPro, STRING (when TaxID known), Biophysics.
    """

    def execute(self, context: dict[str, Any]) -> dict[str, Any]:
        organism = context.get("organism")
        gene = context.get("gene")
        taxon_id = context.get("taxon_id")
        uniprot_data = context.get("uniprot_data")
        uniprot_id = context.get("uniprot_id") or (uniprot_data or {}).get("uniprot_id") or ""
        mutations = context.get("mutations") or []

        if not uniprot_data and gene and not str(gene).lower().startswith("unknown"):
            uniprot_data = UniProtClient.fetch_protein_data(organism, gene, taxon_id=taxon_id)
            if isinstance(uniprot_data, dict):
                uniprot_id = uniprot_id or uniprot_data.get("uniprot_id", "")
                taxon_id = taxon_id or uniprot_data.get("taxon_id")

        primary_physics = BiophysicalEngine.calculate_deltas(
            context.get("old_aa"),
            context.get("new_aa"),
            position=context.get("position"),
        )

        fanout: dict[str, Callable[[], Any]] = {
            "quickgo": lambda: QuickGOClient.fetch_go_annotations(uniprot_id, taxon_id=taxon_id),
            "interpro": lambda: InterProClient.fetch_domains(uniprot_id),
        }
        if taxon_id:
            fanout["string_ppi"] = lambda: StringClient.fetch_interactions(gene, taxon_id=taxon_id)

        ext = _run_parallel(fanout, max_workers=4)
        domains = (ext.get("interpro") or {}).get("domains") or []
        enriched_mutations = _enrich_mutations_with_biophysics_and_domains(mutations, domains)

        return {
            "strategy_used": "UniversalFunctional",
            "biophysics": primary_physics,
            "mutations": enriched_mutations,
            "clinical": None,
            "functional": uniprot_data,
            "quickgo": ext.get("quickgo"),
            "hpa": None,
            "interpro": ext.get("interpro"),
            "gnomad": None,
            "string_ppi": ext.get("string_ppi"),
            "alphagenome": None,
        }


class FallbackStrategy(AnalysisStrategy):
    """
    De novo biophysics & structural analysis fallback for synthetic, engineered,
    or unidentified sequences.
    """

    def execute(self, context: dict[str, Any]) -> dict[str, Any]:
        primary_physics = BiophysicalEngine.calculate_deltas(
            context.get("old_aa"),
            context.get("new_aa"),
            position=context.get("position"),
        )
        return {
            "strategy_used": "DeNovoBiophysics",
            "biophysics": primary_physics,
            "mutations": [],
            "clinical": None,
            "functional": {
                "function": "Organism or reference gene could not be confidently matched; analysis reflects de novo sequence translation, physicochemical profiling, and 3D folding."
            },
            "quickgo": None,
            "hpa": None,
            "interpro": None,
            "gnomad": None,
            "string_ppi": None,
            "alphagenome": None,
            "note": "No close database homolog passed strict E-value filters; de novo sequence analysis performed.",
        }
