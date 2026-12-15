import logging
import math
import urllib.parse
from typing import Any

from django.conf import settings
from django.core.cache import cache

logger = logging.getLogger(__name__)

ATLAS_BASE_URL = "https://deepmind.google.com/science/alphagenome/atlas"
ATLAS_TRACK_URL = f"{ATLAS_BASE_URL}/track-predictions"

RESEARCH_ONLY_NOTICE = (
    "AlphaGenome and the AlphaGenome Atlas are strictly Research Use Only tools. "
    "Scores reflect predicted molecular and regulatory mechanisms (e.g., RNA expression, "
    "splicing, chromatin accessibility, TF binding), not clinical diagnoses or medical advice."
)

# Official 18 AlphaGenome Variant Impact (AVI) biological modality features
AVI_FEATURE_META: dict[str, dict[str, str]] = {
    "MERGED_SPLICING": {
        "name": "Splicing",
        "category": "Splicing",
        "description": "Predicted disruption of canonical splice sites, splice usage, or novel junctions.",
    },
    "MAX_ABS_RNA_SEQ": {
        "name": "RNA-seq",
        "category": "Transcription / RNA-seq",
        "description": "Predicted change in steady-state mRNA transcript abundance across tissues.",
    },
    "MAX_ABS_ATAC": {
        "name": "ATAC-seq",
        "category": "Chromatin Accessibility",
        "description": "Predicted alteration in open chromatin accessibility.",
    },
    "MAX_ABS_DNASE": {
        "name": "DNASE-seq",
        "category": "Chromatin Accessibility",
        "description": "Predicted shift in DNase I hypersensitive regulatory DNA accessibility.",
    },
    "MAX_ABS_CHIP_TF": {
        "name": "ChIP-TF",
        "category": "TF Binding",
        "description": "Predicted gain or loss of transcription factor binding.",
    },
    "MAX_ABS_CHIP_HISTONE": {
        "name": "ChIP-Histone",
        "category": "Histone Modification",
        "description": "Predicted change in enhancer or promoter histone marks.",
    },
    "MAX_ABS_CAGE": {
        "name": "CAGE",
        "category": "Transcription / RNA-seq",
        "description": "Predicted impact on transcription start site initiation activity.",
    },
    "MAX_ABS_PROCAP": {
        "name": "PRO-cap",
        "category": "Transcription / RNA-seq",
        "description": "Predicted effect on nascent RNA polymerase II transcription initiation.",
    },
    "MAX_ABS_POLYADENYLATION": {
        "name": "Polyadenylation",
        "category": "Transcription / RNA-seq",
        "description": "Predicted disruption of 3' cleavage and polyadenylation site usage.",
    },
    "MAX_ABS_CONTACT_MAPS": {
        "name": "3D Genome Contacts",
        "category": "3D Genome Organization",
        "description": "Predicted change in enhancer-promoter chromatin looping and 3D contacts.",
    },
    "ALPHAMISSENSE": {
        "name": "AlphaMissense",
        "category": "Protein Impact",
        "description": "Predicted structural and functional impact of an amino acid substitution.",
    },
    "CACTUS_241_WAY": {
        "name": "Cactus 241-way",
        "category": "Evolutionary Conservation",
        "description": "Mammalian evolutionary constraint across 241 Zoonomia species.",
    },
    "PHASTCONS_470_WAY": {
        "name": "PhastCons 470-way",
        "category": "Evolutionary Conservation",
        "description": "Vertebrate sequence conservation probability across 470 genomes.",
    },
    "PROTEIN_TERMINATION": {
        "name": "Protein Termination",
        "category": "Coding Consequence",
        "description": "Premature stop codon or frameshift truncation indicator.",
    },
    "START_LOST": {
        "name": "Start Lost",
        "category": "Coding Consequence",
        "description": "Disruption of the canonical translation initiation codon.",
    },
    "STOP_LOST": {
        "name": "Stop Lost",
        "category": "Coding Consequence",
        "description": "Loss of canonical stop codon causing C-terminal extension.",
    },
    "IS_INSERTION": {
        "name": "Insertion",
        "category": "Structural Variant",
        "description": "Sequence insertion variant indicator.",
    },
    "IS_DELETION": {
        "name": "Deletion",
        "category": "Structural Variant",
        "description": "Sequence deletion variant indicator.",
    },
}


def _classify_molecular_impact_tier(phred_score: float | None) -> str:
    if phred_score is None:
        return "Scored"
    if phred_score >= 20.0:
        return "Very High Molecular Impact (Top 1%)"
    if phred_score >= 13.0:
        return "High Molecular Impact (Top 5%)"
    if phred_score >= 10.0:
        return "Moderate Molecular Impact (Top 10%)"
    return "Low / Baseline Molecular Impact"


class AlphaGenomeClient:
    """
    Dual-mode AlphaGenome integration:
      1. Always generates validated AlphaGenome Atlas deep-links (variant, gene/locus,
         and Ref vs. Alt Track Predictions with mandatory RNA-seq + splicing co-plotting).
      2. When ALPHAGENOME_API_KEY is configured and the `alphagenome` SDK is installed,
         executes live AlphaGenome Variant Impact (AVI) scoring and modality attributions.
    """

    @staticmethod
    def build_variant_atlas_url(
        variant_str: str,
        biosample: str = "",
        modalities: tuple[str, ...] = ("RNA_SEQ", "DNASE", "CHIP_TF", "SPLICE_JUNCTIONS"),
    ) -> str:
        """
        Builds a specification-compliant AlphaGenome Atlas variant URL.
        Variant format must be 1-based chr:pos:ref>alt.
        """
        l_items = ["avi"] + [f"section:{m}" for m in modalities]
        params: dict[str, str] = {
            "q": variant_str,
            "m": "variant",
            "lItems": ",".join(l_items),
        }
        filters: list[str] = []
        if biosample:
            filters.append(f"BIOSAMPLE_NAME:{biosample}")
        # Mandatory Assay Group rule: include RNA-seq & DNase modalities explicitly
        filters.extend(["SCORER_MODALITY:RNA-seq", "SCORER_MODALITY:DNase"])
        params["f"] = ",".join(filters)
        return f"{ATLAS_BASE_URL}?{urllib.parse.urlencode(params)}"

    @staticmethod
    def build_gene_atlas_url(
        gene_symbol: str,
        interval: str = "",
        biosample: str = "",
    ) -> str:
        params: dict[str, str] = {
            "q": gene_symbol,
            "m": "entity",
            "lItems": "avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF,section:SPLICE_JUNCTIONS",
        }
        if interval:
            params["i"] = interval
        filters = ["SCORER_MODALITY:RNA-seq", "SCORER_MODALITY:DNase"]
        if biosample:
            filters.insert(0, f"BIOSAMPLE_NAME:{biosample}")
        params["f"] = ",".join(filters)
        return f"{ATLAS_BASE_URL}?{urllib.parse.urlencode(params)}"

    @staticmethod
    def build_track_predictions_url(
        variant_str: str,
        interval: str,
        modality: str = "RNA_SEQ",
    ) -> str:
        """
        Constructs a bounded /atlas/track-predictions URL (always bounded by `i=` to prevent lag).
        """
        params = {
            "q": variant_str,
            "i": interval,
            "md": modality,
        }
        return f"{ATLAS_TRACK_URL}?{urllib.parse.urlencode(params)}"

    @staticmethod
    def analyze(
        variant_str: str | None = None,
        gene_symbol: str | None = None,
        genomic_interval: str | None = None,
        biosample: str = "",
        genome_build: str = "GRCh38",
    ) -> dict[str, Any]:
        """
        Runs AlphaGenome analysis (live AVI scoring if API key + SDK available)
        and returns validated GRCh38 AlphaGenome Atlas deep-links.
        Non-GRCh38 builds skip live AVI and coordinate deep-links to avoid build mismatch.
        """
        build_clean = (genome_build or "GRCh38").strip()
        if build_clean.upper() != "GRCH38":
            return {
                "status": "grch38_required",
                "mode": "none",
                "genome_build": build_clean,
                "variant": None,
                "gene": gene_symbol,
                "biosample_filter": biosample or "All biosamples",
                "research_use_only": True,
                "disclaimer": RESEARCH_ONLY_NOTICE,
                "message": (
                    f"AlphaGenome AVI scoring and Atlas coordinate deep-links require GRCh38 (hg38). "
                    f"Skipped for {build_clean} coordinates to prevent reference build mismatch."
                ),
                "links": {},
                "avi_scores": None,
            }

        clean_var = (variant_str or "").strip()
        is_vcf_style = bool(clean_var and clean_var.startswith("chr") and ">" in clean_var)

        links: dict[str, str] = {}
        if is_vcf_style:
            links["atlas_variant_url"] = AlphaGenomeClient.build_variant_atlas_url(
                clean_var, biosample=biosample
            )
            # Bounded +/- 25kb viewport if genomic interval not already provided
            bounded_interval = genomic_interval or AlphaGenomeClient._default_window(clean_var)
            if bounded_interval:
                links["track_predictions_rna_url"] = AlphaGenomeClient.build_track_predictions_url(
                    clean_var, bounded_interval, modality="RNA_SEQ"
                )
                links["track_predictions_splicing_url"] = AlphaGenomeClient.build_track_predictions_url(
                    clean_var, bounded_interval, modality="SPLICE_JUNCTIONS"
                )

        if gene_symbol and not gene_symbol.lower().startswith("unknown"):
            links["atlas_gene_url"] = AlphaGenomeClient.build_gene_atlas_url(
                gene_symbol, interval=genomic_interval or "", biosample=biosample
            )

        if not links:
            return {
                "status": "not_applicable",
                "mode": "none",
                "genome_build": "GRCh38",
                "research_use_only": True,
                "disclaimer": RESEARCH_ONLY_NOTICE,
                "links": {},
            }

        result: dict[str, Any] = {
            "status": "atlas_links_ready",
            "mode": "atlas_deep_link",
            "genome_build": "GRCh38",
            "variant": clean_var if is_vcf_style else None,
            "gene": gene_symbol,
            "biosample_filter": biosample or "All biosamples",
            "research_use_only": True,
            "disclaimer": RESEARCH_ONLY_NOTICE,
            "links": links,
            "avi_scores": None,
        }

        # Optional Live AVI API Scoring if ALPHAGENOME_API_KEY + SDK are present
        api_key = getattr(settings, "ALPHAGENOME_API_KEY", "")
        if api_key and is_vcf_style:
            avi_data = AlphaGenomeClient._query_live_avi(api_key, clean_var)
            if avi_data:
                result["status"] = "ok"
                result["mode"] = "live_api"
                result["avi_scores"] = avi_data

        return result

    @staticmethod
    def _default_window(variant_str: str, flank_bp: int = 25000) -> str:
        try:
            chrom, pos_str, _ = variant_str.split(":")
            pos = int(pos_str)
            start = max(1, pos - flank_bp)
            end = pos + flank_bp
            return f"{chrom}:{start}-{end}"
        except Exception:
            return ""

    @staticmethod
    def _query_live_avi(api_key: str, variant_str: str) -> dict[str, Any] | None:
        cache_key = f"alphagenome_avi_v2:{variant_str}"
        cached = cache.get(cache_key)
        if cached is not None:
            return cached

        try:
            import numpy as np
            from alphagenome.atlas import atlas  # type: ignore
            from alphagenome.data import genome  # type: ignore

            client = atlas.create(api_key)
            variant = genome.Variant.from_str(variant_str)
            scores = client.query_variant(
                variant,
                requested_scorers=("AVI_SCORE", "AVI_SCORE_FEATURE_IMPORTANCE"),
            )

            raw_score: float | None = None
            cdf_quantile: float | None = None
            tail_quantile: float | None = None
            phred_score: float | None = None
            top_percentile: float | None = None

            if "AVI_SCORE" in scores:
                avi_adata = scores["AVI_SCORE"]
                if avi_adata.X is not None and avi_adata.X.size > 0:
                    raw_score = round(float(np.ravel(avi_adata.X)[0]), 4)
                if "quantiles" in avi_adata.layers:
                    cdf_quantile = float(np.ravel(avi_adata.layers["quantiles"])[0])
                    tail_quantile = max(1e-7, 1.0 - cdf_quantile)
                    phred_score = round(-10.0 * math.log10(tail_quantile), 2)
                    top_percentile = round(tail_quantile * 100.0, 4)

            modalities: list[dict[str, Any]] = []
            if "AVI_SCORE_FEATURE_IMPORTANCE" in scores:
                fi_adata = scores["AVI_SCORE_FEATURE_IMPORTANCE"]
                if fi_adata.X is not None and fi_adata.X.size > 0:
                    values = [float(x) for x in np.ravel(fi_adata.X)]
                    if hasattr(fi_adata, "var") and fi_adata.var is not None and "name" in fi_adata.var.columns:
                        names = [str(n) for n in fi_adata.var["name"]]
                    else:
                        names = [str(n) for n in fi_adata.var_names]

                    total_abs = sum(abs(v) for v in values) or 1.0
                    for key, val in zip(names, values, strict=False):
                        meta = AVI_FEATURE_META.get(
                            key,
                            {"name": key.replace("_", " ").title(), "category": "Other", "description": ""},
                        )
                        modalities.append(
                            {
                                "key": key,
                                "name": meta["name"],
                                "category": meta["category"],
                                "description": meta["description"],
                                "score": round(val, 6),
                                "abs_score": round(abs(val), 6),
                                "share_pct": round((abs(val) / total_abs) * 100.0, 1),
                            }
                        )
                    modalities.sort(key=lambda m: m["abs_score"], reverse=True)

            top_mod = modalities[0] if modalities else None
            payload = {
                "variant": variant_str,
                "raw_score": raw_score,
                "phred_score": phred_score,
                "cdf_quantile": round(cdf_quantile, 6) if cdf_quantile is not None else None,
                "top_percentile": top_percentile,
                "impact_tier": _classify_molecular_impact_tier(phred_score),
                "top_modality": top_mod["name"] if top_mod else None,
                "top_modality_category": top_mod["category"] if top_mod else None,
                "top_modality_score": top_mod["score"] if top_mod else None,
                "modality_count": len(modalities),
                "modalities": modalities,
                "source": "AlphaGenome Atlas AVI gRPC API",
            }
            cache.set(cache_key, payload, timeout=86400)
            return payload
        except ImportError:
            logger.info("AlphaGenome SDK not installed; serving Atlas deep-links.")
            return None
        except Exception as exc:
            logger.warning("AlphaGenome live AVI query failed for %s: %s", variant_str, exc)
            return None
