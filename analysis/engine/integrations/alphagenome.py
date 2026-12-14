import logging
import urllib.parse
from typing import Any

from django.conf import settings

logger = logging.getLogger(__name__)

ATLAS_BASE_URL = "https://deepmind.google.com/science/alphagenome/atlas"
ATLAS_TRACK_URL = f"{ATLAS_BASE_URL}/track-predictions"

RESEARCH_ONLY_NOTICE = (
    "AlphaGenome and the AlphaGenome Atlas are strictly Research Use Only tools. "
    "Scores reflect predicted molecular and regulatory mechanisms (e.g., RNA expression, "
    "splicing, chromatin accessibility, TF binding) — not clinical diagnoses or medical advice."
)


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
    ) -> dict[str, Any]:
        """
        Runs AlphaGenome analysis (live AVI scoring if API key + SDK available)
        and always returns validated AlphaGenome Atlas deep-links.
        """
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
                "research_use_only": True,
                "disclaimer": RESEARCH_ONLY_NOTICE,
                "links": {},
            }

        result: dict[str, Any] = {
            "status": "atlas_links_ready",
            "mode": "atlas_deep_link",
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
        try:
            from alphagenome.atlas import atlas  # type: ignore
            from alphagenome.data import genome  # type: ignore

            client = atlas.create(api_key)
            variant = genome.Variant.from_str(variant_str)
            raw = client.query_variant(
                variant,
                requested_scorers=["AVI_SCORE", "AVI_SCORE_FEATURE_IMPORTANCE"],
            )
            # Normalize SDK response flexibly across versions
            if hasattr(raw, "to_dict"):
                payload = raw.to_dict()
            elif isinstance(raw, dict):
                payload = raw
            else:
                payload = {"summary": str(raw)[:500]}

            return {
                "variant": variant_str,
                "raw": payload,
                "source": "AlphaGenome Atlas AVI gRPC API",
            }
        except ImportError:
            logger.info("AlphaGenome SDK not installed; serving Atlas deep-links.")
            return None
        except Exception as exc:
            logger.warning("AlphaGenome live AVI query failed for %s: %s", variant_str, exc)
            return None
