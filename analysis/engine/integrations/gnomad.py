import logging
from typing import Any

from analysis.engine.http_client import cached_post_json

logger = logging.getLogger(__name__)


class GnomADClient:
    """
    Queries the gnomAD GraphQL API (GRCh38 / GRCh37) for:
      - Human gene constraint metrics (pLI, LOEUF oe_lof_upper, missense oe_mis)
      - Human variant population allele frequency (global exome/genome AF & homozygotes)
    """

    API_URL = "https://gnomad.broadinstitute.org/api"

    @staticmethod
    def fetch_gene_constraint(gene_symbol: str | None, genome_build: str = "GRCh38") -> dict[str, Any]:
        if not gene_symbol or gene_symbol.lower().startswith("unknown"):
            return {"status": "skipped"}

        query = """
        query($geneSymbol: String!, $referenceGenome: ReferenceGenomeId!) {
          gene(gene_symbol: $geneSymbol, reference_genome: $referenceGenome) {
            gene_id
            symbol
            gnomad_constraint {
              pli
              oe_lof
              oe_lof_lower
              oe_lof_upper
              oe_mis
              oe_mis_upper
              lof_z
              mis_z
            }
          }
        }
        """
        ref = "GRCh37" if genome_build.upper() == "GRCH37" else "GRCh38"
        dataset = "gnomad_r2_1" if ref == "GRCh37" else "gnomad_r4"
        resp = cached_post_json(
            GnomADClient.API_URL,
            json_body={"query": query, "variables": {"geneSymbol": gene_symbol.upper(), "referenceGenome": ref}},
            timeout=12,
            ttl=86400,
            cache_prefix="gnomad_gene",
        )
        if not isinstance(resp, dict):
            return {"status": "error", "interpretation": "gnomAD temporarily unavailable"}
        gene_data = (resp.get("data") or {}).get("gene")
        if not gene_data:
            errors = resp.get("errors") or []
            if errors and not all("not found" in str(e.get("message", "")).lower() for e in errors if isinstance(e, dict)):
                return {"status": "error", "interpretation": "gnomAD temporarily unavailable"}
            return {"status": "not_found"}

        c = gene_data.get("gnomad_constraint") or {}
        loeuf = c.get("oe_lof_upper")
        pli = c.get("pli")

        interpretation = "Constraint data unavailable"
        if loeuf is not None:
            if loeuf < 0.35:
                interpretation = "Strongly LoF-intolerant (highly constrained essential gene)"
            elif loeuf < 0.6:
                interpretation = "Moderately LoF-constrained"
            else:
                interpretation = "Tolerant of heterozygous LoF"

        return {
            "status": "ok",
            "gene_id": gene_data.get("gene_id", ""),
            "symbol": gene_data.get("symbol", gene_symbol),
            "pli": round(float(pli), 4) if pli is not None else None,
            "oe_lof": round(float(c["oe_lof"]), 3) if c.get("oe_lof") is not None else None,
            "loeuf": round(float(loeuf), 3) if loeuf is not None else None,
            "oe_mis": round(float(c["oe_mis"]), 3) if c.get("oe_mis") is not None else None,
            "mis_z": round(float(c["mis_z"]), 2) if c.get("mis_z") is not None else None,
            "interpretation": interpretation,
            "url": f"https://gnomad.broadinstitute.org/gene/{gene_data.get('gene_id', gene_symbol)}?dataset={dataset}",
        }

    @staticmethod
    def fetch_variant_frequency(
        variant_str: str | None,
        genome_build: str = "GRCh38",
    ) -> dict[str, Any]:
        if not variant_str or ">" not in variant_str:
            return {"status": "skipped"}

        try:
            chrom, pos_s, alleles = variant_str.split(":")
            ref, alt = alleles.split(">")
            vid = f"{chrom.replace('chr', '').replace('CHR', '')}-{int(pos_s)}-{ref.upper()}-{alt.upper()}"
        except Exception:
            return {"status": "skipped"}

        dataset = "gnomad_r2_1" if genome_build.upper() == "GRCH37" else "gnomad_r4"
        query = """
        query($variantId: String!, $datasetId: DatasetId!) {
          variant(variantId: $variantId, dataset: $datasetId) {
            variant_id
            exome { ac an af homozygote_count }
            genome { ac an af homozygote_count }
          }
        }
        """
        resp = cached_post_json(
            GnomADClient.API_URL,
            json_body={"query": query, "variables": {"variantId": vid, "datasetId": dataset}},
            timeout=12,
            ttl=43200,
            cache_prefix="gnomad_var",
        )
        variant_url = f"https://gnomad.broadinstitute.org/variant/{vid}?dataset={dataset}"
        if not isinstance(resp, dict):
            return {
                "status": "error",
                "variant_id": vid,
                "dataset": dataset,
                "global_af": None,
                "rarity": "gnomAD temporarily unavailable",
                "url": variant_url,
            }

        data_obj = resp.get("data")
        vdata = data_obj.get("variant") if isinstance(data_obj, dict) else None
        if not vdata:
            errors = resp.get("errors") or []
            if errors:
                err_msgs = [str(e.get("message", "")).lower() for e in errors if isinstance(e, dict)]
                is_genuine_absent = bool(err_msgs) and all("variant not found" in msg for msg in err_msgs)
            else:
                is_genuine_absent = isinstance(data_obj, dict) and "variant" in data_obj

            if not is_genuine_absent:
                return {
                    "status": "error",
                    "variant_id": vid,
                    "dataset": dataset,
                    "global_af": None,
                    "rarity": "gnomAD temporarily unavailable",
                    "url": variant_url,
                }
            return {
                "status": "absent",
                "variant_id": vid,
                "dataset": dataset,
                "global_af": 0.0,
                "rarity": "Absent from gnomAD (ultra-rare / novel)",
                "url": variant_url,
            }

        ex = vdata.get("exome") or {}
        gn = vdata.get("genome") or {}
        total_ac = (ex.get("ac") or 0) + (gn.get("ac") or 0)
        total_an = (ex.get("an") or 0) + (gn.get("an") or 0)
        total_hom = (ex.get("homozygote_count") or 0) + (gn.get("homozygote_count") or 0)
        global_af = (total_ac / total_an) if total_an > 0 else 0.0

        if global_af == 0:
            rarity = "Absent / Ultra-rare"
        elif global_af < 1e-4:
            rarity = "Ultra-rare (< 0.01%)"
        elif global_af < 1e-2:
            rarity = "Rare (0.01% – 1%)"
        else:
            rarity = "Common polymorphism (≥ 1%)"

        return {
            "status": "ok",
            "variant_id": vid,
            "dataset": dataset,
            "allele_count": total_ac,
            "allele_number": total_an,
            "homozygote_count": total_hom,
            "global_af": global_af,
            "global_af_display": f"{global_af:.2e}" if 0 < global_af < 1e-3 else f"{global_af:.5f}",
            "rarity": rarity,
            "url": f"https://gnomad.broadinstitute.org/variant/{vid}?dataset={dataset}",
        }
