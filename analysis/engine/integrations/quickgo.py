import logging
import urllib.parse
from typing import Any

from analysis.engine.http_client import cached_get_json

logger = logging.getLogger(__name__)

# Experimental ECO evidence codes prioritized over electronic IEA (ECO:0000501)
EXPERIMENTAL_ECO_CODES = {
    "ECO:0000269": "EXP",
    "ECO:0000314": "IDA",
    "ECO:0000315": "IMP",
    "ECO:0000316": "IGI",
    "ECO:0000270": "IEP",
    "ECO:0000353": "IPI",
}


class QuickGOClient:
    """
    Queries EMBL-EBI QuickGO REST API to retrieve Gene Ontology annotations
    (Biological Process, Molecular Function, Cellular Component) and term names,
    prioritizing experimental evidence over electronic predictions.
    """

    BASE_URL = "https://www.ebi.ac.uk/QuickGO/services"

    @staticmethod
    def fetch_go_annotations(
        uniprot_id: str | None,
        taxon_id: int | None = None,
        limit: int = 60,
    ) -> dict[str, Any]:
        if not uniprot_id:
            return {"status": "skipped", "total": 0, "biological_process": [], "molecular_function": [], "cellular_component": []}

        gene_product_id = f"UniProtKB:{uniprot_id.strip().upper()}"
        base_params: dict[str, Any] = {
            "geneProductId": gene_product_id,
            "limit": min(limit, 100),
        }
        if taxon_id:
            base_params["taxonId"] = int(taxon_id)

        # 1. Try experimental evidence first (IDA/IMP/EXP/IPI)
        exp_params = {**base_params, "evidenceCode": ",".join(EXPERIMENTAL_ECO_CODES.keys())}
        data = cached_get_json(
            f"{QuickGOClient.BASE_URL}/annotation/search",
            params=exp_params,
            timeout=12,
            cache_prefix="quickgo_exp",
        )
        results = list((data or {}).get("results") or [])

        # 2. Merge broad annotations when experimental list is sparse (preserving any experimental hits)
        if len(results) < 3:
            broad_data = cached_get_json(
                f"{QuickGOClient.BASE_URL}/annotation/search",
                params=base_params,
                timeout=12,
                cache_prefix="quickgo_all",
            )
            broad_results = (broad_data or {}).get("results") or []
            if broad_results:
                results = results + list(broad_results)

        if not results:
            return {
                "status": "not_found",
                "total": 0,
                "biological_process": [],
                "molecular_function": [],
                "cellular_component": [],
            }

        # Deduplicate by GO ID, keeping highest-priority evidence (experimental > curated > IEA)
        by_go_id: dict[str, dict[str, Any]] = {}
        for row in results:
            go_id = row.get("goId")
            if not go_id:
                continue
            eco = row.get("evidenceCode", "")
            go_ev = row.get("goEvidence", "") or EXPERIMENTAL_ECO_CODES.get(eco, "CURATED")
            is_exp = eco in EXPERIMENTAL_ECO_CODES or go_ev in {"EXP", "IDA", "IPI", "IMP", "IGI", "IEP"}
            is_iea = go_ev.upper() == "IEA" or eco == "ECO:0000501"

            existing = by_go_id.get(go_id)
            if existing:
                if existing["is_experimental"] and not is_exp:
                    continue
                if not existing["is_experimental"] and not existing.get("is_electronic") and is_iea:
                    continue

            by_go_id[go_id] = {
                "go_id": go_id,
                "aspect": row.get("goAspect", ""),
                "qualifier": row.get("qualifier", ""),
                "evidence_code": go_ev,
                "eco_id": eco,
                "is_experimental": is_exp,
                "is_electronic": is_iea,
                "assigned_by": row.get("assignedBy", ""),
                "url": f"https://www.ebi.ac.uk/QuickGO/term/{urllib.parse.quote(go_id, safe='')}",
            }

        # Prioritize experimental GO IDs first when batch-fetching term names in chunks of 40
        ordered_ids = [
            gid
            for gid, _ in sorted(
                by_go_id.items(),
                key=lambda kv: (not kv[1]["is_experimental"], kv[1]["is_electronic"], kv[0]),
            )
        ]
        term_names: dict[str, dict[str, str]] = {}
        for i in range(0, min(len(ordered_ids), 80), 40):
            chunk_ids = ordered_ids[i : i + 40]
            terms_data = cached_get_json(
                f"{QuickGOClient.BASE_URL}/ontology/go/terms/{urllib.parse.quote(','.join(chunk_ids), safe=',')}",
                timeout=12,
                cache_prefix="quickgo_terms",
            )
            for term in (terms_data or {}).get("results") or []:
                tid = term.get("id")
                if tid:
                    term_names[tid] = {
                        "name": term.get("name", tid),
                        "definition": ((term.get("definition") or {}).get("text") or "")[:220],
                    }

        grouped: dict[str, list[dict[str, Any]]] = {
            "biological_process": [],
            "molecular_function": [],
            "cellular_component": [],
        }

        for go_id, item in by_go_id.items():
            meta = term_names.get(go_id, {})
            item["name"] = meta.get("name", go_id)
            item["definition"] = meta.get("definition", "")
            aspect = item["aspect"]
            if aspect in grouped:
                grouped[aspect].append(item)

        # Sort experimental first, then non-electronic curated, then alphabetically
        for key in grouped:
            grouped[key].sort(key=lambda x: (not x["is_experimental"], x["is_electronic"], x["name"]))
            grouped[key] = grouped[key][:12]

        final_items = [item for bucket in grouped.values() for item in bucket]
        has_exp = any(item["is_experimental"] for item in final_items)
        has_non_exp = any(not item["is_experimental"] for item in final_items)
        has_iea = any(item["is_electronic"] for item in final_items)
        for item in final_items:
            item.pop("is_electronic", None)

        if has_exp and not has_non_exp:
            evidence_scope = "Wet-Lab Experimental"
        elif has_exp and has_iea:
            evidence_scope = "Wet-Lab + Curated / Electronic"
        elif has_exp:
            evidence_scope = "Wet-Lab + Curated"
        elif has_iea:
            evidence_scope = "Curated / Electronic"
        else:
            evidence_scope = "Curated"

        return {
            "status": "ok",
            "gene_product_id": gene_product_id,
            "evidence_scope": evidence_scope,
            "total": sum(len(v) for v in grouped.values()),
            "biological_process": grouped["biological_process"],
            "molecular_function": grouped["molecular_function"],
            "cellular_component": grouped["cellular_component"],
            "portal_url": f"https://www.ebi.ac.uk/QuickGO/annotations?geneProductId={urllib.parse.quote(gene_product_id, safe='')}",
        }
