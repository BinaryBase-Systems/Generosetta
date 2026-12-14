import logging
from typing import Any

from analysis.engine.http_client import cached_get_json

logger = logging.getLogger(__name__)


class StringClient:
    """
    Queries the STRING protein-protein interaction database using an explicit
    NCBI Taxon ID (species-aware; never guesses taxonomy).
    """

    URL = "https://string-db.org/api/json/interaction_partners"

    @staticmethod
    def fetch_interactions(
        gene_symbol: str | None,
        taxon_id: int | None,
        limit: int = 8,
        required_score: int = 700,
    ) -> dict[str, Any]:
        if not gene_symbol or not taxon_id or gene_symbol.lower().startswith("unknown"):
            return {"status": "skipped", "partners": []}

        params = {
            "identifiers": gene_symbol.strip(),
            "species": int(taxon_id),
            "limit": min(limit, 15),
            "required_score": required_score,
            "caller_identity": "generosetta_2",
        }
        data = cached_get_json(
            StringClient.URL,
            params=params,
            timeout=12,
            ttl=43200,
            cache_prefix="string_ppi",
        )
        if not isinstance(data, list) or not data:
            return {"status": "not_found", "partners": []}

        partners: list[dict[str, Any]] = []
        seen: set[str] = set()
        query_lower = gene_symbol.strip().lower()

        for row in data:
            name_a = row.get("preferredName_A", "")
            name_b = row.get("preferredName_B", "")
            partner_name = name_b if name_a.lower() == query_lower else name_a
            if not partner_name or partner_name.lower() == query_lower or partner_name in seen:
                continue
            seen.add(partner_name)
            partners.append(
                {
                    "partner": partner_name,
                    "string_id": row.get("stringId_B") if partner_name == name_b else row.get("stringId_A"),
                    "score": round(float(row.get("score") or 0), 3),
                    "experimental": round(float(row.get("escore") or 0), 3),
                    "database": round(float(row.get("dscore") or 0), 3),
                    "textmining": round(float(row.get("tscore") or 0), 3),
                    "coexpression": round(float(row.get("ascore") or 0), 3),
                }
            )

        partners.sort(key=lambda p: -p["score"])
        return {
            "status": "ok",
            "query_gene": gene_symbol,
            "taxon_id": int(taxon_id),
            "partners": partners[:limit],
            "portal_url": f"https://string-db.org/network/{int(taxon_id)}.{gene_symbol}",
        }
