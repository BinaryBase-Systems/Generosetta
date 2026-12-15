import logging
import urllib.parse
from collections import Counter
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
    def _resolve_query_node(data: list[dict[str, Any]], query_lower: str) -> tuple[str, str]:
        """
        Determines the canonical (stringId, preferredName) of the queried protein
        from STRING's interaction_partners response. Handles synonym queries
        (e.g. 'P53' -> 'TP53') where neither preferredName matches the raw input.
        """
        for row in data:
            name_a = str(row.get("preferredName_A") or "").strip()
            name_b = str(row.get("preferredName_B") or "").strip()
            if name_a.lower() == query_lower:
                return str(row.get("stringId_A") or "").strip(), name_a
            if name_b.lower() == query_lower:
                return str(row.get("stringId_B") or "").strip(), name_b

        if len(data) == 1:
            return (
                str(data[0].get("stringId_A") or "").strip(),
                str(data[0].get("preferredName_A") or "").strip(),
            )

        # Across multiple rows from interaction_partners, the queried protein appears in every row
        id_counts: Counter[str] = Counter()
        id_to_name: dict[str, str] = {}
        for row in data:
            sid_a = str(row.get("stringId_A") or "").strip()
            sid_b = str(row.get("stringId_B") or "").strip()
            name_a = str(row.get("preferredName_A") or "").strip()
            name_b = str(row.get("preferredName_B") or "").strip()
            if sid_a:
                id_counts[sid_a] += 1
                id_to_name.setdefault(sid_a, name_a)
            if sid_b:
                id_counts[sid_b] += 1
                id_to_name.setdefault(sid_b, name_b)

        if id_counts:
            top_id, _ = id_counts.most_common(1)[0]
            return top_id, id_to_name.get(top_id, "")

        # Fallback when stringId fields are omitted in minimal responses: count preferredName
        name_counts: Counter[str] = Counter()
        for row in data:
            name_a = str(row.get("preferredName_A") or "").strip()
            name_b = str(row.get("preferredName_B") or "").strip()
            if name_a:
                name_counts[name_a] += 1
            if name_b:
                name_counts[name_b] += 1
        if name_counts:
            return "", name_counts.most_common(1)[0][0]
        return "", ""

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

        query_lower = gene_symbol.strip().lower()
        canonical_id, canonical_name = StringClient._resolve_query_node(data, query_lower)
        canonical_name_lower = canonical_name.lower()

        partners: list[dict[str, Any]] = []
        seen: set[str] = set()

        for row in data:
            sid_a = str(row.get("stringId_A") or "").strip()
            sid_b = str(row.get("stringId_B") or "").strip()
            name_a = str(row.get("preferredName_A") or "").strip()
            name_b = str(row.get("preferredName_B") or "").strip()

            a_is_query = (
                (canonical_id and sid_a == canonical_id)
                or (canonical_name_lower and name_a.lower() == canonical_name_lower)
                or name_a.lower() == query_lower
            )
            b_is_query = (
                (canonical_id and sid_b == canonical_id)
                or (canonical_name_lower and name_b.lower() == canonical_name_lower)
                or name_b.lower() == query_lower
            )

            if a_is_query and not b_is_query:
                partner_name, partner_sid = name_b, sid_b
            elif b_is_query and not a_is_query:
                partner_name, partner_sid = name_a, sid_a
            elif a_is_query and b_is_query:
                continue  # self-interaction
            else:
                partner_name, partner_sid = name_b, sid_b

            if (
                not partner_name
                or (canonical_name_lower and partner_name.lower() == canonical_name_lower)
                or partner_name.lower() == query_lower
                or partner_name in seen
            ):
                continue
            seen.add(partner_name)
            partners.append(
                {
                    "partner": partner_name,
                    "string_id": partner_sid,
                    "score": round(float(row.get("score") or 0), 3),
                    "experimental": round(float(row.get("escore") or 0), 3),
                    "database": round(float(row.get("dscore") or 0), 3),
                    "textmining": round(float(row.get("tscore") or 0), 3),
                    "coexpression": round(float(row.get("ascore") or 0), 3),
                }
            )

        partners.sort(key=lambda p: -p["score"])
        resolved_label = canonical_name or gene_symbol.strip()
        portal_target = (
            urllib.parse.quote(canonical_id, safe="")
            if canonical_id
            else f"{int(taxon_id)}.{urllib.parse.quote(resolved_label, safe='')}"
        )
        return {
            "status": "ok",
            "query_gene": resolved_label,
            "canonical_string_id": canonical_id,
            "taxon_id": int(taxon_id),
            "partners": partners[:limit],
            "portal_url": f"https://string-db.org/network/{portal_target}",
        }
