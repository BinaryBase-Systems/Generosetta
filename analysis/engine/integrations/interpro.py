import logging
import urllib.parse
from typing import Any

from analysis.engine.http_client import cached_get_json

logger = logging.getLogger(__name__)


class InterProClient:
    """
    Queries the EMBL-EBI InterPro REST API to map functional protein domains,
    families, and conserved sites along a UniProt protein sequence.
    """

    URL = "https://www.ebi.ac.uk/interpro/api/entry/interpro/protein/uniprot/{accession}"

    @staticmethod
    def fetch_domains(uniprot_id: str | None) -> dict[str, Any]:
        if not uniprot_id:
            return {"status": "skipped", "domains": []}

        acc = uniprot_id.strip().upper()
        acc_q = urllib.parse.quote(acc, safe="")
        data = cached_get_json(
            InterProClient.URL.format(accession=acc_q),
            params={"page_size": 50},
            timeout=14,
            ttl=43200,
            cache_prefix="interpro",
        )
        results = (data or {}).get("results") or []
        if not results:
            return {"status": "not_found", "domains": []}

        domains: list[dict[str, Any]] = []
        protein_length = 0
        for item in results:
            meta = item.get("metadata") or {}
            ipr_acc = meta.get("accession", "")
            name = meta.get("name", "")
            entry_type = meta.get("type", "domain")

            for prot in item.get("proteins") or []:
                protein_length = max(protein_length, int(prot.get("protein_length") or 0))
                for loc in prot.get("entry_protein_locations") or []:
                    for frag in loc.get("fragments") or []:
                        start = frag.get("start")
                        end = frag.get("end")
                        if start is not None and end is not None:
                            domains.append(
                                {
                                    "accession": ipr_acc,
                                    "name": name,
                                    "type": entry_type,
                                    "start": int(start),
                                    "end": int(end),
                                    "url": f"https://www.ebi.ac.uk/interpro/entry/InterPro/{ipr_acc}/",
                                }
                            )

        # Prefer compact domains & active/binding sites first, then homologous superfamilies
        type_priority = {
            "domain": 0,
            "active_site": 1,
            "binding_site": 1,
            "conserved_site": 2,
            "repeat": 3,
            "family": 4,
            "homologous_superfamily": 5,
        }
        domains.sort(key=lambda d: (type_priority.get(d["type"], 9), d["start"], d["end"]))

        return {
            "status": "ok",
            "uniprot_id": acc,
            "protein_length": protein_length,
            "domains": domains[:24],
            "portal_url": f"https://www.ebi.ac.uk/interpro/protein/UniProt/{acc_q}/",
        }

    @staticmethod
    def map_residue_to_domains(domains: list[dict[str, Any]], position: int | None) -> list[dict[str, Any]]:
        if not domains or not position:
            return []
        pos = int(position)
        return [d for d in domains if d.get("start", 0) <= pos <= d.get("end", 0)]
