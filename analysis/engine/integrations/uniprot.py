import logging
import re
from typing import Any

from analysis.engine.http_client import cached_get_json

logger = logging.getLogger(__name__)

_PUBMED_ID_RE = re.compile(r"PubMed:(\d+)")
_PUBMED_PAREN_RE = re.compile(
    r"\s*\((?:(?:PubMed:\d+|By similarity|Probable|Potential)(?:,\s*|;\s*)?)+\)"
)


def clean_uniprot_citations(text: str) -> tuple[str, list[str]]:
    """
    Extracts deduplicated PubMed IDs from UniProt narrative text and removes
    repetitive inline `(PubMed:12345, PubMed:67890, ...)` citation walls.
    """
    if not text:
        return "", []
    seen: list[str] = []
    for pmid in _PUBMED_ID_RE.findall(text):
        if pmid not in seen:
            seen.append(pmid)
    cleaned = _PUBMED_PAREN_RE.sub(
        lambda m: "" if "PubMed:" in m.group(0) else m.group(0),
        text,
    )
    cleaned = re.sub(r"\s+([.,;:])", r"\1", cleaned)
    cleaned = " ".join(cleaned.split()).strip()
    return cleaned, seen


class UniProtClient:
    """
    Queries the UniProt Knowledgebase (Swiss-Prot prioritized) for protein function,
    canonical sequence, active/binding sites, subcellular localization, disease links,
    and PDB / AlphaFoldDB / Ensembl cross-references.
    """

    SEARCH_URL = "https://rest.uniprot.org/uniprotkb/search"
    ENTRY_URL = "https://rest.uniprot.org/uniprotkb/{accession}.json"
    FIELDS = (
        "accession,id,protein_name,gene_names,organism_name,organism_id,length,sequence,"
        "reviewed,cc_function,cc_catalytic_activity,cc_subcellular_location,cc_disease,"
        "ft_act_site,ft_binding,xref_pdb,xref_ensembl,xref_alphafolddb"
    )

    @staticmethod
    def fetch_by_accession(accession: str) -> dict[str, Any] | None:
        if not accession:
            return None
        acc = accession.strip().upper()
        data = cached_get_json(
            UniProtClient.ENTRY_URL.format(accession=acc),
            timeout=12,
            cache_prefix="uniprot_acc",
        )
        if not data or "primaryAccession" not in data:
            return None
        return UniProtClient._parse_entry(data)

    @staticmethod
    def fetch_protein_data(
        organism_name: str | None,
        gene_name: str | None,
        taxon_id: int | None = None,
    ) -> dict[str, Any]:
        if not gene_name or gene_name.lower().startswith("unknown"):
            return {"function": "No gene symbol available for UniProt lookup."}

        clean_gene = gene_name.strip().replace('"', "")
        org_clause = ""
        if taxon_id:
            org_clause = f" AND organism_id:{int(taxon_id)}"
        elif organism_name and "unknown" not in organism_name.lower():
            clean_org = organism_name.strip().replace('"', "")
            org_clause = f' AND organism_name:"{clean_org}"'

        # 1. Prefer reviewed (Swiss-Prot) exact gene match
        queries = [
            f"(gene_exact:{clean_gene}){org_clause} AND reviewed:true",
            f"(gene:{clean_gene}){org_clause} AND reviewed:true",
            f"(gene:{clean_gene}){org_clause}",
        ]

        for query in queries:
            data = cached_get_json(
                UniProtClient.SEARCH_URL,
                params={"query": query, "format": "json", "fields": UniProtClient.FIELDS, "size": 3},
                timeout=12,
                cache_prefix="uniprot_q",
            )
            results = (data or {}).get("results") or []
            if results:
                return UniProtClient._parse_entry(results[0])

        return {"function": f"No UniProt entry found for {clean_gene}."}

    @staticmethod
    def _parse_entry(entry: dict[str, Any]) -> dict[str, Any]:
        acc = entry.get("primaryAccession", "")
        protein_desc = entry.get("proteinDescription", {})
        rec_name = (
            protein_desc.get("recommendedName", {}).get("fullName", {}).get("value")
            or (protein_desc.get("submissionNames") or [{}])[0].get("fullName", {}).get("value")
            or acc
        )

        genes = entry.get("genes") or []
        primary_gene = ""
        if genes and isinstance(genes[0], dict):
            primary_gene = genes[0].get("geneName", {}).get("value", "")

        organism_obj = entry.get("organism") or {}
        organism_name = organism_obj.get("scientificName", "")
        taxon_id = organism_obj.get("taxonId")

        comments = entry.get("comments") or []
        function_text = ""
        pubmed_ids: list[str] = []
        catalytic_activities: list[str] = []
        subcellular_locations: list[str] = []
        diseases: list[dict[str, str]] = []

        for c in comments:
            ctype = c.get("commentType")
            if ctype == "FUNCTION" and not function_text:
                texts = c.get("texts") or []
                if texts:
                    raw_fn = texts[0].get("value", "")
                    function_text, fn_pmids = clean_uniprot_citations(raw_fn)
                    for pid in fn_pmids:
                        if pid not in pubmed_ids:
                            pubmed_ids.append(pid)
            elif ctype == "CATALYTIC ACTIVITY":
                rxn = c.get("reaction", {}).get("name")
                if rxn:
                    catalytic_activities.append(rxn)
            elif ctype == "SUBCELLULAR LOCATION":
                for loc in c.get("subcellularLocations") or []:
                    val = loc.get("location", {}).get("value")
                    if val and val not in subcellular_locations:
                        subcellular_locations.append(val)
            elif ctype == "DISEASE":
                dis = c.get("disease") or {}
                if dis.get("diseaseId"):
                    clean_desc, dis_pmids = clean_uniprot_citations(dis.get("description") or "")
                    for pid in dis_pmids:
                        if pid not in pubmed_ids:
                            pubmed_ids.append(pid)
                    diseases.append(
                        {
                            "name": dis.get("diseaseId", ""),
                            "acronym": dis.get("acronym", ""),
                            "description": clean_desc[:240],
                        }
                    )

        # Functional sites (active sites & binding sites)
        functional_sites: list[dict[str, Any]] = []
        for feat in entry.get("features") or []:
            ftype = feat.get("type", "")
            if ftype in {"Active site", "Binding site"}:
                loc = feat.get("location") or {}
                start = (loc.get("start") or {}).get("value")
                end = (loc.get("end") or {}).get("value")
                ligand = (feat.get("ligand") or {}).get("name", "")
                desc = feat.get("description") or ligand or ftype
                if start is not None:
                    functional_sites.append(
                        {"type": ftype, "start": start, "end": end or start, "description": desc}
                    )

        # Cross-references: PDB, Ensembl, AlphaFoldDB
        pdb_entries: list[dict[str, Any]] = []
        ensembl_gene_id = ""
        alphafold_ids: list[str] = []
        for xref in entry.get("uniProtKBCrossReferences") or []:
            db = xref.get("database")
            xid = xref.get("id", "")
            props = {p.get("key"): p.get("value") for p in (xref.get("properties") or [])}
            if db == "PDB" and xid:
                res_raw = props.get("Resolution", "")
                res_val = None
                if res_raw and "A" in res_raw:
                    try:
                        res_val = float(res_raw.replace("A", "").strip())
                    except ValueError:
                        res_val = None
                pdb_entries.append(
                    {
                        "id": xid,
                        "method": props.get("Method", ""),
                        "resolution": res_val,
                        "chains": props.get("Chains", ""),
                    }
                )
            elif db == "Ensembl" and not ensembl_gene_id:
                gid = props.get("GeneId", "")
                if gid:
                    ensembl_gene_id = gid.split(".")[0]
            elif db == "AlphaFoldDB" and xid:
                alphafold_ids.append(xid)

        # Sort experimental PDB hits by resolution (lowest A first)
        pdb_entries.sort(key=lambda p: (p["resolution"] is None, p["resolution"] or 99.0))

        seq_obj = entry.get("sequence") or {}
        canonical_sequence = seq_obj.get("value", "")

        return {
            "uniprot_id": acc,
            "entry_name": entry.get("uniProtkbId", ""),
            "reviewed": "Swiss-Prot" in str(entry.get("entryType", "")),
            "protein_name": rec_name,
            "gene_symbol": primary_gene,
            "organism": organism_name,
            "taxon_id": taxon_id,
            "length": seq_obj.get("length") or len(canonical_sequence),
            "canonical_sequence": canonical_sequence,
            "function": function_text or "Function description unavailable in UniProt.",
            "pubmed_ids": pubmed_ids[:30],
            "catalytic_activities": catalytic_activities[:4],
            "subcellular_locations": subcellular_locations[:8],
            "diseases": diseases[:6],
            "functional_sites": functional_sites[:15],
            "pdb_entries": pdb_entries[:5],
            "ensembl_gene_id": ensembl_gene_id,
            "alphafold_id": alphafold_ids[0] if alphafold_ids else acc,
            "url": f"https://www.uniprot.org/uniprotkb/{acc}" if acc else "",
        }
