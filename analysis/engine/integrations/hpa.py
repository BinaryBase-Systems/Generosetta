import logging
import xml.etree.ElementTree as ET
from typing import Any

from analysis.engine.http_client import cached_get_json, cached_get_text

logger = logging.getLogger(__name__)

IHC_LEVEL_RANK = {"High": 3, "Medium": 2, "Low": 1, "Not detected": 0}


class HumanProteinAtlasClient:
    """
    Queries the Human Protein Atlas (HPA) for human protein subcellular spatial
    localization, normal tissue IHC protein expression, RNA tissue specificity,
    RNA-protein verification reliability, and pathology notes.
    """

    SEARCH_URL = "https://www.proteinatlas.org/api/search_download.php"
    XML_URL = "https://www.proteinatlas.org/{ensembl_id}.xml"

    @staticmethod
    def fetch_atlas_data(
        gene_symbol: str | None = None,
        ensembl_id: str | None = None,
    ) -> dict[str, Any]:
        query_term = (ensembl_id or gene_symbol or "").strip()
        if not query_term or query_term.lower().startswith("unknown"):
            return {"status": "skipped"}

        cols = "g,gs,eg,gd,up,scl,scml,scal,pc,ectissue,rnats,rnatd,rnatss,patho"
        params = {
            "search": query_term,
            "format": "json",
            "columns": cols,
            "compress": "no",
        }
        data = cached_get_json(
            HumanProteinAtlasClient.SEARCH_URL,
            params=params,
            timeout=14,
            ttl=43200,
            cache_prefix="hpa_search",
        )
        if not isinstance(data, list) or not data:
            return {"status": "not_found"}

        # Pick exact gene symbol or Ensembl ID match when possible
        entry = data[0]
        for row in data:
            if ensembl_id and row.get("Ensembl", "").upper() == ensembl_id.upper():
                entry = row
                break
            if gene_symbol and row.get("Gene", "").upper() == gene_symbol.upper():
                entry = row
                break

        resolved_ensg = entry.get("Ensembl", ensembl_id or "")
        resolved_gene = entry.get("Gene", gene_symbol or "")

        main_locs = HumanProteinAtlasClient._ensure_list(entry.get("Subcellular main location"))
        add_locs = HumanProteinAtlasClient._ensure_list(entry.get("Subcellular additional location"))
        all_locs = HumanProteinAtlasClient._ensure_list(entry.get("Subcellular location"))
        protein_classes = HumanProteinAtlasClient._ensure_list(entry.get("Protein class"))

        # Parse IHC tissue staining levels and RNA-protein reliability from HPA XML
        ihc_tissues: list[dict[str, Any]] = []
        rna_protein_agreement: dict[str, str] = {}

        if resolved_ensg:
            xml_text = cached_get_text(
                HumanProteinAtlasClient.XML_URL.format(ensembl_id=resolved_ensg),
                headers={"Accept": "application/xml"},
                timeout=15,
                ttl=43200,
                cache_prefix="hpa_xml",
            )
            if xml_text:
                ihc_tissues, rna_protein_agreement = HumanProteinAtlasClient._parse_hpa_xml(xml_text)

        # Rank top tissues with detectable protein expression first
        ihc_tissues.sort(
            key=lambda t: (-IHC_LEVEL_RANK.get(t["level"], -1), t["tissue"].lower())
        )
        detected_count = sum(1 for t in ihc_tissues if t["level"] in {"High", "Medium", "Low"})

        # Summarize RNA tissue distribution/specificity
        rna_specificity = entry.get("RNA tissue specificity", "")
        rna_distribution = entry.get("RNA tissue distribution", "")
        rna_nx_raw = entry.get("RNA tissue specific nTPM") or entry.get("RNA tissue specific NX") or {}
        top_rna_tissues: list[dict[str, Any]] = []
        if isinstance(rna_nx_raw, dict):
            sorted_nx = sorted(
                ((k, float(v)) for k, v in rna_nx_raw.items() if str(v).replace(".", "", 1).isdigit()),
                key=lambda kv: -kv[1],
            )
            top_rna_tissues = [{"tissue": k, "ntpm": round(v, 1)} for k, v in sorted_nx[:10]]

        return {
            "status": "ok",
            "gene_symbol": resolved_gene,
            "ensembl_id": resolved_ensg,
            "description": entry.get("Gene description", ""),
            "protein_classes": protein_classes[:8],
            "subcellular_main": main_locs,
            "subcellular_additional": add_locs,
            "subcellular_all": all_locs,
            "rna_tissue_specificity": rna_specificity,
            "rna_tissue_distribution": rna_distribution,
            "top_rna_tissues": top_rna_tissues,
            "ihc_tissues": ihc_tissues[:24],
            "ihc_detected_count": detected_count,
            "ihc_total_tissues": len(ihc_tissues),
            "rna_protein_agreement": rna_protein_agreement,
            "portal_url": f"https://www.proteinatlas.org/{resolved_ensg}-{resolved_gene}"
            if resolved_ensg
            else "https://www.proteinatlas.org/",
        }

    @staticmethod
    def _ensure_list(val: Any) -> list[str]:
        if not val:
            return []
        if isinstance(val, list):
            return [str(v).strip() for v in val if str(v).strip()]
        return [s.strip() for s in str(val).split(",") if s.strip()]

    @staticmethod
    def _parse_hpa_xml(xml_text: str) -> tuple[list[dict[str, Any]], dict[str, str]]:
        tissues: list[dict[str, Any]] = []
        agreement: dict[str, str] = {}
        try:
            root = ET.fromstring(xml_text)
            for elem in root.iter():
                if "}" in elem.tag:
                    elem.tag = elem.tag.split("}", 1)[1]

            ver = root.find(".//tissueExpression/verification")
            if ver is not None:
                agreement = {
                    "reliability": (ver.text or "").strip(),
                    "description": (ver.get("description") or "").strip(),
                }

            seen: set[str] = set()
            for te in root.findall(".//tissueExpression"):
                if te.get("technology") == "IHC":
                    for data_node in te.findall("./data"):
                        t_node = data_node.find("tissue")
                        l_node = data_node.find("level")
                        if t_node is not None and l_node is not None and t_node.text:
                            t_name = t_node.text.strip()
                            if t_name.lower() in seen:
                                continue
                            seen.add(t_name.lower())
                            raw_level = (l_node.text or "").strip().lower()
                            norm_level = (
                                "Not detected"
                                if raw_level == "not detected"
                                else raw_level.capitalize()
                            )
                            tissues.append(
                                {
                                    "tissue": t_name,
                                    "organ": (t_node.get("organ") or "").strip(),
                                    "level": norm_level,
                                }
                            )
        except Exception as exc:
            logger.warning("HPA XML parsing skipped: %s", exc)
        return tissues, agreement
