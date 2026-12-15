import logging
import re
from typing import Any

from Bio import Entrez
from django.conf import settings
from django.core.cache import cache

logger = logging.getLogger(__name__)

REVIEW_STATUS_STARS = {
    "practice guideline": 4,
    "reviewed by expert panel": 3,
    "criteria provided, multiple submitters, no conflicts": 2,
    "criteria provided, conflicting classifications": 1,
    "criteria provided, conflicting interpretations": 1,
    "criteria provided, single submitter": 1,
    "no assertion criteria provided": 0,
    "no assertion provided": 0,
    "no classification provided": 0,
}

IGNORED_TRAITS = {
    "not provided",
    "not specified",
    "see cases",
    "all highly penetrant phenotypes",
    "unspecified condition",
}

AA1_TO_AA3 = {
    "A": "Ala", "R": "Arg", "N": "Asn", "D": "Asp", "C": "Cys",
    "E": "Glu", "Q": "Gln", "G": "Gly", "H": "His", "I": "Ile",
    "L": "Leu", "K": "Lys", "M": "Met", "F": "Phe", "P": "Pro",
    "S": "Ser", "T": "Thr", "W": "Trp", "Y": "Tyr", "V": "Val",
    "*": "Ter",
}

_RE_PROT_1LETTER = re.compile(
    r"^(?:p\.)?([ACDEFGHIKLMNPQRSTVWY])(\d+)([ACDEFGHIKLMNPQRSTVWY*])$"
)
_RE_PROT_3LETTER = re.compile(
    r"^p\.[A-Z][a-z]{2}\d+(?:[A-Z][a-z]{2}|Ter|\*|del|dup|ins\S*|fs\S*)$"
)
_RE_RSID = re.compile(r"^rs\d+$", re.IGNORECASE)


class ClinVarClient:
    """
    Queries NCBI ClinVar via E-utilities for variant pathogenicity classifications,
    review status star ratings, associated conditions, and VCV accessions.
    Strictly verifies returned DocumentSummary records against the queried gene and
    variant change to eliminate wrong-variant matches.
    """

    @staticmethod
    def _configure_entrez():
        Entrez.email = getattr(settings, "NCBI_EMAIL", "generosetta@example.org")
        api_key = getattr(settings, "NCBI_API_KEY", "")
        if api_key:
            Entrez.api_key = api_key

    @staticmethod
    def _normalize_hgvs_p3(variant_code: str | None) -> str:
        if not variant_code:
            return ""
        v = variant_code.strip()
        if ":" in v:
            v = v.rsplit(":", 1)[-1].strip()
        if v.startswith(("c.", "g.", "n.", "m.", "r.")):
            return ""
        m1 = _RE_PROT_1LETTER.match(v)
        if m1:
            old1, pos, new1 = m1.groups()
            return f"p.{AA1_TO_AA3[old1]}{pos}{AA1_TO_AA3[new1]}"
        if v.endswith("*") and v.startswith("p.") and len(v) > 5:
            v = v[:-1] + "Ter"
        if _RE_PROT_3LETTER.match(v):
            return v
        return ""

    @staticmethod
    def _normalize_hgvs_c(hgvs_c: str | None, variant_code: str | None = None) -> str:
        for candidate in (hgvs_c, variant_code):
            if not candidate:
                continue
            v = candidate.strip()
            if ":" in v:
                v = v.rsplit(":", 1)[-1].strip()
            if re.match(r"^c\.[A-Za-z0-9_.*+\->()]+$", v):
                return v
        return ""

    @staticmethod
    def _extract_stars(data: dict[str, Any]) -> tuple[str, str, int]:
        significance = "Unknown"
        review_status = ""
        if "germline_classification" in data and isinstance(data["germline_classification"], dict):
            gc = data["germline_classification"]
            significance = gc.get("description") or significance
            review_status = gc.get("review_status") or ""
        elif "clinical_significance" in data and isinstance(data["clinical_significance"], dict):
            cs = data["clinical_significance"]
            significance = cs.get("description") or significance
            review_status = cs.get("review_status") or ""

        stars = 0
        rs_lower = review_status.lower()
        for phrase, count in REVIEW_STATUS_STARS.items():
            if phrase in rs_lower:
                stars = count
                break
        return significance, review_status, stars

    @staticmethod
    def _token_in_title(token: str, title: str) -> bool:
        if not token or not title:
            return False
        if token.endswith("Ter"):
            prefix = re.escape(token[:-3])
            pattern = rf"(?<![A-Za-z0-9_]){prefix}(?:Ter|\*)(?![A-Za-z0-9_])"
        else:
            pattern = rf"(?<![A-Za-z0-9_]){re.escape(token)}(?![A-Za-z0-9_])"
        return bool(re.search(pattern, title, re.IGNORECASE))

    @staticmethod
    def _doc_matches_query(
        data: dict[str, Any],
        clean_gene: str,
        hgvs_p3: str,
        clean_hgvs_c: str,
    ) -> bool:
        title = str(data.get("title", "")).strip()
        if not title:
            return False

        if clean_gene:
            gene_upper = clean_gene.upper()
            genes_field = data.get("genes") or []
            doc_genes = {
                str(g.get("symbol", "")).upper()
                for g in genes_field
                if isinstance(g, dict) and g.get("symbol")
            }
            if doc_genes:
                if gene_upper not in doc_genes and f"({gene_upper})" not in title.upper():
                    return False
            elif f"({gene_upper})" not in title.upper() and not re.search(
                rf"\b{re.escape(gene_upper)}\b", title, re.IGNORECASE
            ):
                return False

        # Strict variant change verification whenever a coding/protein change is known
        if hgvs_p3 and clean_hgvs_c:
            return ClinVarClient._token_in_title(hgvs_p3, title) or ClinVarClient._token_in_title(clean_hgvs_c, title)
        if hgvs_p3:
            return ClinVarClient._token_in_title(hgvs_p3, title)
        if clean_hgvs_c:
            return ClinVarClient._token_in_title(clean_hgvs_c, title)
        return True

    @staticmethod
    def fetch_variant_data(
        gene_name: str | None,
        variant_code: str | None = None,
        rsid: str | None = None,
        hgvs_c: str | None = None,
    ) -> dict[str, Any]:
        if not gene_name and not rsid and not variant_code and not hgvs_c:
            return {"status": "skipped", "significance": None}

        clean_gene = ""
        if gene_name and not gene_name.strip().lower().startswith("unknown"):
            clean_gene = re.sub(r"[^A-Za-z0-9_\-]", "", gene_name.strip())

        hgvs_p3 = ClinVarClient._normalize_hgvs_p3(variant_code)
        clean_hgvs_c = ClinVarClient._normalize_hgvs_c(hgvs_c, variant_code)
        clean_rsid = rsid.strip().lower() if rsid and _RE_RSID.match(rsid.strip()) else ""

        cache_key = (
            f"gr:clinvar:v2:{clean_gene}:{hgvs_p3}:{clean_hgvs_c}:{clean_rsid}"
            .lower()
            .replace(" ", "_")
        )
        cached = cache.get(cache_key)
        if cached is not None:
            return cached

        ClinVarClient._configure_entrez()

        # Query exact ClinVar indexed fields first; never blindly accept [Text Word] hits
        terms_to_try: list[str] = []
        if clean_gene and hgvs_p3:
            terms_to_try.append(f'{clean_gene}[Gene Name] AND "{hgvs_p3}"[Variant Name]')
        if clean_gene and clean_hgvs_c:
            terms_to_try.append(f'{clean_gene}[Gene Name] AND "{clean_hgvs_c}"[Variant Name]')
        if clean_rsid:
            terms_to_try.append(f"{clean_rsid}[dbSNP ID]")

        if not terms_to_try:
            return {"status": "skipped", "significance": None}

        try:
            matched_doc: dict[str, Any] | None = None
            matched_id: str | None = None
            best_rank: tuple[int, int, int] = (-1, -1, -1)

            for search_term in terms_to_try:
                logger.info("ClinVar Search: %s", search_term)
                handle = Entrez.esearch(db="clinvar", term=search_term, retmax=5)
                record = Entrez.read(handle, validate=False)
                handle.close()
                id_list = [str(cid) for cid in (record.get("IdList") or [])[:5]]  # type: ignore[union-attr]
                if not id_list:
                    continue

                summary_handle = Entrez.esummary(db="clinvar", id=",".join(id_list))
                summary_record = Entrez.read(summary_handle, validate=False)
                summary_handle.close()

                docs = summary_record["DocumentSummarySet"]["DocumentSummary"]  # type: ignore[index]
                for idx, doc in enumerate(docs):
                    if not isinstance(doc, dict):
                        continue
                    if not ClinVarClient._doc_matches_query(doc, clean_gene, hgvs_p3, clean_hgvs_c):
                        continue

                    title = str(doc.get("title", ""))
                    _, _, stars = ClinVarClient._extract_stars(doc)
                    p3_hit = int(bool(hgvs_p3 and ClinVarClient._token_in_title(hgvs_p3, title)))
                    c_hit = int(bool(clean_hgvs_c and ClinVarClient._token_in_title(clean_hgvs_c, title)))
                    rank = (p3_hit + c_hit, stars, -idx)

                    attrs = getattr(doc, "attributes", None) or {}
                    doc_uid = str(attrs.get("uid") or doc.get("uid") or (id_list[idx] if idx < len(id_list) else id_list[0]))

                    if rank > best_rank:
                        best_rank = rank
                        matched_doc = doc
                        matched_id = doc_uid

                if matched_doc is not None:
                    break

            if matched_doc is None or not matched_id:
                res = {
                    "status": "not_found",
                    "significance": "Not listed in ClinVar",
                    "stars": 0,
                    "disease": "Unspecified Condition",
                }
                cache.set(cache_key, res, timeout=3600)
                return res

            data = matched_doc
            significance, review_status, stars = ClinVarClient._extract_stars(data)

            # Extract real disease traits (filtering placeholders)
            traits_found: list[str] = []
            trait_sources = data.get("trait_set") or []
            if not trait_sources and isinstance(data.get("germline_classification"), dict):
                trait_sources = data["germline_classification"].get("trait_set") or []

            for trait in trait_sources:
                name = str(trait.get("trait_name", "")).strip()
                if name and name.lower() not in IGNORED_TRAITS and name not in traits_found:
                    traits_found.append(name)

            disease_name = traits_found[0] if traits_found else "Unspecified Condition"
            accession = str(data.get("accession", ""))
            title = str(data.get("title", ""))

            res = {
                "status": "ok",
                "clinvar_id": matched_id,
                "accession": accession,
                "title": title,
                "significance": significance,
                "review_status": review_status,
                "stars": stars,
                "disease": disease_name,
                "all_traits": traits_found[:6],
                "url": f"https://www.ncbi.nlm.nih.gov/clinvar/variation/{matched_id}/",
            }
            cache.set(cache_key, res, timeout=21600)
            return res

        except Exception as exc:
            logger.warning("ClinVar API error: %s", exc)
            return {
                "status": "error",
                "significance": "ClinVar temporarily unavailable",
                "stars": 0,
            }
