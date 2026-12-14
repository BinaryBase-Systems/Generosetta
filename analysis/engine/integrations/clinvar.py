import logging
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


class ClinVarClient:
    """
    Queries NCBI ClinVar via E-utilities for variant pathogenicity classifications,
    review status star ratings, associated conditions, and VCV accessions.
    """

    @staticmethod
    def _configure_entrez():
        Entrez.email = getattr(settings, "NCBI_EMAIL", "generosetta@example.org")
        api_key = getattr(settings, "NCBI_API_KEY", "")
        if api_key:
            Entrez.api_key = api_key

    @staticmethod
    def fetch_variant_data(
        gene_name: str | None,
        variant_code: str | None = None,
        rsid: str | None = None,
    ) -> dict[str, Any]:
        if not gene_name and not rsid and not variant_code:
            return {"status": "skipped", "significance": None}

        cache_key = f"gr:clinvar:{gene_name}:{variant_code}:{rsid}".lower().replace(" ", "_")
        cached = cache.get(cache_key)
        if cached is not None:
            return cached

        ClinVarClient._configure_entrez()

        terms_to_try: list[str] = []
        if rsid:
            terms_to_try.append(f"{rsid}[Variant Name] OR {rsid}[Text Word]")
        if gene_name and variant_code and not gene_name.lower().startswith("unknown"):
            terms_to_try.append(f"{gene_name}[Gene Name] AND {variant_code}[Text Word]")
            # Strip leading 'p.' if present for broader ClinVar text match
            short_v = variant_code.replace("p.", "")
            if short_v != variant_code:
                terms_to_try.append(f"{gene_name}[Gene Name] AND {short_v}[Text Word]")

        if not terms_to_try:
            return {"status": "skipped", "significance": None}

        try:
            clinvar_id = None
            for search_term in terms_to_try:
                logger.info("ClinVar Search: %s", search_term)
                handle = Entrez.esearch(db="clinvar", term=search_term, retmax=3)
                record = Entrez.read(handle, validate=False)
                handle.close()
                id_list = record.get("IdList") or []  # type: ignore[union-attr]
                if id_list:
                    clinvar_id = str(id_list[0])
                    break

            if not clinvar_id:
                res = {
                    "status": "not_found",
                    "significance": "Not listed in ClinVar",
                    "stars": 0,
                    "disease": "Unspecified Condition",
                }
                cache.set(cache_key, res, timeout=3600)
                return res

            summary_handle = Entrez.esummary(db="clinvar", id=clinvar_id)
            summary_record = Entrez.read(summary_handle, validate=False)
            summary_handle.close()

            docs = summary_record["DocumentSummarySet"]["DocumentSummary"]  # type: ignore[index]
            data = docs[0]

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
                "clinvar_id": clinvar_id,
                "accession": accession,
                "title": title,
                "significance": significance,
                "review_status": review_status,
                "stars": stars,
                "disease": disease_name,
                "all_traits": traits_found[:6],
                "url": f"https://www.ncbi.nlm.nih.gov/clinvar/variation/{clinvar_id}/",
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
