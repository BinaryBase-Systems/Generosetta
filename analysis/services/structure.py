import logging
from dataclasses import dataclass
from typing import Any

import requests
from django.core.cache import cache

from analysis.engine.http_client import cached_get_json, cached_get_text

logger = logging.getLogger(__name__)


@dataclass
class StructurePayload:
    pdb_data: str | None = None
    source: str = ""
    accession: str = ""
    resolution: float | None = None
    mean_plddt: float | None = None
    plddt_scale: float = 100.0  # 100.0 for AFDB (0-100), 1.0 for raw ESMFold (normalized to 100)
    truncated: bool = False
    portal_url: str = ""
    note: str = ""

    def to_meta(self) -> dict[str, Any]:
        return {
            "source": self.source,
            "accession": self.accession,
            "resolution": self.resolution,
            "mean_plddt": self.mean_plddt,
            "plddt_scale": self.plddt_scale,
            "truncated": self.truncated,
            "portal_url": self.portal_url,
            "note": self.note,
            "has_structure": bool(self.pdb_data),
        }


class StructureService:
    """
    3-tier 3D Protein Structure Resolution Waterfall:
      1. AlphaFold Protein Structure Database (AFDB v4) by UniProt accession (fast, full-length, pLDDT 0-100)
      2. RCSB PDB experimental structure (if UniProt maps to a compact high-resolution PDB & AFDB unavailable,
         plus always attaches best experimental PDB cross-reference metadata!)
      3. Meta ESMFold API de novo prediction fallback (for novel, synthetic, viral, or mutated sequences <= 400 aa)
    """

    AFDB_API = "https://alphafold.ebi.ac.uk/api/prediction/{uniprot_id}"
    RCSB_PDB_URL = "https://files.rcsb.org/download/{pdb_id}.pdb"
    ESMFOLD_URL = "https://api.esmatlas.com/foldSequence/v1/pdb/"

    @staticmethod
    def resolve_structure(
        protein_sequence: str | None = None,
        uniprot_id: str | None = None,
        pdb_entries: list[dict[str, Any]] | None = None,
        prefer_de_novo: bool = False,
    ) -> StructurePayload:
        # 1. For short novel/mutated proteins when de novo folding is explicitly requested
        if prefer_de_novo and protein_sequence and 12 <= len(protein_sequence) <= 400:
            esm = StructureService._fetch_esmfold(protein_sequence)
            if esm.pdb_data:
                return esm

        # 2. AlphaFold DB v4 (full-length, instant, uniform pLDDT coloring, ideal for residue-numbered 1D->3D sync)
        if uniprot_id:
            afdb = StructureService._fetch_alphafold_db(uniprot_id)
            if afdb.pdb_data:
                if pdb_entries:
                    best_pdb = pdb_entries[0]
                    res_str = f" ({best_pdb['resolution']} Å)" if best_pdb.get("resolution") else ""
                    afdb.note = (
                        f"Full-length AlphaFold DB model (exact UniProt residue numbering). "
                        f"Experimental PDB available: {best_pdb['id']}{res_str}."
                    )
                return afdb

        # 3. Experimental RCSB PDB fallback (when UniProt has PDB cross-refs but no AFDB model, e.g. viral/synthetic)
        if pdb_entries:
            best_pdb = pdb_entries[0]
            rcsb = StructureService._fetch_rcsb_pdb(best_pdb["id"], best_pdb.get("resolution"))
            if rcsb.pdb_data:
                return rcsb

        # 4. Meta ESMFold API de novo folding fallback
        if protein_sequence:
            esm = StructureService._fetch_esmfold(protein_sequence)
            if esm.pdb_data:
                return esm

        return StructurePayload(
            source="Unavailable",
            note="No precomputed AlphaFold/PDB structure found and de novo ESMFold prediction was unavailable.",
        )

    @staticmethod
    def _is_valid_pdb(text: str | None) -> bool:
        if not text or len(text) < 200:
            return False
        return "ATOM  " in text

    @staticmethod
    def _compute_mean_plddt(pdb_text: str) -> tuple[float | None, float]:
        b_vals: list[float] = []
        for line in pdb_text.splitlines():
            if line.startswith("ATOM  ") and line[12:16].strip() == "CA":
                try:
                    b_vals.append(float(line[60:66].strip()))
                except (ValueError, IndexError):
                    continue
        if not b_vals:
            return None, 100.0
        mean_val = sum(b_vals) / len(b_vals)
        if max(b_vals) <= 1.05:
            return round(mean_val * 100.0, 1), 1.0
        return round(mean_val, 1), 100.0

    @staticmethod
    def _fetch_alphafold_db(uniprot_id: str) -> StructurePayload:
        acc = uniprot_id.strip().upper()
        meta_list = cached_get_json(
            StructureService.AFDB_API.format(uniprot_id=acc),
            timeout=10,
            ttl=86400,
            cache_prefix="afdb_meta",
        )
        if not isinstance(meta_list, list) or not meta_list:
            return StructurePayload()

        entry = meta_list[0]
        pdb_url = entry.get("pdbUrl")
        if not pdb_url:
            return StructurePayload()

        pdb_text = cached_get_text(
            pdb_url,
            headers={"Accept": "text/plain"},
            timeout=18,
            ttl=86400,
            cache_prefix="afdb_pdb",
        )
        if not StructureService._is_valid_pdb(pdb_text):
            return StructurePayload()

        mean_plddt, scale = StructureService._compute_mean_plddt(pdb_text)  # type: ignore[arg-type]
        return StructurePayload(
            pdb_data=pdb_text,
            source="AlphaFold DB v4",
            accession=entry.get("entryId", f"AF-{acc}-F1"),
            mean_plddt=mean_plddt,
            plddt_scale=scale,
            portal_url=f"https://alphafold.ebi.ac.uk/entry/{acc}",
            note="Full-length AlphaFold Protein Structure Database prediction.",
        )

    @staticmethod
    def _fetch_rcsb_pdb(pdb_id: str, resolution: float | None = None) -> StructurePayload:
        pid = pdb_id.strip().upper()
        pdb_text = cached_get_text(
            StructureService.RCSB_PDB_URL.format(pdb_id=pid),
            headers={"Accept": "text/plain"},
            timeout=15,
            ttl=86400,
            cache_prefix="rcsb_pdb",
        )
        if not StructureService._is_valid_pdb(pdb_text):
            return StructurePayload()

        # Guard against massive multi-megabyte cryo-EM ribosome complexes in DB/browser
        if len(pdb_text) > 1_800_000:  # type: ignore[arg-type]
            return StructurePayload()

        res_txt = f" ({resolution} Å)" if resolution else ""
        return StructurePayload(
            pdb_data=pdb_text,
            source=f"RCSB PDB ({pid}{res_txt})",
            accession=pid,
            resolution=resolution,
            plddt_scale=100.0,
            portal_url=f"https://www.rcsb.org/structure/{pid}",
            note=f"Experimental 3D structure from RCSB Protein Data Bank ({pid}).",
        )

    @staticmethod
    def _fetch_esmfold(sequence: str) -> StructurePayload:
        # ESMFold strictly requires standard 20 AA letters without X or *
        clean = "".join(c for c in sequence.upper() if c in set("ACDEFGHIKLMNPQRSTVWY"))
        if len(clean) < 12:
            return StructurePayload(note="Sequence too short (<12 aa) for de novo 3D folding.")

        truncated = False
        if len(clean) > 400:
            clean = clean[:400]
            truncated = True

        cache_key = f"gr:esmfold:{hash(clean)}"
        cached_pdb = cache.get(cache_key)
        if cached_pdb:
            mean_plddt, scale = StructureService._compute_mean_plddt(cached_pdb)
            return StructurePayload(
                pdb_data=cached_pdb,
                source="ESMFold (De Novo)",
                mean_plddt=mean_plddt,
                plddt_scale=scale,
                truncated=truncated,
                portal_url="https://esmatlas.com/",
                note="Truncated to first 400 residues for ESMFold public API." if truncated else "De novo ESMFold structure prediction.",
            )

        try:
            logger.info("Requesting ESMFold structure (len=%d)...", len(clean))
            response = requests.post(
                StructureService.ESMFOLD_URL,
                data=clean,
                headers={"User-Agent": "GeneRosetta/2.0"},
                timeout=55,
            )
            if response.status_code != 200 or not StructureService._is_valid_pdb(response.text):
                logger.warning("ESMFold error status=%s", response.status_code)
                return StructurePayload()

            pdb_text = response.text
            cache.set(cache_key, pdb_text, timeout=43200)
            mean_plddt, scale = StructureService._compute_mean_plddt(pdb_text)
            return StructurePayload(
                pdb_data=pdb_text,
                source="ESMFold (De Novo)",
                mean_plddt=mean_plddt,
                plddt_scale=scale,
                truncated=truncated,
                portal_url="https://esmatlas.com/",
                note="Truncated to first 400 residues for ESMFold public API." if truncated else "De novo ESMFold structure prediction.",
            )
        except Exception as exc:
            logger.warning("ESMFold structure prediction failed: %s", exc)
            return StructurePayload()

    @staticmethod
    def generate_pdb(sequence: str) -> str | None:
        """Backward-compatible wrapper returning raw PDB string."""
        return StructureService._fetch_esmfold(sequence).pdb_data
