import logging
import re
import socket
from dataclasses import dataclass
from typing import Any
from urllib.error import HTTPError, URLError

from Bio import Entrez
from Bio.Blast import NCBIWWW, NCBIXML
from django.conf import settings
from django.core.exceptions import ObjectDoesNotExist

from analysis.models import AnalysisProject

logger = logging.getLogger(__name__)

# Tokens commonly inside parentheses in GenBank titles that are NOT gene symbols
NON_GENE_PARENS = {
    "DNA", "RNA", "MRNA", "CDS", "TRNA", "RRNA", "ORF", "COMPLETE", "PARTIAL",
    "5S", "16S", "18S", "23S", "28S", "ITS", "ITS1", "ITS2", "COI", "CYTB",
}


@dataclass
class ScanResult:
    organism: str = "Unknown"
    gene_name: str = "Unknown Gene"
    taxon_id: int | None = None
    accession: str = ""
    hit_title: str = ""
    e_value: float | None = None
    identity_pct: float | None = None
    query_coverage_pct: float | None = None
    hsp_frame: int | None = None
    blast_program: str = "blastn"
    failed: bool = False
    error: str = ""

    def to_dict(self) -> dict[str, Any]:
        return {
            "organism": self.organism,
            "gene_name": self.gene_name,
            "taxon_id": self.taxon_id,
            "accession": self.accession,
            "hit_title": self.hit_title,
            "e_value": self.e_value,
            "identity_pct": self.identity_pct,
            "query_coverage_pct": self.query_coverage_pct,
            "hsp_frame": self.hsp_frame,
            "blast_program": self.blast_program,
            "ncbi_url": f"https://www.ncbi.nlm.nih.gov/nuccore/{self.accession}"
            if self.accession and self.blast_program == "blastn"
            else (
                f"https://www.ncbi.nlm.nih.gov/protein/{self.accession}"
                if self.accession
                else ""
            ),
        }


class OrganismScanner:
    """
    Identifies the organism, NCBI Taxon ID, and gene symbol of a DNA/RNA or Protein
    sequence via NCBI BLAST + Entrez esummary taxonomy lookup, with strict quality
    filtering and hardened fallback parsing.
    """

    @staticmethod
    def _configure_entrez():
        Entrez.email = getattr(settings, "NCBI_EMAIL", "generosetta@example.org")
        api_key = getattr(settings, "NCBI_API_KEY", "")
        if api_key:
            Entrez.api_key = api_key

    @staticmethod
    def identify_sequence(sequence: str, sequence_type: str = "DNA", max_evalue: float = 1e-3) -> ScanResult:
        OrganismScanner._configure_entrez()

        is_protein = sequence_type.upper() == "PROTEIN"
        program = "blastp" if is_protein else "blastn"
        database = "swissprot" if is_protein else "nt"
        query_seq = sequence[:600] if not is_protein else sequence[:500]
        query_len = len(query_seq)

        logger.info("Initiating NCBI %s (%s) query (len=%d)...", program, database, query_len)

        prev_timeout = socket.getdefaulttimeout()
        try:
            socket.setdefaulttimeout(60)
            result_handle = NCBIWWW.qblast(
                program,
                database,
                query_seq,
                hitlist_size=5,
                expect=max_evalue,
            )
            blast_record = NCBIXML.read(result_handle)
            result_handle.close()
        except HTTPError as exc:
            logger.error("NCBI BLAST HTTP error: %s", exc.code)
            return ScanResult(failed=True, error=f"NCBI BLAST service returned HTTP {exc.code}.", blast_program=program)
        except (URLError, TimeoutError, socket.timeout) as exc:
            logger.error("NCBI BLAST network/timeout error: %s", exc)
            return ScanResult(failed=True, error="NCBI BLAST timed out or was unreachable.", blast_program=program)
        except Exception as exc:
            logger.exception("Unexpected BLAST failure: %s", exc)
            return ScanResult(failed=True, error=f"BLAST error: {exc}", blast_program=program)
        finally:
            socket.setdefaulttimeout(prev_timeout)

        # Safe initialization prevents UnboundLocalError when alignments are empty
        organism = "Unknown"
        gene_name = "Unknown Gene"
        taxon_id: int | None = None

        if not getattr(blast_record, "alignments", None):
            logger.warning("BLAST completed with zero alignments passing E-value <= %s.", max_evalue)
            return ScanResult(
                organism=organism,
                gene_name=gene_name,
                blast_program=program,
            )

        top_alignment = blast_record.alignments[0]
        top_hsp = top_alignment.hsps[0] if top_alignment.hsps else None

        e_val = float(top_hsp.expect) if top_hsp else None
        if e_val is not None and e_val > max_evalue:
            return ScanResult(organism="Unknown", gene_name="Unknown Gene", e_value=e_val, blast_program=program)

        identity_pct = (
            round((top_hsp.identities / max(top_hsp.align_length, 1)) * 100, 2)
            if top_hsp
            else None
        )
        coverage_pct = (
            round((abs(top_hsp.query_end - top_hsp.query_start) + 1) / max(query_len, 1) * 100, 2)
            if top_hsp
            else None
        )
        # blastn hsp.frame is (query_strand, hit_strand), NOT reading frame; only set for translated BLAST
        hsp_frame = None
        if program in ("blastx", "tblastn") and top_hsp and getattr(top_hsp, "frame", None):
            fr = top_hsp.frame[0] if isinstance(top_hsp.frame, tuple) else top_hsp.frame
            if fr:
                hsp_frame = int(fr)

        top_title = top_alignment.title or ""
        accession = getattr(top_alignment, "accession", "") or OrganismScanner._extract_accession(top_title)

        # Prefer authoritative NCBI Entrez metadata lookup over title regexes
        entrez_meta = OrganismScanner._lookup_entrez_metadata(
            accession, db="protein" if is_protein else "nuccore"
        )
        organism = entrez_meta.get("organism") or OrganismScanner._extract_organism_name(top_title)
        taxon_id = entrez_meta.get("taxon_id")
        gene_name = entrez_meta.get("gene_name") or OrganismScanner._extract_gene_name(top_title)

        logger.info(
            "BLAST Success: organism=%s (taxid=%s), gene=%s, acc=%s, E=%.2e, id=%s%%",
            organism, taxon_id, gene_name, accession, e_val or 0.0, identity_pct,
        )

        return ScanResult(
            organism=organism,
            gene_name=gene_name,
            taxon_id=taxon_id,
            accession=accession,
            hit_title=top_title[:300],
            e_value=e_val,
            identity_pct=identity_pct,
            query_coverage_pct=coverage_pct,
            hsp_frame=hsp_frame,
            blast_program=program,
        )

    @staticmethod
    def identify_organism(project_id) -> ScanResult:
        """
        Backward-compatible project-ID entry point returning ScanResult.
        """
        try:
            project = AnalysisProject.objects.get(id=project_id)
        except ObjectDoesNotExist:
            logger.error("Scanner Error: Project %s not found.", project_id)
            return ScanResult(failed=True, error="Analysis project not found.")

        return OrganismScanner.identify_sequence(
            project.input_sequence,
            sequence_type=project.sequence_type,
        )

    @staticmethod
    def _lookup_entrez_metadata(accession: str, db: str = "nuccore") -> dict[str, Any]:
        if not accession:
            return {}
        try:
            handle = Entrez.esummary(db=db, id=accession)
            records = Entrez.read(handle, validate=False)
            handle.close()
            if not records or not isinstance(records, list):
                return {}
            rec = records[0]
            taxid_raw = rec.get("TaxId")
            taxid = int(taxid_raw) if taxid_raw else None
            title = str(rec.get("Title", ""))
            organism = str(rec.get("Organism", "")).strip() or OrganismScanner._extract_organism_name(title)
            gene_name = OrganismScanner._extract_gene_name(title)
            return {
                "taxon_id": taxid,
                "organism": organism if organism != "Unknown Organism" else "",
                "gene_name": gene_name if gene_name != "Unknown Gene" else "",
            }
        except Exception as exc:
            logger.debug("Entrez esummary lookup skipped for %s: %s", accession, exc)
            return {}

    @staticmethod
    def _extract_accession(title_string: str) -> str:
        parts = [p.strip() for p in title_string.split("|") if p.strip()]
        for i, token in enumerate(parts):
            if token in {"ref", "gb", "emb", "dbj", "sp", "tr"} and i + 1 < len(parts):
                return parts[i + 1].split()[0]
        return ""

    @staticmethod
    def _extract_organism_name(title_string: str) -> str:
        # 1. Bracketed scientific name [Homo sapiens] (common in protein/Swiss-Prot BLAST)
        match = re.search(r"\[([^\[\]]+)\]", title_string)
        if match:
            return match.group(1).strip()

        # 2. Strip pipe prefix and PREDICTED:/TPA:/MAG: qualifiers
        description = title_string.split("|")[-1].strip()
        description = re.sub(r"^(?:PREDICTED|TPA_exp|TPA_inf|MAG|UNVERIFIED):\s*", "", description, flags=re.IGNORECASE)

        # Handle well-known viral full names before taking first two words
        lower_desc = description.lower()
        if "severe acute respiratory syndrome coronavirus 2" in lower_desc or "sars-cov-2" in lower_desc:
            return "Severe acute respiratory syndrome coronavirus 2"
        if "human immunodeficiency virus 1" in lower_desc:
            return "Human immunodeficiency virus 1"
        if "influenza a virus" in lower_desc:
            return "Influenza A virus"

        words = description.split()
        if len(words) >= 2:
            return f"{words[0]} {words[1]}".rstrip(",;:")
        return "Unknown Organism"

    @staticmethod
    def _extract_gene_name(title_string: str) -> str:
        # Match human (TP53, HLA-A, MT-CO1) and microbial (lacZ, rpoB, dnaA) parenthesized symbols
        for candidate in re.findall(r"\(([A-Za-z][A-Za-z0-9\-]{1,14})\)", title_string):
            if candidate.upper() not in NON_GENE_PARENS:
                return candidate

        # Match explicit 'gene=XYZ' or 'GN=XYZ' annotations (common in Swiss-Prot / FASTA headers)
        m_gn = re.search(r"\b(?:GN|gene)=([A-Za-z][A-Za-z0-9\-]{1,14})\b", title_string)
        if m_gn:
            return m_gn.group(1)

        return "Unknown Gene"
