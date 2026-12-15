import hashlib
import io
import itertools
import re
from dataclasses import dataclass, field
from typing import Any

from Bio import SeqIO
from django.core.exceptions import ValidationError

DNA_IUPAC_CHARS = set("ACGTRYKMSWBDHVN")
RNA_IUPAC_CHARS = set("ACGURYKMSWBDHVN")
PROTEIN_CHARS = set("ACDEFGHIKLMNPQRSTVWYBXZJUO*")
STRICT_DNA_CHARS = set("ACGTN")
STRICT_RNA_CHARS = set("ACGUN")
PROTEIN_ONLY_CHARS = set("EFILPQZJO")  # Letters never valid in DNA/RNA IUPAC

AA3_TO_AA1 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
    "TER": "*", "STOP": "*",
}

# Variant & identifier patterns
RE_GENOMIC_VARIANT = re.compile(
    r"^(?:chr)?(?P<chrom>[1-9]|1[0-9]|2[0-2]|X|Y|MT|M)[:\-_](?P<pos>\d+)[:\-_](?P<ref>[ACGTNacgtn]+)(?:>|[:\-_])(?P<alt>[ACGTNacgtn]+)$"
)
RE_RSID = re.compile(r"^rs\d{3,}$", re.IGNORECASE)
RE_HGVS_TRANSCRIPT = re.compile(
    r"^(?P<acc>(?:NM|NR|NP|NC|XM|XP|ENST|ENSP|ENSG)_[0-9A-Za-z.]+|ENS[GTP]\d+(?:\.\d+)?)"
    r":(?P<change>[cgpmrn]\.[A-Za-z0-9_.*+\-<>()=?]+)$",
    re.IGNORECASE,
)
RE_VCF_CHROM = re.compile(r"^(?:chr)?(?:[1-9]|1[0-9]|2[0-2]|X|Y|M|MT)$", re.IGNORECASE)
RE_GENE_PROTEIN_VARIANT = re.compile(
    r"^(?P<gene>[A-Za-z][A-Za-z0-9\-]{1,15})\s+(?:p\.)?(?P<old>[A-Za-z]{3}|[ACDEFGHIKLMNPQRSTVWYacdefghiklmnpqrstvwy])(?P<pos>\d+)(?P<new>[A-Za-z]{3}|[ACDEFGHIKLMNPQRSTVWYacdefghiklmnpqrstvwy\*])$"
)
RE_UNIPROT = re.compile(
    r"^(?:[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})(?:-\d+)?$"
)
RE_ENSEMBL = re.compile(r"^ENS[A-Z]{0,4}[GTP]\d{8,}(?:\.\d+)?$", re.IGNORECASE)
RE_REFSEQ = re.compile(r"^(?:NM|NR|NP|XM|XP|NC)_\d+(?:\.\d+)?$", re.IGNORECASE)
RE_GENE_SYMBOL = re.compile(r"^[A-Za-z][A-Za-z0-9\-_]{1,15}$")

MAX_VCF_VARIANTS = 25
MAX_DNA_NT = 50_000
MAX_PROTEIN_AA = 15_000


@dataclass
class IngestPayload:
    input_type: str  # FASTA | VCF | TEXT | PROTEIN | VARIANT | IDENTIFIER
    sequence_type: str  # DNA | RNA | PROTEIN | VARIANT | UNKNOWN
    normalized_input: str
    sequence_hash: str
    title: str = ""
    metadata: dict[str, Any] = field(default_factory=dict)


class IngestService:
    """
    Multi-modal biological ingestion & validation engine.
    Accepts:
      - DNA / RNA / Protein FASTA files or pasted FASTA/raw sequences
      - VCF files or pasted VCF variant blocks
      - Direct genomic variants (chr17:7674220:C>T), rsIDs (rs28934576),
        HGVS (NM_000546.6:c.743G>A), or Gene+AA shorthand (TP53 p.R248Q)
      - Direct Gene Symbols / UniProt / Ensembl / RefSeq accessions
    """

    @staticmethod
    def process(validated_data: dict[str, Any]) -> IngestPayload:
        input_mode = (validated_data.get("input_mode") or "auto").lower()
        genome_build = validated_data.get("genome_build") or "GRCh38"
        custom_title = (validated_data.get("title") or "").strip()
        genetic_code = int(validated_data.get("genetic_code") or 0)
        tissue_context = (validated_data.get("tissue_context") or "").strip()

        base_meta: dict[str, Any] = {
            "genome_build": genome_build,
            "genetic_code": genetic_code,
            "tissue_context": tissue_context,
            "input_mode": input_mode,
        }

        filename = ""
        raw_content = ""

        if "sequence_file" in validated_data and validated_data["sequence_file"] is not None:
            uploaded_file = validated_data["sequence_file"]
            filename = (uploaded_file.name or "").strip()
            raw_bytes = uploaded_file.read()
            if b"\x00" in raw_bytes:
                raise ValidationError("Uploaded file contains null bytes and is not valid plain-text input.")
            try:
                raw_content = raw_bytes.decode("utf-8-sig")
            except UnicodeDecodeError as exc:
                raise ValidationError(
                    "Uploaded file is not valid UTF-8 text. Please upload plain-text FASTA, VCF, or TXT."
                ) from exc
            base_meta["source_filename"] = filename
        elif "raw_text" in validated_data:
            raw_content = validated_data["raw_text"]
            if "\x00" in (raw_content or ""):
                raise ValidationError("Input contains null bytes and is not valid plain-text input.")
        else:
            raise ValidationError("No input data provided.")

        stripped = raw_content.strip()
        if not stripped:
            raise ValidationError("Input data is empty.")

        ext = filename.lower().rsplit(".", 1)[-1] if "." in filename else ""

        # 1. VCF file or pasted VCF content
        if ext == "vcf" or IngestService._looks_like_vcf(stripped):
            payload = IngestService._parse_vcf(stripped, custom_title, base_meta)
            return payload

        # 2. Single-line variant notation or gene/accession identifier
        lines = [ln.strip() for ln in stripped.splitlines() if ln.strip()]
        if len(lines) == 1 and not lines[0].startswith(">"):
            single = lines[0]

            variant_payload = IngestService._try_parse_variant_notation(
                single, custom_title, base_meta
            )
            if variant_payload is not None:
                return variant_payload

            if input_mode == "variant":
                raise ValidationError(
                    "Could not parse variant notation. Examples: 'chr17:7674220:C>T', "
                    "'rs28934576', 'TP53 p.R248Q', or 'NM_000546.6:c.743G>A'."
                )

            id_payload = IngestService._try_parse_identifier(
                single, input_mode, custom_title, base_meta
            )
            if id_payload is not None:
                return id_payload

        # 3. FASTA format (file or pasted starting with '>')
        is_fasta = stripped.startswith(">") or ext in {"fasta", "fa", "fna", "faa", "fas"}
        if is_fasta and stripped.startswith(">"):
            return IngestService._parse_fasta(stripped, ext, input_mode, custom_title, base_meta)

        if ext in {"fasta", "fa", "fna", "faa", "fas"} and not stripped.startswith(">"):
            # Some users save bare sequences inside a .fasta file; wrap gently if valid sequence
            return IngestService._parse_raw_sequence(
                stripped, ext, input_mode, custom_title or filename, base_meta, from_fasta_file=True
            )

        # 4. Raw sequence text
        return IngestService._parse_raw_sequence(
            stripped, ext, input_mode, custom_title or filename, base_meta, from_fasta_file=False
        )

    @staticmethod
    def _hash_input(
        input_type: str,
        normalized: str,
        genome_build: str = "GRCh38",
        genetic_code: int = 0,
        tissue_context: str = "",
    ) -> str:
        digest_src = (
            f"{input_type}:{genome_build}:{int(genetic_code or 0)}:{(tissue_context or '').strip().lower()}:{normalized}"
        ).encode("utf-8")
        return hashlib.sha256(digest_src).hexdigest()

    @staticmethod
    def _looks_like_vcf(text: str) -> bool:
        if text.startswith("##fileformat=VCF") or text.startswith("#CHROM"):
            return True
        for line in text.splitlines()[:5]:
            ln = line.strip()
            if not ln or ln.startswith("#"):
                continue
            cols = ln.split("\t") if "\t" in ln else ln.split()
            if (
                len(cols) >= 5
                and cols[1].isdigit()
                and RE_VCF_CHROM.match(cols[0])
                and re.match(r"^[ACGTNacgtn]+$", cols[3])
            ):
                return True
        return False

    @staticmethod
    def _parse_vcf(text: str, custom_title: str, base_meta: dict[str, Any]) -> IngestPayload:
        variants: list[dict[str, Any]] = []
        total_records = 0

        for line in text.splitlines():
            ln = line.strip()
            if not ln or ln.startswith("#"):
                continue
            cols = ln.split("\t") if "\t" in ln else ln.split()
            if len(cols) < 5:
                continue
            chrom_raw, pos_str, var_id, ref, alt_field = cols[:5]
            if not pos_str.isdigit() or not RE_VCF_CHROM.match(chrom_raw):
                continue

            chrom = chrom_raw if chrom_raw.lower().startswith("chr") else f"chr{chrom_raw}"
            chrom = "chr" + chrom[3:].upper()
            pos = int(pos_str)
            ref = ref.upper()
            qual = cols[5] if len(cols) > 5 else "."
            flt = cols[6] if len(cols) > 6 else "."
            info_str = cols[7] if len(cols) > 7 else ""

            for alt in alt_field.split(","):
                alt_clean = alt.strip().upper()
                if not re.match(r"^[ACGTN]+$", ref) or not re.match(r"^[ACGTN]+$", alt_clean):
                    continue
                if ref == alt_clean:
                    continue
                total_records += 1
                if len(variants) < MAX_VCF_VARIANTS:
                    variants.append(
                        {
                            "chrom": chrom,
                            "pos": pos,
                            "id": var_id if var_id != "." else "",
                            "ref": ref,
                            "alt": alt_clean,
                            "variant_str": f"{chrom}:{pos}:{ref}>{alt_clean}",
                            "qual": qual,
                            "filter": flt,
                            "info": info_str[:300],
                        }
                    )

        if not variants:
            raise ValidationError(
                "Invalid VCF input: no valid variant records (CHROM POS ID REF ALT) were found."
            )

        primary = variants[0]
        normalized = "\n".join(v["variant_str"] for v in variants)
        title = custom_title or (
            f"VCF: {primary['variant_str']}"
            if len(variants) == 1
            else f"VCF ({len(variants)} variants): {primary['variant_str']}…"
        )
        meta = {
            **base_meta,
            "variants": variants,
            "primary_variant": primary,
            "total_vcf_records": total_records,
            "truncated": total_records > MAX_VCF_VARIANTS,
        }
        return IngestPayload(
            input_type="VCF",
            sequence_type="VARIANT",
            normalized_input=normalized,
            sequence_hash=IngestService._hash_input("VCF", normalized, base_meta["genome_build"], base_meta.get("genetic_code", 0), base_meta.get("tissue_context", "")),
            title=title[:200],
            metadata=meta,
        )

    @staticmethod
    def _try_parse_variant_notation(
        single: str, custom_title: str, base_meta: dict[str, Any]
    ) -> IngestPayload | None:
        # 1. chr:pos:ref>alt
        m_gen = RE_GENOMIC_VARIANT.match(single)
        if m_gen:
            chrom = f"chr{m_gen.group('chrom').upper()}"
            pos = int(m_gen.group("pos"))
            ref = m_gen.group("ref").upper()
            alt = m_gen.group("alt").upper()
            if ref == alt:
                raise ValidationError("Reference and alternate alleles are identical; no variant to analyze.")
            vstr = f"{chrom}:{pos}:{ref}>{alt}"
            variant_obj = {
                "chrom": chrom,
                "pos": pos,
                "ref": ref,
                "alt": alt,
                "variant_str": vstr,
                "notation_type": "genomic",
            }
            meta = {**base_meta, "primary_variant": variant_obj, "variants": [variant_obj]}
            return IngestPayload(
                input_type="VARIANT",
                sequence_type="VARIANT",
                normalized_input=vstr,
                sequence_hash=IngestService._hash_input("VARIANT", vstr, base_meta["genome_build"], base_meta.get("genetic_code", 0), base_meta.get("tissue_context", "")),
                title=(custom_title or f"Variant {vstr}")[:200],
                metadata=meta,
            )

        # 2. rsID
        if RE_RSID.match(single):
            rsid = single.lower()
            variant_obj = {"rsid": rsid, "variant_str": rsid, "notation_type": "rsid"}
            meta = {**base_meta, "primary_variant": variant_obj, "variants": [variant_obj]}
            return IngestPayload(
                input_type="VARIANT",
                sequence_type="VARIANT",
                normalized_input=rsid,
                sequence_hash=IngestService._hash_input("VARIANT", rsid, base_meta["genome_build"], base_meta.get("genetic_code", 0), base_meta.get("tissue_context", "")),
                title=(custom_title or f"dbSNP {rsid}")[:200],
                metadata=meta,
            )

        # 3. Transcript HGVS (NM_000546.6:c.743G>A)
        m_hgvs = RE_HGVS_TRANSCRIPT.match(single)
        if m_hgvs:
            hgvs = f"{m_hgvs.group('acc')}:{m_hgvs.group('change')}"
            variant_obj = {
                "hgvs": hgvs,
                "accession": m_hgvs.group("acc"),
                "change": m_hgvs.group("change"),
                "variant_str": hgvs,
                "notation_type": "hgvs",
            }
            meta = {**base_meta, "primary_variant": variant_obj, "variants": [variant_obj]}
            return IngestPayload(
                input_type="VARIANT",
                sequence_type="VARIANT",
                normalized_input=hgvs,
                sequence_hash=IngestService._hash_input("VARIANT", hgvs, base_meta["genome_build"], base_meta.get("genetic_code", 0), base_meta.get("tissue_context", "")),
                title=(custom_title or f"HGVS {hgvs}")[:200],
                metadata=meta,
            )

        # 4. Gene + protein change shorthand ("TP53 p.R248Q", "BRAF V600E", "TP53 p.Arg248Gln")
        m_gp = RE_GENE_PROTEIN_VARIANT.match(single)
        if m_gp:
            gene = m_gp.group("gene").upper()
            old_raw = m_gp.group("old")
            new_raw = m_gp.group("new")
            pos = int(m_gp.group("pos"))
            old_aa = AA3_TO_AA1.get(old_raw.upper(), old_raw.upper()) if len(old_raw) == 3 else old_raw.upper()
            new_aa = AA3_TO_AA1.get(new_raw.upper(), new_raw.upper()) if len(new_raw) == 3 else new_raw.upper()
            if old_aa in PROTEIN_CHARS and new_aa in PROTEIN_CHARS:
                vcode = f"p.{old_aa}{pos}{new_aa}"
                norm = f"{gene} {vcode}"
                variant_obj = {
                    "gene": gene,
                    "old_aa": old_aa,
                    "pos": pos,
                    "new_aa": new_aa,
                    "variant_code": vcode,
                    "variant_str": norm,
                    "notation_type": "protein_change",
                }
                meta = {**base_meta, "primary_variant": variant_obj, "variants": [variant_obj]}
                return IngestPayload(
                    input_type="VARIANT",
                    sequence_type="VARIANT",
                    normalized_input=norm,
                    sequence_hash=IngestService._hash_input("VARIANT", norm, base_meta["genome_build"], base_meta.get("genetic_code", 0), base_meta.get("tissue_context", "")),
                    title=(custom_title or norm)[:200],
                    metadata=meta,
                )

        return None

    @staticmethod
    def _try_parse_identifier(
        single: str, input_mode: str, custom_title: str, base_meta: dict[str, Any]
    ) -> IngestPayload | None:
        id_type = None
        if RE_ENSEMBL.match(single):
            id_type = "ensembl"
        elif RE_REFSEQ.match(single):
            id_type = "refseq"
        elif RE_UNIPROT.match(single) and not set(single.upper()).issubset(STRICT_DNA_CHARS):
            id_type = "uniprot"
        elif input_mode == "identifier" and RE_GENE_SYMBOL.match(single):
            id_type = "gene_symbol"
        elif (
            input_mode == "auto"
            and RE_GENE_SYMBOL.match(single)
            and len(single) <= 12
            and not set(single.upper()).issubset(STRICT_DNA_CHARS)
            and not set(single.upper()).issubset(STRICT_RNA_CHARS)
        ):
            # Short alphanumeric non-DNA string like TP53, BRCA1, INS, lacZ, APOE
            id_type = "gene_symbol"

        if not id_type:
            return None

        normalized = single.upper() if id_type in {"ensembl", "refseq", "uniprot"} else single
        meta = {**base_meta, "identifier": normalized, "identifier_type": id_type}
        return IngestPayload(
            input_type="IDENTIFIER",
            sequence_type="UNKNOWN",
            normalized_input=normalized,
            sequence_hash=IngestService._hash_input("IDENTIFIER", normalized, base_meta["genome_build"], base_meta.get("genetic_code", 0), base_meta.get("tissue_context", "")),
            title=(custom_title or f"{id_type.replace('_', ' ').title()}: {normalized}")[:200],
            metadata=meta,
        )

    @staticmethod
    def _parse_fasta(
        text: str, ext: str, input_mode: str, custom_title: str, base_meta: dict[str, Any]
    ) -> IngestPayload:
        records = list(itertools.islice(SeqIO.parse(io.StringIO(text), "fasta"), 11))
        if not records:
            raise ValidationError("Invalid FASTA format: no sequence records were found.")

        primary = records[0]
        raw_seq = str(primary.seq)
        seq_type, clean_seq = IngestService._classify_and_clean_sequence(raw_seq, ext, input_mode)

        extra_headers = [r.description for r in records[1:10]]
        title = custom_title or primary.description or primary.id or "FASTA Sequence"
        meta = {
            **base_meta,
            "fasta_id": primary.id,
            "fasta_description": primary.description,
            "record_count": len(records),
            "record_count_capped": len(records) > 10,
            "additional_headers": extra_headers,
        }
        input_type = "PROTEIN" if seq_type == "PROTEIN" else "FASTA"
        return IngestPayload(
            input_type=input_type,
            sequence_type=seq_type,
            normalized_input=clean_seq,
            sequence_hash=IngestService._hash_input(seq_type, clean_seq, base_meta["genome_build"], base_meta.get("genetic_code", 0), base_meta.get("tissue_context", "")),
            title=title[:200],
            metadata=meta,
        )

    @staticmethod
    def _parse_raw_sequence(
        text: str,
        ext: str,
        input_mode: str,
        custom_title: str,
        base_meta: dict[str, Any],
        from_fasta_file: bool = False,
    ) -> IngestPayload:
        seq_type, clean_seq = IngestService._classify_and_clean_sequence(text, ext, input_mode)
        input_type = "PROTEIN" if seq_type == "PROTEIN" else ("FASTA" if from_fasta_file else "TEXT")
        title = custom_title or f"{seq_type} Sequence ({len(clean_seq)} {'aa' if seq_type == 'PROTEIN' else 'nt'})"
        return IngestPayload(
            input_type=input_type,
            sequence_type=seq_type,
            normalized_input=clean_seq,
            sequence_hash=IngestService._hash_input(seq_type, clean_seq, base_meta["genome_build"], base_meta.get("genetic_code", 0), base_meta.get("tissue_context", "")),
            title=title[:200],
            metadata=base_meta,
        )

    @staticmethod
    def _classify_and_clean_sequence(raw_seq: str, ext: str, input_mode: str) -> tuple[str, str]:
        # Remove whitespace and common GenBank/UniProt position digits
        cleaned = re.sub(r"[\s0-9\-]", "", raw_seq).upper()
        if not cleaned:
            raise ValidationError("Sequence is empty after removing whitespace.")

        chars = set(cleaned)

        # Explicit protein mode or .faa extension
        if input_mode == "protein" or ext == "faa":
            if not chars.issubset(PROTEIN_CHARS):
                bad = sorted(chars - PROTEIN_CHARS)
                raise ValidationError(f"Invalid protein characters detected: {', '.join(bad[:6])}")
            clean_prot = cleaned.rstrip("*")
            if len(clean_prot) < 8:
                raise ValidationError("Protein sequence must be at least 8 amino acids long.")
            if len(clean_prot) > MAX_PROTEIN_AA:
                raise ValidationError(f"Protein sequence exceeds maximum length of {MAX_PROTEIN_AA:,} amino acids.")
            return "PROTEIN", clean_prot

        # Explicit RNA mode
        if input_mode == "rna":
            if not chars.issubset(RNA_IUPAC_CHARS):
                bad = sorted(chars - RNA_IUPAC_CHARS)
                raise ValidationError(f"Invalid RNA characters detected: {', '.join(bad[:6])}")
            if len(cleaned) < 15:
                raise ValidationError("RNA sequence must be at least 15 nucleotides long.")
            if len(cleaned) > MAX_DNA_NT:
                raise ValidationError(f"RNA sequence exceeds maximum length of {MAX_DNA_NT:,} nucleotides.")
            return "RNA", cleaned.replace("U", "T")

        # Explicit DNA mode
        if input_mode == "dna":
            if not chars.issubset(DNA_IUPAC_CHARS):
                bad = sorted(chars - DNA_IUPAC_CHARS)
                raise ValidationError(
                    f"Invalid DNA sequence detected. Disallowed characters: {', '.join(bad[:6])}"
                )
            if len(cleaned) < 15:
                raise ValidationError("DNA sequence must be at least 15 nucleotides long.")
            if len(cleaned) > MAX_DNA_NT:
                raise ValidationError(f"DNA sequence exceeds maximum length of {MAX_DNA_NT:,} nucleotides.")
            return "DNA", cleaned

        # Auto-detection:
        # 1. Pure/IUPAC RNA (contains U and no T, no protein-only letters)
        if "U" in chars and "T" not in chars and chars.issubset(RNA_IUPAC_CHARS):
            if len(cleaned) < 15:
                raise ValidationError("RNA sequence must be at least 15 nucleotides long.")
            if len(cleaned) > MAX_DNA_NT:
                raise ValidationError(f"RNA sequence exceeds maximum length of {MAX_DNA_NT:,} nucleotides.")
            return "RNA", cleaned.replace("U", "T")

        # 2. Pure/IUPAC DNA (at least 85% A/C/G/T/N and all chars valid DNA IUPAC)
        acgtn_fraction = sum(1 for c in cleaned if c in STRICT_DNA_CHARS) / len(cleaned)
        if chars.issubset(DNA_IUPAC_CHARS) and acgtn_fraction >= 0.85:
            if len(cleaned) < 15:
                raise ValidationError("DNA sequence must be at least 15 nucleotides long.")
            if len(cleaned) > MAX_DNA_NT:
                raise ValidationError(f"DNA sequence exceeds maximum length of {MAX_DNA_NT:,} nucleotides.")
            return "DNA", cleaned

        # 3. Protein sequence (contains protein-only letters or low ACGTN ratio)
        if chars.issubset(PROTEIN_CHARS) and (chars & PROTEIN_ONLY_CHARS or acgtn_fraction < 0.85):
            clean_prot = cleaned.rstrip("*")
            if len(clean_prot) < 8:
                raise ValidationError("Protein sequence must be at least 8 amino acids long.")
            if len(clean_prot) > MAX_PROTEIN_AA:
                raise ValidationError(f"Protein sequence exceeds maximum length of {MAX_PROTEIN_AA:,} amino acids.")
            return "PROTEIN", clean_prot

        bad = sorted(chars - PROTEIN_CHARS)
        raise ValidationError(
            "Invalid biological sequence. Provide valid DNA (A/C/G/T), RNA (A/C/G/U), "
            f"Protein (IUPAC amino acids), VCF, variant notation, or gene ID. Unexpected: {', '.join(bad[:6])}"
        )
