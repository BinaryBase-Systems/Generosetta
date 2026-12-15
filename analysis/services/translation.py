import re
from dataclasses import dataclass, field
from typing import Any

from Bio.Data import CodonTable
from Bio.Seq import Seq

COMMON_RESTRICTION_ENZYMES = {
    "EcoRI": "GAATTC",
    "BamHI": "GGATCC",
    "HindIII": "AAGCTT",
    "XhoI": "CTCGAG",
    "NotI": "GCGGCCGC",
    "NcoI": "CCATGG",
    "NdeI": "CATATG",
    "KpnI": "GGTACC",
    "SalI": "GTCGAC",
    "PstI": "CTGCAG",
    "SacI": "GAGCTC",
    "XbaI": "TCTAGA",
    "SmaI": "CCCGGG",
    "BsaI": "GGTCTC",
}

BACTERIAL_KEYWORDS = (
    "escherichia", "bacillus", "staphylococcus", "streptococcus", "pseudomonas",
    "mycobacterium", "salmonella", "klebsiella", "clostridium", "lactobacillus",
    "vibrio", "helicobacter", "bacterium", "bacteria", "archaea", "archaeon",
    "plasmid", "prokaryot",
)
MITO_KEYWORDS = ("mitochondri", "mt-co", "mt-nd", "mt-cyb", "mt-atp")


@dataclass
class ORFResult:
    protein_sequence: str
    frame: int  # +1, +2, +3, -1, -2, -3
    strand: str  # '+' or '-'
    start_nt: int  # 1-based on query strand
    end_nt: int
    orf_length_nt: int
    coverage_pct: float
    genetic_code: int
    genetic_code_name: str
    has_start_codon: bool
    has_stop_codon: bool
    warnings: list[str] = field(default_factory=list)
    candidate_orfs: list[dict[str, Any]] = field(default_factory=list)

    def to_dict(self) -> dict[str, Any]:
        return {
            "protein_length_aa": len(self.protein_sequence),
            "frame": self.frame,
            "strand": self.strand,
            "start_nt": self.start_nt,
            "end_nt": self.end_nt,
            "orf_length_nt": self.orf_length_nt,
            "coverage_pct": self.coverage_pct,
            "genetic_code": self.genetic_code,
            "genetic_code_name": self.genetic_code_name,
            "has_start_codon": self.has_start_codon,
            "has_stop_codon": self.has_stop_codon,
            "warnings": self.warnings,
            "candidate_orfs": self.candidate_orfs,
        }


class ORFTranslator:
    """
    6-frame genetic-code-aware ORF finder and nucleotide analyzer.
    """

    @staticmethod
    def select_genetic_code(organism: str | None = None, gene_name: str | None = None, override: int = 0) -> tuple[int, str]:
        if override and override in CodonTable.unambiguous_dna_by_id:
            tbl = CodonTable.unambiguous_dna_by_id[override]
            return override, tbl.names[0]

        combined = f"{organism or ''} {gene_name or ''}".lower()
        if any(k in combined for k in MITO_KEYWORDS):
            return 2, "Vertebrate Mitochondrial (Table 2)"
        if any(k in combined for k in BACTERIAL_KEYWORDS):
            return 11, "Bacterial, Archaeal and Plant Plastid (Table 11)"
        return 1, "Standard (Table 1)"

    @staticmethod
    def _clean_for_translation(dna_seq: str) -> str:
        # Replace IUPAC ambiguity codes outside ACGT with N so Biopython translates cleanly to X
        return re.sub(r"[^ACGT]", "N", dna_seq.upper())

    @staticmethod
    def find_best_orf(
        dna_seq: str,
        genetic_code: int = 1,
        genetic_code_name: str = "Standard (Table 1)",
        preferred_frame: int | None = None,
    ) -> ORFResult:
        clean_dna = ORFTranslator._clean_for_translation(dna_seq)
        seq_len = len(clean_dna)
        seq_obj = Seq(clean_dna)
        rc_obj = seq_obj.reverse_complement()

        candidates: list[dict[str, Any]] = []
        table = CodonTable.unambiguous_dna_by_id.get(genetic_code, CodonTable.unambiguous_dna_by_id[1])
        start_codons = set(table.start_codons)

        for strand_label, strand_seq, sign in (("+", seq_obj, 1), ("-", rc_obj, -1)):
            for offset in range(3):
                frame_num = sign * (offset + 1)
                sub = strand_seq[offset:]
                trim_len = (len(sub) // 3) * 3
                if trim_len < 9:
                    continue
                sub_trimmed = sub[:trim_len]
                aa_full = str(sub_trimmed.translate(table=genetic_code, to_stop=False))

                # Split into stop-delimited ORFs
                codon_cursor = 0
                for seg in aa_full.split("*"):
                    seg_len = len(seg)
                    has_stop = (codon_cursor + seg_len) < len(aa_full)
                    if seg_len >= 5:
                        # Prefer ATG/canonical start codon inside the segment if it preserves >=55% length
                        best_sub = seg
                        best_start_idx = codon_cursor
                        has_start = False

                        # Check first codon of segment; in Standard Table 1 prioritize ATG over TTG/CTG
                        first_codon = str(sub_trimmed[codon_cursor * 3 : codon_cursor * 3 + 3])
                        if genetic_code == 1:
                            if first_codon == "ATG":
                                has_start = True
                            else:
                                m_idx = seg.find("M")
                                if m_idx != -1 and (seg_len - m_idx) >= max(10, int(seg_len * 0.55)):
                                    best_sub = seg[m_idx:]
                                    best_start_idx = codon_cursor + m_idx
                                    has_start = True
                                elif first_codon in start_codons:
                                    has_start = True
                        elif first_codon in start_codons:
                            has_start = True
                        else:
                            m_idx = seg.find("M")
                            if m_idx != -1 and (seg_len - m_idx) >= max(10, int(seg_len * 0.55)):
                                best_sub = seg[m_idx:]
                                best_start_idx = codon_cursor + m_idx
                                has_start = True

                        nt_start = offset + best_start_idx * 3 + 1
                        nt_end = nt_start + len(best_sub) * 3 - 1
                        # Score prioritizes length, canonical start, and BLAST-matched frame
                        score = len(best_sub)
                        if has_start:
                            score += 12
                        if preferred_frame is not None and frame_num == preferred_frame:
                            score += max(20, int(len(best_sub) * 0.25))

                        candidates.append(
                            {
                                "protein": best_sub,
                                "length_aa": len(best_sub),
                                "frame": frame_num,
                                "strand": strand_label,
                                "start_nt": nt_start,
                                "end_nt": nt_end,
                                "has_start": has_start,
                                "has_stop": has_stop,
                                "score": score,
                            }
                        )
                    codon_cursor += seg_len + 1

        candidates.sort(key=lambda c: (c["score"], c["length_aa"]), reverse=True)

        warnings: list[str] = []
        if not candidates:
            # Ultimate fallback: frame +1 straight translation
            trim_len = (seq_len // 3) * 3
            fallback_prot = str(seq_obj[:trim_len].translate(table=genetic_code, to_stop=True)) if trim_len >= 3 else ""
            warnings.append("No extended open reading frame (>5 aa) was found; used direct frame +1 translation.")
            return ORFResult(
                protein_sequence=fallback_prot,
                frame=1,
                strand="+",
                start_nt=1,
                end_nt=len(fallback_prot) * 3,
                orf_length_nt=len(fallback_prot) * 3,
                coverage_pct=round((len(fallback_prot) * 3 / max(seq_len, 1)) * 100, 1),
                genetic_code=genetic_code,
                genetic_code_name=genetic_code_name,
                has_start_codon=fallback_prot.startswith("M"),
                has_stop_codon=False,
                warnings=warnings,
            )

        best = candidates[0]
        orf_nt = best["length_aa"] * 3
        coverage_pct = round((orf_nt / max(seq_len, 1)) * 100, 1)

        if seq_len >= 150 and coverage_pct < 35.0:
            warnings.append(
                f"Longest ORF covers only {coverage_pct}% of the input DNA ({orf_nt}/{seq_len} bp). "
                "Input may contain introns (genomic DNA), long UTRs, or represent a non-coding transcript."
            )
        if not best["has_start"]:
            warnings.append(
                "No canonical start codon (ATG/GTG/TTG) found at the start of the longest ORF; sequence may be a partial CDS fragment."
            )
        if best["strand"] == "-":
            warnings.append(f"Best open reading frame detected on the reverse-complement strand (frame {best['frame']}).")

        top_summary = [
            {
                "frame": c["frame"],
                "strand": c["strand"],
                "length_aa": c["length_aa"],
                "start_nt": c["start_nt"],
                "end_nt": c["end_nt"],
                "has_start": c["has_start"],
                "has_stop": c["has_stop"],
            }
            for c in candidates[:5]
        ]

        return ORFResult(
            protein_sequence=best["protein"],
            frame=best["frame"],
            strand=best["strand"],
            start_nt=best["start_nt"],
            end_nt=best["end_nt"],
            orf_length_nt=orf_nt,
            coverage_pct=coverage_pct,
            genetic_code=genetic_code,
            genetic_code_name=genetic_code_name,
            has_start_codon=best["has_start"],
            has_stop_codon=best["has_stop"],
            warnings=warnings,
            candidate_orfs=top_summary,
        )

    @staticmethod
    def analyze_dna(dna_seq: str) -> dict[str, Any]:
        seq = dna_seq.upper()
        length = len(seq)
        if length == 0:
            return {}

        counts = {base: seq.count(base) for base in ("A", "T", "G", "C", "N")}
        gc_count = counts["G"] + counts["C"]
        at_count = counts["A"] + counts["T"]
        gc_pct = round((gc_count / length) * 100, 2)
        at_pct = round((at_count / length) * 100, 2)

        # CpG observed / expected ratio
        cpg_obs = seq.count("CG")
        cpg_exp = (counts["C"] * counts["G"]) / length if length else 0
        cpg_oe = round(cpg_obs / cpg_exp, 2) if cpg_exp > 0 else 0.0

        # Common cloning restriction enzyme cut sites (1-based positions, dsDNA both strands for non-palindromes)
        restriction_sites = []
        for enzyme, motif in COMMON_RESTRICTION_ENZYMES.items():
            rc_motif = str(Seq(motif).reverse_complement())
            pos_set = {m.start() + 1 for m in re.finditer(f"(?={motif})", seq)}
            if rc_motif != motif:
                pos_set.update(m.start() + 1 for m in re.finditer(f"(?={rc_motif})", seq))
            positions = sorted(pos_set)
            if positions:
                restriction_sites.append(
                    {
                        "enzyme": enzyme,
                        "motif": motif,
                        "count": len(positions),
                        "positions": positions[:12],
                    }
                )
        restriction_sites.sort(key=lambda r: (-r["count"], r["enzyme"]))

        return {
            "length_bp": length,
            "gc_pct": gc_pct,
            "at_pct": at_pct,
            "base_counts": counts,
            "cpg_oe_ratio": cpg_oe,
            "restriction_sites": restriction_sites,
        }
