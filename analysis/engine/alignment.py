import logging
from typing import Any

from Bio.Align import PairwiseAligner, substitution_matrices

logger = logging.getLogger(__name__)

AA1_TO_AA3 = {
    "A": "Ala", "R": "Arg", "N": "Asn", "D": "Asp", "C": "Cys",
    "Q": "Gln", "E": "Glu", "G": "Gly", "H": "His", "I": "Ile",
    "L": "Leu", "K": "Lys", "M": "Met", "F": "Phe", "P": "Pro",
    "S": "Ser", "T": "Thr", "W": "Trp", "Y": "Tyr", "V": "Val",
    "*": "Ter",
}


class VariantAlignmentCaller:
    """
    Aligns a user's translated or direct protein sequence against the canonical
    reference protein (e.g. UniProt Swiss-Prot) to automatically detect missense,
    nonsense, and in-frame indel variants.
    """

    @staticmethod
    def _clean_aa(seq: str) -> str:
        valid = set("ACDEFGHIKLMNPQRSTVWYBXZ*")
        return "".join(c if c in valid else "X" for c in seq.upper())

    @staticmethod
    def align_and_call(
        query_protein: str,
        ref_protein: str,
        gene_symbol: str = "",
        has_stop_codon: bool = False,
    ) -> dict[str, Any]:
        if not query_protein or not ref_protein:
            return {"status": "skipped", "mutations": [], "blocks": []}

        q_clean = VariantAlignmentCaller._clean_aa(query_protein).replace("*", "")
        r_clean = VariantAlignmentCaller._clean_aa(ref_protein).replace("*", "")
        if len(q_clean) < 8 or len(r_clean) < 8:
            return {"status": "too_short", "mutations": [], "blocks": []}

        # Avoid slow O(N*M) DP on huge proteins (>2500 aa)
        if len(q_clean) > 2500 or len(r_clean) > 2500:
            return {
                "status": "skipped_length",
                "note": "Sequence exceeds 2,500 aa interactive alignment threshold.",
                "mutations": [],
                "blocks": [],
            }

        try:
            aligner = PairwiseAligner()
            aligner.mode = "local"
            aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
            aligner.open_gap_score = -10.0
            aligner.extend_gap_score = -0.5

            alignment = aligner.align(r_clean, q_clean)[0]
        except Exception as exc:
            logger.warning("Pairwise alignment failed: %s", exc)
            return {"status": "error", "mutations": [], "blocks": []}

        # Reconstruct gapped aligned strings from coordinates
        ref_blocks, qry_blocks = alignment.aligned
        if len(ref_blocks) == 0:
            return {"status": "no_alignment", "mutations": [], "blocks": []}

        aligned_ref: list[str] = []
        aligned_qry: list[str] = []
        ref_positions: list[int | None] = []
        qry_positions: list[int | None] = []

        prev_r_end = ref_blocks[0][0]
        prev_q_end = qry_blocks[0][0]

        for (r_start, r_end), (q_start, q_end) in zip(ref_blocks, qry_blocks):
            # Gap in query (deletion relative to reference)
            if r_start > prev_r_end:
                for pos in range(prev_r_end, r_start):
                    aligned_ref.append(r_clean[pos])
                    aligned_qry.append("-")
                    ref_positions.append(pos + 1)
                    qry_positions.append(None)
            # Gap in reference (insertion relative to reference)
            if q_start > prev_q_end:
                for pos in range(prev_q_end, q_start):
                    aligned_ref.append("-")
                    aligned_qry.append(q_clean[pos])
                    ref_positions.append(None)
                    qry_positions.append(pos + 1)
            # Aligned match/mismatch block
            for r_i, q_i in zip(range(r_start, r_end), range(q_start, q_end)):
                aligned_ref.append(r_clean[r_i])
                aligned_qry.append(q_clean[q_i])
                ref_positions.append(r_i + 1)
                qry_positions.append(q_i + 1)

            prev_r_end = r_end
            prev_q_end = q_end

        aligned_len = len(aligned_ref)
        identities = sum(1 for r, q in zip(aligned_ref, aligned_qry) if r == q and r != "-")
        identity_pct = round(float(identities / max(aligned_len, 1)) * 100, 2)
        query_coverage_pct = round(
            float((qry_blocks[-1][1] - qry_blocks[0][0]) / max(len(q_clean), 1)) * 100, 2
        )
        ref_coverage_pct = round(
            float((ref_blocks[-1][1] - ref_blocks[0][0]) / max(len(r_clean), 1)) * 100, 2
        )

        # Call mutations only if alignment shows genuine homology (>=60% identity)
        mutations: list[dict[str, Any]] = []
        if identity_pct >= 60.0:
            last_r_pos: int | None = None
            for r_ch, q_ch, r_pos, q_pos in zip(
                aligned_ref, aligned_qry, ref_positions, qry_positions
            ):
                if r_pos is not None:
                    last_r_pos = r_pos
                if r_ch == q_ch or r_ch == "X" or q_ch == "X":
                    continue
                if r_ch != "-" and q_ch != "-":
                    hgvs_p = f"p.{AA1_TO_AA3.get(r_ch, r_ch)}{r_pos}{AA1_TO_AA3.get(q_ch, q_ch)}"
                    short_p = f"p.{r_ch}{r_pos}{q_ch}"
                    mutations.append(
                        {
                            "type": "missense",
                            "position": r_pos,
                            "query_position": q_pos,
                            "old_aa": r_ch,
                            "new_aa": q_ch,
                            "hgvs_p": hgvs_p,
                            "short_p": short_p,
                            "gene": gene_symbol,
                        }
                    )
                elif q_ch == "-" and r_pos is not None:
                    mutations.append(
                        {
                            "type": "deletion",
                            "position": r_pos,
                            "query_position": q_pos,
                            "old_aa": r_ch,
                            "new_aa": "-",
                            "hgvs_p": f"p.{AA1_TO_AA3.get(r_ch, r_ch)}{r_pos}del",
                            "short_p": f"p.{r_ch}{r_pos}del",
                            "gene": gene_symbol,
                        }
                    )
                elif r_ch == "-" and q_pos is not None:
                    anchor_pos = last_r_pos or int(ref_blocks[0][0]) + 1
                    mutations.append(
                        {
                            "type": "insertion",
                            "position": anchor_pos,
                            "query_position": q_pos,
                            "old_aa": "-",
                            "new_aa": q_ch,
                            "hgvs_p": f"p.{anchor_pos}_{anchor_pos + 1}ins{AA1_TO_AA3.get(q_ch, q_ch)}",
                            "short_p": f"ins{q_ch}",
                            "gene": gene_symbol,
                        }
                    )

            # Check for premature truncation (query ended early with stop codon)
            if (has_stop_codon or "*" in query_protein) and ref_blocks[-1][1] < len(r_clean) - 2 and query_coverage_pct >= 90:
                trunc_pos = int(ref_blocks[-1][1]) + 1
                ref_aa_at_trunc = r_clean[trunc_pos - 1]
                mutations.append(
                    {
                        "type": "nonsense",
                        "position": trunc_pos,
                        "query_position": len(q_clean) + 1,
                        "old_aa": ref_aa_at_trunc,
                        "new_aa": "*",
                        "hgvs_p": f"p.{AA1_TO_AA3.get(ref_aa_at_trunc, ref_aa_at_trunc)}{trunc_pos}Ter",
                        "short_p": f"p.{ref_aa_at_trunc}{trunc_pos}*",
                        "gene": gene_symbol,
                    }
                )

        # Build 60-char alignment diff blocks (up to 10 blocks / 600 cols) for clean UI rendering
        blocks: list[dict[str, Any]] = []
        chunk = 60
        max_cols = min(aligned_len, 600)
        for i in range(0, max_cols, chunk):
            r_seg = "".join(aligned_ref[i : i + chunk])
            q_seg = "".join(aligned_qry[i : i + chunk])
            m_seg = "".join(
                "|" if (r == q and r != "-") else (" " if (r == "-" or q == "-") else "×")
                for r, q in zip(r_seg, q_seg)
            )
            r_nums = [p for p in ref_positions[i : i + chunk] if p is not None]
            q_nums = [p for p in qry_positions[i : i + chunk] if p is not None]
            blocks.append(
                {
                    "ref_start": r_nums[0] if r_nums else None,
                    "ref_end": r_nums[-1] if r_nums else None,
                    "qry_start": q_nums[0] if q_nums else None,
                    "qry_end": q_nums[-1] if q_nums else None,
                    "ref": r_seg,
                    "match": m_seg,
                    "query": q_seg,
                }
            )

        return {
            "status": "aligned",
            "score": round(float(alignment.score), 1),
            "aligned_length": aligned_len,
            "identities": identities,
            "identity_pct": identity_pct,
            "query_coverage_pct": query_coverage_pct,
            "ref_coverage_pct": ref_coverage_pct,
            "ref_length": len(r_clean),
            "query_length": len(q_clean),
            "mutation_count": len(mutations),
            "mutations": mutations[:25],
            "blocks": blocks,
        }
