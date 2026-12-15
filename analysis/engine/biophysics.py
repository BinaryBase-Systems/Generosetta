import math
import re
from typing import Any

from Bio.Align import substitution_matrices
from Bio.SeqUtils.ProtParam import ProteinAnalysis

try:
    _BLOSUM62 = substitution_matrices.load("BLOSUM62")
except Exception:
    _BLOSUM62 = None


class BiophysicalEngine:
    """
    Deterministic, species-agnostic protein biophysics engine.
    Computes:
      - Residue substitution deltas (mass, charge at pH 7.4, Kyte-Doolittle hydropathy,
        side-chain volume, BLOSUM62, Grantham distance, structural motif disruption alerts)
      - Full protein physicochemical profiling via Biopython ProteinAnalysis
      - 3D structural burial & local pLDDT confidence from PDB coordinates
    """

    # Keys: IUPAC Single-Letter Codes
    # mass: free amino acid mass (Da), charge: net charge at pH 7.4,
    # hydropathy: Kyte-Doolittle, volume: Zamyatnin residue volume (A^3),
    # polarity: Grantham polarity, composition: Grantham side-chain atomic composition
    AMINO_ACIDS: dict[str, dict[str, Any]] = {
        "A": {"name": "Alanine", "mass": 89.1, "charge": 0.0, "hydropathy": 1.8, "volume": 88.6, "polarity": 8.1, "comp": 0.00, "gvol": 31},
        "R": {"name": "Arginine", "mass": 174.2, "charge": 1.0, "hydropathy": -4.5, "volume": 173.4, "polarity": 10.5, "comp": 0.65, "gvol": 124},
        "N": {"name": "Asparagine", "mass": 132.1, "charge": 0.0, "hydropathy": -3.5, "volume": 114.1, "polarity": 11.6, "comp": 1.33, "gvol": 56},
        "D": {"name": "Aspartic Acid", "mass": 133.1, "charge": -1.0, "hydropathy": -3.5, "volume": 111.1, "polarity": 13.0, "comp": 1.38, "gvol": 54},
        "C": {"name": "Cysteine", "mass": 121.2, "charge": 0.0, "hydropathy": 2.5, "volume": 108.5, "polarity": 5.5, "comp": 2.75, "gvol": 55},
        "E": {"name": "Glutamic Acid", "mass": 147.1, "charge": -1.0, "hydropathy": -3.5, "volume": 138.4, "polarity": 12.3, "comp": 0.92, "gvol": 83},
        "Q": {"name": "Glutamine", "mass": 146.2, "charge": 0.0, "hydropathy": -3.5, "volume": 143.8, "polarity": 10.5, "comp": 0.89, "gvol": 85},
        "G": {"name": "Glycine", "mass": 75.1, "charge": 0.0, "hydropathy": -0.4, "volume": 60.1, "polarity": 9.0, "comp": 0.74, "gvol": 3},
        "H": {"name": "Histidine", "mass": 155.2, "charge": 0.1, "hydropathy": -3.2, "volume": 153.2, "polarity": 10.4, "comp": 0.58, "gvol": 96},
        "I": {"name": "Isoleucine", "mass": 131.2, "charge": 0.0, "hydropathy": 4.5, "volume": 166.7, "polarity": 5.2, "comp": 0.00, "gvol": 111},
        "L": {"name": "Leucine", "mass": 131.2, "charge": 0.0, "hydropathy": 3.8, "volume": 166.7, "polarity": 4.9, "comp": 0.00, "gvol": 111},
        "K": {"name": "Lysine", "mass": 146.2, "charge": 1.0, "hydropathy": -3.9, "volume": 168.6, "polarity": 11.3, "comp": 0.33, "gvol": 119},
        "M": {"name": "Methionine", "mass": 149.2, "charge": 0.0, "hydropathy": 1.9, "volume": 162.9, "polarity": 5.7, "comp": 0.00, "gvol": 105},
        "F": {"name": "Phenylalanine", "mass": 165.2, "charge": 0.0, "hydropathy": 2.8, "volume": 189.9, "polarity": 5.2, "comp": 0.00, "gvol": 132},
        "P": {"name": "Proline", "mass": 115.1, "charge": 0.0, "hydropathy": -1.6, "volume": 112.7, "polarity": 8.0, "comp": 0.39, "gvol": 32.5},
        "S": {"name": "Serine", "mass": 105.1, "charge": 0.0, "hydropathy": -0.8, "volume": 89.0, "polarity": 9.2, "comp": 1.42, "gvol": 32},
        "T": {"name": "Threonine", "mass": 119.1, "charge": 0.0, "hydropathy": -0.7, "volume": 116.1, "polarity": 8.6, "comp": 0.71, "gvol": 61},
        "W": {"name": "Tryptophan", "mass": 204.2, "charge": 0.0, "hydropathy": -0.9, "volume": 227.8, "polarity": 5.4, "comp": 0.13, "gvol": 170},
        "Y": {"name": "Tyrosine", "mass": 181.2, "charge": 0.0, "hydropathy": -1.3, "volume": 193.6, "polarity": 6.2, "comp": 0.20, "gvol": 136},
        "V": {"name": "Valine", "mass": 117.2, "charge": 0.0, "hydropathy": 4.2, "volume": 140.0, "polarity": 5.9, "comp": 0.00, "gvol": 84},
    }

    AROMATIC = {"F", "W", "Y"}

    @staticmethod
    def _grantham_distance(old_aa: dict[str, Any], new_aa: dict[str, Any]) -> tuple[int, str]:
        # Classic Grantham (1974) formula: D = 50.723 * sqrt(1.833*(c1-c2)^2 + 0.1018*(p1-p2)^2 + 0.000399*(v1-v2)^2)
        dc = old_aa["comp"] - new_aa["comp"]
        dp = old_aa["polarity"] - new_aa["polarity"]
        dv = old_aa["gvol"] - new_aa["gvol"]
        dist = round(50.723 * math.sqrt(1.833 * dc * dc + 0.1018 * dp * dp + 0.000399 * dv * dv))
        if dist <= 50:
            tier = "Conservative"
        elif dist <= 100:
            tier = "Moderately Conservative"
        elif dist <= 150:
            tier = "Moderately Radical"
        else:
            tier = "Radical"
        return dist, tier

    @staticmethod
    def calculate_deltas(old_residue_char: str | None, new_residue_char: str | None, position: int | None = None) -> dict[str, Any] | None:
        if not old_residue_char or not new_residue_char:
            return None

        old_c = old_residue_char.upper()
        new_c = new_residue_char.upper()

        # Handle nonsense / stop-gain mutation explicitly
        if new_c == "*" and old_c in BiophysicalEngine.AMINO_ACIDS:
            old_aa = BiophysicalEngine.AMINO_ACIDS[old_c]
            return {
                "position": position,
                "old_aa": old_c,
                "new_aa": "*",
                "old_aa_name": old_aa["name"],
                "new_aa_name": "Stop Codon (Truncation)",
                "mass_delta": None,
                "charge_delta": None,
                "hydropathy_delta": None,
                "volume_delta": None,
                "blosum62": -4,
                "grantham_distance": None,
                "grantham_tier": "Truncating (Nonsense)",
                "is_truncating": True,
                "alerts": [
                    "Premature termination codon (nonsense) truncates the downstream polypeptide and may trigger nonsense-mediated mRNA decay (NMD)."
                ],
            }

        old_aa = BiophysicalEngine.AMINO_ACIDS.get(old_c)
        new_aa = BiophysicalEngine.AMINO_ACIDS.get(new_c)
        if not old_aa or not new_aa:
            return None

        mass_delta = round(new_aa["mass"] - old_aa["mass"], 2)
        charge_delta = round(new_aa["charge"] - old_aa["charge"], 2)
        hydro_delta = round(new_aa["hydropathy"] - old_aa["hydropathy"], 2)
        volume_delta = round(new_aa["volume"] - old_aa["volume"], 1)
        grantham_dist, grantham_tier = BiophysicalEngine._grantham_distance(old_aa, new_aa)

        blosum = None
        if _BLOSUM62 is not None and old_c in _BLOSUM62.alphabet and new_c in _BLOSUM62.alphabet:
            blosum = int(_BLOSUM62[old_c, new_c])

        alerts: list[str] = []
        if new_c == "P" and old_c != "P":
            alerts.append("Proline introduction introduces a rigid cyclic backbone kink that frequently breaks α-helices and β-sheets.")
        elif old_c == "P" and new_c != "P":
            alerts.append("Loss of Proline removes a structural turn constraint and increases local backbone flexibility.")

        if old_c == "G" and new_c != "G":
            alerts.append("Replacing Glycine adds a side chain where tight backbone torsion angles or steric clearance are often required.")
        elif new_c == "G" and old_c != "G":
            alerts.append("Introducing Glycine increases conformational entropy and may destabilize ordered secondary structure.")

        if old_c == "C" and new_c != "C":
            alerts.append("Loss of Cysteine can break a stabilizing disulfide bridge or metal-coordination site.")
        elif new_c == "C" and old_c != "C":
            alerts.append("Gain of an unpaired Cysteine can form aberrant intermolecular disulfide cross-links.")

        if abs(charge_delta) >= 1.0:
            alerts.append(f"Electrostatic shift ({charge_delta:+.1f} at pH 7.4) can disrupt salt bridges, DNA/ligand binding, or surface electrostatics.")
        if abs(hydro_delta) >= 3.0:
            alerts.append(f"Large hydropathy shift ({hydro_delta:+.1f} Kyte-Doolittle) can destabilize hydrophobic core packing or promote aggregation.")
        if (old_c in BiophysicalEngine.AROMATIC) != (new_c in BiophysicalEngine.AROMATIC):
            alerts.append("Alters aromatic π-stacking / hydrophobic ring packing.")

        return {
            "position": position,
            "old_aa": old_c,
            "new_aa": new_c,
            "old_aa_name": old_aa["name"],
            "new_aa_name": new_aa["name"],
            "mass_delta": mass_delta,
            "charge_delta": charge_delta,
            "hydropathy_delta": hydro_delta,
            "volume_delta": volume_delta,
            "blosum62": blosum,
            "grantham_distance": grantham_dist,
            "grantham_tier": grantham_tier,
            "alerts": alerts,
        }

    @staticmethod
    def analyze_protein_profile(protein_sequence: str | None) -> dict[str, Any]:
        """Whole-protein physicochemical profiling via Biopython ProteinAnalysis."""
        if not protein_sequence:
            return {}

        # ProteinAnalysis requires strictly the 20 standard amino acids
        clean = re.sub(r"[^ACDEFGHIKLMNPQRSTVWY]", "", protein_sequence.upper())
        if len(clean) < 5:
            return {}

        pa = ProteinAnalysis(clean)
        helix, turn, sheet = pa.secondary_structure_fraction()
        ext_reduced, ext_oxidized = pa.molar_extinction_coefficient()
        instability = round(pa.instability_index(), 2)
        aa_percent = pa.amino_acids_percent

        charged_pos = round((aa_percent.get("K", 0) + aa_percent.get("R", 0)) * 100, 1)
        charged_neg = round((aa_percent.get("D", 0) + aa_percent.get("E", 0)) * 100, 1)
        hydrophobic_pct = round(
            sum(aa_percent.get(a, 0) for a in ("A", "V", "I", "L", "M", "F", "W")) * 100, 1
        )

        return {
            "length_aa": len(clean),
            "molecular_weight_da": round(pa.molecular_weight(), 1),
            "molecular_weight_kda": round(pa.molecular_weight() / 1000.0, 2),
            "isoelectric_point": round(pa.isoelectric_point(), 2),
            "net_charge_ph74": round(pa.charge_at_pH(7.4), 2),
            "gravy": round(pa.gravy(), 3),
            "aromaticity": round(pa.aromaticity(), 3),
            "instability_index": instability,
            "stability_verdict": "Stable" if instability < 40.0 else "Predicted Unstable",
            "extinction_coeff_reduced": int(ext_reduced),
            "extinction_coeff_oxidized": int(ext_oxidized),
            "secondary_structure_pct": {
                "helix": round(helix * 100, 1),
                "turn": round(turn * 100, 1),
                "sheet": round(sheet * 100, 1),
            },
            "composition_summary_pct": {
                "positively_charged": charged_pos,
                "negatively_charged": charged_neg,
                "hydrophobic": hydrophobic_pct,
            },
        }

    @staticmethod
    def analyze_3d_residue_context(
        pdb_text: str | None,
        residue_pos: int | None,
        plddt_scale: float = 100.0,
        is_predicted: bool = True,
    ) -> dict[str, Any] | None:
        """
        Inspects PDB C-alpha coordinates around a residue position to estimate
        structural burial (core vs surface), local pLDDT confidence (for predicted
        models) or crystallographic B-factor (for experimental RCSB PDB), and
        spatial neighbors within 6 A.
        """
        if not pdb_text or not residue_pos:
            return None

        ca_atoms: dict[int, tuple[float, float, float, float, str]] = {}
        first_chain: str | None = None

        for line in pdb_text.splitlines():
            if line.startswith("ENDMDL"):
                break
            if not line.startswith("ATOM  "):
                continue
            atom_name = line[12:16].strip()
            if atom_name != "CA":
                continue
            alt_loc = line[16] if len(line) > 16 else " "
            if alt_loc not in (" ", "A"):
                continue
            chain = line[21].strip() or "A"
            if first_chain is None:
                first_chain = chain
            if chain != first_chain:
                continue
            try:
                res_seq = int(line[22:26].strip())
                if res_seq in ca_atoms:
                    continue
                x = float(line[30:38].strip())
                y = float(line[38:46].strip())
                z = float(line[46:54].strip())
                bfactor = float(line[60:66].strip())
                res_name = line[17:20].strip()
                ca_atoms[res_seq] = (x, y, z, bfactor, res_name)
            except (ValueError, IndexError):
                continue

        target = ca_atoms.get(int(residue_pos))
        if not target:
            return None

        tx, ty, tz, tb, tres = target
        neighbors_10a = 0
        close_neighbors: list[dict[str, Any]] = []

        for rseq, (x, y, z, _b, rname) in ca_atoms.items():
            if rseq == int(residue_pos):
                continue
            dist = math.sqrt((x - tx) ** 2 + (y - ty) ** 2 + (z - tz) ** 2)
            if dist <= 10.0:
                neighbors_10a += 1
            if dist <= 6.0 and abs(rseq - int(residue_pos)) > 1:
                close_neighbors.append({"position": rseq, "residue": rname, "distance_a": round(dist, 2)})

        close_neighbors.sort(key=lambda item: item["distance_a"])

        if neighbors_10a >= 18:
            burial = "Deeply Buried Core"
        elif neighbors_10a >= 12:
            burial = "Partially Buried"
        else:
            burial = "Solvent-Exposed Surface"

        if is_predicted:
            plddt_val: float | None = round(tb * 100.0, 1) if plddt_scale == 1.0 and tb <= 1.0 else round(tb, 1)
            bfactor_val: float | None = None
            if plddt_val >= 90:
                conf_band = "Very High (pLDDT ≥ 90)"
            elif plddt_val >= 70:
                conf_band = "Confident (70–90)"
            elif plddt_val >= 50:
                conf_band = "Low (50–70)"
            else:
                conf_band = "Very Low / Disordered (< 50)"
        else:
            plddt_val = None
            bfactor_val = round(tb, 1)
            conf_band = "Experimental PDB"

        return {
            "position": int(residue_pos),
            "chain": first_chain,
            "pdb_residue": tres,
            "ca_neighbors_10a": neighbors_10a,
            "burial_class": burial,
            "is_predicted": is_predicted,
            "local_plddt": plddt_val,
            "local_bfactor": bfactor_val,
            "confidence_band": conf_band,
            "spatial_contacts_6a": close_neighbors[:8],
        }
