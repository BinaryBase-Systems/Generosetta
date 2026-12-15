import re
from typing import Any


class NarrativeComposer:
    """
    Deterministic Natural Language Generation engine producing both:
      1. Plain-English Biological Story (accessible to students, clinicians, wet-lab teams)
      2. Technical Bioinformatician Brief (quantitative metrics, IDs, and molecular details)
    """

    @staticmethod
    def _strip_pubmed_inline(text: str) -> str:
        """Removes repetitive inline UniProt (PubMed:12345, PubMed:67890) parenthetical blocks."""
        if not text:
            return ""
        cleaned = re.sub(
            r"\s*\((?:(?:PubMed:\d+|By similarity|Probable|Potential)(?:,\s*|;\s*)?)+\)",
            lambda m: "" if "PubMed:" in m.group(0) else m.group(0),
            text,
        )
        cleaned = re.sub(r"\s+([.,;:])", r"\1", cleaned)
        return " ".join(cleaned.split()).strip()

    @staticmethod
    def _first_sentences(text: str, count: int = 2) -> str:
        """Splits sentences safely without breaking on e.g., i.e., EC 2.7.11.1, or p.Arg248Gln."""
        cleaned = NarrativeComposer._strip_pubmed_inline(text or "")
        if not cleaned:
            return ""
        # Split on sentence-ending punctuation followed by whitespace and an uppercase letter,
        # avoiding common abbreviations (e.g., i.e., Fig., vs., Dr.)
        sentences = re.split(
            r"(?<!\be\.g\.)(?<!\bi\.e\.)(?<!\bFig\.)(?<!\bvs\.)(?<!\bDr\.)(?<=[.!?])\s+(?=[A-Z])",
            cleaned,
        )
        selected = " ".join(sentences[:count]).strip()
        if selected and not selected.endswith((".", "!", "?")):
            selected += "."
        return selected

    @staticmethod
    def generate_reports(dossier: dict[str, Any]) -> dict[str, str]:
        plain = NarrativeComposer._build_plain_story(dossier)
        technical = NarrativeComposer._build_technical_brief(dossier)
        return {"plain": plain, "technical": technical}

    @staticmethod
    def generate_report(context: dict[str, Any]) -> str:
        """Backward-compatible entry point returning the plain-English Markdown story."""
        return NarrativeComposer._build_plain_story(context)

    @staticmethod
    def _build_plain_story(dossier: dict[str, Any]) -> str:
        sections: list[str] = []

        organism = dossier.get("organism") or "Unidentified organism"
        gene = dossier.get("gene_symbol") or ""
        func = dossier.get("functional") or {}
        clin = dossier.get("clinical") or {}
        vep = dossier.get("vep") or {}
        bio = dossier.get("biophysics") or {}
        hpa = dossier.get("hpa") or {}
        quickgo = dossier.get("quickgo") or {}
        gnomad = dossier.get("gnomad") or {}
        alphagenome = dossier.get("alphagenome") or {}
        structure = dossier.get("structure") or {}
        protein_profile = dossier.get("protein_profile") or {}
        mutations = dossier.get("mutations") or []

        # 1. Identity & Biological Role
        prot_name = func.get("protein_name") or gene or "Target sequence"
        if gene and not gene.lower().startswith("unknown"):
            sections.append(
                f"### Biological Identity\n"
                f"This submission maps to **{prot_name}** (`{gene}`) in ***{organism}***."
            )
        else:
            sections.append(
                f"### Biological Identity\n"
                f"Sequence analysis was performed for ***{organism}***."
            )

        if func.get("function"):
            summary = NarrativeComposer._first_sentences(func["function"], count=2)
            sections.append(f"**What It Does:** {summary}")

        # 2. Where It Lives (Human Protein Atlas / UniProt)
        loc_bits: list[str] = []
        if hpa.get("status") == "ok":
            main_locs = hpa.get("subcellular_main") or []
            if main_locs:
                loc_bits.append(f"inside the **{', '.join(main_locs)}**")
            high_tissues = [t["tissue"] for t in (hpa.get("ihc_tissues") or []) if t.get("level") == "High"][:5]
            if high_tissues:
                loc_bits.append(f"with high protein levels detected in **{', '.join(high_tissues)}**")
            elif hpa.get("rna_tissue_specificity"):
                loc_bits.append(f"({hpa['rna_tissue_specificity']})")
        elif func.get("subcellular_locations"):
            loc_bits.append(f"localized to **{', '.join(func['subcellular_locations'][:3])}**")

        if loc_bits:
            sections.append(f"**Where It Lives:** This protein is found {' '.join(loc_bits)}.")

        # 3. Clinical & Functional Impact (Mutations / VEP / ClinVar)
        impact_lines: list[str] = []
        if clin.get("status") == "ok" and clin.get("significance"):
            stars = "★" * int(clin.get("stars") or 0) + "☆" * (4 - int(clin.get("stars") or 0))
            line = f"**ClinVar Classification:** **{clin['significance']}** ({stars})"
            if clin.get("disease") and "unspecified" not in clin["disease"].lower():
                line += f", associated with *{clin['disease']}*"
            impact_lines.append(line + ".")

        if vep.get("status") == "ok":
            conseq = (vep.get("most_severe_consequence") or "").replace("_", " ")
            am_cls = vep.get("alphamissense_class")
            am_score = vep.get("alphamissense_score")
            vep_line = f"**Predicted Consequence:** `{conseq}`"
            if am_cls and am_score is not None:
                vep_line += f"; **AlphaMissense** scores this variant at **{am_score}** (*{am_cls.replace('_', ' ')}*)"
            impact_lines.append(vep_line + ".")

        g_var = (gnomad.get("variant") or {}) if isinstance(gnomad, dict) else {}
        if g_var.get("rarity"):
            af_note = f" (AF = `{g_var['global_af_display']}`)" if g_var.get("global_af_display") else ""
            impact_lines.append(f"**Population Rarity (gnomAD):** {g_var['rarity']}{af_note}.")

        if impact_lines:
            sections.append("### Variant & Clinical Impact\n" + "\n".join(f"- {ln}" for ln in impact_lines))

        # 4. Molecular Mechanism (Biophysics + 3D Burial + Domain Overlap)
        if bio and bio.get("old_aa_name"):
            pos_txt = f" at residue **{bio['position']}**" if bio.get("position") else ""
            is_truncating = bio.get("new_aa") == "*" or bool(bio.get("is_truncating"))

            if is_truncating:
                mech: list[str] = [
                    f"At this site{pos_txt}, **{bio['old_aa_name']}** (`{bio.get('old_aa', '')}`) "
                    f"is converted into a **premature stop codon** (`*`), "
                    f"a **{bio.get('grantham_tier', 'Truncating (Nonsense)')}** change "
                    f"(Grantham distance **N/A (Truncating)**, BLOSUM62 **{bio.get('blosum62', 'N/A')}**)."
                ]
            else:
                grantham_str = (
                    str(bio["grantham_distance"])
                    if bio.get("grantham_distance") is not None
                    else "N/A"
                )
                mech = [
                    f"At this site{pos_txt}, **{bio['old_aa_name']}** (`{bio.get('old_aa', '')}`) "
                    f"is replaced by **{bio['new_aa_name']}** (`{bio.get('new_aa', '')}`), "
                    f"a **{bio.get('grantham_tier', 'physicochemical')}** substitution "
                    f"(Grantham distance **{grantham_str}**, BLOSUM62 **{bio.get('blosum62', 'N/A')}**)."
                ]

                mass_delta = bio.get("mass_delta")
                if mass_delta is not None:
                    if mass_delta > 30:
                        mech.append("The incoming side chain is substantially bulkier, risking **steric clashes** inside tight structural pockets.")
                    elif mass_delta < -30:
                        mech.append("The substitution swaps in a much smaller residue, potentially creating an internal **destabilizing cavity**.")

                charge_delta = bio.get("charge_delta")
                has_charge_sentence = False
                if charge_delta is not None and abs(charge_delta) >= 0.9:
                    mech.append(f"It alters local electrostatic charge by **{charge_delta:+.1f}**, which can break salt bridges or disrupt ligand/DNA binding.")
                    has_charge_sentence = True

                hydro_delta = bio.get("hydropathy_delta")
                has_hydro_sentence = False
                if hydro_delta is not None:
                    if hydro_delta > 2.0:
                        mech.append("Replacing a water-loving residue with a hydrophobic one can promote misfolding or surface aggregation.")
                        has_hydro_sentence = True
                    elif hydro_delta < -2.0:
                        mech.append("Introducing a polar/hydrophilic residue into a hydrophobic environment is a classic driver of protein destabilization.")
                        has_hydro_sentence = True

                for alert in (bio.get("alerts") or [])[:2]:
                    al_low = alert.lower()
                    if has_charge_sentence and "electrostatic" in al_low:
                        continue
                    if has_hydro_sentence and "hydropathy" in al_low:
                        continue
                    if alert not in " ".join(mech):
                        mech.append(alert)

            if is_truncating:
                for alert in (bio.get("alerts") or [])[:2]:
                    if alert not in " ".join(mech):
                        mech.append(alert)

            # Structural 3D burial & domain context from primary enriched mutation
            if mutations:
                m0 = mutations[0]
                ctx3d = m0.get("structure_context") or {}
                if ctx3d.get("burial_class"):
                    if ctx3d.get("local_plddt") is not None:
                        conf_txt = f"local pLDDT **{ctx3d['local_plddt']}**"
                    elif ctx3d.get("local_bfactor") is not None:
                        conf_txt = f"experimental B-factor **{ctx3d['local_bfactor']} Å²**"
                    else:
                        conf_txt = f"confidence **{ctx3d.get('confidence_band', 'N/A')}**"
                    mech.append(
                        f"**3D Context:** Residue {ctx3d['position']} sits in a **{ctx3d['burial_class']}** "
                        f"environment ({ctx3d['ca_neighbors_10a']} Cα neighbors within 10 Å; {conf_txt})."
                    )
                ov_doms = m0.get("overlapping_domains") or []
                if ov_doms:
                    dom_names = ", ".join(f"*{d['name']}* (`{d['accession']}`)" for d in ov_doms[:2])
                    mech.append(f"**Domain Impact:** Falls directly inside {dom_names}.")

            sections.append("### Molecular Mechanism\n" + " ".join(mech))

        # 5. AlphaGenome Regulatory Context (strictly molecular, Research Use Only)
        if alphagenome.get("status") in {"ok", "atlas_links_ready"}:
            avi = alphagenome.get("avi_scores") or {}
            if avi.get("phred_score") is not None:
                tp = avi.get("top_percentile")
                if tp is not None:
                    pct_fmt = "<0.01%" if tp < 0.01 else f"{tp:.2f}%"
                    pct_txt = f" (Top **{pct_fmt}** genome-wide)"
                else:
                    pct_txt = ""
                dom_txt = (
                    f" Dominant predicted molecular signal: **{avi['top_modality']}** "
                    f"({avi.get('top_modality_category', 'Molecular')}, weight `{avi['top_modality_score']:+.4f}`)."
                    if avi.get("top_modality") and avi.get("top_modality_score") is not None
                    else ""
                )
                ag_note = (
                    "### Regulatory & Molecular Impact (AlphaGenome AVI, Research Use Only)\n"
                    f"Live AlphaGenome Variant Impact scoring returned **AVI Phred {avi['phred_score']}**{pct_txt} "
                    f"(*{avi.get('impact_tier', 'Scored')}*).{dom_txt} "
                    "Inspect the full 18-modality breakdown and Ref vs. Alt Atlas tracks in the **Variants & AlphaGenome** tab."
                )
            else:
                ag_note = (
                    "### Regulatory & Splicing Analysis (AlphaGenome, Research Use Only)\n"
                    "Explore predicted variant effects across RNA-seq expression, chromatin accessibility (DNase), "
                    "transcription factor ChIP-seq, and splice junctions directly in the **Variants & AlphaGenome** tab "
                    "and via the interactive AlphaGenome Atlas deep-links."
                )
            sections.append(ag_note)

        # 6. Protein Biophysics & 3D Structure Summary
        tail_bits: list[str] = []
        if protein_profile.get("molecular_weight_kda"):
            tail_bits.append(
                f"**{protein_profile['length_aa']} aa**, **{protein_profile['molecular_weight_kda']} kDa**, "
                f"pI **{protein_profile['isoelectric_point']}**, net charge **{protein_profile['net_charge_ph74']:+.1f}** at pH 7.4 "
                f"(*{protein_profile['stability_verdict']}*)"
            )
        if structure.get("source") and structure.get("has_structure"):
            plddt_str = f" (mean pLDDT **{structure['mean_plddt']}**)" if structure.get("mean_plddt") else ""
            tail_bits.append(f"3D structure resolved via **{structure['source']}**{plddt_str}")
        if quickgo.get("status") == "ok" and quickgo.get("biological_process"):
            top_bp = ", ".join(t["name"] for t in quickgo["biological_process"][:3])
            tail_bits.append(f"key GO processes: *{top_bp}*")

        if tail_bits:
            sections.append("### Structural & Physicochemical Snapshot\n" + " · ".join(tail_bits) + ".")

        return "\n\n".join(sections)

    @staticmethod
    def _build_technical_brief(dossier: dict[str, Any]) -> str:
        lines: list[str] = ["### Technical Bioinformatician Brief"]

        organism = dossier.get("organism") or "Unknown"
        taxon_id = dossier.get("taxon_id")
        gene = dossier.get("gene_symbol") or "Unknown"
        uniprot_id = dossier.get("uniprot_id") or "N/A"
        ensembl_id = dossier.get("ensembl_id") or "N/A"
        scan = dossier.get("scan") or {}
        orf = dossier.get("orf") or {}
        dna_stats = dossier.get("dna_stats") or {}
        alignment = dossier.get("alignment") or {}
        gnomad = dossier.get("gnomad") or {}
        vep = dossier.get("vep") or {}
        clin = dossier.get("clinical") or {}
        hpa = dossier.get("hpa") or {}
        quickgo = dossier.get("quickgo") or {}
        interpro = dossier.get("interpro") or {}
        string_ppi = dossier.get("string_ppi") or {}
        structure = dossier.get("structure") or {}
        protein_profile = dossier.get("protein_profile") or {}

        tax_txt = f" (TaxID: `{taxon_id}`)" if taxon_id else ""
        lines.append(
            f"- **Taxonomy & Identifiers:** *{organism}*{tax_txt} | Gene: `{gene}` | "
            f"UniProt: `{uniprot_id}` | Ensembl: `{ensembl_id}`"
        )

        if scan.get("accession"):
            e_str = f"{scan['e_value']:.2e}" if scan.get("e_value") is not None else "N/A"
            lines.append(
                f"- **BLAST ({scan.get('blast_program', 'blastn')}):** Top hit `{scan['accession']}` | "
                f"Identity: `{scan.get('identity_pct')}%` | Coverage: `{scan.get('query_coverage_pct')}%` | E-value: `{e_str}`"
            )

        if dna_stats.get("length_bp"):
            lines.append(
                f"- **Nucleotide Metrics:** `{dna_stats['length_bp']} bp` | GC: `{dna_stats['gc_pct']}%` | "
                f"CpG O/E: `{dna_stats['cpg_oe_ratio']}` | Restriction enzymes with cut sites: `{len(dna_stats.get('restriction_sites') or [])}`"
            )

        if orf.get("protein_length_aa"):
            lines.append(
                f"- **ORF & Translation:** Frame `{orf['frame']:+d}` ({orf['strand']} strand) | "
                f"`{orf['start_nt']}..{orf['end_nt']} nt` (`{orf['protein_length_aa']} aa`, `{orf['coverage_pct']}%` coverage) | "
                f"{orf['genetic_code_name']}"
            )
            for w in orf.get("warnings") or []:
                lines.append(f"  - *Warning:* {w}")

        if alignment.get("status") == "aligned":
            lines.append(
                f"- **Reference Alignment (BLOSUM62):** Identity `{alignment['identity_pct']}%` | "
                f"Query Cov `{alignment['query_coverage_pct']}%` | Ref Cov `{alignment['ref_coverage_pct']}%` | "
                f"Detected variants: `{alignment['mutation_count']}`"
            )

        if vep.get("status") == "ok":
            lines.append(
                f"- **Ensembl VEP ({vep.get('genome_build', 'GRCh38')}):** `{vep.get('most_severe_consequence')}` | "
                f"Transcript: `{vep.get('transcript_id')}` | HGVSc: `{vep.get('hgvsc') or 'N/A'}` | "
                f"AlphaMissense: `{vep.get('alphamissense_score')}` ({vep.get('alphamissense_class') or 'N/A'}) | "
                f"SIFT: `{vep.get('sift_prediction') or 'N/A'}` | PolyPhen: `{vep.get('polyphen_prediction') or 'N/A'}`"
            )

        if clin.get("status") == "ok":
            lines.append(
                f"- **ClinVar:** `{clin.get('significance')}` ({clin.get('stars', 0)}/4 stars, {clin.get('review_status') or 'N/A'}) | "
                f"Accession: `{clin.get('accession') or clin.get('clinvar_id')}` | Trait: `{clin.get('disease')}`"
            )

        g_con = (gnomad.get("constraint") or {}) if isinstance(gnomad, dict) else {}
        if g_con.get("status") == "ok":
            lines.append(
                f"- **gnomAD Constraint:** pLI=`{g_con.get('pli')}`, LOEUF=`{g_con.get('loeuf')}`, "
                f"o/e mis=`{g_con.get('oe_mis')}` ({g_con.get('interpretation')})"
            )

        if protein_profile.get("molecular_weight_da"):
            ss = protein_profile.get("secondary_structure_pct") or {}
            lines.append(
                f"- **ProtParam Biophysics:** MW `{protein_profile['molecular_weight_kda']} kDa`, "
                f"pI `{protein_profile['isoelectric_point']}`, Charge(pH 7.4) `{protein_profile['net_charge_ph74']:+.2f}`, "
                f"GRAVY `{protein_profile['gravy']}`, Instability `{protein_profile['instability_index']}` ({protein_profile['stability_verdict']}), "
                f"2° propensities H/T/S `{ss.get('helix')}% / {ss.get('turn')}% / {ss.get('sheet')}%`"
            )

        if interpro.get("status") == "ok":
            doms = interpro.get("domains") or []
            dom_list = ", ".join(f"`{d['accession']}` {d['name']} ({d['start']}-{d['end']})" for d in doms[:4])
            lines.append(f"- **InterPro Architecture ({len(doms)} mapped):** {dom_list or 'None'}")

        if quickgo.get("status") == "ok":
            lines.append(
                f"- **QuickGO ({quickgo.get('evidence_scope')}):** `{len(quickgo.get('biological_process') or [])}` BP, "
                f"`{len(quickgo.get('molecular_function') or [])}` MF, "
                f"`{len(quickgo.get('cellular_component') or [])}` CC terms."
            )

        if hpa.get("status") == "ok":
            rel = (hpa.get("rna_protein_agreement") or {}).get("reliability") or "N/A"
            lines.append(
                f"- **Human Protein Atlas:** Subcellular `{', '.join(hpa.get('subcellular_main') or ['N/A'])}` | "
                f"IHC detected in `{hpa.get('ihc_detected_count')}/{hpa.get('ihc_total_tissues')}` normal tissues | "
                f"Verification: `{rel}`"
            )

        if string_ppi.get("status") == "ok" and string_ppi.get("partners"):
            top_p = ", ".join(f"`{p['partner']}` ({p['score']})" for p in string_ppi["partners"][:5])
            lines.append(f"- **STRING High-Confidence PPIs (≥0.7):** {top_p}")

        if structure.get("source"):
            if structure.get("is_predicted") is False:
                res_label = f"{structure['resolution']} Å" if structure.get("resolution") is not None else "Experimental"
                lines.append(
                    f"- **3D Structure:** `{structure['source']}` | Accession: `{structure.get('accession') or 'Experimental'}` | "
                    f"Resolution: `{res_label}`"
                )
            else:
                lines.append(
                    f"- **3D Structure:** `{structure['source']}` | Accession: `{structure.get('accession') or 'De novo'}` | "
                    f"Mean pLDDT: `{structure.get('mean_plddt') if structure.get('mean_plddt') is not None else 'N/A'}`"
                )

        ag = dossier.get("alphagenome") or {}
        avi = ag.get("avi_scores") or {}
        if avi.get("phred_score") is not None:
            tp = avi.get("top_percentile")
            tp_str = "<0.01%" if (tp is not None and tp < 0.01) else (f"{tp:.2f}%" if tp is not None else "N/A")
            lines.append(
                f"- **AlphaGenome AVI (Research Use Only):** Phred `{avi['phred_score']}` | "
                f"Raw `{avi.get('raw_score')}` | Top `{tp_str}` | "
                f"Top Modality: `{avi.get('top_modality')}` ({avi.get('modality_count', 18)} modalities scored)"
            )

        return "\n".join(lines)
