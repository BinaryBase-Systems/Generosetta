import logging
import urllib.parse
from typing import Any

from analysis.engine.http_client import cached_get_json

logger = logging.getLogger(__name__)


class EnsemblClient:
    """
    Queries the Ensembl REST API (GRCh38 / GRCh37) for:
      - Gene/transcript resolution (MANE Select / Canonical, genomic coordinates, exons)
      - Variant Effect Predictor (VEP) with open-licensed plugins:
        AlphaMissense, SIFT, PolyPhen-2, Conservation, LOEUF, LoF (Loftee), NMD.
    """

    GRCH38_URL = "https://rest.ensembl.org"
    GRCH37_URL = "https://grch37.rest.ensembl.org"
    VEP_QUERY = (
        "AlphaMissense=1&Conservation=1&DosageSensitivity=1"
        "&LoF=loftee&NMD=1&LOEUF=1&canonical=1&mane=1&hgvs=1"
    )

    @staticmethod
    def _base(genome_build: str = "GRCh38") -> str:
        return EnsemblClient.GRCH37_URL if genome_build.upper() == "GRCH37" else EnsemblClient.GRCH38_URL

    @staticmethod
    def lookup_gene(
        gene_or_id: str,
        species: str = "human",
        genome_build: str = "GRCh38",
    ) -> dict[str, Any] | None:
        if not gene_or_id or gene_or_id.lower().startswith("unknown"):
            return None

        base = EnsemblClient._base(genome_build)
        term = gene_or_id.strip()
        if term.upper().startswith("ENS"):
            url = f"{base}/lookup/id/{urllib.parse.quote(term.split('.')[0])}?expand=1;mane=1"
        else:
            url = f"{base}/lookup/symbol/{urllib.parse.quote(species)}/{urllib.parse.quote(term)}?expand=1;mane=1"

        data = cached_get_json(url, timeout=12, cache_prefix="ensembl_lookup")
        if not isinstance(data, dict) or not data.get("id"):
            return None

        # Pick MANE Select or Canonical transcript
        transcripts = data.get("Transcript") or []
        primary_tx = None
        for tx in transcripts:
            if tx.get("MANE"):
                primary_tx = tx
                break
        if primary_tx is None:
            for tx in transcripts:
                if tx.get("is_canonical") == 1:
                    primary_tx = tx
                    break
        if primary_tx is None and transcripts:
            primary_tx = transcripts[0]

        chrom = str(data.get("seq_region_name", ""))
        start = data.get("start")
        end = data.get("end")
        strand = "+" if data.get("strand") == 1 else "-"
        interval = f"chr{chrom}:{start}-{end}" if chrom and start and end else ""

        return {
            "ensembl_id": data.get("id", ""),
            "gene_symbol": data.get("display_name") or term,
            "biotype": data.get("biotype", ""),
            "description": (data.get("description") or "").split("[")[0].strip(),
            "chromosome": f"chr{chrom}" if chrom and not chrom.startswith("chr") else chrom,
            "start": start,
            "end": end,
            "strand": strand,
            "genomic_interval": interval,
            "genome_build": genome_build,
            "canonical_transcript": (primary_tx or {}).get("id", ""),
            "exon_count": len((primary_tx or {}).get("Exon") or []),
            "protein_length_aa": ((primary_tx or {}).get("Translation") or {}).get("length"),
            "url": f"https://www.ensembl.org/Homo_sapiens/Gene/Summary?g={data.get('id', '')}",
        }

    @staticmethod
    def run_vep(
        variant_obj: dict[str, Any],
        species: str = "human",
        genome_build: str = "GRCh38",
    ) -> dict[str, Any] | None:
        """
        Runs Ensembl VEP for genomic coordinate, rsID, or HGVS variant inputs.
        Returns normalized consequence, AlphaMissense, SIFT, PolyPhen, LOEUF,
        amino acid change, and resolved 1-based chr:pos:ref>alt coordinates.
        """
        if not variant_obj:
            return None

        base = EnsemblClient._base(genome_build)
        url = ""

        if variant_obj.get("chrom") and variant_obj.get("pos") and variant_obj.get("ref") and variant_obj.get("alt"):
            chrom = str(variant_obj["chrom"]).replace("chr", "").replace("CHR", "")
            pos = int(variant_obj["pos"])
            ref = variant_obj["ref"].upper()
            alt = variant_obj["alt"].upper()
            end = pos + len(ref) - 1
            region = f"{chrom}:{pos}-{end}:1"
            url = f"{base}/vep/{species}/region/{urllib.parse.quote(region)}/{urllib.parse.quote(alt)}?{EnsemblClient.VEP_QUERY}"
        elif variant_obj.get("rsid"):
            rsid = variant_obj["rsid"]
            url = f"{base}/vep/{species}/id/{urllib.parse.quote(rsid)}?{EnsemblClient.VEP_QUERY}"
        elif variant_obj.get("hgvs"):
            hgvs = variant_obj["hgvs"]
            url = f"{base}/vep/{species}/hgvs/{urllib.parse.quote(hgvs)}?{EnsemblClient.VEP_QUERY}"
        else:
            return None

        data = cached_get_json(url, timeout=18, cache_prefix="ensembl_vep")
        if not isinstance(data, list) or not data:
            return None

        top = data[0]
        tcs = top.get("transcript_consequences") or []

        # Prioritize MANE Select -> Canonical -> First coding transcript
        chosen = None
        for tc in tcs:
            if tc.get("mane_select") or tc.get("mane"):
                chosen = tc
                break
        if chosen is None:
            for tc in tcs:
                if tc.get("canonical") == 1:
                    chosen = tc
                    break
        if chosen is None and tcs:
            chosen = tcs[0]

        chrom = str(top.get("seq_region_name", ""))
        start = top.get("start")
        allele_str = top.get("allele_string", "")
        vep_strand = top.get("strand")
        resolved_variant_str = ""
        ref_allele = ""
        alt_allele = ""
        if chrom and start and "/" in allele_str:
            parts = allele_str.split("/")
            ref_allele = parts[0]
            alt_allele = parts[1] if len(parts) > 1 else ""
            if ref_allele != "-" and alt_allele and alt_allele != "-":
                # Ensembl VEP HGVS lookups on minus-strand transcripts return reverse-strand alleles;
                # normalize to canonical GRCh38 forward (+) strand for AlphaGenome & gnomAD.
                if vep_strand == -1:
                    comp = str.maketrans("ACGTNacgtn", "TGCANtgcan")
                    ref_allele = ref_allele.translate(comp)[::-1]
                    alt_allele = alt_allele.translate(comp)[::-1]
                c_pref = chrom if chrom.startswith("chr") else f"chr{chrom}"
                resolved_variant_str = f"{c_pref}:{start}:{ref_allele}>{alt_allele}"

        am_obj = (chosen or {}).get("alphamissense") or {}
        am_score = am_obj.get("am_pathogenicity") or (chosen or {}).get("am_pathogenicity")
        am_class = am_obj.get("am_class") or (chosen or {}).get("am_class")

        aa_pair = (chosen or {}).get("amino_acids", "")
        old_aa, new_aa = None, None
        if "/" in aa_pair:
            old_aa, new_aa = aa_pair.split("/", 1)
        prot_pos = (chosen or {}).get("protein_start")

        # Extract rsID from colocated variants if available
        colocated_rsid = variant_obj.get("rsid", "")
        clin_sigs: list[str] = []
        for col in top.get("colocated_variants") or []:
            if not colocated_rsid and str(col.get("id", "")).startswith("rs"):
                colocated_rsid = col["id"]
            for cs in col.get("clin_sig") or []:
                if cs not in clin_sigs:
                    clin_sigs.append(cs)

        return {
            "status": "ok",
            "input": top.get("input", ""),
            "genome_build": genome_build,
            "most_severe_consequence": top.get("most_severe_consequence", "unknown"),
            "chromosome": f"chr{chrom}" if chrom and not chrom.startswith("chr") else chrom,
            "position": start,
            "ref": ref_allele,
            "alt": alt_allele,
            "resolved_variant_str": resolved_variant_str or variant_obj.get("variant_str", ""),
            "rsid": colocated_rsid,
            "gene_symbol": (chosen or {}).get("gene_symbol", ""),
            "ensembl_gene_id": (chosen or {}).get("gene_id", ""),
            "transcript_id": (chosen or {}).get("transcript_id", ""),
            "mane_select": (chosen or {}).get("mane_select", ""),
            "impact": (chosen or {}).get("impact", ""),
            "consequence_terms": (chosen or {}).get("consequence_terms") or [],
            "hgvsc": (chosen or {}).get("hgvsc", ""),
            "hgvsp": (chosen or {}).get("hgvsp", ""),
            "old_aa": old_aa,
            "new_aa": new_aa,
            "protein_position": prot_pos,
            "sift_prediction": (chosen or {}).get("sift_prediction"),
            "sift_score": (chosen or {}).get("sift_score"),
            "polyphen_prediction": (chosen or {}).get("polyphen_prediction"),
            "polyphen_score": (chosen or {}).get("polyphen_score"),
            "alphamissense_score": round(float(am_score), 4) if am_score is not None else None,
            "alphamissense_class": am_class,
            "conservation": (chosen or {}).get("conservation"),
            "loeuf": (chosen or {}).get("loeuf"),
            "lof": (chosen or {}).get("lof"),
            "clin_sig": clin_sigs,
            "transcript_count": len(tcs),
        }
