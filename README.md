<div align="center">

<img src="static/img/generosetta-logo.svg" alt="GeneRosetta logo" width="88" height="88" />

# GeneRosetta

**From Raw Sequence to Biological Story**

*Open-sourced by [BinaryBase Systems](https://binarybase.systems). A species-agnostic multi-omics bioinformatics workbench turning DNA, RNA, proteins, VCFs, HGVS variants, rsIDs, and gene accessions into interactive 3D structures, domain tracks, QuickGO ontologies, Human Protein Atlas spatial profiles, and live AlphaGenome AVI insights.*

[![Live App](https://img.shields.io/badge/Live_App-generosetta.binarybase.systems-0284c7?style=flat-square&logo=google-chrome&logoColor=white)](https://generosetta.binarybase.systems)
[![Docs & Field Guide](https://img.shields.io/badge/Docs_%26_Field_Guide-generosetta.binarybase.systems%2Fdocs-0ea5e9?style=flat-square&logo=readthedocs&logoColor=white)](https://generosetta.binarybase.systems/docs/)
[![Swagger API](https://img.shields.io/badge/Swagger_API-OpenAPI_3.0-10b981?style=flat-square&logo=swagger&logoColor=white)](https://generosetta.binarybase.systems/api/docs/)
[![CI Status](https://img.shields.io/github/actions/workflow/status/BinaryBase-Systems/Generosetta/deploy.yml?branch=main&style=flat-square&label=CI%20%26%20Deploy&logo=githubactions&logoColor=white)](https://github.com/BinaryBase-Systems/Generosetta/actions)
[![Python 3.13](https://img.shields.io/badge/Python-3.13-3776AB?style=flat-square&logo=python&logoColor=white)](https://www.python.org/)
[![Django 5.2](https://img.shields.io/badge/Django-5.2-092E20?style=flat-square&logo=django&logoColor=white)](https://www.djangoproject.com/)
[![MIT License](https://img.shields.io/badge/License-MIT-f59e0b?style=flat-square)](LICENSE)

</div>

---

## Table of Contents

1. [What Is GeneRosetta?](#what-is-generosetta)
2. [30-Second Quickstart & Built-in Presets](#30-second-quickstart--built-in-presets)
3. [Supported Biological Inputs & Options](#supported-biological-inputs--options)
4. [How the Pipeline Works](#how-the-pipeline-works)
5. [The 7-Tab Scientific Dossier](#the-7-tab-scientific-dossier)
6. [Accounts, Guest Mode & Privacy](#accounts-guest-mode--privacy)
7. [Programmatic REST API & Rate Limits](#programmatic-rest-api--rate-limits)
8. [Data Sources & Research Use Only Notice](#data-sources--research-use-only-notice)
9. [Local Development, Satori OG Cards, Docker & Testing](#local-development-satori-og-cards-docker--testing)
10. [Attribution & License](#attribution--license)

---

## What Is GeneRosetta?

Understanding a single gene, protein, or mutation normally requires hopping across NCBI BLAST, UniProt, Ensembl VEP, ClinVar, gnomAD, InterPro, QuickGO, Human Protein Atlas, STRING, AlphaFold DB, and AlphaGenome in ten separate browser tabs. GeneRosetta unifies those public scientific resources behind one asynchronous workbench and REST API.

- **Species-Agnostic:** Works for *Homo sapiens* clinical and regulatory variants as well as bacterial, viral, yeast, plant, and model-organism sequences.
- **Deterministic Biophysics:** Computes reproducible biophysical deltas, pairwise reference alignments, 3D structural burial, and structured reports directly from live upstream API records with zero fabricated claims.
- **Two Reading Levels:** Toggle any dossier between a **Plain-English Story** for immediate biological clarity and a **Technical Bioinformatician Brief** packed with database accessions, E-values, LOEUF, BLOSUM62, and GO counts.

> **Research Use Only:** GeneRosetta is an open-source research and educational platform by [BinaryBase Systems](https://binarybase.systems) under the [MIT License](LICENSE). Its dossiers and AlphaGenome predictions describe molecular mechanisms and public database annotations, not clinical diagnoses or medical advice.

---

## 30-Second Quickstart & Built-in Presets

Visit **[generosetta.binarybase.systems](https://generosetta.binarybase.systems)** (no account required). Click any of the six built-in one-click presets above the input box, then click **Launch Multi-Omics Analysis**:

| Preset | Input Type | What It Demonstrates |
| :--- | :--- | :--- |
| **Human TP53 p.R248Q** | Protein-change shorthand | Ensembl VEP GRCh38 resolution, AlphaMissense, ClinVar, gnomAD, QuickGO, HPA, InterPro, STRING, AlphaFold DB, and AlphaGenome AVI + Atlas links |
| **Genomic SNV `chr17:7674220:C>T`** | GRCh38 genomic coordinate | Direct Ensembl VEP resolution with AlphaMissense, SIFT, PolyPhen-2, ClinVar review stars, gnomAD allele frequency, and AlphaGenome track predictions |
| **Regulatory Variant (`chr9:128225994:G>A`)** | Non-coding regulatory SNV | K562 biosample-filtered AlphaGenome Atlas exploration and Ref vs. Alt RNA-seq and splicing tracks |
| **Human Insulin (`INS`)** | Gene symbol | Instant UniProt/Ensembl resolution (skips BLAST) with pancreatic HPA tissue expression and full-length AlphaFold 3D structure |
| **Mutated INS FASTA (`R89C` Auto-Call)** | Raw DNA FASTA | 6-frame ORF translation and automatic missense variant calling by BLOSUM62 alignment against canonical UniProt Swiss-Prot |
| ***E. coli* LacZ (`P00722`)** | Bacterial UniProt accession | Universal Functional strategy for non-human organisms (UniProt, QuickGO, InterPro, STRING, and AlphaFold DB) |

For an interactive walkthrough right inside the web app, open the **[Docs & Field Guide](https://generosetta.binarybase.systems/docs/)**.

---

## Supported Biological Inputs & Options

Leave **Input Modality** on **Auto-Detect** for most submissions, or pick an explicit mode for short or ambiguous strings. Submit either pasted text or a UTF-8 file upload (not both at once).

| Modality | Accepted Formats & Examples | Rules & Behavior |
| :--- | :--- | :--- |
| **DNA / FASTA** | `>seq1` + `ATGGCC...` or `.fasta`, `.fa`, `.fna`, `.fas`, `.seq`, `.txt` | Minimum 15 nucleotides; IUPAC ambiguity codes accepted; FASTA headers are extracted as the project title and whitespace/position digits are stripped. |
| **RNA** | `AUGGCCCUGUGG...` | Minimum 15 nucleotides; uracil (`U`) is normalized to thymine (`T`) for BLAST and ORF translation while preserving RNA metadata. |
| **Protein** | `MEEPQSDPSVEP...` or `.faa` | Minimum 8 amino acids; skips ORF translation and runs Swiss-Prot `blastp`, ProtParam, pairwise alignment, and 3D structure resolution directly. |
| **VCF & Variants** | `.vcf`, `chr17:7674220:C>T`, `rs28934576`, `NM_000546.6:c.743G>A`, `TP53 p.R248Q` | Parses up to **25** variant rows from a VCF; the primary variant receives the full multi-omics dossier and up to **6** variants appear in the batch Ensembl VEP summary table. |
| **Gene / Accession** | `TP53`, `INS`, `P04637`, `ENSG00000141510`, `NM_000546.6`, `NP_000537.3` | Instant UniProt, Ensembl, and RefSeq (`NM_...` / `NP_...`) lookup with zero BLAST wait time. |

### Payload Limits & Advanced Options

- **Payload & Sequence Ceilings:** Uploaded files and pasted text are capped at **250 KB** (`250,000` characters for pasted `raw_text`, `250 KB` for file uploads in Django validation; explicit sequence bounds of up to **50,000 nt** for DNA/RNA and **15,000 aa** for Protein) inside a **1 MB** Nginx HTTP request body ceiling (`client_max_body_size 1m`), keeping gene-level and clinical callset jobs fast.
- **Human Reference Build:** `GRCh38` (default) or `GRCh37` for Ensembl VEP and gnomAD (`gnomad_r4` on GRCh38, `gnomad_r2_1` on GRCh37). AlphaGenome live AVI and Atlas deep-links apply exclusively to `GRCh38` human variants (non-GRCh38 inputs skip AlphaGenome cleanly).
- **Translation Genetic Code:** Auto-selected from organism/gene context, or overridden manually to Standard (Table 1), Bacterial/Archaeal (Table 11), or Vertebrate Mitochondrial (Table 2); the REST API accepts NCBI genetic code IDs `0` to `33`.
- **Target Tissue / Cell Line:** Optional biosample hint (e.g., `K562`, `Liver`, `Brain`) passed to AlphaGenome Atlas filters.
- **Bypass Cache (`force_refresh`):** Skips your caller-scoped SHA-256 deduplication cache to force fresh upstream API lookups.

---

## How the Pipeline Works

Every analysis runs asynchronously in Celery with live progress polling (0% to 100%) and per-integration fault isolation so a slow upstream database never breaks the rest of your dossier.

```mermaid
flowchart TD
    IN["Biological Input: DNA / RNA / Protein / VCF / Variant / ID"] --> S1
    S1["Stage 1: Ingest, Validate & SHA-256 Cache Check"] --> CACHE{"Cache Hit?"}
    CACHE -->|"Yes (unless force_refresh)"| DONE["Clone Verified Result Instantly"]
    CACHE -->|"No"| S2
    S2["Stage 2: Smart Biological Routing & Sequence Calling"]
    S2 --> BA["Variants / VCF to Ensembl VEP (forward-strand normalized)"]
    S2 --> BB["Gene / Accession to Instant UniProt + Ensembl Lookup"]
    S2 --> BC["Raw Sequence to NCBI BLAST + 6-Frame ORF + BLOSUM62 Diff"]
    BA --> S3
    BB --> S3
    BC --> S3
    S3["Stage 3: Bio-Router & Concurrent Multi-Omics Fan-Out"]
    S3 --> HM["HumanMultiOmics (TaxID 9606): UniProt, QuickGO, HPA, InterPro, ClinVar, gnomAD, STRING, AlphaGenome"]
    S3 --> UF["UniversalFunctional (Non-Human): UniProt, QuickGO, InterPro, STRING"]
    S3 --> DN["DeNovoBiophysics (Novel / Synthetic): ProtParam + De Novo Folding"]
    HM --> S4
    UF --> S4
    DN --> S4
    S4["Stage 4: 3D Waterfall (AlphaFold DB / RCSB PDB / ESMFold), 10A Burial & Dual-Mode Synthesis"]
```

1. **Stage 1: Ingest, Validate & Cache Check:** Validates UTF-8 syntax and extensions, classifies input modality, normalizes coordinates or sequence strings, and checks a caller-scoped SHA-256 deduplication hash (keyed on input type, genome build, genetic code, tissue context, and normalized input) for instant repeat responses.
2. **Stage 2: Smart Biological Routing & Sequence Calling:** Variants route directly to Ensembl VEP (normalizing minus-strand HGVS alleles onto the canonical forward strand for AlphaGenome and gnomAD); gene, UniProt, Ensembl, and RefSeq (`NM_...`/`NP_...`) IDs resolve directly via UniProt and Ensembl; raw DNA/RNA/protein sequences run NCBI BLAST (`blastn`/`blastp`, `E <= 1e-3`) + Entrez taxonomy lookup, organism-aware 6-frame ORF detection, and BLOSUM62 pairwise alignment against canonical UniProt Swiss-Prot to auto-call missense, nonsense, and indel variants.
3. **Stage 3: Bio-Router & Concurrent Multi-Omics Enrichment:** Selects `HumanMultiOmics` (TaxID 9606), `UniversalFunctional` (microbes, viruses, yeast, plants, model animals), or `DeNovoBiophysics` (novel or synthetic sequences) and executes independent API calls concurrently in a thread pool with graceful fault isolation.
4. **Stage 4: 3D Structure Waterfall, Burial Physics & Synthesis:** Fetches 3D coordinates via **AlphaFold DB -> RCSB PDB -> Meta ESMFold**, computes whole-protein ProtParam metrics and 10 Angstrom C-alpha residue burial around each detected mutation, and synthesizes both Plain-English and Technical reports with provenance metadata.

---

## The 7-Tab Scientific Dossier

Completed analyses display a 6-card top **KPI Strip** (Organism, Gene & Constraint, ClinVar, AlphaMissense, 3D Confidence, and Detected Variants) above seven focused tabs:

### 1. Overview
- **Dual-Mode Narrative:** Switch between **Plain-English Story** and **Technical Bioinformatician Brief**.
- **Clean PubMed References:** Strips repetitive inline `(PubMed:...)` citation walls from UniProt narratives into clean prose and organizes deduplicated PubMed IDs (up to 30) into a collapsible **Literature References** section with direct PubMed links.
- **Provenance & Snapshot Cards:** Displays which databases answered, elapsed runtime, cache status, and high-level AlphaGenome AVI and HPA highlight cards.

### 2. 3D Structure & Domains
- **3-Tier Structure Waterfall:** Prioritizes **AlphaFold DB** (dynamically serving the latest full-length AlphaFold model with exact UniProt residue numbering and best experimental PDB cross-reference notes), falls back to experimental **RCSB PDB** structures (reporting experimental crystallographic B-factors cleanly instead of pLDDT), and finally calls **Meta ESMFold** for de novo folding (12 to 400 amino acids).
- **1D-to-3D Interactive Sync:** Click any InterPro domain bar or red mutation lollipop pin on the 1D SVG track to highlight and zoom into that region inside the **3Dmol.js** viewport (plus 5 Angstrom local contact focus on mutated side chains). Includes color modes (pLDDT, Secondary Structure, Rainbow N to C, Hydrophobicity), rendering styles (Cartoon, Surface + Cartoon, Ball & Stick, Spacefill), Spin, Reset, PNG capture, and `.pdb` download.
- **pLDDT Confidence Tiers (0 to 100):**
  - **Very High (`>= 90`, `#0053D6`):** Reliable atomic backbone and side-chain geometry.
  - **Confident (`70 to 90`, `#65CBF3`):** Well-modeled fold and trustworthy backbone position.
  - **Low (`50 to 70`, `#FFDB13`):** Flexible loop or lower structural confidence.
  - **Very Low (`< 50`, `#FF7D45`):** Typically an intrinsically disordered region (IDR).

### 3. Variants & AlphaGenome
- **Live 18-Modality AlphaGenome AVI + Atlas Deep-Links (Research Use Only, GRCh38):** For **GRCh38** human variants and loci, always generates validated **AlphaGenome Atlas** deep-links plus bounded +/- 25 kb Ref vs. Alt **RNA-seq** and **Splice Junction** track prediction links (non-GRCh38 / GRCh37 inputs skip AlphaGenome cleanly so mismatched coordinates are never queried). When `ALPHAGENOME_API_KEY` is configured (using the bundled `alphagenome==2.1.0` SDK), GeneRosetta also queries the live AlphaGenome Atlas AVI gRPC API for the raw AVI score, Phred-scaled tail score (`-10 * log10(1 - quantile)`), molecular impact tier (**Very High >= 20 / Top 1%**, **High >= 13 / Top 5%**, **Moderate >= 10 / Top 10%**, **Low / Baseline**), and ranked attributions across all **18 AVI modalities** (`Splicing`, `RNA-seq`, `ATAC-seq`, `DNASE-seq`, `ChIP-TF`, `ChIP-Histone`, `CAGE`, `PRO-cap`, `Polyadenylation`, `3D Genome Contacts`, `AlphaMissense`, `Cactus 241-way`, `PhastCons 470-way`, `Protein Termination`, `Start Lost`, `Stop Lost`, `Insertion`, and `Deletion`).
- **Ensembl VEP & AlphaMissense:** Prioritizes MANE Select and Canonical transcripts, reporting consequence terms, HGVS coding/protein notation, SIFT, PolyPhen-2, **AlphaMissense** (0 to 1), Conservation, LOEUF, LoF (Loftee), and NMD.
- **NCBI ClinVar & gnomAD:** Displays germline significance, 0 to 4 review stars (4 = practice guideline, 3 = expert panel, 2 = multiple submitters without conflicts, 1 = single submitter or conflicting, 0 = no assertion criteria), disease traits, gene constraint (**LOEUF** `< 0.35` strongly intolerant, `0.35 to 0.6` moderately constrained, `>= 0.6` tolerant; plus **pLI**), and exome/genome allele frequency.
- **Substitution Biophysics, 3D Burial & Alignment Diff:** Computes mass delta (Da), net charge shift at pH 7.4, Kyte-Doolittle hydropathy delta, Zamyatnin volume delta, **BLOSUM62**, **Grantham distance** (`<= 50` Conservative, `51 to 100` Moderately Conservative, `101 to 150` Moderately Radical, `> 150` Radical), structural disruption alerts (Proline, Glycine, Cysteine, electrostatics, hydropathy, aromatic stacking), 3D C-alpha burial within 10 Angstroms (`>= 18` Deeply Buried Core, `12 to 17` Partially Buried, `< 12` Solvent-Exposed Surface), and color-coded pairwise reference alignment blocks.

### 4. Function & QuickGO
- **UniProtKB (Swiss-Prot Prioritized):** Protein function, catalytic reactions, active and binding site coordinates, subcellular locations, disease associations, and deduplicated PubMed references.
- **EMBL-EBI QuickGO with Wet-Lab Evidence Legend:** Groups Gene Ontology annotations into **Biological Process**, **Molecular Function**, and **Cellular Component**. Prioritizes **Wet-Lab Experimental** ECO evidence (`IDA` Direct Assay, `IMP` Mutant Phenotype, `IPI` Physical Interaction, `IGI` Genetic Interaction, `IEP` Expression Pattern, `EXP` Inferred from Experiment) ahead of electronic annotations (`IEA`), falling back to `Wet-Lab + Curated` when fewer than 3 experimental records exist, accompanied by an in-app Evidence Code Legend.

### 5. Tissue Atlas (HPA)
- Available for *Homo sapiens* genes. Displays **Subcellular Spatial Localization** (main and additional compartments), protein classes, **51-tissue consensus RNA expression (`nTPM`) bars** with tissue specificity/distribution, **RNA-protein verification reliability**, and normal human tissue **Immunohistochemistry (IHC)** staining intensity bars (`High`, `Medium`, `Low`, `Not detected`).

### 6. STRING & Biophysics
- **STRING Interaction Network:** TaxID-enforced, high-confidence protein-protein interaction partners (`combined score >= 0.700`, up to 8 partners) rendered as a radial SVG network with Experimental, Database, Textmining, and Coexpression sub-scores.
- **Whole-Protein ProtParam Profile:** Length (aa), molecular weight (Da/kDa), theoretical isoelectric point (`pI`), net charge at pH 7.4, GRAVY hydropathy, Instability Index (`< 40` predicts stability in vitro), aromaticity, 280 nm reduced/oxidized molar extinction coefficients, and helix/turn/sheet fractions.
- **DNA Metrics, 6-Frame ORF & Cloning Restriction Map:** Length (bp), GC%, AT%, CpG observed/expected ratio, best ORF frame/strand/coverage warnings (flagging potential genomic introns or missing start codons), and cut-site scanning across **14 common cloning restriction enzymes** (reporting up to 12 cut-site positions per enzyme, scanning both forward and reverse-complement strands for non-palindromic Type IIS `BsaI`): `EcoRI` (`GAATTC`), `BamHI` (`GGATCC`), `HindIII` (`AAGCTT`), `XhoI` (`CTCGAG`), `NotI` (`GCGGCCGC`), `NcoI` (`CCATGG`), `NdeI` (`CATATG`), `KpnI` (`GGTACC`), `SalI` (`GTCGAC`), `PstI` (`CTGCAG`), `SacI` (`GAGCTC`), `XbaI` (`TCTAGA`), `SmaI` (`CCCGGG`), and `BsaI` (`GGTCTC` / `GAGACC`).

### 7. Exports & API
Download any completed project in five pipeline-ready formats:
- **JSON (`.json`):** Full structured dossier, scores, and provenance metadata.
- **Markdown (`.md`):** Combined Plain-English Story and Technical Bioinformatician Brief.
- **3D Structure (`.pdb`):** Atomic coordinates from AlphaFold DB, RCSB PDB, or ESMFold.
- **FASTA (`.fasta`):** Translated protein (or normalized input sequence), wrapped at 70 characters per line.
- **Variants CSV (`.csv`):** Batch VEP summary table (for VCF submissions) or called mutation biophysics and 3D burial table.

---

## Accounts, Guest Mode & Privacy

- **Frictionless Guest Mode:** Run full analyses immediately with zero signup. Up to **25** guest projects remain privately tied to your browser session and **automatically transfer to your researcher account** (`claim_guest_projects`) whenever you sign in or register later.
- **Researcher Accounts:** Sign in with Email & Password or **Google OAuth2** (PKCE + CSRF-protected POST button via `django-allauth`) to unlock the searchable `/projects/` dashboard, rename or delete analyses, and manage your personal REST API token.
- **Private by Default (IDOR-Protected):** Every analysis is private to its owning user (or creating guest session). Toggle **Public Link** in any result header to generate a read-only `/projects/<uuid>/` permalink for papers or collaborators.
- **Honest Password Reset Notice (No Outbound SMTP):** Outbound SMTP mail is intentionally not configured on the hosted instance. Visiting `/accounts/password/reset/` serves an honest notice on `GET` explaining that automated password-reset emails are disabled (and rejects `POST` with HTTP `405` so reset tokens are never generated or logged), guiding users to **Continue with Google** (auto-connects matching account emails), **Continue as Guest**, or email `hello@binarybase.systems` for manual assistance.

---

## Programmatic REST API & Rate Limits

Inspect live schemas and run interactive requests in **[Swagger UI (`/api/docs/`)](https://generosetta.binarybase.systems/api/docs/)** or download the **[OpenAPI 3.0 Schema (`/api/schema/`)](https://generosetta.binarybase.systems/api/schema/)**.

### Endpoints

| Method & Endpoint | Auth | Purpose |
| :--- | :--- | :--- |
| `POST /api/analyze/` | Guest or Token/Session | Submit JSON (`raw_text`) or multipart upload (`sequence_file`); returns project UUID and cache status. |
| `GET /api/status/{project_id}/` | Owner / Public | Poll job status (`PENDING`, `PROCESSING`, `COMPLETED`, `FAILED`), stage progress, and retrieve full dossier JSON + PDB once completed. |
| `GET /api/projects/` | Guest or Token/Session | List up to 50 recent projects for the authenticated user or active guest session. |
| `GET` / `PATCH` / `DELETE /api/projects/{project_id}/` | Owner | Read project summary, update `title` or `is_public`, or delete a project. |
| `GET /api/projects/{project_id}/export/{fmt}/` | Owner / Public | Download completed artifacts as `json`, `md`, `pdb`, `fasta`, or `csv`. |
| `GET` / `POST /api/token/` | Authenticated | Retrieve (`GET`) or rotate (`POST`) your personal `Authorization: Token <key>` credential. |
| `GET /api/health/` | Public (Unthrottled) | Container and load-balancer health check verifying PostgreSQL/SQLite and cache connectivity. |

### Default Rate Limits

Enforced per real client IP (trusted reverse-proxy `X-Real-IP` resolution across Nginx, DRF, and `django-allauth`) and configurable via `DRF_THROTTLE_*` environment variables in `config/settings.py`:

| Endpoint / Scope | Guest (Anonymous) | Authenticated (Token / Session) | Edge & Auth Protection |
| :--- | :--- | :--- | :--- |
| **`POST /api/analyze/`** | `15/hour` (`analyze_anon`) | `90/hour` (`analyze_user`) | Nginx `10r/m` (`burst=5`, real client IP) |
| **`GET /api/status/{project_id}/`** | `600/hour` (`status_anon`) | `2400/hour` (`status_user`) | Nginx `60r/m` (`burst=30`) |
| **`GET /api/projects/{project_id}/export/{fmt}/`** | `60/hour` (`export_anon`) | `300/hour` (`export_user`) | Nginx `60r/m` (`burst=30`) |
| **`GET` / `POST /api/token/`** | Auth required | `20/hour` (`token_user`) | Nginx `60r/m` (`burst=30`) |
| **General API Endpoints (`/api/projects/`, Schema)** | `120/hour` (`anon`) | `600/hour` (`user`) | Nginx `60r/m` (`burst=30`) |
| **Auth Endpoints (`/accounts/login/`, `/accounts/signup/`, `/admin/login/`)** | `django-allauth` limits (`login_failed: 5/300s`, `login: 10/m`, `signup: 5/m`) | Same | Nginx `10r/m` (`burst=5`) |
| **Health Check (`GET /api/health/`)** | Unthrottled | Unthrottled | Exempt from SSL redirect |

### Quick API Examples

```python
import time
import requests

BASE = "https://generosetta.binarybase.systems"
headers = {"Authorization": "Token <YOUR_TOKEN>"}

resp = requests.post(
    f"{BASE}/api/analyze/",
    headers=headers,
    json={"raw_text": "TP53 p.R248Q", "input_mode": "variant", "genome_build": "GRCh38"},
    timeout=30,
)
resp.raise_for_status()
project_id = resp.json()["id"]

while True:
    dossier = requests.get(f"{BASE}/api/status/{project_id}/", headers=headers, timeout=30).json()
    if dossier["status"] in ("COMPLETED", "FAILED"):
        break
    time.sleep(2)

print(dossier["gene_symbol"], dossier["structure_source"])
```

```bash
curl -X POST "https://generosetta.binarybase.systems/api/analyze/" \
  -H "Authorization: Token <YOUR_TOKEN>" \
  -F "sequence_file=@variants.vcf" \
  -F "genome_build=GRCh38"
```

---

## Data Sources & Research Use Only Notice

GeneRosetta queries public scientific resources live with polite retry and caching policies. Review each upstream provider's license and terms before redistributing data or publishing derivative results.

| # | Database / Service | Role in GeneRosetta |
| :--- | :--- | :--- |
| 1 | **[NCBI BLAST & Entrez](https://blast.ncbi.nlm.nih.gov/)** | Sequence organism identification (`blastn` / Swiss-Prot `blastp`), TaxID resolution, and GenBank/RefSeq metadata |
| 2 | **[UniProtKB (Swiss-Prot)](https://www.uniprot.org/)** | Canonical reference sequences, curated function, catalytic reactions, active/binding sites, PubMed IDs, and cross-references |
| 3 | **[EMBL-EBI QuickGO](https://www.ebi.ac.uk/QuickGO/)** | Experimental-prioritized Gene Ontology terms (BP, MF, CC) and ECO evidence badges |
| 4 | **[Human Protein Atlas (HPA)](https://www.proteinatlas.org/)** | Subcellular spatial localization, normal-tissue IHC staining, 51-tissue consensus RNA expression (`nTPM`), and verification reliability |
| 5 | **[Ensembl REST & VEP](https://rest.ensembl.org/)** | GRCh38/GRCh37 gene models, MANE Select transcripts, AlphaMissense, SIFT, PolyPhen-2, Conservation, LOEUF, and LoF |
| 6 | **[NCBI ClinVar](https://www.ncbi.nlm.nih.gov/clinvar/)** | Germline variant pathogenicity classifications, 0 to 4 review stars, VCV accessions, and disease traits |
| 7 | **[gnomAD](https://gnomad.broadinstitute.org/)** | Human gene LoF constraint (`pLI`, `LOEUF`, `oe_mis`) and population allele frequencies (`gnomad_r4` / `gnomad_r2_1`) |
| 8 | **[EMBL-EBI InterPro](https://www.ebi.ac.uk/interpro/)** | Functional protein domains, families, and conserved sites for synced 1D-to-3D mapping |
| 9 | **[STRING](https://string-db.org/)** | Species-aware (TaxID-enforced) high-confidence protein-protein interaction networks |
| 10 | **[AlphaFold Protein Structure DB](https://alphafold.ebi.ac.uk/)** | Tier-1 full-length 3D protein coordinates (AlphaFold DB) and per-residue pLDDT confidence scores |
| 11 | **[RCSB PDB](https://www.rcsb.org/)** | Tier-2 experimental X-ray / cryo-EM 3D protein structures, crystallographic B-factors, and resolution cross-references |
| 12 | **[Meta ESMFold](https://esmatlas.com/)** | Tier-3 de novo 3D structure prediction fallback for novel, viral, or synthetic proteins (12 to 400 aa) |
| 13 | **[Google DeepMind AlphaGenome](https://deepmind.google.com/science/alphagenome/)** | Research-use-only regulatory and splicing Atlas deep-links plus live 18-modality AVI gRPC scoring (GRCh38 human variants) |

> **Research Use Only:** All databases and predictive models surfaced in GeneRosetta (including AlphaFold DB, ESMFold, AlphaMissense, and Google DeepMind AlphaGenome) are strictly for research and educational exploration and must not be used for clinical diagnosis, patient triage, or medical decision-making.

---

## Local Development, Satori OG Cards, Docker & Testing

### 1. Local Python Quickstart (SQLite + Eager Celery)

```bash
# Clone and create a Python 3.13 virtual environment
git clone https://github.com/BinaryBase-Systems/Generosetta.git
cd Generosetta
uv venv --python 3.13 .venv
uv pip install --python .venv/bin/python -r requirements-dev.txt

# Configure environment variables
cp .env.example .env

# Run migrations and start locally (SQLite + inline eager Celery)
USE_SQLITE=1 DEBUG=True CELERY_TASK_ALWAYS_EAGER=True .venv/bin/python manage.py migrate
USE_SQLITE=1 DEBUG=True CELERY_TASK_ALWAYS_EAGER=True .venv/bin/python manage.py runserver
```

Visit `http://127.0.0.1:8000/` for the Workbench, `http://127.0.0.1:8000/docs/` for the Field Guide, and `http://127.0.0.1:8000/api/docs/` for Swagger UI.

### 2. Optional Integrations

- **Google OAuth2:** Create an OAuth2 Web Application client in Google Cloud Console with Authorized Redirect URIs `http://127.0.0.1:8000/accounts/google/login/callback/` (local) and `https://generosetta.binarybase.systems/accounts/google/login/callback/` (production). Set `GOOGLE_OAUTH_CLIENT_ID` and `GOOGLE_OAUTH_CLIENT_SECRET` in `.env`. The Google button activates automatically when both keys are present.
- **Live AlphaGenome AVI Scoring:** AlphaGenome Atlas deep-links work out of the box with no API key. To enable live 18-modality AVI gRPC scoring (`alphagenome==2.1.0` is already pinned in `requirements.txt`), register for a Research Use Only API key at [deepmind.google.com/science/alphagenome](https://deepmind.google.com/science/alphagenome/) and set `ALPHAGENOME_API_KEY` in `.env`.
- **NCBI Fair-Use Credentials:** Set `NCBI_EMAIL` (and optional `NCBI_API_KEY` to raise NCBI E-utilities throughput from 3 req/s to 10 req/s) in `.env`.

### 3. Regenerating Satori OpenGraph Social Cards

Route-specific `1200x630` OpenGraph PNG cards (`home.png`, `docs.png`, `api-docs.png`, `login.png`, `signup.png`, `projects.png` in `static/img/og/`) are rendered deterministically via [Satori](https://github.com/vercel/satori) and `@resvg/resvg-js` (`scripts/og/`):

```bash
npm --prefix scripts/og install
npm --prefix scripts/og run build
```

### 4. Full-Stack Docker Compose

Run the complete production-shaped stack (PostgreSQL 15 + Redis 7 + Celery worker + Gunicorn + Nginx on `127.0.0.1:8001`):

```bash
docker compose -f docker-compose.yml -f docker-compose.dev.yml up --build
```

Production runs at **[generosetta.binarybase.systems](https://generosetta.binarybase.systems)** and deploys automatically via `.github/workflows/deploy.yml` after Ruff linting, Django system and migration checks, automated tests, GHCR container build, and post-deploy health/favicon/OG asset verification pass.

### 5. Testing & Linting

```bash
USE_SQLITE=1 DEBUG=True .venv/bin/python manage.py test --verbosity=2
.venv/bin/ruff check .
```

---

## Attribution & License

Open-sourced by **[BinaryBase Systems](https://binarybase.systems)** under the [MIT License](LICENSE).

Created with love by **Emediong "Bendito" Francis** ([GitHub](https://github.com/EmediongFrancis) | [LinkedIn](https://linkedin.com/in/emediongfrancis)).
