# 🧬 GeneRosetta 2.0

[![Live App](https://img.shields.io/badge/Live_App-generosetta.binarybase.systems-0284c7?style=for-the-badge&logo=google-chrome)](https://generosetta.binarybase.systems)
[![Open Sourced By](https://img.shields.io/badge/BinaryBase_Systems-Open_Source-10b981?style=for-the-badge&logo=github)](https://github.com/BinaryBase-Systems/Generosetta)
[![Build Status](https://img.shields.io/github/actions/workflow/status/BinaryBase-Systems/Generosetta/deploy.yml?style=for-the-badge)](https://github.com/BinaryBase-Systems/Generosetta/actions)
[![Python](https://img.shields.io/badge/Python-3.13-3776AB?style=for-the-badge&logo=python)](https://www.python.org/)
[![Django](https://img.shields.io/badge/Django-5.2-092E20?style=for-the-badge&logo=django)](https://www.djangoproject.com/)
[![Docker](https://img.shields.io/badge/Docker-Enabled-2496ED?style=for-the-badge&logo=docker)](https://www.docker.com/)

> **From Raw Sequence to Biological Story.**
> *An open-source, species-agnostic multi-omics bioinformatics workbench by **[BinaryBase Systems](https://github.com/BinaryBase-Systems)** — transforming DNA/RNA/protein sequences, VCFs, HGVS variants, rsIDs, and gene accessions into interactive 3D structures, domain tracks, QuickGO ontologies, Human Protein Atlas expression profiles, AlphaGenome regulatory insights, and publication-ready reports.*

---

## Core Capabilities

* **Multi-Modal Biological Intake:** Drag-and-drop or paste **DNA/RNA/Protein FASTA**, **multi-variant VCFs**, **genomic coordinates (`chr17:7674220:C>T`)**, **dbSNP rsIDs (`rs28934576`)**, **HGVS (`NM_000546.6:c.743G>A`, `TP53 p.R248Q`)**, or **Gene/UniProt/Ensembl accessions**.
* **6-Frame ORF Finder & Auto-Mutation Caller:** Organism-aware NCBI genetic code selection (Standard, Bacterial Table 11, Mitochondrial Table 2), GC%/CpG/restriction enzyme mapping, and BLOSUM62 pairwise alignment against canonical UniProt Swiss-Prot sequences to automatically call missense/nonsense/indel mutations from raw FASTA.
* **Multi-Database Scientific Enrichment (Concurrent & Cached):**
  * **UniProtKB (Swiss-Prot prioritized):** Function, catalytic activity, active/binding sites, canonical sequence, cross-references.
  * **EMBL-EBI QuickGO:** Experimental-prioritized Gene Ontology terms (Biological Process, Molecular Function, Cellular Component) with ECO evidence badges.
  * **Human Protein Atlas (HPA):** Spatial subcellular localization, normal-tissue IHC protein expression, RNA tissue specificity, and RNA–protein verification reliability.
  * **AlphaGenome (Research Use Only):** Automatic **AlphaGenome Atlas** & **Ref vs. Alt Track Prediction** deep-links (RNA-seq, DNase, ChIP-TF, Splice Junctions), plus live **AlphaGenome Variant Impact (AVI)** scoring when `ALPHAGENOME_API_KEY` is configured.
  * **Ensembl REST & VEP:** GRCh38/GRCh37 resolution, MANE Select transcripts, **AlphaMissense**, SIFT, PolyPhen-2, Conservation, and LOEUF.
  * **NCBI ClinVar & gnomAD v4:** Germline classifications with review star ratings, disease traits, gene constraint (`pLI`, `LOEUF`), and population allele frequency.
  * **EMBL-EBI InterPro & STRING:** Interactive **1D SVG Domain & Mutation Track** synced with 3Dmol.js + species-aware protein-protein interaction network.
* **3-Tier 3D Protein Structure Waterfall:** **AlphaFold DB v4** (full-length, pLDDT-colored) → **RCSB PDB** (experimental) → **Meta ESMFold** (de novo fallback) + **3D residue burial (10 Å Cα neighbor density)** and local pLDDT calculations.
* **Flexible Auth & Workspace:** **Guest Mode** (with automatic session-project claiming when you sign in), **Email & Password**, and **Google OAuth2** (PKCE + CSRF-protected POST), full searchable **Projects Dashboard**, explicit Public/Private permalinks, **JSON/Markdown/PDB/FASTA/CSV exports**, and **Swagger/OpenAPI docs (`/api/docs/`)**.

---

## Quickstart (Local Development)

```bash
# 1. Clone and create Python 3.13 environment
git clone https://github.com/BinaryBase-Systems/Generosetta.git
cd Generosetta
uv venv --python 3.13 .venv
uv pip install --python .venv/bin/python -r requirements-dev.txt

# 2. Configure environment
cp .env.example .env

# 3. Run migrations & start locally with SQLite + eager inline Celery
USE_SQLITE=1 DEBUG=True CELERY_TASK_ALWAYS_EAGER=True .venv/bin/python manage.py migrate
USE_SQLITE=1 DEBUG=True CELERY_TASK_ALWAYS_EAGER=True .venv/bin/python manage.py runserver
```

Visit `http://127.0.0.1:8000/` for the Workbench and `http://127.0.0.1:8000/api/docs/` for Swagger UI.

### Configuring Google OAuth2

1. Create an OAuth 2.0 Web Application client in Google Cloud Console.
2. Add Authorized Redirect URIs:
   * Local: `http://127.0.0.1:8000/accounts/google/login/callback/`
   * Production: `https://generosetta.binarybase.systems/accounts/google/login/callback/`
3. Set `GOOGLE_OAUTH_CLIENT_ID` and `GOOGLE_OAUTH_CLIENT_SECRET` in `.env` (or your VPS environment). The Google login button activates automatically once both keys are present.

### Enabling Live AlphaGenome AVI Scoring (Optional)

AlphaGenome Atlas deep-links work out of the box with zero API key. To enable live AVI scoring, register for a Research Use Only key at [deepmind.google.com/science/alphagenome](https://deepmind.google.com/science/alphagenome/), install the `alphagenome` SDK, and set `ALPHAGENOME_API_KEY` in `.env`.

---

## Docker Deployment

```bash
# Local full-stack Docker (PostgreSQL + Redis + Celery + Gunicorn + Nginx)
docker compose -f docker-compose.yml -f docker-compose.dev.yml up --build
```

Production runs at **[generosetta.binarybase.systems](https://generosetta.binarybase.systems)** and deploys via `.github/workflows/deploy.yml` after Ruff linting, Django system/migration checks, and the automated test suite pass.

---

## Testing & Linting

```bash
USE_SQLITE=1 DEBUG=True .venv/bin/python manage.py test --verbosity=2
.venv/bin/ruff check .
```

---

## Attribution & License

Open-sourced under the [MIT License](LICENSE) by **[BinaryBase Systems](https://github.com/BinaryBase-Systems)**. Created with love by **Emediong "Bendito" Francis** ([GitHub](https://github.com/EmediongFrancis) · [LinkedIn](https://linkedin.com/in/emediongfrancis)).

*Research Use Only: GeneRosetta integrates public scientific databases (NCBI, UniProt, EMBL-EBI QuickGO & InterPro, Human Protein Atlas, Ensembl, gnomAD, STRING, AlphaFold DB, ESMFold, and AlphaGenome) for research and educational use and is not intended for clinical diagnosis or medical advice.*
