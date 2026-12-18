# ASPIRE Lab — Protein Bioinformatics Workbench

This repository preserves the existing ASPIRE Lab website and adds a separate advanced workbench for real sequence/structure analyses.

## Architecture (important for GitHub)

- **Frontend:** `index.html` — deploy on GitHub Pages.
- **Backend:** `backend.py` — FastAPI service; deploy separately (Render, a university server, or a managed VM).
- GitHub Pages is static hosting. It cannot run MAFFT, DSSP, US-align, Foldseek, or long-running structure calculations itself.
- The website does not generate mock analysis results. If a backend program/database is missing, the API returns a clear `503` message.

## Functions included

| Function | Implementation | Requirements / caveats |
|---|---|---|
| BLASTp | NCBI remote BLAST service | Requires internet; NCBI queues/rate limits apply. XML and TSV are downloadable. |
| Multiple sequence alignment | MAFFT `--auto` | MAFFT installed on backend. Downloadable aligned FASTA. |
| Structure prediction | ESMFold public inference endpoint | Public endpoint availability/limits can change; interface limits sequences to 400 aa. Predicted model is clearly labelled as predicted. |
| Secondary structure | DSSP (`mkdssp` or `dssp`) | Requires valid coordinate PDB and DSSP binary. DSSP assignments are coordinate-derived. |
| Structural superimposition | US-align | Install `USalign` binary on backend. Returns aligned PDB, RMSD and TM-score output. |
| Foldseek | Foldseek `easy-search` | Install `foldseek` and configure a prepared database with `FOLDSEEK_DB`. A database is not bundled. |
| 3D structure display | 3Dmol.js | Cartoon representation; actual secondary-structure records in the PDB determine helix/sheet/loop styling. Check that the input PDB contains correct HELIX/SHEET records or run DSSP first. |

## 1. Deploy the frontend on GitHub Pages

1. Create or open your GitHub repository for the ASPIRE Lab website.
2. Replace the repository's existing `index.html` with this updated `index.html`.
3. Commit and push the change.
4. Open **Settings → Pages**.
5. Under **Build and deployment**, select **Deploy from a branch**, choose your production branch (usually `main`) and `/ (root)`, then save.
6. Wait for GitHub Pages to publish the website.

## 2. Deploy the API backend

### Recommended: Docker-capable service

The included `Dockerfile` installs Python dependencies, MAFFT and DSSP. It does not bundle US-align, Foldseek, or a Foldseek database because those need platform-specific binaries and a separately selected database.

For Render:

1. Create a **New → Web Service** and connect this repository.
2. Choose **Docker** as the runtime.
3. Set the root directory to the repository root.
4. Deploy. The health endpoint is `/api/health` and interactive API documentation is `/docs`.
5. In the service environment variables, set `ALLOWED_ORIGINS` to the exact GitHub Pages origin, e.g. `https://YOUR-USERNAME.github.io` (or your custom website domain). Do not include a trailing slash.
6. After deployment, copy the backend service URL.
7. Open the ASPIRE website → **Advanced Bioinformatics** → paste the backend URL → **Test connection**.

For heavy or publication-scale Foldseek searches, use a university/HPC server or a VM with adequate CPU/RAM and storage rather than a small web-service instance. Do not expose an HPC login node directly to the public internet.

### Install optional structural tools

The backend checks for executables at runtime:

- `USalign` — required for superimposition.
- `foldseek` — required for Foldseek searches.
- `FOLDSEEK_DB` — absolute path to a prebuilt Foldseek database readable by the API process.

Install the official binaries for the host architecture and verify them with `USalign` and `foldseek version`. Build and validate the Foldseek database separately, document its source/release/date, and set `FOLDSEEK_DB` in the backend environment. The website reports unavailable tools rather than returning invented hits.

## 3. CORS and API URL

The backend defaults to permissive CORS for initial testing. For production, set `ALLOWED_ORIGINS` to your exact GitHub Pages origin, e.g. `https://YOUR-USERNAME.github.io`. If using a project site, the origin is still `https://YOUR-USERNAME.github.io` (the repository path is not part of the origin).

The frontend stores the API URL in the current browser's local storage after it is entered. Each visitor may need to enter it once per browser.

## 4. Local testing

Python 3.11+ recommended. Install dependencies and run:

```bash
pip install -r requirements.txt
uvicorn backend:app --reload --host 127.0.0.1 --port 8000
```

Open `http://127.0.0.1:8000/api/health` and `http://127.0.0.1:8000/docs`. MAFFT/DSSP endpoints require their system executables to be installed.

## Scientific and reproducibility safeguards

- Keep original FASTA/PDB inputs and all raw outputs.
- Report database names/releases, retrieval/search date, program versions, parameters, chain IDs, residue ranges and alignment conventions.
- BLAST E-values and identity must be interpreted with alignment coverage, domain architecture and biological context.
- For MSA, inspect sequence quality, orthology, fragments and alignment uncertainty before interpreting conserved residues.
- A predicted structure is not an experimental structure. Inspect confidence (where supplied), templates/sequence coverage, oligomeric state, ligands/cofactors and biological assembly independently.
- DSSP assignments depend on coordinates and may omit unresolved residues.
- Structural RMSD depends on atom/residue selection and correspondence. TM-score normalization convention and aligned length must accompany comparisons.
- Foldseek hits depend on the database content/build and search settings. Archive the database provenance.
- These tools provide computational evidence, not standalone experimental validation.

## Security / operational notes

This starter API is intended for a controlled academic deployment. Before opening it to the public, add authentication or rate limiting, request quotas, job queueing, upload scanning, server-side storage policies, and monitoring. Do not store confidential unpublished sequences on a public/shared backend unless the lab has approved that data handling. Set appropriate upload and compute limits. Avoid using a public small web host for large structure calculations.
