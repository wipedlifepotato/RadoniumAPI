# SMILES API Rdkit

SMILES API Rdkit is a FastAPI web application for interactive molecular structure work and cheminformatics calculations. A user can draw or enter a SMILES string in the browser, inspect calculated molecular properties, render structures, and call the same functionality through the JSON API.

The application is a collection of structure utilities and calculated estimates. It is not a complete chemical database, a laboratory information system, a clinical tool, or a general purpose mass spectrometry platform.

<div style="color: red; font-weight: bold; border: 2px solid red; padding: 12px;">

WARNING: Scientific, toxicological, biological, periodic-table and safety-related information in this application may be incomplete, outdated or incorrect. A missing warning or classification does not mean that a substance is safe. Results are provided "as is", without warranties of accuracy, completeness, safety or fitness for a particular purpose. Do not use the application as the sole basis for medical, toxicological, laboratory, regulatory, environmental or other safety-critical decisions. Verify critical information with authoritative sources and a qualified specialist.

</div>

## What the application provides

### Structure and molecular properties

The application accepts SMILES and uses RDKit for local structure processing. Available functions include:

- molecular formula, molecular weight and exact mass;
- LogP, TPSA, hydrogen bond donors and acceptors, rotatable bonds and related descriptors;
- QED and Lipinski-style rule checks;
- optional RDKit SA Score calculation;
- a larger RDKit descriptor set;
- functional-group detection using predefined SMARTS patterns;
- SMILES validation and diagnostic information;
- canonical and isomeric SMILES, InChI and InChIKey conversion;
- SMARTS substructure search;
- Morgan fingerprint Tanimoto similarity and molecule comparison;
- tautomer, scaffold, stereoisomer and clustering utilities.

These values are calculated descriptors. They are not experimental measurements. QED, Lipinski checks and SA Score are heuristic or rule-based indicators and do not establish drug efficacy, safety or synthetic feasibility.

### Chemical analysis

The API includes:

- a pattern-based pKa estimate for selected acidic and basic environments;
- atom hybridization, formal charge, lone-pair, p-orbital and pi-electron information;
- approximate ring-system and Hückel-style analysis;
- RECAP fragmentation for retrosynthetic analysis;
- application of a caller-supplied reaction SMARTS/SMIRKS pattern.

The pKa endpoint is a limited structural heuristic. It does not model all chemical classes, solvent effects, temperature, ionic strength, tautomerism or long-range interactions. RECAP returns rule-based fragments; it does not produce a complete synthetic route or prove that a reaction is feasible.

### NMR estimates

`GET /rdkit/api/nmr` returns heuristic 1H and 13C chemical-shift ranges. It estimates molecular environments, groups equivalent sites, and uses an n + 1 style multiplicity rule.

The result is a calculated estimate, not an experimental spectrum or a validated universal NMR predictor. It does not provide measured peak positions, J coupling constants or line widths. Exchangeable OH and NH signals are limited by the implementation. The project’s NMR audit records the tested scope and limitations in [`tests/API/nmr/NMR_PREDICTOR_RESEARCH.md`](tests/API/nmr/NMR_PREDICTOR_RESEARCH.md).

### MS1 isotope pattern calculation

`GET /rdkit/api/ms` calculates a theoretical isotope pattern from a molecular structure using PyOpenMS. In the corrected MS1 implementation, the fine isotope generator uses real isotope masses.

The supported workflow is limited to neutral molecular species within the implementation’s formula and library scope. Non-zero net formal charges are explicitly rejected. Zwitterions and structures whose total formal charge is zero can pass the charge check, but a neutral salt may be represented as one combined formula rather than as separate ions.

The endpoint does not implement adducts such as `[M+H]+`, `[M-H]-` or `[M+Na]+`, ionic m/z calculation, ionization modes, charge-state handling, mzML or mzXML processing, MS/MS, MSP or MGF workflows, peak picking, deisotoping, fragment annotation or spectral matching. The existing `m_z` field must therefore be interpreted within the endpoint’s current neutral-species contract, not as a general experimental ionic m/z value.

`exact_mass` and the first isotope peak can represent different quantities for elements such as B, Li, Fe, U and Sn. Critical MS results require independent review. The detailed MS1 audit is in [`tests/API/ms/MS_PREDICTOR_RESEARCH.md`](tests/API/ms/MS_PREDICTOR_RESEARCH.md).

### Toxicity-related information

The application exposes separate types of toxicity-related output:

- RDKit Brenk and PAINS structural alerts;
- PubChem lookup of available GHS hazard statements;
- a combined endpoint that reports both sources.

Structural alerts are not a comprehensive toxicity model. PubChem data may be unavailable, incomplete, stale or absent for a compound. GHS hazard classification is not the same as a complete dose-response toxicity assessment. Concentration, route of exposure, chemical form and biological context matter.

The periodic table also contains descriptive fields such as toxicity and bioavailability. These fields have not been independently validated as a complete safety database. In particular, an element or compound must not be treated as safe merely because the interface shows no warning or labels it as low risk.

### Structure rendering and 3D tools

- 2D rendering with optional atom indices, charges and chiral-center highlighting;
- PNG and SVG rendering;
- 3D embedding with RDKit ETKDG;
- MMFF or UFF geometry optimization where parameters are available;
- SDF, MOL and PDB output;
- generation and energy ranking of multiple conformers;
- approximate ring-conformation analysis;
- browser visualization through JSME and 3Dmol.js.

Generated coordinates and force-field energies are model results. They do not prove that a conformer is the global minimum or that it represents an experimentally observed structure.

### Image to SMILES (OSRA, no AI/ML/DL)

`POST /rdkit/api/image_to_smiles` recognizes a chemical structure from an uploaded image and returns SMILES. The endpoint uses **OSRA** (Optical Structure Recognition Application), a local algorithmic OCSR engine. No neural networks and no PyTorch/TensorFlow/ML/DL dependencies are used. OSRA output candidates are validated with RDKit (`Chem.MolFromSmiles`) before being returned.

The web UI also provides an **Image → SMILES** control: the selected image is sent to this endpoint, and the first valid recognized SMILES is inserted into the SMILES field and loaded into JSME.

**Request:** `multipart/form-data`
- `file` — structure image (`PNG`, `JPG/JPEG`, `WEBP`), max 10 MB
- `lang` — optional UI/API language

**Response:** first valid canonical SMILES, `candidates`, and `source: "osra"`. If OSRA is not installed, the API returns `503` with a clear message.

**Installation**
- Debian/Ubuntu: `sudo apt-get update && sudo apt-get install -y --no-install-recommends osra`
- Docker: OSRA is installed in the project `Dockerfile`; rebuild the image after updates: `docker compose build chem && docker compose up -d chem`
- Check: `osra --version` (or `docker compose exec chem osra --version`)

**Limitations (MVP)**
- Designed for **one chemical structure per image**.
- Works best on clean 2D structure drawings (publication/screenshot style) with good contrast and low noise.
- May fail or produce incorrect SMILES for handwritten structures, low-resolution/noisy scans, reaction schemes, tables, or multiple disconnected structures.
- Recognition is heuristic/algorithmic, not proof of correctness; always verify the resulting SMILES before using it in calculations or decisions.
- No AI/ML fallback is used.

### Inorganic chemistry and periodic table

The inorganic API provides formula, molar-mass, element and related inorganic calculations using `molmass` and RDKit where applicable. The browser periodic table is served at `/periodatic_table` and includes element categories, electron-configuration information and other descriptive fields. The separate historical periodic system of Thomson and Bohr (`/bohr_system`) is not implemented yet and currently returns HTTP 501 with an explanatory note and a reference image. The periodic-table content is reference material for exploration and requires verification before safety-critical use.

### Biochemistry

The separate biochemical interface is served at `/biochemistry`, with API routes under `/api/biochemistry`. It provides source-backed lookup and analysis for compounds, reactions, known pathways, organism-related networks, reaction balance reports, network topology and flux-balance-analysis workflows.

The adapters use KEGG, Rhea, UniProt and ChEBI. Source availability, record coverage, retrieval failures and cached data affect results. A database record or structure identification does not by itself prove that a pathway operates in a particular organism. Network and FBA results are computational analyses of the assembled input and are not measurements of cellular flux.

## Web interface and API documentation

Run the server and open:

- Web molecule editor and analysis client: `http://localhost:1235/`
- Periodic table: `http://localhost:1235/periodatic_table`
- Historical periodic system of Thomson and Bohr: `http://localhost:1235/bohr_system`
- Biochemistry client: `http://localhost:1235/biochemistry`
- Swagger UI: `http://localhost:1235/docs`
- ReDoc: `http://localhost:1235/redoc`
- Static project documentation page: `docs.html`

The running OpenAPI document at `/docs` and `/redoc` is the authoritative reference for current parameters and response schemas.

### Main API route groups

| Prefix or route | Function |
| --- | --- |
| `/rdkit/api` | RDKit molecular analysis, descriptors, pKa, NMR, MS1, reactions, rendering, stereochemistry and conformers |
| `/inorg/api` | Inorganic chemistry calculations |
| `/polarity` | Structure-based polarity and solubility analysis |
| `/api` | Similarity, naming, conversion, rendering, 3D SDF, PubChem-related lookup and cached application utilities |
| `/api/biochemistry` | Biochemical source lookup, pathways, reactions, networks, organisms and FBA |

## Installation

The supplied Dockerfile uses Python 3.13. For a local installation:

```bash
python3 -m venv venv
source venv/bin/activate
python3 -m pip install -r reqs.txt
python3 main.py
```

The dependency file includes RDKit, molmass, Uvicorn, FastAPI, PySocks, Pydantic, PyOpenMS, httpx and networkx. The Dockerfile additionally installs SQLAlchemy and NumPy, which are imported by the application. Dependency versions are not pinned in `reqs.txt`.

## Configuration

The default configuration is:

```ini
[server]
host = 127.0.0.1
port = 1235
proxy =

[database]
url = sqlite:///cache.db

[stereochemistry]
max_isomers = 1024
```

Command-line options override values from `config.ini`:

```text
--host HOST
--port PORT
--socks HOST:PORT
--db DATABASE_URL
```

The optional `.env.example` documents `RADONIUM_LOCALES_DIR`. The biochemical subsystem also recognizes `BIOCHEM_OFFLINE` and `BIOCHEM_SOURCES` when configured.

The application uses SQLite databases for local application data and caches. The exact database URL can be changed with `--db` or `config.ini`.

## Docker

The repository contains `Dockerfile` and `compose.yaml`:

```bash
docker compose up --build
```

The container listens on port `1235`. Compose maps host port `1235` to container port `1235` and starts the application on `0.0.0.0`. The compose configuration uses `/app/cache.db` for its SQLite database and does not declare a persistent volume; deployments that need persistence must configure storage separately.

### Optional AiZynthFinder on Windows

The main container deliberately does not install AiZynthFinder: the current
application uses Python 3.13, while the audited AiZynthFinder 4.4.1 environment
requires Python `<3.13` and its own model/template/stock files. On Windows, use
the supplied batch files from the project directory:

```bat
start_docker.bat
start_docker_ai.bat
```

The second file starts the optional `aizynthfinder` Compose profile in a
separate Python 3.11 container. Put a compatible `config.yml` and the licensed
model/template/stock artifacts in `predictor\models`. Until those files exist,
`/rdkit/api/retrosynthesis/predict` returns `not_configured` and states that
AiZynthFinder is unavailable and only RECAP is available. The existing
`/rdkit/api/retrosynthesis` endpoint remains the rule-based RECAP endpoint.
The adapter is exposed at `http://localhost:8000/health`; without model files it
returns `not_configured`, which is an expected healthy state.

## External services and data

Some operations use external services, including PubChem, the Cactus/NCI resolver, KEGG, Rhea, UniProt and ChEBI. Network access, service availability, rate limits, database updates and cached responses can affect results. External data remains subject to the terms and accuracy of its original provider.

The repository does not contain a general experimental NMR or MS spectral archive. NMR and MS outputs described above are calculated results.

## Testing and audit documentation

Tests are located in `tests/`. Scientific and technical audit material is located in `tests/API/`, including reports for stereochemistry, NMR, MS1 and the general audit process.

Passing tests demonstrate the behavior covered by those tests. They do not establish complete chemical coverage, universal scientific accuracy, experimental validation or safety.

## License

This project is released under the **Do What The Fuck You Want To Public License, Version 2 (WTFPL v2)**. See [`LICENSE.md`](LICENSE.md).

Third-party libraries, bundled frontend components and external databases may have separate licenses or terms. Those terms remain applicable to the corresponding components and data.
