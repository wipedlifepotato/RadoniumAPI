# RadoniumAPI

RadoniumAPI is a FastAPI application for SMILES based molecular analysis, cheminformatics, selected spectroscopy calculations, and evidence aware biochemical lookups. It serves a browser client and a JSON API.

The project combines deterministic structure calculations, rule based estimates, heuristic predictions, and data retrieved from external services. These outputs have different scientific meanings. A result returned by the API is not automatically an experimental measurement or a validated clinical, toxicological, or biochemical conclusion.

## Current status

The application is an actively developed research and engineering project. The implemented features are usable for structure exploration and API integration, with limitations described below.

The MS1 corrective phase is complete. It corrected isotope pattern generation and error classification while preserving the existing public response shape. MS1 remains a limited neutral species isotope pattern feature; it is not a complete mass spectrometry platform.

The biochemical subsystem is implemented as an evidence aware integration layer, but its network results are incomplete and depend on the availability, coverage, and current contents of external databases. It does not represent a complete experimentally verified metabolic network.

## Features

### Molecular analysis

- RDKit molecular formula, molecular weight, exact mass, LogP, TPSA, hydrogen bond donors and acceptors, rotatable bonds, ring counts, fraction sp3, stereocenter counts, and other descriptors.
- QED, Lipinski rule checks, and an RDKit SA Score when available in the installed RDKit build.
- SMARTS based functional group detection with atom indices and counts.
- SMILES validation with canonicalization, basic syntax and sanitization diagnostics, and warnings for large or high property structures.
- InChI and InChIKey conversion, name lookup through PubChem, similarity by Morgan fingerprints and Tanimoto similarity, substructure search, molecule comparison, clustering, tautomer and scaffold utilities.
- Hybridization, formal charge, lone pair, p orbital, pi electron, ring system, RDKit aromaticity, and approximate Hückel analysis.

These molecular properties are algorithmic results from RDKit or related local libraries. They are not measurements. QED and Lipinski are drug likeness heuristics or rules; they do not establish efficacy or safety. SA Score is a synthetic accessibility estimate, not a synthesis plan or a laboratory assessment.

### pKa

`GET /rdkit/api/pka` applies fixed structural heuristics to recognized environments including carboxylic acids, phenols, aliphatic amines, anilines, thiols, and sulfonic acids. It returns representative estimated values for those patterns. It is not a general pKa solver and is not experimentally validated by this project. Solvent, temperature, ionic strength, tautomerism, intramolecular interactions, and unusual chemical environments are not comprehensively modeled.

### NMR prediction

`GET /rdkit/api/nmr` returns heuristic 1H and 13C chemical shift ranges. The implementation uses RDKit structure information, approximate environment rules, canonical atom ranks for equivalent sites, and an n + 1 style multiplicity estimate. Equivalent proton groups are combined and equivalent carbon environments are represented once.

The endpoint is a calculated estimate, not an experimental spectrum and not an ML model. It does not provide measured peak positions, line widths, or J coupling constants. Exchangeable OH and NH protons are generally omitted except for the carboxylic acid case. Ranges are approximate and unusual environments may be unsupported or unreliable. The audit documents the scope in [`tests/API/nmr/SPEC.md`](tests/API/nmr/SPEC.md) and [`tests/API/nmr/NMR_PREDICTOR_RESEARCH.md`](tests/API/nmr/NMR_PREDICTOR_RESEARCH.md).

### Mass spectrometry: MS1 isotope patterns

`GET /rdkit/api/ms` calculates a theoretical isotope pattern from a molecular structure. The current implementation uses PyOpenMS `FineIsotopePatternGenerator(1e-6, False)` and real isotope masses. The `False` setting selects the stable configuration used by this project; the total probability mode is not used because it was unstable for some formulas in the audited PyOpenMS version.

The supported use case is a neutral molecular formula within the implementation's formula and library scope. The endpoint returns the existing fields `smiles`, `exact_mass`, `molecular_formula`, and `isotope_pattern`. `exact_mass` retains its monoisotopic mass meaning.

Molecules with a non-zero net formal charge are explicitly rejected with HTTP 400. Zwitterions and salts whose summed formal charge is zero can pass the structural charge check. A neutral salt may therefore be represented as one combined neutral formula; this is not an ion-by-ion treatment of a salt.

MS1 limitations:

- Charged molecular species are not currently supported; they are rejected rather than assigned a fictitious neutral result.
- Adducts such as `[M+H]+`, `[M-H]-`, and `[M+Na]+` are not implemented.
- Ionic m/z calculation, ionization mode, and charge state handling are not implemented.
- The existing `m_z` peak field has unresolved public semantic limitations for a neutral calculation, and the browser label has not been changed.
- `exact_mass` and the first isotope peak are different quantities for elements such as B, Li, Fe, U, and Sn. The current response has no separate field that resolves this distinction.
- mzML, mzXML, MS/MS, MSP, MGF reading, peak picking, deisotoping, fragment annotation, and spectral library matching are not implemented by this application. The presence of corresponding PyOpenMS classes does not mean that the application supports those workflows.

The Phase 2.1 audit reported 31 MS API tests passing and 383 full-suite tests passing with 10 skipped. Mutation testing against the pre-fix baseline detected the targeted regressions. These results support the tested software behavior; they do not constitute universal mass accuracy, experimental validation, or proof that the whole MS1 domain is scientifically complete. See [`tests/API/ms/MS_PREDICTOR_RESEARCH.md`](tests/API/ms/MS_PREDICTOR_RESEARCH.md).

### Toxicity and ADMET related functionality

The application exposes two different kinds of toxicity information:

- RDKit Brenk and PAINS FilterCatalog alerts are structural alerts and rule based flags. They are not comprehensive toxicity predictions.
- PubChem lookup retrieves a compound identifier and available GHS hazard statements through the PubChem PUG REST service. Results may be cached in SQLite and may be absent or incomplete when PubChem has no matching record or no GHS classification.

The combined endpoint reports both sources. It must not be interpreted as a complete ADMET model, regulatory classification, exposure assessment, or safety determination. Novel compounds and concentration dependent hazards require independent review.

### Retrosynthesis and reactions

`GET /rdkit/api/retrosynthesis` applies RDKit RECAP bond cleavage rules and returns terminal fragments from the decomposition tree. This is rule based fragmentation, not comprehensive retrosynthetic planning, reaction prediction, reagent selection, route ranking, or laboratory validation.

`GET /rdkit/api/reaction` applies a caller supplied reaction SMARTS/SMIRKS pattern with RDKit and returns sanitized products. The result depends on the supplied transformation and does not claim that the reaction is experimentally feasible.

### Geometry and visualization

- 2D molecule rendering, highlighted rendering, SVG export, and browser drawing through the static client.
- 3D embedding with RDKit ETKDG and MMFF or UFF optimization, with SDF, MOL, and PDB output.
- Multiple conformer generation with ETKDG and force field energy ranking.
- Ring conformation analysis with approximate Cremer–Pople style parameters. The endpoint itself warns that the calculation is approximate; values should not be treated as experimental geometry.
- Interactive 3D display uses the bundled 3Dmol.js client library.

Conformer energies and generated coordinates are model outputs. They do not establish the global minimum energy structure or an experimentally observed conformation.

### Inorganic chemistry and periodic table

The inorganic API uses `molmass` for element and formula data and RDKit for structure based operations where applicable. It provides formula and molar mass utilities, element information, oxidation state related calculations, and inorganic analysis endpoints. The browser exposes an interactive periodic table at `/periodatic_table`. The UI includes element categories and descriptive fields; critical toxicity and bioavailability interpretations should be checked against authoritative sources.

### Biochemistry

The biochemistry API is mounted under `/api/biochemistry` and supports compound and reaction identification, known pathway lookup, reaction balance reports, network statistics and topology, organism specific builds, exports, and flux balance analysis endpoints.

The subsystem integrates the following sources through cached adapters:

| Source | Use in this project |
| --- | --- |
| KEGG | Compound, reaction, reference pathway, and module records |
| Rhea | Curated reaction records, equations, directions, and compound links through SPARQL and curated TSV releases |
| UniProt | Protein and enzyme records, catalytic activity claims, physiological reaction annotations, and ECO evidence codes |
| ChEBI | Chemical entity records, chemical data, roles, and ontology classification |

Responses carry source status, retrieval times, record identifiers, URLs, limitations, and provenance where available. The cache can return stale data after a source failure, and source availability can be controlled with `BIOCHEM_OFFLINE` and `BIOCHEM_SOURCES`.

The implementation distinguishes database curated evidence, experimentally confirmed evidence attached to a concrete claim, model predictions, hypothetical statements, unknown status, and structure identity. An identified compound is not evidence that a pathway occurs in a particular organism. Reference pathway direction is not automatically physiological flux direction. Organism associations may be direct annotations, UniProt supported, reference only, or inferred. Stoichiometric balance checks are local consistency checks and do not prove biological operation.

Coverage is limited by the external records returned for each query and by the adapters' supported capabilities. FBA and network analysis operate on the assembled, potentially incomplete network. They are computational analyses of that input and not measurements of cellular flux.

## Architecture

- `app.py` creates the FastAPI application, exposes the general `/api` routes, mounts the feature routers and serves the browser client.
- `rdkit_router.py` contains the main RDKit analysis endpoints under `/rdkit/api`.
- `inorg_router.py` contains the inorganic chemistry API under `/inorg/api`.
- `polarity.py` contains the SMILES driven polarity and solubility analysis under `/polarity`.
- `biochemistry/` contains source adapters, provenance models, reaction and structure handling, pathway and network analysis, organism workflows, and FBA services.
- `database.py` provides SQLAlchemy sessions and SQLite backed application caches.
- `StaticFiles/` contains the browser pages and bundled frontend assets.

FastAPI documentation is available at `/docs` and `/redoc` when the server is running. The application currently adds router routes directly in `app.py`; this is part of the existing implementation.

## API overview

The principal route groups are:

| Prefix or route | Scope |
| --- | --- |
| `/rdkit/api` | Molecular properties, descriptors, pKa, NMR, MS1 isotope patterns, reactions, visualization, stereoisomers, conformers, toxicity alerts, and RECAP |
| `/inorg/api` | Inorganic formula, element, and related calculations |
| `/polarity` | Polarity and solubility related structural analysis |
| `/api/biochemistry` | External source lookup, pathways, reactions, organism networks, provenance, and FBA |
| `/api` | Similarity, conversion, naming, rendering, PubChem lookup, and cached toxicity endpoints |
| `/docs`, `/redoc` | OpenAPI documentation |

The OpenAPI document served by the running application is the authoritative route and schema reference. Query parameter names and response shapes should be checked there before client integration.

## Installation

The repository targets Python 3.13 in the supplied Dockerfile. A local installation can be created with:

```bash
python3 -m venv venv
source venv/bin/activate
python3 -m pip install -r reqs.txt
python3 main.py
```

`reqs.txt` lists RDKit, molmass, uvicorn, FastAPI, PySocks, pydantic, PyOpenMS, httpx, and networkx. The application also imports SQLAlchemy and NumPy; the Dockerfile installs those two packages explicitly in addition to `reqs.txt`. Dependency versions are not pinned in the repository dependency file, so results can vary across library versions.

## Configuration and running

The default server is `127.0.0.1:1235` with SQLite cache URL `sqlite:///cache.db`. `config.ini` can set:

```ini
[server]
host = 127.0.0.1
port = 1235
proxy =

[database]
url = sqlite:///cache.db
```

Command line options override corresponding configuration values:

```text
--host HOST   bind address
--port PORT   port
--socks HOST:PORT   SOCKS proxy address
--db URL      SQLAlchemy database URL
```

Run the application with `python3 main.py`. It initializes the configured database, applies the proxy setting to the relevant routers, and starts Uvicorn without reload mode. The main browser client is at `http://localhost:1235/`; the periodic table is at `http://localhost:1235/periodatic_table`; the biochemical client is at `http://localhost:1235/biochemistry`.

Optional `.env` configuration is represented by [`.env.example`](.env.example). `RADONIUM_LOCALES_DIR` selects the locales directory and defaults to `/app/locales` in the container. Biochemistry also recognizes `BIOCHEM_OFFLINE=1` and `BIOCHEM_SOURCES` as described above.

## Docker

The supplied Docker configuration builds a Python 3.13 slim image, installs `reqs.txt` plus SQLAlchemy and NumPy, exposes port 1235, and starts `main.py` on `0.0.0.0`.

```bash
docker compose up --build
```

The compose service maps host port 1235 to container port 1235 and passes the optional `.env` file. It starts the application with `sqlite:////app/cache.db`. The compose file does not declare a persistent volume, so production deployments should explicitly plan persistence for the SQLite database if it is required.

There is no Nginx configuration or systemd unit in this repository. A reverse proxy or service manager may be added by an operator, but those deployment files are outside the verified project configuration.

## Data, caches, and external services

Local SQLite storage is used for application caches, name and toxicity lookups, and biochemical source records. External requests include PubChem, KEGG, Rhea, UniProt, ChEBI, and the Cactus/NCI resolver for the InChIKey lookup route. Availability, rate limits, record changes, network configuration, and stale cache entries can affect responses.

The project does not bundle experimental NMR or MS spectra. The NMR and MS endpoints described above return calculated or heuristic results. Biochemical records are external curated data accessed through adapters; their provenance is exposed per claim where implemented.

## Testing and validation

The repository contains unit, API, and audit material under `tests/`. The reported Phase 2.1 verification was:

```text
MS API tests: 31 passed, 2 warnings
Full suite: 383 passed, 10 skipped, 2 warnings
```

These are reported audit results for the corrective MS1 phase. They should not be read as a fresh run in every environment or as scientific validation of every module. Passing software tests demonstrates tested behavior against the selected assertions; it does not establish experimental accuracy, complete chemical coverage, or production readiness.

The scientific audit records are available in [`tests/API/`](tests/API/), including the MS1 and NMR research reports and the general audit findings. No experimental spectrum benchmark is claimed by this README.

## Known limitations

- Results depend on RDKit, PyOpenMS, molmass, FastAPI, and other unpinned dependency versions.
- SMILES parsing and formula generation do not provide a universal representation of every chemical or ionic species.
- pKa, NMR, polarity, ring geometry, toxicity alerts, SA Score, and related estimates have the scope and assumptions of their implemented rules or models.
- PubChem GHS data and biochemical source data can be missing, stale, or unavailable.
- Biochemical pathway and organism networks are assembled from available records and do not prove in vivo activity or flux.
- MS1 is restricted to the documented neutral species workflow. It does not implement ionic m/z, adducts, raw file processing, or MS/MS.
- The application has no claim of clinical, regulatory, toxicological, diagnostic, or experimental measurement validity.

## License

See [`LICENSE.md`](LICENSE.md) for the repository license.
