import os
import json
import urllib.parse
import urllib.request
import urllib.error
import time
import logging
from fastapi import FastAPI, HTTPException, Query, Depends, Response
from fastapi.middleware.cors import CORSMiddleware
from fastapi.responses import HTMLResponse, RedirectResponse, FileResponse
from fastapi.staticfiles import StaticFiles
from sqlalchemy.orm import Session
from sqlalchemy.exc import IntegrityError
from database import get_db, CachedName, NameToSmilesCache, PubChemToxicityCache
from Molecule import Molecule
from rdkit_router import router as rdkit_router, set_proxy as set_rdkit_proxy
from inorg_router import router as inorg_router, set_proxy as set_inorg_proxy
from polarity import router as polarity_router
from biochemistry.router import router as biochemistry_router
from biochemistry.target_router import router as target_router
from biochemistry.xenobiotic_router import router as xenobiotic_router
from biochemistry.toxicogenomics_router import router as toxicogenomics_router
from biochemistry.organism_toxicity_router import router as organism_toxicity_router
from biochemistry.mechanistic_router import router as mechanistic_router
from middleware import LoggingMiddleware
from i18n import get_text, get_lang
import httpx

from rdkit import Chem
from rdkit import DataStructs
from rdkit.Chem import AllChem, Draw
from rdkit.Chem import Descriptors
from rdkit.Chem import rdMolDescriptors
from rdkit.Chem import inchi  # ИСПРАВЛЕНИЕ: Отдельный импорт для генерации InChI

app = FastAPI(
    title="SMILES API Rdkit",
    description=get_text("app_description"),
    version="2.0.0",
    docs_url="/docs",
    redoc_url="/redoc",
)

# Инициализация БД (создание таблиц при первом запуске)
import database
from database import init_db
if database.SessionLocal is None:  # main.py уже мог инициализировать БД из конфига
    init_db("sqlite:///./chem.db")

# Подключаем расширенный RDKit роутер
# include_router не работает с текущей версией FastAPI — добавляем маршруты вручную
for route in rdkit_router.routes:
    app.routes.append(route)

# Подключаем Inorganic Chemistry роутер
for route in inorg_router.routes:
    app.routes.append(route)

# Подключаем SMILES-driven полярность/растворимость
for route in polarity_router.routes:
    app.routes.append(route)

# Подключаем биохимию известных путей (аддитивно)
for route in biochemistry_router.routes:
    app.routes.append(route)

# Подключаем предсказание мишеней
for route in target_router.routes:
    app.routes.append(route)

# Подключаем предсказание ксенобиотического метаболизма
for route in xenobiotic_router.routes:
    app.routes.append(route)

# Подключаем предсказание токсикогеномики
for route in toxicogenomics_router.routes:
    app.routes.append(route)

# Подключаем предсказание организм-специфичной токсичности
for route in organism_toxicity_router.routes:
    app.routes.append(route)

# Подключаем механистическое / AOP предсказание
for route in mechanistic_router.routes:
    app.routes.append(route)

# ИСПРАВЛЕНИЕ: Создаем директорию, чтобы FastAPI не падал при старте, если ее нет
os.makedirs("StaticFiles", exist_ok=True)

# Раздаём статические файлы из StaticFiles (JSME и др.)
app.mount(
    "/StaticFiles",
    StaticFiles(directory="StaticFiles"),
    name="StaticFiles",
)


@app.get("/", response_class=HTMLResponse, include_in_schema=False)
async def serve_index():
    """Serve the main JSME client at the root path."""
    index_path = os.path.join(
        os.path.dirname(__file__), "StaticFiles", "index_jsme.html"
    )
    if os.path.exists(index_path):
        with open(index_path, "r", encoding="utf-8") as f:
            return f.read()
    return f"<h1>SMILES API Rdkit</h1><p>{get_text('index_not_found')}</p>"

@app.get("/favicon.ico")
async def favicon():
    """Serve the favicon."""
    favicon_path = os.path.join(
        os.path.dirname(__file__), "StaticFiles", "favicon.ico"
    )
    if os.path.exists(favicon_path):
        return FileResponse(favicon_path)
    return Response(status_code=404)


@app.get("/periodatic_table", response_class=HTMLResponse, include_in_schema=False)
async def serve_periodatic_table():
    """Serve the periodic table of the elements."""
    table_path = os.path.join(
        os.path.dirname(__file__), "StaticFiles", "periodic_table.html"
    )
    if os.path.exists(table_path):
        with open(table_path, "r", encoding="utf-8") as f:
            return f.read()
    return f"<h1>{get_text('periodic_table_title')}</h1><p>{get_text('periodic_table_not_found')}</p>"


@app.get("/bohr_system", response_class=HTMLResponse, include_in_schema=False)
async def serve_bohr_system():
    """Historical Thomson–Bohr system: not implemented yet (placeholder + reference image)."""
    return HTMLResponse(
        status_code=501,
        content="""<!doctype html>
<html lang="ru">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>501 — Периодическая система по Томсону и Бору: не реализовано</title>
<style>
body{margin:0;padding:24px;background:#141821;color:#e8e6e1;font:16px Georgia,serif;line-height:1.5}
main{max-width:900px;margin:0 auto;text-align:center}
h1{font-size:26px;font-weight:normal;color:#ff7675}
.reason{margin:18px auto;padding:14px 18px;border:1px solid #6c5b7b;background:#1e2230;border-radius:6px;max-width:720px;color:#d2c6df}
img{max-width:100%;height:auto;margin-top:20px;border:1px solid #4a5264;background:#fff}
a{color:#74b9ff}
</style>
</head>
<body><main>
<h1>501 — Не реализовано</h1>
<p>Периодическая система по Томсону и Бору (<code>/bohr_system</code>) временно отключена.</p>
<p class="reason"><b>Причина (важно): слоп не понимает что от него просят ни одна модель.</b><br>Точная топология связей схемы не восстановлена, поэтому страница намеренно не выдаёт неверную реконструкцию за оригинал.</p>
<p><a href="/periodatic_table">Вернуться к периодической таблице</a></p>
<img src="/StaticFiles/bohr_system_reference.jpg" alt="Периодическая система по Томсону и Бору (фото из учебника)">
</main></body></html>""",
    )


@app.get("/biochemistry", response_class=HTMLResponse, include_in_schema=False)
async def serve_biochemistry():
    """Serve the enhanced biochemistry page."""
    # Try enhanced version first
    biochem_path = os.path.join(
        os.path.dirname(__file__), "StaticFiles", "biochemistry_enhanced.html"
    )
    if os.path.exists(biochem_path):
        with open(biochem_path, "r", encoding="utf-8") as f:
            return f.read()
    
    # Fallback to original
    biochem_path = os.path.join(
        os.path.dirname(__file__), "StaticFiles", "biochemistry.html"
    )
    if os.path.exists(biochem_path):
        with open(biochem_path, "r", encoding="utf-8") as f:
            return f.read()
    
    return (
        f"<h1>{get_text('biochemistry.title')}</h1>"
        f"<p>{get_text('biochemistry.no_pathways')}</p>"
    )


# Add logging middleware
app.add_middleware(LoggingMiddleware)

app.add_middleware(
    CORSMiddleware,
    allow_origins=["*"],
    allow_methods=["*"],
    allow_headers=["*"],
)

PROXY_ADDRESS = "127.0.0.1:9050"


def set_proxy(proxy: str):
    global PROXY_ADDRESS
    PROXY_ADDRESS = proxy
    set_rdkit_proxy(proxy)
    set_inorg_proxy(proxy)


@app.get("/api/similarity")
def calculate_similarity(
    smiles1: str = Query(..., description=get_text("param_smiles1")),
    smiles2: str = Query(..., description=get_text("param_smiles2")),
    lang: str = Depends(get_lang),
):
    try:
        m1 = Molecule(smiles1).m
        m2 = Molecule(smiles2).m

        if m1 is None or m2 is None:
            raise ValueError(get_text("invalid_smiles", lang))

        fp1 = AllChem.GetMorganFingerprintAsBitVect(m1, 2, nBits=2048)
        fp2 = AllChem.GetMorganFingerprintAsBitVect(m2, 2, nBits=2048)

        similarity = DataStructs.TanimotoSimilarity(fp1, fp2)

        return {
            "smiles1": smiles1,
            "smiles2": smiles2,
            "tanimoto_similarity": round(similarity, 4),
        }
    except Exception as e:
        raise HTTPException(status_code=400, detail=str(e))


@app.get("/api/get_3d_sdf")
def get_3d_sdf(
    smiles: str = Query(..., description=get_text("param_smiles")),
    lang: str = Depends(get_lang),
):
    try:
        m = Molecule(smiles)
        if m.m is None:
            raise ValueError(get_text("invalid_smiles", lang))

        mol_3d = Chem.AddHs(m.m)
        res = AllChem.EmbedMolecule(mol_3d, AllChem.ETKDG())
        if res == -1:
            raise ValueError(get_text("failed_to_embed_molecule", lang))
        AllChem.MMFFOptimizeMolecule(mol_3d)

        sdf_block = Chem.MolToMolBlock(mol_3d)
        return Response(content=sdf_block, media_type="chemical/x-mdl-sdfile")
    except Exception as e:
        raise HTTPException(status_code=400, detail=str(e))


@app.get("/api/get_name")
def get_name(
    smiles: str = Query(..., description=get_text("param_smiles_to_name")),
    lang: str = Depends(get_lang),
    db: Session = Depends(get_db),
):
    if not smiles.strip():
        raise HTTPException(status_code=400, detail=get_text("empty_smiles", lang))

    cached_record = db.query(CachedName).filter(CachedName.smiles == smiles).first()
    if cached_record:
        return {"smiles": smiles, "name": cached_record.name}

    safe_smiles = urllib.parse.quote(smiles, safe="")
    target_url = (
        f"https://cactus.nci.nih.gov/chemical/structure/{safe_smiles}/iupac_name"
    )

    try:
        opener = urllib.request.build_opener()
        if PROXY_ADDRESS.strip():
            proxy_host, proxy_port = PROXY_ADDRESS.split(":")
            import socks
            from sockshandler import SocksiPyHandler

            proxy_handler = SocksiPyHandler(socks.SOCKS5, proxy_host, int(proxy_port))
            opener = urllib.request.build_opener(proxy_handler)

        req = urllib.request.Request(target_url, headers={"User-Agent": "Mozilla/5.0"})
        with opener.open(req, timeout=10) as resp:
            name = resp.read().decode("utf-8").strip()
            try:
                new_cache = CachedName(smiles=smiles, name=name)
                db.add(new_cache)
                db.commit()
            except IntegrityError:
                db.rollback()  # Если параллельный поток успел записать раньше — откатываем

            return {"smiles": smiles, "name": name}

    except urllib.error.HTTPError as e:
        db.rollback()
        if e.code == 404:
            raise HTTPException(status_code=404, detail=get_text("name_not_found", lang))
        raise HTTPException(status_code=e.code, detail=str(e))
    except Exception as e:
        db.rollback()
        raise HTTPException(status_code=500, detail=f"{get_text('proxy_request_error', lang)}: {str(e)}")


@app.get("/api/get_chiral")
def getChiralCenters(
    smiles: str = Query(..., description=get_text("param_smiles")),
    lang: str = Depends(get_lang),
):
    try:
        m = Molecule(smiles)
        if m.m is None:
            raise ValueError(get_text("invalid_smiles", lang))

        centers = Chem.FindMolChiralCenters(
            m.m, includeUnassigned=True, useLegacyImplementation=False
        )

        return {"centers": centers, "centers_count": len(centers)}
    except Exception as e:
        raise HTTPException(status_code=400, detail=str(e))


@app.get("/api/get_properties")
def get_properties(
    smiles: str = Query(..., description=get_text("param_smiles")),
    lang: str = Depends(get_lang),
):
    try:
        m = Molecule(smiles)
        if m.m is None:
            raise ValueError(get_text("invalid_smiles", lang))

        mol = m.m

        exact_mass = round(Descriptors.ExactMolWt(mol), 6)

        return {
            "smiles": smiles,
            "formula": rdMolDescriptors.CalcMolFormula(mol),
            "molecular_weight": Descriptors.MolWt(mol),
            "exact_mass": exact_mass,
            "logp": Descriptors.MolLogP(mol),
            "hbd": Descriptors.NumHDonors(mol),
            "hba": Descriptors.NumHAcceptors(mol),
            "tpsa": Descriptors.TPSA(mol),
            "rotatable_bonds": Descriptors.NumRotatableBonds(mol),
        }
    except Exception as e:
        raise HTTPException(status_code=400, detail=str(e))


@app.get("/api/convert")
def convert_smiles(
    smiles: str = Query(..., description=get_text("param_smiles_to_convert")),
    lang: str = Depends(get_lang),
):
    try:
        m = Molecule(smiles)
        if m.m is None:
            return {"valid": False, "error": get_text("invalid_smiles_structure", lang)}

        mol = m.m
        return {
            "valid": True,
            "canonical_smiles": Chem.MolToSmiles(mol, isomericSmiles=False),  # без стереохимии
            "isomeric_smiles": Chem.MolToSmiles(mol, isomericSmiles=True),
            "inchi": inchi.MolToInchi(mol),        # ИСПРАВЛЕНИЕ: Использование подмодуля inchi
            "inchikey": inchi.MolToInchiKey(mol),  # ИСПРАВЛЕНИЕ: Использование подмодуля inchi
        }
    except Exception as e:
        raise HTTPException(status_code=400, detail=str(e))


@app.get("/api/substructure_search")
def substructure_search(
    target_smiles: str = Query(..., description=get_text("param_target_smiles")),
    pattern_smarts: str = Query(..., description=get_text("param_pattern_smarts")),
    lang: str = Depends(get_lang),
):
    try:
        target = Molecule(target_smiles)
        pattern = Chem.MolFromSmarts(pattern_smarts)

        if target.m is None or pattern is None:
            raise ValueError(get_text("invalid_smiles_or_smarts", lang))

        has_substruct = target.m.HasSubstructMatch(pattern)
        matches = target.m.GetSubstructMatches(pattern)

        return {
            "has_match": has_substruct,
            "match_count": len(matches),
            "matched_atom_indices": matches,
        }
    except Exception as e:
        raise HTTPException(status_code=400, detail=str(e))


@app.get("/api/render")
def render(
    smiles: str = Query(..., description=get_text("param_smiles")),
    draw_type: str = Query("just", description=get_text("param_draw_type")),
    highlight_chiral: bool = Query(False, description=get_text("param_highlight_chiral")),
    lang: str = Depends(get_lang),
):
    try:
        m = Molecule(smiles)
        type_map = {
            "just": Molecule.DrawType.JUST,
            "indexes": Molecule.DrawType.INDEXES,
            "charges": Molecule.DrawType.CHARGES,
        }
        selected_type = type_map.get(draw_type.lower(), Molecule.DrawType.JUST)
        mol_obj = m.Get(selected_type)

        highlight_atoms = []
        if highlight_chiral or draw_type.lower() == "chiral":
            chiral_centers = Chem.FindMolChiralCenters(m.m, includeUnassigned=True)
            highlight_atoms = [c[0] for c in chiral_centers]

        if highlight_atoms:
            img = Draw.MolToImage(
                mol_obj,
                size=(500, 500),
                highlightAtoms=highlight_atoms,
                highlightAtomColors={a: (1.0, 0.2, 0.2) for a in highlight_atoms},
            )
            from io import BytesIO
            import base64

            buffer = BytesIO()
            img.save(buffer, format="PNG")
            b64_str = base64.b64encode(buffer.getvalue()).decode("utf-8")
        else:
            b64_str = Molecule.GetB64(mol_obj)

        return {
            "status": "ok",
            "smiles": smiles,
            "type": draw_type,
            "image_base64": b64_str,
            "chiral_centers": highlight_atoms
            if highlight_chiral or draw_type.lower() == "chiral"
            else [],
        }
    except Exception as e:
        raise HTTPException(status_code=400, detail=str(e))


@app.get("/api/name_to_smiles")
def name_to_smiles(
    name: str = Query(..., description=get_text("param_name")),
    lang: str = Depends(get_lang),
    db: Session = Depends(get_db),
):
    """
    Convert a molecule name (IUPAC or trivial) to SMILES.

    Uses the OPSIN API (https://opsin.ch.cam.ac.uk) to convert names to
    SMILES. Falls back to Cactus (NCI/NIH) when that fails. Results are
    cached in SQLite to speed up repeated requests.

    **Parameters:**
    - `name` — molecule name (for example, "Aspirin", "2-acetoxybenzoic acid")
    - `lang` — response language (en, ru, uk, es)

    **Returns:**
    - `name` — original name
    - `smiles` — resulting SMILES
    - `source` — result source ("opsin", "cactus" or "cache")

    **Example request:**
    ```
    GET /api/name_to_smiles?name=Aspirin&lang=en
    ```

    **Example response:**
    ```json
    {
        "name": "Aspirin",
        "smiles": "CC(=O)Oc1ccccc1C(=O)O",
        "source": "opsin"
    }
    ```

    **Note:**
    Repeated requests for the same name are served from the cache.
    """
    if not name.strip():
        raise HTTPException(status_code=400, detail=get_text("empty_name", lang))

    # Проверяем кеш
    cached = db.query(NameToSmilesCache).filter(NameToSmilesCache.name == name).first()
    if cached:
        return {"name": name, "smiles": cached.smiles, "source": "cache"}

    # Пробуем OPSIN API
    try:
        safe_name = urllib.parse.quote(name, safe="")
        target_url = f"https://opsin.ch.cam.ac.uk/opsin/{safe_name}.json"

        opener = urllib.request.build_opener()
        if PROXY_ADDRESS.strip():
            proxy_host, proxy_port = PROXY_ADDRESS.split(":")
            import socks
            from sockshandler import SocksiPyHandler

            proxy_handler = SocksiPyHandler(socks.SOCKS5, proxy_host, int(proxy_port))
            opener = urllib.request.build_opener(proxy_handler)

        req = urllib.request.Request(target_url, headers={"User-Agent": "Mozilla/5.0"})
        with opener.open(req, timeout=10) as resp:
            data = json.loads(resp.read().decode("utf-8"))
            smiles = data.get("smiles", "")

        if smiles:
            # Сохраняем в кеш
            try:
                new_cache = NameToSmilesCache(name=name, smiles=smiles)
                db.add(new_cache)
                db.commit()
            except IntegrityError:
                db.rollback()

            return {"name": name, "smiles": smiles, "source": "opsin"}
    except Exception:
        pass

    # Fallback на Cactus
    try:
        safe_name = urllib.parse.quote(name, safe="")
        target_url = f"https://cactus.nci.nih.gov/chemical/structure/{safe_name}/smiles"

        opener = urllib.request.build_opener()
        if PROXY_ADDRESS.strip():
            proxy_host, proxy_port = PROXY_ADDRESS.split(":")
            import socks
            from sockshandler import SocksiPyHandler

            proxy_handler = SocksiPyHandler(socks.SOCKS5, proxy_host, int(proxy_port))
            opener = urllib.request.build_opener(proxy_handler)

        req = urllib.request.Request(target_url, headers={"User-Agent": "Mozilla/5.0"})
        with opener.open(req, timeout=10) as resp:
            smiles = resp.read().decode("utf-8").strip()

        if smiles:
            try:
                new_cache = NameToSmilesCache(name=name, smiles=smiles)
                db.add(new_cache)
                db.commit()
            except IntegrityError:
                db.rollback()

            return {"name": name, "smiles": smiles, "source": "cactus"}
    except urllib.error.HTTPError as e:
        if e.code == 404:
            raise HTTPException(status_code=404, detail=get_text("name_not_found", lang))
        raise HTTPException(status_code=502, detail=f"{get_text('proxy_request_error', lang)}: {e}")
    except Exception as e:
        raise HTTPException(
            status_code=500,
            detail=f"{get_text('proxy_request_error', lang)}: {str(e)}",
        )

    raise HTTPException(status_code=404, detail=get_text("name_not_found", lang))


# ─────────────────────────────────────────────────────────────────────────────
# PubChem API — Токсикологические данные (GHS Classification)
# ─────────────────────────────────────────────────────────────────────────────

PUBCHEM_SMILES_URL = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/smiles/{smiles}/cids/JSON"
PUBCHEM_VIEW_URL = "https://pubchem.ncbi.nlm.nih.gov/rest/pug_view/data/compound/{cid}/JSON?heading=GHS+Classification"




def extract_ghs_hazards(data: dict) -> list:
    """
    Recursively walk the entire PubChem JSON response
    and collect every unique GHS Hazard Statement string.
    """
    hazards = set()

    def recursive_search(item):
        if isinstance(item, dict):
            if item.get("Name") == "GHS Hazard Statements":
                string_markup = item.get("Value", {}).get("StringWithMarkup", [])
                for entry in string_markup:
                    text = entry.get("String")
                    if text:
                        hazards.add(text)
            for key, value in item.items():
                recursive_search(value)
        elif isinstance(item, list):
            for element in item:
                recursive_search(element)

    recursive_search(data)
    return sorted(list(hazards))


def _get_pubchem_data(url: str, use_proxy: bool = True) -> dict:
    """
    Perform an HTTP GET request to the PubChem API with SOCKS5 proxy support.

    Uses the same approach as the Cactus lookup (PySocks + sockshandler).
    Falls back to a direct connection when the proxy fails.
    """
    import socks
    from sockshandler import SocksiPyHandler
    
    for attempt_proxy in ([True, False] if use_proxy else [False]):
        try:
            if attempt_proxy and PROXY_ADDRESS.strip():
                proxy_host, proxy_port = PROXY_ADDRESS.split(":")
                proxy_handler = SocksiPyHandler(socks.SOCKS5, proxy_host, int(proxy_port))
                opener = urllib.request.build_opener(proxy_handler)
            else:
                opener = urllib.request.build_opener()
            
            req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
            with opener.open(req, timeout=10) as resp:
                return json.loads(resp.read().decode("utf-8"))
        except Exception:
            if attempt_proxy:
                continue  # Пробуем без прокси
            raise
    
    raise HTTPException(status_code=502, detail="PubChem API unavailable")


@app.get("/api/pubchem_toxicity")
def check_toxicity_via_pubchem(
    smiles: str = Query(..., description=get_text("param_smiles_example")),
    lang: str = Depends(get_lang),
    db: Session = Depends(get_db),
):
    """
    Check molecule toxicity through the PubChem API.

    Uses the PubChem PUG REST API to:
    1. Find the CID (Compound ID) by SMILES
    2. Fetch the GHS Classification (Hazard Statements)

    Results are cached in SQLite to speed up repeated requests.

    **Parameters:**
    - `smiles` — molecule SMILES string
    - `lang` — response language (en, ru, uk, es)

    **Returns:**
    - `pubchem_cid` — PubChem Compound ID
    - `high_toxicity_risk` — high-risk flag
    - `hazard_statements` — list of hazard statements
    - `source` — data source ("cache" or "pubchem")

    **Example request:**
    ```
    GET /api/pubchem_toxicity?smiles=CC(=O)Oc1ccccc1C(=O)O&lang=en
    ```
    """
    # Проверяем кеш в БД
    cached = db.query(PubChemToxicityCache).filter(PubChemToxicityCache.smiles == smiles).first()
    if cached:
        return {
            "smiles": smiles,
            "pubchem_cid": cached.pubchem_cid,
            "high_toxicity_risk": cached.high_toxicity_risk == "true",
            "hazard_statements": json.loads(cached.hazard_statements) if cached.hazard_statements else [],
            "source": "cache"
        }
    
    encoded_smiles = urllib.parse.quote(smiles, safe='')
    
    # 1. Получаем CID по SMILES (с прокси/fallback)
    try:
        data = _get_pubchem_data(PUBCHEM_SMILES_URL.format(smiles=encoded_smiles))
    except HTTPException:
        raise
    except Exception as e:
        raise HTTPException(status_code=502, detail=f"PubChem API error: {str(e)}")
    
    cids = data.get("IdentifierList", {}).get("CID", [])
    if not cids:
        raise HTTPException(status_code=404, detail=get_text("pubchem_cid_not_found", lang))
    
    cid = cids[0]

    # 2. Запрашиваем токсикологические предупреждения GHS по CID
    hazards = []
    is_high_risk = False
    ghs_ok = False  # True только если данные реально получены

    try:
        view_data = _get_pubchem_data(PUBCHEM_VIEW_URL.format(cid=cid))
        
        if view_data and "Record" in view_data:
            # Рекурсивно извлекаем все GHS Hazard Statements
            hazards = extract_ghs_hazards(view_data)
            ghs_ok = True
            # Фильтруем ключевые слова острой токсичности
            for msg in hazards:
                if any(w in msg.lower() for w in ["fatal", "toxic", "danger", "poison", "mortal"]):
                    is_high_risk = True
    except urllib.error.HTTPError as e:
        if e.code == 404:  # у соединения нет GHS-раздела — это валидный ответ
            ghs_ok = True
    except Exception:
        pass

    # Сохраняем в кеш БД
    try:
        new_cache = PubChemToxicityCache(
            smiles=smiles,
            pubchem_cid=str(cid),
            high_toxicity_risk="true" if is_high_risk else "false",
            hazard_statements=json.dumps(hazards[:10])
        )
        if ghs_ok:
            db.add(new_cache)
            db.commit()
    except IntegrityError:
        db.rollback()

    return {
        "smiles": smiles,
        "pubchem_cid": cid,
        "high_toxicity_risk": is_high_risk,
        "hazard_statements": hazards[:10],
        "source": "pubchem"
    }


@app.get("/api/combined_toxicity")
def combined_toxicity_assessment(
    smiles: str = Query(..., description=get_text("param_smiles_example")),
    lang: str = Depends(get_lang),
    db: Session = Depends(get_db),
):
    """
    Combined toxicity assessment: RDKit (Brenk/PAINS) + PubChem (GHS).

    Merges results from two sources:
    - RDKit FilterCatalog (Brenk filters, PAINS)
    - PubChem GHS Classification (Hazard Statements)

    **Parameters:**
    - `smiles` — molecule SMILES string
    - `lang` — response language (en, ru, uk, es)

    **Returns:**
    - `rdkit_alerts` — alerts from RDKit
    - `pubchem_ghs` — hazard statements from PubChem
    - `overall_risk` — overall risk estimate (HIGH/MEDIUM/LOW)
    - `high_toxicity_risk` — high-risk flag from PubChem

    **Example request:**
    ```
    GET /api/combined_toxicity?smiles=CC(=O)Oc1ccccc1C(=O)O&lang=en
    ```
    """
    # Получаем данные от RDKit
    m = Molecule(smiles)
    if m.m is None:
        raise HTTPException(status_code=400, detail=get_text("invalid_smiles", lang))
    mol = m.m
    try:

        from rdkit.Chem import FilterCatalog
        params = FilterCatalog.FilterCatalogParams()
        params.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.BRENK)
        params.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.PAINS)
        catalog = FilterCatalog.FilterCatalog(params)
        
        matches = catalog.GetMatches(mol)
        rdkit_alerts = []
        for entry in matches:
            rdkit_alerts.append({
                "name": entry.GetDescription(),
                "heading": entry.GetHeading() if hasattr(entry, 'GetHeading') else "RDKit"
            })
    except Exception:
        rdkit_alerts = []

    # Получаем данные от PubChem (с кешированием)
    pubchem_data = {
        "pubchem_cid": None,
        "high_toxicity_risk": False,
        "hazard_statements": []
    }
    
    # Проверяем кеш в БД
    cached = db.query(PubChemToxicityCache).filter(PubChemToxicityCache.smiles == smiles).first()
    if cached:
        pubchem_data["pubchem_cid"] = cached.pubchem_cid
        pubchem_data["high_toxicity_risk"] = cached.high_toxicity_risk == "true"
        pubchem_data["hazard_statements"] = json.loads(cached.hazard_statements) if cached.hazard_statements else []
    else:
        ghs_ok = False
        encoded_smiles = urllib.parse.quote(smiles, safe='')
        
        try:
            # 1. Получаем CID
            data = _get_pubchem_data(PUBCHEM_SMILES_URL.format(smiles=encoded_smiles))
            cids = data.get("IdentifierList", {}).get("CID", [])
            if cids:
                cid = cids[0]
                pubchem_data["pubchem_cid"] = cid
                
                # 2. Получаем GHS Classification
                try:
                    view_data = _get_pubchem_data(PUBCHEM_VIEW_URL.format(cid=cid))
                    if view_data and "Record" in view_data:
                        # Рекурсивно извлекаем все GHS Hazard Statements
                        pubchem_data["hazard_statements"] = extract_ghs_hazards(view_data)
                        ghs_ok = True
                        # Фильтруем ключевые слова острой токсичности
                        for msg in pubchem_data["hazard_statements"]:
                            if any(w in msg.lower() for w in ["fatal", "toxic", "danger", "poison", "mortal"]):
                                pubchem_data["high_toxicity_risk"] = True
                except urllib.error.HTTPError as e:
                    if e.code == 404:
                        ghs_ok = True
                except Exception:
                    pass
                
                # Сохраняем в кеш БД
                try:
                    new_cache = PubChemToxicityCache(
                        smiles=smiles,
                        pubchem_cid=str(cid),
                        high_toxicity_risk="true" if pubchem_data["high_toxicity_risk"] else "false",
                        hazard_statements=json.dumps(pubchem_data["hazard_statements"][:10])
                    )
                    if ghs_ok:
                        db.add(new_cache)
                        db.commit()
                except IntegrityError:
                    db.rollback()
        except Exception:
            pass

    # Определяем общий риск
    total_alerts = len(rdkit_alerts) + len(pubchem_data["hazard_statements"])
    if pubchem_data["high_toxicity_risk"] or len(rdkit_alerts) >= 2:
        overall_risk = get_text("tox_risk_high", lang)
    elif total_alerts >= 1:
        overall_risk = get_text("tox_risk_medium", lang)
    else:
        overall_risk = get_text("tox_risk_low", lang)

    return {
        "smiles": smiles,
        "overall_risk": overall_risk,
        "total_alerts": total_alerts,
        "rdkit_alerts": rdkit_alerts,
        "pubchem_ghs": pubchem_data,
        "high_toxicity_risk": pubchem_data["high_toxicity_risk"]
    }
