"""Small HTTP adapter around AiZynthFinder.

The model/data files are deliberately mounted at runtime.  This keeps the
main API usable when the optional predictor assets are not installed.
"""
import os
from pathlib import Path

from fastapi import FastAPI, HTTPException
from pydantic import BaseModel

app = FastAPI(title="Radonium AiZynthFinder adapter")
MODEL_DIR = Path(os.getenv("AIZYNTH_MODEL_DIR", "/models"))
CONFIG_FILE = Path(os.getenv("AIZYNTH_CONFIG", str(MODEL_DIR / "config.yml")))


class PredictRequest(BaseModel):
    smiles: str
    expansion_time: int = 30
    max_routes: int = 3


def _finder():
    if not CONFIG_FILE.is_file():
        return None
    try:
        from aizynthfinder import AiZynthFinder
        # AiZynthFinder 4.x accepts the configuration path at construction.
        finder = AiZynthFinder(configfile=str(CONFIG_FILE))
        return finder
    except Exception as exc:
        raise RuntimeError(f"AiZynthFinder initialization failed: {exc}") from exc


@app.get("/health")
def health():
    if not CONFIG_FILE.is_file():
        return {"status": "not_configured", "message": "AiZynthFinder недоступен, доступен только RECAP"}
    try:
        _finder()
    except RuntimeError as exc:
        return {"status": "error", "message": str(exc)}
    return {"status": "ready", "engine": "AiZynthFinder", "config": str(CONFIG_FILE)}


@app.post("/predict")
def predict(request: PredictRequest):
    try:
        finder = _finder()
    except RuntimeError as exc:
        raise HTTPException(status_code=503, detail=str(exc))
    if finder is None:
        return {"status": "not_configured", "message": "AiZynthFinder недоступен, доступен только RECAP", "routes": []}
    try:
        finder.target_smiles = request.smiles
        finder.tree_search()
        routes = finder.routes.dicts()[: request.max_routes]
        return {"status": "ok", "engine": "AiZynthFinder", "routes": routes}
    except Exception as exc:
        # Never fabricate a route when the installed model/API is incomplete.
        raise HTTPException(status_code=500, detail=f"AiZynthFinder prediction failed: {exc}")
