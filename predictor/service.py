"""Optional retrosynthesis service boundary.

The service is intentionally explicit when model artifacts are absent. A
language model or RECAP fragmentation must not be presented as a trained
chemical route predictor.
"""
import os
import threading
import time
from typing import Any

from fastapi import FastAPI, HTTPException
from pydantic import BaseModel, Field

app = FastAPI(title="Radonium retrosynthesis predictor", version="0.1.0")
_finder = None
_finder_error = None
_finder_lock = threading.Lock()


class PredictRequest(BaseModel):
    smiles: str = Field(..., min_length=1, max_length=10000)
    max_routes: int = Field(3, ge=1, le=10)
    max_depth: int = Field(5, ge=1, le=10)
    time_limit_seconds: int = Field(60, ge=1, le=300)
    stock: str = Field("default", min_length=1, max_length=100)


def _get_finder():
    """Load the configured AiZynthFinder once, on the first real request."""
    global _finder, _finder_error
    if _finder is not None or _finder_error is not None:
        return _finder
    with _finder_lock:
        if _finder is not None or _finder_error is not None:
            return _finder
        config_path = os.getenv("AIZYNTH_CONFIG", "/models/config.yml")
        if not os.path.isfile(config_path):
            _finder_error = f"Configuration is missing: {config_path}"
            return None
        try:
            from aizynthfinder import AiZynthFinder
            _finder = AiZynthFinder(configfile=config_path)
        except Exception as exc:
            _finder_error = f"AiZynthFinder initialization failed: {exc}"
    return _finder


def _configuration_status() -> dict[str, Any]:
    config_path = os.getenv("AIZYNTH_CONFIG", "/models/config.yml")
    if _finder_error:
        return {
            "status": "error",
            "engine": "AiZynthFinder",
            "config": config_path,
            "error": _finder_error,
        }
    if not os.path.isfile(config_path):
        return {
            "status": "not_configured",
            "engine": "AiZynthFinder",
            "config": config_path,
            "error": "Configuration and model artifacts are not mounted",
        }
    return {"status": "configured", "engine": "AiZynthFinder", "config": config_path}


@app.get("/health")
def health():
    return _configuration_status()


@app.post("/predict")
def predict(request: PredictRequest):
    started = time.monotonic()
    finder = _get_finder()
    if finder is None:
        raise HTTPException(
            status_code=503,
            detail={
                "code": "predictor_not_configured",
                "message": _finder_error or "Predictor is not configured",
                "required": "Mount a licensed AiZynthFinder config, model, templates and stock under predictor/models.",
            },
        )
    try:
        if request.stock and hasattr(finder.stock, "select"):
            finder.stock.select(request.stock)
        finder.target_smiles = request.smiles
        # AiZynthFinder prepares the search tree when target_smiles is set.
        # Search limits are normally defined by the mounted config.yml; only
        # override fields that exist in the installed engine version.
        search_config = getattr(finder.config, "search", None)
        if search_config is not None:
            if hasattr(search_config, "max_transforms"):
                search_config.max_transforms = request.max_depth
            if hasattr(search_config, "time_limit"):
                search_config.time_limit = request.time_limit_seconds
        finder.tree_search()
        finder.build_routes()
        route_collection = finder.routes
        extracted = list(getattr(route_collection, "dicts", []))[:request.max_routes]
        return {
            "status": "completed" if extracted else "no_route",
            "target_smiles": request.smiles,
            "routes": extracted,
            "diagnostics": {
                "engine": "AiZynthFinder",
                "elapsed_seconds": round(time.monotonic() - started, 3),
                "max_routes": request.max_routes,
                "max_depth": request.max_depth,
                "stock": request.stock,
            },
        }
    except Exception as exc:
        raise HTTPException(status_code=500, detail=f"Prediction failed: {exc}")
