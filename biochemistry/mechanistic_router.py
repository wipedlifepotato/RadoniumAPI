"""
API Router for mechanistic / AOP prediction.
"""

from typing import Any, Dict, Optional
import logging

from fastapi import APIRouter, Depends, HTTPException, Query

from .mechanistic_prediction import MechanisticPredictionEngine, MechanisticResult

router = APIRouter(prefix="/api/mechanistic", tags=["mechanistic_prediction"])

_engine: Optional[MechanisticPredictionEngine] = None


def get_engine() -> MechanisticPredictionEngine:
    global _engine
    if _engine is None:
        _engine = MechanisticPredictionEngine()
        logging.info("Mechanistic prediction engine initialized")
    return _engine


@router.on_event("startup")
async def startup_event():
    get_engine()


@router.get("/alerts")
async def list_alerts(engine: MechanisticPredictionEngine = Depends(get_engine)) -> Dict[str, Any]:
    alerts = engine.list_alerts()
    return {"count": len(alerts), "alerts": alerts}


@router.get("/predict")
async def predict_mechanistic(
    smiles: str = Query(..., description="SMILES string of the compound"),
    engine: MechanisticPredictionEngine = Depends(get_engine),
) -> Dict[str, Any]:
    try:
        if not smiles or not smiles.strip():
            raise HTTPException(status_code=400, detail="SMILES string is required")
        result: MechanisticResult = engine.predict(smiles.strip())
        return engine.to_dict(result)
    except HTTPException:
        raise
    except ValueError as e:
        raise HTTPException(status_code=400, detail=str(e))
    except Exception as e:
        logging.error(f"Error in mechanistic prediction: {e}")
        raise HTTPException(status_code=500, detail=f"Prediction failed: {e}")
