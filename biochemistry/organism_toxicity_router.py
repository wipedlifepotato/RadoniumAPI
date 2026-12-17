"""
API Router for organism-specific toxicity prediction.
"""

from typing import Any, Dict, List, Optional
import logging

from fastapi import APIRouter, Depends, HTTPException, Query

from .organism_toxicity import OrganismToxicityEngine, OrganismToxicityResult

router = APIRouter(prefix="/api/organism-toxicity", tags=["organism_toxicity"])

_engine: Optional[OrganismToxicityEngine] = None


def get_engine() -> OrganismToxicityEngine:
    global _engine
    if _engine is None:
        _engine = OrganismToxicityEngine()
        logging.info("Organism toxicity engine initialized")
    return _engine


@router.on_event("startup")
async def startup_event():
    get_engine()


@router.get("/organisms")
async def list_organisms(engine: OrganismToxicityEngine = Depends(get_engine)) -> Dict[str, Any]:
    organisms = engine.list_organisms()
    return {"count": len(organisms), "organisms": organisms}


@router.get("/predict")
async def predict_organism_toxicity(
    smiles: str = Query(..., description="SMILES string of the compound"),
    organism: str = Query("Homo sapiens", description="Target organism (scientific or common name)"),
    engine: OrganismToxicityEngine = Depends(get_engine),
) -> Dict[str, Any]:
    try:
        if not smiles or not smiles.strip():
            raise HTTPException(status_code=400, detail="SMILES string is required")
        result: OrganismToxicityResult = engine.predict(smiles=smiles.strip(), organism=organism)
        return engine._result_to_dict(result)
    except HTTPException:
        raise
    except ValueError as e:
        raise HTTPException(status_code=400, detail=str(e))
    except Exception as e:
        logging.error(f"Error in organism toxicity prediction: {e}")
        raise HTTPException(status_code=500, detail=f"Prediction failed: {e}")


@router.get("/compare")
async def compare_organism_toxicity(
    smiles: str = Query(..., description="SMILES string of the compound"),
    organisms: Optional[str] = Query(None, description="Comma-separated organisms (scientific/common names). Default: all supported."),
    engine: OrganismToxicityEngine = Depends(get_engine),
) -> Dict[str, Any]:
    try:
        if not smiles or not smiles.strip():
            raise HTTPException(status_code=400, detail="SMILES string is required")
        organism_list = None
        if organisms:
            organism_list = [o.strip() for o in organisms.split(",") if o.strip()]
            if not organism_list:
                raise HTTPException(status_code=400, detail="No valid organisms provided")
        return engine.compare(smiles=smiles.strip(), organisms=organism_list)
    except HTTPException:
        raise
    except ValueError as e:
        raise HTTPException(status_code=400, detail=str(e))
    except Exception as e:
        logging.error(f"Error in organism toxicity comparison: {e}")
        raise HTTPException(status_code=500, detail=f"Comparison failed: {e}")
