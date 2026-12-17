"""
API Router for Target Prediction Engine.
"""

from fastapi import APIRouter, HTTPException, Query, Depends
from fastapi.responses import JSONResponse
from typing import Dict, List, Optional, Any
import logging
from datetime import datetime

from .target_prediction import TargetPredictionEngine, TargetPredictionResult
from .models import EvidenceStatus, SourceName

router = APIRouter(prefix="/api/targets", tags=["target_prediction"])

# Global engine instance
_target_engine: Optional[TargetPredictionEngine] = None


def get_target_engine() -> TargetPredictionEngine:
    """Get or create the target prediction engine."""
    global _target_engine
    if _target_engine is None:
        _target_engine = TargetPredictionEngine()
    return _target_engine


@router.on_event("startup")
async def startup_event():
    """Initialize the target prediction engine on startup."""
    global _target_engine
    _target_engine = TargetPredictionEngine()
    logging.info("Target prediction engine initialized")


@router.get("/predict")
async def predict_targets(
    smiles: str = Query(..., description="SMILES string of the compound"),
    organism: str = Query("Homo sapiens", description="Organism name"),
    max_targets: int = Query(10, description="Maximum number of targets to return"),
    include_features: bool = Query(False, description="Include molecular features in response"),
    engine: TargetPredictionEngine = Depends(get_target_engine)
) -> Dict[str, Any]:
    """
    Predict potential molecular targets for a given compound.
    
    Args:
        smiles: SMILES string of the compound
        organism: Organism name (default: Homo sapiens)
        max_targets: Maximum number of targets to return
        include_features: Whether to include molecular features in response
        engine: Target prediction engine instance
    
    Returns:
        Dictionary containing prediction results
    """
    try:
        # Validate input
        if not smiles or not smiles.strip():
            raise HTTPException(status_code=400, detail="SMILES string is required")
        
        # Perform prediction
        result: TargetPredictionResult = engine.predict_targets(
            smiles=smiles.strip(),
            organism=organism,
            max_targets=max_targets
        )
        
        # Convert to dictionary
        response = {
            "query_compound": result.query_compound,
            "query_smiles": result.query_smiles,
            "timestamp": result.timestamp.isoformat(),
            "processing_time": result.processing_time,
            "summary": {
                "total_predictions": result.total_predictions,
                "high_confidence_targets": result.high_confidence_targets,
                "medium_confidence_targets": result.medium_confidence_targets,
                "low_confidence_targets": result.low_confidence_targets
            },
            "targets": []
        }
        
        # Add target information
        for target in result.targets:
            target_dict = {
                "target_id": target.target_id,
                "target_name": target.target_name,
                "target_type": target.target_type,
                "organism": target.organism,
                "similarity_score": target.similarity_score,
                "prediction_confidence": target.prediction_confidence,
                "interaction_type": target.interaction_type,
                "known_ligands": target.known_ligands,
                "evidence": [
                    {
                        "source": evidence.source.value,
                        "record_id": evidence.record_id,
                        "url": evidence.url,
                        "field": evidence.field,
                        "claim": evidence.claim,
                        "method": evidence.method,
                        "retrieved_at": evidence.retrieved_at.isoformat(),
                        "limitations": evidence.limitations
                    }
                    for evidence in target.evidence
                ],
                "limitations": target.limitations
            }
            
            # Add features if requested
            if include_features and target.features:
                target_dict["features"] = {
                    "molecular_weight": target.features.molecular_weight,
                    "logp": target.features.logp,
                    "tpsa": target.features.tpsa,
                    "num_hbd": target.features.num_hbd,
                    "num_hba": target.features.num_hba,
                    "num_rotatable_bonds": target.features.num_rotatable_bonds,
                    "num_aromatic_rings": target.features.num_aromatic_rings,
                    "charge": target.features.charge,
                    "num_rings": target.features.num_rings,
                    "complexity": target.features.complexity
                }
            
            response["targets"].append(target_dict)
        
        return response
    
    except HTTPException:
        raise
    except ValueError as e:
        raise HTTPException(status_code=400, detail=str(e))
    except Exception as e:
        logging.error(f"Error in target prediction: {str(e)}")
        raise HTTPException(status_code=500, detail=f"Prediction failed: {str(e)}")


@router.get("/target/{target_id}")
async def get_target_details(
    target_id: str,
    engine: TargetPredictionEngine = Depends(get_target_engine)
) -> Dict[str, Any]:
    """
    Get detailed information about a specific target.
    
    Args:
        target_id: Target identifier (e.g., UniProt ID)
        engine: Target prediction engine instance
    
    Returns:
        Dictionary containing target details
    """
    try:
        details = engine.get_target_details(target_id)
        
        if details is None:
            raise HTTPException(status_code=404, detail=f"Target {target_id} not found")
        
        return {
            "target_id": target_id,
            "details": details,
            "timestamp": datetime.now().isoformat()
        }
    
    except HTTPException:
        raise
    except Exception as e:
        logging.error(f"Error getting target details: {str(e)}")
        raise HTTPException(status_code=500, detail=f"Failed to get target details: {str(e)}")


@router.get("/compound/{compound_id}/interactions")
async def get_compound_interactions(
    compound_id: str,
    engine: TargetPredictionEngine = Depends(get_target_engine)
) -> Dict[str, Any]:
    """
    Get known interactions for a specific compound.
    
    Args:
        compound_id: Compound identifier (e.g., DrugBank ID)
        engine: Target prediction engine instance
    
    Returns:
        Dictionary containing compound interactions
    """
    try:
        interactions = engine.get_known_interactions(compound_id)
        
        return {
            "compound_id": compound_id,
            "interactions": interactions,
            "timestamp": datetime.now().isoformat()
        }
    
    except Exception as e:
        logging.error(f"Error getting compound interactions: {str(e)}")
        raise HTTPException(status_code=500, detail=f"Failed to get compound interactions: {str(e)}")


@router.get("/status")
async def get_status(
    engine: TargetPredictionEngine = Depends(get_target_engine)
) -> Dict[str, Any]:
    """
    Get the status of the target prediction engine.
    
    Args:
        engine: Target prediction engine instance
    
    Returns:
        Dictionary containing engine status
    """
    try:
        return {
            "status": "ready",
            "timestamp": datetime.now().isoformat(),
            "target_database_size": len(engine.target_database),
            "known_interactions_size": len(engine.known_interactions),
            "models_loaded": list(engine.models.keys()),
            "cache_size": len(engine.fingerprint_cache)
        }
    
    except Exception as e:
        logging.error(f"Error getting engine status: {str(e)}")
        raise HTTPException(status_code=500, detail=f"Failed to get engine status: {str(e)}")


@router.get("/health")
async def health_check() -> Dict[str, str]:
    """
    Health check endpoint.
    
    Returns:
        Dictionary containing health status
    """
    return {"status": "healthy", "timestamp": datetime.now().isoformat()}


@router.post("/reset")
async def reset_engine(
    engine: TargetPredictionEngine = Depends(get_target_engine)
) -> Dict[str, str]:
    """
    Reset the target prediction engine.
    
    Args:
        engine: Target prediction engine instance
    
    Returns:
        Dictionary containing reset confirmation
    """
    try:
        global _target_engine
        _target_engine = TargetPredictionEngine()
        
        return {
            "status": "reset",
            "message": "Target prediction engine has been reset",
            "timestamp": datetime.now().isoformat()
        }
    
    except Exception as e:
        logging.error(f"Error resetting engine: {str(e)}")
        raise HTTPException(status_code=500, detail=f"Failed to reset engine: {str(e)}")


# Note: Exception handlers should be added to the FastAPI app, not the router