"""
API Router for Xenobiotic Metabolism Prediction.

This module provides REST API endpoints for predicting metabolic pathways
and biotransformations of xenobiotic compounds.
"""

from fastapi import APIRouter, HTTPException, Query, Depends
from fastapi.responses import JSONResponse
from typing import Dict, List, Optional, Any
import logging
from datetime import datetime

from .xenobiotic_metabolism import XenobioticMetabolismEngine, XenobioticMetabolismResult, MetabolicPathway

router = APIRouter(prefix="/api/xenobiotic", tags=["xenobiotic_metabolism"])

# Global engine instance
_xenobiotic_engine: Optional[XenobioticMetabolismEngine] = None


def get_xenobiotic_engine() -> XenobioticMetabolismEngine:
    """Get or create the xenobiotic metabolism engine."""
    global _xenobiotic_engine
    if _xenobiotic_engine is None:
        _xenobiotic_engine = XenobioticMetabolismEngine()
        logging.info("Xenobiotic metabolism engine initialized")
    return _xenobiotic_engine


@router.on_event("startup")
async def startup_event():
    """Initialize the xenobiotic metabolism engine on startup."""
    get_xenobiotic_engine()
    logging.info("Xenobiotic metabolism engine startup complete")


@router.get("/predict")
async def predict_xenobiotic_metabolism(
    smiles: str = Query(..., description="SMILES string of the compound"),
    organism: str = Query("Homo sapiens", description="Organism for metabolism prediction"),
    tissue: str = Query("liver", description="Tissue for metabolism prediction")
) -> Dict[str, Any]:
    """
    Predict metabolic pathways for a xenobiotic compound.
    
    Args:
        smiles: SMILES string of the compound to analyze
        organism: Organism for metabolism prediction (default: Homo sapiens)
        tissue: Tissue for metabolism prediction (default: liver)
    
    Returns:
        Dictionary containing prediction results with metabolites, pathways,
        and metabolic stability information
    """
    try:
        if not smiles or not smiles.strip():
            raise HTTPException(status_code=400, detail="SMILES string is required")

        engine = get_xenobiotic_engine()
        
        # Perform prediction
        result: XenobioticMetabolismResult = engine.predict_metabolism(
            smiles=smiles.strip(),
            organism=organism,
            tissue=tissue
        )
        
        # Format response
        response = {
            "query_compound": result.query_compound,
            "query_smiles": result.query_smiles,
            "timestamp": result.timestamp.isoformat(),
            "summary": {
                "total_metabolites": result.total_metabolites,
                "high_risk_metabolites": result.high_risk_metabolites,
                "metabolic_stability_score": result.metabolic_stability_score,
                "bioactivation_potential": result.bioactivation_potential,
                "processing_time": result.processing_time,
                "prediction_confidence": {
                    "high": result.high_confidence_predictions,
                    "medium": result.medium_confidence_predictions,
                    "low": result.low_confidence_predictions
                }
            },
            "pathways": []
        }
        
        # Add pathway information
        for pathway in result.pathways:
            pathway_data = {
                "pathway_probability": pathway.pathway_probability,
                "primary_enzymes": pathway.primary_enzymes,
                "phase1_transformations": pathway.phase1_transformations,
                "phase2_transformations": pathway.phase2_transformations,
                "phase3_transformations": pathway.phase3_transformations,
                "bioactivation_score": pathway.bioactivation_score,
                "clearance_estimate": pathway.clearance_estimate,
                "tissue_specificity": pathway.tissue_specificity,
                "metabolites": []
            }
            
            # Add metabolite information
            for metabolite in pathway.metabolites:
                metabolite_data = {
                    "smiles": metabolite.smiles,
                    "molecular_weight": metabolite.molecular_weight,
                    "transformation_type": metabolite.transformation_type,
                    "enzymes": metabolite.enzymes,
                    "bioactivation_risk": metabolite.bioactivation_risk,
                    "reactivity_alerts": metabolite.reactivity_alerts,
                    "evidence_count": len(metabolite.evidence)
                }
                pathway_data["metabolites"].append(metabolite_data)
            
            response["pathways"].append(pathway_data)
        
        # Add primary clearance pathways
        response["primary_clearance_pathways"] = result.primary_clearance_pathways
        
        return response
        
    except HTTPException:
        raise
    except ValueError as e:
        raise HTTPException(status_code=400, detail=str(e))
    except Exception as e:
        logging.error(f"Error in xenobiotic metabolism prediction: {str(e)}")
        raise HTTPException(status_code=500, detail=f"Prediction failed: {str(e)}")


@router.get("/enzymes")
async def get_enzyme_info(
    enzyme_id: str = Query(..., description="Enzyme identifier (e.g., CYP3A4)"),
    organism: str = Query("Homo sapiens", description="Organism for enzyme information")
) -> Dict[str, Any]:
    """
    Get detailed information about a specific enzyme.
    
    Args:
        enzyme_id: Identifier of the enzyme (e.g., CYP3A4)
        organism: Organism for enzyme information (default: Homo sapiens)
    
    Returns:
        Dictionary containing enzyme information including substrates,
        inhibitors, inducers, and expression levels
    """
    try:
        engine = get_xenobiotic_engine()
        
        enzyme_info = engine.get_enzyme_info(enzyme_id)
        if enzyme_info is None:
            raise HTTPException(status_code=404, detail=f"Enzyme {enzyme_id} not found")
        
        response = {
            "enzyme_id": enzyme_id,
            "organism": organism,
            "timestamp": datetime.now().isoformat(),
            "info": enzyme_info
        }
        
        return response
        
    except HTTPException:
        raise
    except Exception as e:
        logging.error(f"Error getting enzyme info: {str(e)}")
        raise HTTPException(status_code=500, detail=f"Failed to get enzyme info: {str(e)}")


@router.get("/reactions")
async def get_reaction_patterns(
    phase: Optional[int] = Query(None, description="Filter by metabolic phase (1, 2, or 3)")
) -> Dict[str, Any]:
    """
    Get metabolic reaction patterns.
    
    Args:
        phase: Optional filter for metabolic phase (1, 2, or 3)
    
    Returns:
        Dictionary containing reaction patterns with SMARTS patterns
        and associated enzymes
    """
    try:
        engine = get_xenobiotic_engine()
        
        patterns = engine.get_reaction_patterns(phase)
        
        response = {
            "phase_filter": phase,
            "total_patterns": len(patterns),
            "timestamp": datetime.now().isoformat(),
            "patterns": patterns
        }
        
        return response
        
    except Exception as e:
        logging.error(f"Error getting reaction patterns: {str(e)}")
        raise HTTPException(status_code=500, detail=f"Failed to get reaction patterns: {str(e)}")


@router.get("/enzymes/list")
async def list_enzymes(
    family: Optional[str] = Query(None, description="Filter by enzyme family (e.g., CYP450, UGT)"),
    organism: str = Query("Homo sapiens", description="Organism for enzyme listing")
) -> Dict[str, Any]:
    """
    List available enzymes in the database.
    
    Args:
        family: Optional filter for enzyme family
        organism: Organism for enzyme listing (default: Homo sapiens)
    
    Returns:
        Dictionary containing list of enzymes with basic information
    """
    try:
        engine = get_xenobiotic_engine()
        
        enzymes = []
        for enzyme_id, enzyme_info in engine.enzyme_database.items():
            if family is None or family.lower() in enzyme_info.get("family", "").lower():
                enzymes.append({
                    "id": enzyme_id,
                    "name": enzyme_info["name"],
                    "family": enzyme_info["family"]
                })
        
        response = {
            "organism": organism,
            "family_filter": family,
            "total_enzymes": len(enzymes),
            "timestamp": datetime.now().isoformat(),
            "enzymes": enzymes
        }
        
        return response
        
    except Exception as e:
        logging.error(f"Error listing enzymes: {str(e)}")
        raise HTTPException(status_code=500, detail=f"Failed to list enzymes: {str(e)}")


@router.post("/reset")
async def reset_engine() -> Dict[str, Any]:
    """
    Reset the xenobiotic metabolism engine.
    
    This clears the cache and reinitializes the engine.
    """
    try:
        global _xenobiotic_engine
        _xenobiotic_engine = None
        get_xenobiotic_engine()  # Reinitialize
        
        return {
            "message": "Xenobiotic metabolism engine has been reset",
            "timestamp": datetime.now().isoformat()
        }
        
    except Exception as e:
        logging.error(f"Error resetting engine: {str(e)}")
        raise HTTPException(status_code=500, detail=f"Failed to reset engine: {str(e)}")


# Exception handlers belong on the FastAPI app, not APIRouter.