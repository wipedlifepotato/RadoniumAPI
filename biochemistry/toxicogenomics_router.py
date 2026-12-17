"""
API Router for Toxicogenomics Prediction.

This module provides REST API endpoints for predicting toxicogenomic effects
of chemical compounds based on gene expression changes and pathway analysis.
"""

from fastapi import APIRouter, HTTPException, Query, Depends
from fastapi.responses import JSONResponse
from typing import Dict, List, Optional, Any
import logging
from datetime import datetime

from .toxicogenomics import (
    ToxicogenomicsEngine,
    ToxicogenomicResult,
    GeneExpressionChange,
    PathwayEnrichment,
    ToxicogenomicNetwork
)

router = APIRouter(prefix="/api/toxicogenomics", tags=["toxicogenomics"])

# Global engine instance
_toxicogenomics_engine: Optional[ToxicogenomicsEngine] = None


def get_toxicogenomics_engine() -> ToxicogenomicsEngine:
    """Get or create the toxicogenomics engine."""
    global _toxicogenomics_engine
    if _toxicogenomics_engine is None:
        _toxicogenomics_engine = ToxicogenomicsEngine()
        logging.info("Toxicogenomics engine initialized")
    return _toxicogenomics_engine


@router.on_event("startup")
async def startup_event():
    """Initialize the toxicogenomics engine on startup."""
    get_toxicogenomics_engine()
    logging.info("Toxicogenomics engine startup complete")


@router.get("/predict")
async def predict_toxicogenomics(
    smiles: str = Query(..., description="SMILES string of the compound"),
    top_genes: int = Query(20, description="Number of top genes to return"),
    top_pathways: int = Query(10, description="Number of top pathways to return")
) -> Dict[str, Any]:
    """
    Predict complete toxicogenomic profile for a compound.
    
    Args:
        smiles: SMILES string of the compound to analyze
        top_genes: Number of top genes to return (default: 20)
        top_pathways: Number of top pathways to return (default: 10)
    
    Returns:
        Dictionary containing gene expression changes, pathway enrichments,
        toxicogenomic network, and toxicity predictions
    """
    try:
        if not smiles or not smiles.strip():
            raise HTTPException(status_code=400, detail="SMILES string is required")
        engine = get_toxicogenomics_engine()
        
        # Perform prediction
        result: ToxicogenomicResult = engine.predict_toxicogenomics(smiles.strip())
        
        # Format response
        response = {
            "query_compound": result.query_compound,
            "query_smiles": result.query_smiles,
            "timestamp": result.timestamp.isoformat(),
            "summary": {
                "total_genes_affected": result.total_genes_affected,
                "pathways_affected": result.pathways_affected,
                "network_score": result.network_score,
                "processing_time": result.processing_time,
                "prediction_confidence": {
                    "high": result.high_confidence_predictions,
                    "medium": result.medium_confidence_predictions,
                    "low": result.low_confidence_predictions
                },
                "toxicity_predictions": {
                    "carcinogenicity": result.carcinogenicity_prediction,
                    "mutagenicity": result.mutagenicity_prediction,
                    "reproductive_toxicity": result.reproductive_toxicity_prediction
                }
            },
            "gene_expression_changes": [],
            "pathway_enrichments": [],
            "toxicogenomic_network": None
        }
        
        # Add gene expression changes (limit to top_genes)
        for change in result.gene_expression_changes[:top_genes]:
            change_data = {
                "gene_id": change.gene_id,
                "gene_name": change.gene_name,
                "gene_family": change.gene_family,
                "log2_fold_change": change.log2_fold_change,
                "p_value": change.p_value,
                "adjusted_p_value": change.adjusted_p_value,
                "regulation": change.regulation,
                "pathways": change.pathways,
                "biological_processes": change.biological_processes,
                "evidence_count": len(change.evidence)
            }
            response["gene_expression_changes"].append(change_data)
        
        # Add pathway enrichments (limit to top_pathways)
        for enrichment in result.pathway_enrichments[:top_pathways]:
            enrichment_data = {
                "pathway_id": enrichment.pathway_id,
                "pathway_name": enrichment.pathway_name,
                "pathway_category": enrichment.pathway_category,
                "p_value": enrichment.p_value,
                "fold_enrichment": enrichment.fold_enrichment,
                "gene_count": enrichment.gene_count,
                "background_genes": enrichment.background_genes,
                "overlapping_genes": enrichment.overlapping_genes,
                "regulation_direction": enrichment.regulation_direction,
                "significance_level": enrichment.significance_level,
                "evidence_count": len(enrichment.evidence)
            }
            response["pathway_enrichments"].append(enrichment_data)
        
        # Add toxicogenomic network if available
        if result.toxicogenomic_network:
            network = result.toxicogenomic_network
            network_data = {
                "nodes_count": len(network.nodes),
                "edges_count": len(network.edges),
                "network_metrics": network.network_metrics,
                "hub_genes": network.hub_genes,
                "key_regulators": network.key_regulators,
                "evidence_count": len(network.evidence)
            }
            response["toxicogenomic_network"] = network_data
        
        return response
        
    except HTTPException:
        raise
    except ValueError as e:
        raise HTTPException(status_code=400, detail=str(e))
    except Exception as e:
        logging.error(f"Error in toxicogenomic prediction: {str(e)}")
        raise HTTPException(status_code=500, detail=f"Prediction failed: {str(e)}")


@router.get("/genes")
async def get_gene_info(
    gene_id: str = Query(..., description="Gene identifier (e.g., TP53)")
) -> Dict[str, Any]:
    """
    Get detailed information about a specific gene.
    
    Args:
        gene_id: Identifier of the gene (e.g., TP53)
    
    Returns:
        Dictionary containing gene information including functions,
        pathways, and toxicity associations
    """
    try:
        engine = get_toxicogenomics_engine()
        
        gene_info = engine.get_gene_info(gene_id)
        if gene_info is None:
            raise HTTPException(status_code=404, detail=f"Gene {gene_id} not found")
        
        response = {
            "gene_id": gene_id,
            "timestamp": datetime.now().isoformat(),
            "info": gene_info
        }
        
        return response
        
    except HTTPException:
        raise
    except Exception as e:
        logging.error(f"Error getting gene info: {str(e)}")
        raise HTTPException(status_code=500, detail=f"Failed to get gene info: {str(e)}")


@router.get("/pathways")
async def get_pathway_info(
    pathway_id: str = Query(..., description="Pathway identifier (e.g., hsa04110)")
) -> Dict[str, Any]:
    """
    Get detailed information about a specific pathway.
    
    Args:
        pathway_id: Identifier of the pathway (e.g., hsa04110)
    
    Returns:
        Dictionary containing pathway information including genes,
        functions, and category
    """
    try:
        engine = get_toxicogenomics_engine()
        
        pathway_info = engine.get_pathway_info(pathway_id)
        if pathway_info is None:
            raise HTTPException(status_code=404, detail=f"Pathway {pathway_id} not found")
        
        response = {
            "pathway_id": pathway_id,
            "timestamp": datetime.now().isoformat(),
            "info": pathway_info
        }
        
        return response
        
    except HTTPException:
        raise
    except Exception as e:
        logging.error(f"Error getting pathway info: {str(e)}")
        raise HTTPException(status_code=500, detail=f"Failed to get pathway info: {str(e)}")


@router.get("/genes/list")
async def list_genes(
    family: Optional[str] = Query(None, description="Filter by gene family (e.g., Transcription factor)")
) -> Dict[str, Any]:
    """
    List available genes in the database.
    
    Args:
        family: Optional filter for gene family
    
    Returns:
        Dictionary containing list of genes with basic information
    """
    try:
        engine = get_toxicogenomics_engine()
        
        genes = engine.list_genes(family)
        
        response = {
            "family_filter": family,
            "total_genes": len(genes),
            "timestamp": datetime.now().isoformat(),
            "genes": genes
        }
        
        return response
        
    except Exception as e:
        logging.error(f"Error listing genes: {str(e)}")
        raise HTTPException(status_code=500, detail=f"Failed to list genes: {str(e)}")


@router.get("/pathways/list")
async def list_pathways(
    category: Optional[str] = Query(None, description="Filter by pathway category (e.g., Cellular processes)")
) -> Dict[str, Any]:
    """
    List available pathways in the database.
    
    Args:
        category: Optional filter for pathway category
    
    Returns:
        Dictionary containing list of pathways with basic information
    """
    try:
        engine = get_toxicogenomics_engine()
        
        pathways = engine.list_pathways(category)
        
        response = {
            "category_filter": category,
            "total_pathways": len(pathways),
            "timestamp": datetime.now().isoformat(),
            "pathways": pathways
        }
        
        return response
        
    except Exception as e:
        logging.error(f"Error listing pathways: {str(e)}")
        raise HTTPException(status_code=500, detail=f"Failed to list pathways: {str(e)}")


@router.get("/toxicity-signatures")
async def get_toxicity_signatures() -> Dict[str, Any]:
    """
    Get available toxicity signatures for prediction.
    
    Returns:
        Dictionary containing available toxicity signatures
    """
    try:
        engine = get_toxicogenomics_engine()
        
        signatures = {}
        for sig_name, sig_data in engine.toxicity_signatures.items():
            signatures[sig_name] = {
                "description": f"Signature for {sig_name.replace('_', ' ')}",
                "feature_count": len(sig_data),
                "mean": float(sig_data.mean()),
                "std": float(sig_data.std())
            }
        
        response = {
            "total_signatures": len(signatures),
            "timestamp": datetime.now().isoformat(),
            "signatures": signatures
        }
        
        return response
        
    except Exception as e:
        logging.error(f"Error getting toxicity signatures: {str(e)}")
        raise HTTPException(status_code=500, detail=f"Failed to get toxicity signatures: {str(e)}")


@router.post("/reset")
async def reset_engine() -> Dict[str, Any]:
    """
    Reset the toxicogenomics engine.
    
    This clears the cache and reinitializes the engine.
    """
    try:
        global _toxicogenomics_engine
        _toxicogenomics_engine = None
        get_toxicogenomics_engine()  # Reinitialize
        
        return {
            "message": "Toxicogenomics engine has been reset",
            "timestamp": datetime.now().isoformat()
        }
        
    except Exception as e:
        logging.error(f"Error resetting engine: {str(e)}")
        raise HTTPException(status_code=500, detail=f"Failed to reset engine: {str(e)}")


# Exception handlers belong on the FastAPI app, not APIRouter.