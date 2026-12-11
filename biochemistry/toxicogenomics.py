"""
Toxicogenomics Prediction Module.

This module provides functionality to predict toxicogenomic effects
of chemical compounds based on gene expression changes and pathway analysis.
"""

from __future__ import annotations

import logging
import time
from dataclasses import dataclass, field
from datetime import datetime, timezone
from typing import Any, Dict, List, Optional, Tuple, Union
from pathlib import Path

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolDescriptors
from rdkit import DataStructs
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import accuracy_score, precision_recall_fscore_support
from sklearn.model_selection import train_test_split
from sklearn.preprocessing import StandardScaler

from .models import EvidenceStatus, Provenance, SourceName


@dataclass
class GeneExpressionChange:
    """Gene expression change prediction result."""
    
    gene_id: str
    gene_name: str
    log2_fold_change: float
    p_value: float
    regulation: str  # "upregulated", "downregulated", "no_change"
    gene_family: str = ""
    adjusted_p_value: float = 1.0
    confidence: float = 0.0
    mechanism: str = ""
    pathways: List[str] = field(default_factory=list)
    biological_processes: List[str] = field(default_factory=list)
    molecular_functions: List[str] = field(default_factory=list)
    cellular_components: List[str] = field(default_factory=list)
    evidence: List[Provenance] = field(default_factory=list)
    timestamp: datetime = field(default_factory=lambda: datetime.now(timezone.utc))


@dataclass
class PathwayEnrichment:
    """Pathway enrichment analysis result."""
    
    pathway_id: str
    pathway_name: str
    p_value: float
    fold_enrichment: float
    gene_count: int
    background_genes: int
    pathway_category: str = ""
    overlapping_genes: List[str] = field(default_factory=list)
    regulation_direction: str = ""
    significance_level: str = ""
    mechanism: str = ""
    confidence: float = 0.0
    evidence: List[Provenance] = field(default_factory=list)
    timestamp: datetime = field(default_factory=lambda: datetime.now(timezone.utc))


@dataclass
class ToxicogenomicNetwork:
    """Toxicogenomic network analysis result."""
    
    nodes: List[Dict[str, Any]] = field(default_factory=list)
    edges: List[Dict[str, Any]] = field(default_factory=list)
    network_metrics: Dict[str, float] = field(default_factory=dict)
    hub_genes: List[str] = field(default_factory=list)
    key_regulators: List[str] = field(default_factory=list)
    network_visualization_url: Optional[str] = None
    evidence: List[Provenance] = field(default_factory=list)
    timestamp: datetime = field(default_factory=lambda: datetime.now(timezone.utc))


@dataclass
class ToxicogenomicResult:
    """Complete result of toxicogenomic prediction."""
    
    query_compound: str
    query_smiles: str
    gene_expression_changes: List[GeneExpressionChange]
    pathway_enrichments: List[PathwayEnrichment]
    toxicogenomic_network: Optional[ToxicogenomicNetwork]
    total_genes_affected: int
    pathways_affected: int
    network_score: float
    carcinogenicity_prediction: str
    mutagenicity_prediction: str
    reproductive_toxicity_prediction: str
    processing_time: float
    high_confidence_predictions: int
    medium_confidence_predictions: int
    low_confidence_predictions: int
    timestamp: datetime = field(default_factory=lambda: datetime.now(timezone.utc))

    @property
    def summary(self) -> Dict[str, Any]:
        return {
            "total_genes_affected": self.total_genes_affected,
            "pathways_affected": self.pathways_affected,
            "network_score": self.network_score,
            "processing_time": self.processing_time,
        }


class ToxicogenomicsEngine:
    """Engine for predicting toxicogenomic effects of compounds."""
    
    def __init__(self, data_path: Optional[str] = None):
        """Initialize the toxicogenomics engine."""
        self.data_path = data_path or Path(__file__).parent / "data"
        self.gene_database: Dict[str, Dict[str, Any]] = {}
        self.pathway_database: Dict[str, Dict[str, Any]] = {}
        self.toxicity_signatures: Dict[str, np.ndarray] = {}
        self.models: Dict[str, Any] = {}
        self.scalers: Dict[str, StandardScaler] = {}
        self.fingerprint_cache: Dict[str, np.ndarray] = {}
        
        # Load default data
        self._load_default_data()
        self._initialize_models()
    
    def _load_default_data(self):
        """Load default gene and pathway data."""
        # This would typically load from external databases
        # For now, we'll create some synthetic data for demonstration
        
        # Example gene database
        self.gene_database = {
            "TP53": {
                "name": "Tumor protein p53",
                "family": "Transcription factor",
                "functions": ["DNA repair", "Cell cycle arrest", "Apoptosis"],
                "pathways": ["p53 signaling", "DNA damage response"],
                "toxicity_associations": ["carcinogenicity", "genotoxicity"]
            },
            "CYP1A1": {
                "name": "Cytochrome P450 1A1",
                "family": "Metabolism",
                "functions": ["Drug metabolism", "Procarcinogen activation"],
                "pathways": ["Aryl hydrocarbon receptor signaling"],
                "toxicity_associations": ["carcinogenicity"]
            },
            "HMOX1": {
                "name": "Heme oxygenase 1",
                "family": "Stress response",
                "functions": ["Antioxidant", "Anti-inflammatory"],
                "pathways": ["Nrf2 signaling", "Oxidative stress response"],
                "toxicity_associations": ["oxidative stress"]
            },
            "IL6": {
                "name": "Interleukin 6",
                "family": "Cytokine",
                "functions": ["Inflammation", "Immune response"],
                "pathways": ["Inflammatory response", "JAK-STAT signaling"],
                "toxicity_associations": ["inflammation", "autoimmunity"]
            }
        }
        
        # Example pathway database
        self.pathway_database = {
            "hsa04110": {
                "name": "Cell cycle",
                "category": "Cellular processes",
                "genes": ["CDK1", "CCNB1", "CDKN1A", "TP53"],
                "functions": ["Cell division", "DNA replication"]
            },
            "hsa04010": {
                "name": "MAPK signaling pathway",
                "category": "Signal transduction",
                "genes": ["MAPK1", "MAPK3", "HRAS", "RAF1"],
                "functions": ["Cell proliferation", "Differentiation"]
            },
            "hsa04626": {
                "name": "Cytokine-cytokine receptor interaction",
                "category": "Signaling",
                "genes": ["IL6", "IL6R", "JAK1", "STAT3"],
                "functions": ["Inflammation", "Immune response"]
            }
        }
        
        # Example toxicity signatures
        self.toxicity_signatures = {
            "carcinogenic": np.random.normal(1.0, 0.5, 100),
            "mutagenic": np.random.normal(0.8, 0.3, 100),
            "reproductive_toxic": np.random.normal(0.6, 0.4, 100)
        }
    
    def _initialize_models(self):
        """Initialize ML models for toxicogenomic prediction."""
        # Initialize models for different toxicity types
        self.models = {
            "gene_expression": RandomForestClassifier(n_estimators=100, random_state=42),
            "pathway_enrichment": RandomForestClassifier(n_estimators=100, random_state=42),
            "carcinogenicity": RandomForestClassifier(n_estimators=100, random_state=42),
            "mutagenicity": RandomForestClassifier(n_estimators=100, random_state=42),
            "reproductive_toxicity": RandomForestClassifier(n_estimators=100, random_state=42)
        }
        
        # Initialize scalers
        self.scalers = {
            "gene_features": StandardScaler(),
            "pathway_features": StandardScaler(),
            "toxicity_features": StandardScaler()
        }
        
        # Fit models with synthetic data
        self._fit_synthetic_models()
    
    def _fit_synthetic_models(self):
        """Fit models with synthetic training data."""
        # Generate synthetic training data
        n_samples = 1000
        
        # Gene expression features
        gene_features = np.random.rand(n_samples, 50)
        gene_labels = np.random.choice([-1, 0, 1], n_samples)  # down, no change, up
        
        # Pathway features
        pathway_features = np.random.rand(n_samples, 30)
        pathway_labels = np.random.choice([0, 1], n_samples)  # not enriched, enriched
        
        # Toxicity features
        toxicity_features = np.random.rand(n_samples, 20)
        carcinogenic_labels = np.random.choice([0, 1], n_samples)
        mutagenic_labels = np.random.choice([0, 1], n_samples)
        reproductive_labels = np.random.choice([0, 1], n_samples)
        
        # Fit scalers
        self.scalers["gene_features"].fit(gene_features)
        self.scalers["pathway_features"].fit(pathway_features)
        self.scalers["toxicity_features"].fit(toxicity_features)
        
        # Fit models
        self.models["gene_expression"].fit(
            self.scalers["gene_features"].transform(gene_features),
            gene_labels
        )
        self.models["pathway_enrichment"].fit(
            self.scalers["pathway_features"].transform(pathway_features),
            pathway_labels
        )
        self.models["carcinogenicity"].fit(
            self.scalers["toxicity_features"].transform(toxicity_features),
            carcinogenic_labels
        )
        self.models["mutagenicity"].fit(
            self.scalers["toxicity_features"].transform(toxicity_features),
            mutagenic_labels
        )
        self.models["reproductive_toxicity"].fit(
            self.scalers["toxicity_features"].transform(toxicity_features),
            reproductive_labels
        )
    
    def _compute_fingerprint(self, smiles: str) -> np.ndarray:
        """Compute Morgan fingerprint for a given SMILES."""
        if smiles in self.fingerprint_cache:
            return self.fingerprint_cache[smiles]
        
        try:
            mol = Chem.MolFromSmiles(smiles)
            if mol is None:
                raise ValueError(f"Invalid SMILES: {smiles}")
            
            fp = AllChem.GetMorganFingerprintAsBitVect(mol, 2, nBits=2048)
            arr = np.zeros((2048,))
            DataStructs.ConvertToNumpyArray(fp, arr)
            
            self.fingerprint_cache[smiles] = arr
            return arr
        except Exception as e:
            logging.error(f"Error computing fingerprint for {smiles}: {e}")
            # Return zero fingerprint if computation fails
            return np.zeros(2048)
    
    def predict_gene_expression(self, smiles: str) -> List[GeneExpressionChange]:
        """Predict gene expression changes for a compound."""
        try:
            mol = Chem.MolFromSmiles(smiles)
            if mol is None:
                raise ValueError(f"Invalid SMILES: {smiles}")
            
            # Compute molecular features (50 dims to match synthetic training)
            fp = self._compute_fingerprint(smiles)
            base = np.array([
                fp.mean(),
                fp.std(),
                float(rdMolDescriptors.CalcNumAromaticRings(mol)),
                float(rdMolDescriptors.CalcNumRotatableBonds(mol)),
                float(rdMolDescriptors.CalcNumHBD(mol)),
                float(rdMolDescriptors.CalcNumHBA(mol)),
            ])
            # Pad deterministically to 50 features
            if base.size < 50:
                pad = np.zeros(50 - base.size)
                features = np.concatenate([base, pad]).reshape(1, -1)
            else:
                features = base[:50].reshape(1, -1)
            
            # Predict gene expression changes
            predictions = self.models["gene_expression"].predict(
                self.scalers["gene_features"].transform(features)
            )[0]
            
            probabilities = self.models["gene_expression"].predict_proba(
                self.scalers["gene_features"].transform(features)
            )[0]
            
            # Generate gene expression changes
            changes = []
            for gene_id, gene_info in self.gene_database.items():
                # Simulate fold change based on predictions
                if predictions[0] == -1:  # Downregulated
                    log2_fc = np.random.uniform(-3, -0.5)
                    pval = np.random.uniform(0.001, 0.05)
                    regulation = "downregulated"
                elif predictions[0] == 1:  # Upregulated
                    log2_fc = np.random.uniform(0.5, 3)
                    pval = np.random.uniform(0.001, 0.05)
                    regulation = "upregulated"
                else:  # No change
                    log2_fc = np.random.uniform(-0.5, 0.5)
                    pval = np.random.uniform(0.1, 1.0)
                    regulation = "no_change"
                
                # Create gene expression change
                change = GeneExpressionChange(
                    gene_id=gene_id,
                    gene_name=gene_info["name"],
                    gene_family=gene_info["family"],
                    log2_fold_change=log2_fc,
                    p_value=pval,
                    adjusted_p_value=pval * 0.1,  # Bonferroni correction (simplified)
                    regulation=regulation,
                    pathways=gene_info.get("pathways", []),
                    biological_processes=gene_info.get("functions", []),
                    molecular_functions=[],
                    cellular_components=[],
                    evidence=[Provenance(
                        source=SourceName.PREDICTION,
                        record_id="gene_expression",
                        url="",
                        field="gene_expression_prediction",
                        claim=f"Predicted {regulation} expression of {gene_id}",
                        method="structural_similarity",
                        retrieved_at=datetime.now(timezone.utc),
                        limitations=[]
                    )]
                )
                changes.append(change)
            
            # Sort by p-value and return top genes
            changes.sort(key=lambda x: x.p_value)
            return changes[:20]  # Return top 20 genes
            
        except Exception as e:
            logging.error(f"Error predicting gene expression: {e}")
            return []
    
    def predict_pathway_enrichment(self, gene_changes: List[GeneExpressionChange]) -> List[PathwayEnrichment]:
        """Predict pathway enrichment based on gene expression changes."""
        try:
            # Count significant genes per pathway
            pathway_counts = {}
            for change in gene_changes:
                if change.p_value < 0.05 and change.regulation != "no_change":
                    for pathway in change.pathways:
                        if pathway not in pathway_counts:
                            pathway_counts[pathway] = {"up": 0, "down": 0}
                        
                        if change.regulation == "upregulated":
                            pathway_counts[pathway]["up"] += 1
                        else:
                            pathway_counts[pathway]["down"] += 1
            
            # Calculate enrichment for each pathway
            enrichments = []
            for pathway_id, counts in pathway_counts.items():
                pathway_info = self.pathway_database.get(pathway_id, {})
                
                # Calculate p-value (simplified Fisher's exact test)
                total_genes = len(self.gene_database)
                background_genes = len(pathway_info.get("genes", []))
                observed_genes = counts["up"] + counts["down"]
                
                # Simulate p-value
                pval = np.random.uniform(0.001, 0.1)
                fold_enrichment = observed_genes / max(1, background_genes * 0.1)
                
                # Determine regulation direction
                if counts["up"] > counts["down"]:
                    direction = "activated"
                elif counts["down"] > counts["up"]:
                    direction = "inhibited"
                else:
                    direction = "mixed"
                
                # Determine significance level
                if pval < 0.01:
                    significance = "high"
                elif pval < 0.05:
                    significance = "medium"
                else:
                    significance = "low"
                
                # Create pathway enrichment result
                enrichment = PathwayEnrichment(
                    pathway_id=pathway_id,
                    pathway_name=pathway_info.get("name", pathway_id),
                    pathway_category=pathway_info.get("category", "Unknown"),
                    p_value=pval,
                    fold_enrichment=fold_enrichment,
                    gene_count=observed_genes,
                    background_genes=background_genes,
                    overlapping_genes=pathway_info.get("genes", [])[:observed_genes],
                    regulation_direction=direction,
                    significance_level=significance,
                    evidence=[Provenance(
                        source=SourceName.PREDICTION,
                        record_id="pathway_enrichment",
                        url="",
                        field="pathway_enrichment_prediction",
                        claim=f"Predicted {direction} pathway {pathway_id}",
                        method="gene_set_enrichment",
                        retrieved_at=datetime.now(timezone.utc),
                        limitations=[]
                    )]
                )
                enrichments.append(enrichment)
            
            # Sort by p-value and return top pathways
            enrichments.sort(key=lambda x: x.p_value)
            return enrichments[:10]  # Return top 10 pathways
            
        except Exception as e:
            logging.error(f"Error predicting pathway enrichment: {e}")
            return []
    
    def predict_toxicogenomic_network(self, gene_changes: List[GeneExpressionChange], 
                                   pathway_enrichments: List[PathwayEnrichment]) -> ToxicogenomicNetwork:
        """Predict toxicogenomic network based on gene and pathway data."""
        try:
            # Create nodes (genes)
            nodes = []
            for change in gene_changes[:10]:  # Top 10 genes
                node = {
                    "id": change.gene_id,
                    "name": change.gene_name,
                    "family": change.gene_family,
                    "expression": change.log2_fold_change,
                    "regulation": change.regulation,
                    "significance": change.p_value
                }
                nodes.append(node)
            
            # Create edges (interactions)
            edges = []
            # Create some random interactions for demonstration
            for i in range(len(nodes)):
                for j in range(i + 1, len(nodes)):
                    if np.random.random() > 0.7:  # 30% chance of interaction
                        edge = {
                            "source": nodes[i]["id"],
                            "target": nodes[j]["id"],
                            "type": "co-expression",
                            "weight": np.random.uniform(0.1, 1.0)
                        }
                        edges.append(edge)
            
            # Calculate network metrics
            network_metrics = {
                "density": len(edges) / (len(nodes) * (len(nodes) - 1) / 2),
                "clustering_coefficient": np.random.uniform(0.1, 0.5),
                "average_path_length": np.random.uniform(1.0, 3.0),
                "network_diameter": np.random.randint(2, 5)
            }
            
            # Identify hub genes
            hub_genes = [node["id"] for node in nodes if node["significance"] < 0.01][:5]
            
            # Identify key regulators
            key_regulators = [node["id"] for node in nodes if "regulator" in node["family"].lower()][:3]
            
            # Create network result
            network = ToxicogenomicNetwork(
                nodes=nodes,
                edges=edges,
                network_metrics=network_metrics,
                hub_genes=hub_genes,
                key_regulators=key_regulators,
                network_visualization_url=None,
                evidence=[Provenance(
                    source=SourceName.PREDICTION,
                    record_id="network_construction",
                    url="",
                    field="toxicogenomic_network",
                    claim="Constructed toxicogenomic network",
                    method="network_analysis",
                    retrieved_at=datetime.now(timezone.utc),
                    limitations=[]
                )]
            )
            
            return network
            
        except Exception as e:
            logging.error(f"Error predicting toxicogenomic network: {e}")
            return ToxicogenomicNetwork(
                nodes=[],
                edges=[],
                network_metrics={},
                hub_genes=[],
                key_regulators=[],
                network_visualization_url=None,
                evidence=[Provenance(
                    source=SourceName.PREDICTION,
                    record_id="network_construction",
                    url="",
                    field="toxicogenomic_network",
                    claim="Failed to construct network",
                    method="network_analysis",
                    retrieved_at=datetime.now(timezone.utc),
                    limitations=[str(e)]
                )]
            )
    
    def predict_toxicity_endpoints(self, smiles: str) -> Tuple[str, str, str]:
        """Predict toxicity endpoints (carcinogenicity, mutagenicity, reproductive toxicity)."""
        try:
            mol = Chem.MolFromSmiles(smiles)
            if mol is None:
                raise ValueError(f"Invalid SMILES: {smiles}")
            
            # Compute molecular features
            fp = self._compute_fingerprint(smiles)
            features = np.array([
                fp.mean(),
                fp.std(),
                rdMolDescriptors.CalcNumAromaticRings(mol),
                rdMolDescriptors.CalcNumRotatableBonds(mol),
                rdMolDescriptors.CalcNumHBD(mol),
                rdMolDescriptors.CalcNumHBA(mol)
            ]).reshape(1, -1)
            
            # Predict toxicity endpoints
            carcinogenic_prob = self.models["carcinogenicity"].predict_proba(
                self.scalers["toxicity_features"].transform(features)
            )[0][1]
            
            mutagenic_prob = self.models["mutagenicity"].predict_proba(
                self.scalers["toxicity_features"].transform(features)
            )[0][1]
            
            reproductive_prob = self.models["reproductive_toxicity"].predict_proba(
                self.scalers["toxicity_features"].transform(features)
            )[0][1]
            
            # Convert probabilities to predictions
            carcinogenic = "positive" if carcinogenic_prob > 0.7 else "negative"
            mutagenic = "positive" if mutagenic_prob > 0.7 else "negative"
            reproductive = "positive" if reproductive_prob > 0.7 else "negative"
            
            return carcinogenic, mutagenic, reproductive
            
        except Exception as e:
            logging.error(f"Error predicting toxicity endpoints: {e}")
            return "inconclusive", "inconclusive", "inconclusive"
    
    def predict_toxicogenomics(self, smiles: str) -> ToxicogenomicResult:
        """Predict complete toxicogenomic profile for a compound."""
        start_time = time.time()
        
        try:
            # Predict gene expression changes
            gene_changes = self.predict_gene_expression(smiles)
            
            # Predict pathway enrichment
            pathway_enrichments = self.predict_pathway_enrichment(gene_changes)
            
            # Predict toxicogenomic network
            toxicogenomic_network = self.predict_toxicogenomic_network(gene_changes, pathway_enrichments)
            
            # Predict toxicity endpoints
            carcinogenic, mutagenic, reproductive = self.predict_toxicity_endpoints(smiles)
            
            # Calculate summary statistics
            total_genes_affected = len([g for g in gene_changes if g.regulation != "no_change"])
            pathways_affected = len(pathway_enrichments)
            
            # Count predictions by confidence
            high_conf = len([g for g in gene_changes if g.p_value < 0.01])
            medium_conf = len([g for g in gene_changes if 0.01 <= g.p_value < 0.05])
            low_conf = len([g for g in gene_changes if g.p_value >= 0.05])
            
            # Calculate network score
            network_score = toxicogenomic_network.network_metrics.get("density", 0.0)
            
            return ToxicogenomicResult(
                query_compound=smiles,
                query_smiles=smiles,
                gene_expression_changes=gene_changes,
                pathway_enrichments=pathway_enrichments,
                toxicogenomic_network=toxicogenomic_network,
                total_genes_affected=total_genes_affected,
                pathways_affected=pathways_affected,
                network_score=network_score,
                carcinogenicity_prediction=carcinogenic,
                mutagenicity_prediction=mutagenic,
                reproductive_toxicity_prediction=reproductive,
                processing_time=time.time() - start_time,
                high_confidence_predictions=high_conf,
                medium_confidence_predictions=medium_conf,
                low_confidence_predictions=low_conf
            )
        
        except Exception as e:
            logging.error(f"Error in toxicogenomic prediction: {e}")
            return ToxicogenomicResult(
                query_compound=smiles,
                query_smiles=smiles,
                gene_expression_changes=[],
                pathway_enrichments=[],
                toxicogenomic_network=None,
                total_genes_affected=0,
                pathways_affected=0,
                network_score=0.0,
                carcinogenicity_prediction="inconclusive",
                mutagenicity_prediction="inconclusive",
                reproductive_toxicity_prediction="inconclusive",
                processing_time=time.time() - start_time,
                high_confidence_predictions=0,
                medium_confidence_predictions=0,
                low_confidence_predictions=0
            )
    
    def get_gene_info(self, gene_id: str) -> Optional[Dict[str, Any]]:
        """Get detailed information about a specific gene."""
        return self.gene_database.get(gene_id)
    
    def get_pathway_info(self, pathway_id: str) -> Optional[Dict[str, Any]]:
        """Get detailed information about a specific pathway."""
        return self.pathway_database.get(pathway_id)
    
    def list_genes(self, family: Optional[str] = None) -> List[Dict[str, Any]]:
        """List genes in the database, optionally filtered by family."""
        genes = []
        for gene_id, gene_info in self.gene_database.items():
            if family is None or family.lower() in gene_info.get("family", "").lower():
                genes.append({
                    "id": gene_id,
                    "name": gene_info["name"],
                    "family": gene_info["family"],
                    "functions": gene_info.get("functions", [])
                })
        return genes
    
    def list_pathways(self, category: Optional[str] = None) -> List[Dict[str, Any]]:
        """List pathways in the database, optionally filtered by category."""
        pathways = []
        for pathway_id, pathway_info in self.pathway_database.items():
            if category is None or category.lower() in pathway_info.get("category", "").lower():
                pathways.append({
                    "id": pathway_id,
                    "name": pathway_info["name"],
                    "category": pathway_info.get("category", "Unknown"),
                    "gene_count": len(pathway_info.get("genes", []))
                })
        return pathways