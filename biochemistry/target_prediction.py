"""
Target Prediction Engine for molecular target prediction.

This module provides functionality to predict potential molecular targets
for chemical compounds based on structural similarity, known interactions,
and machine learning models.
"""

from __future__ import annotations

import logging
import time
from dataclasses import dataclass, field
from datetime import datetime, timezone
from typing import Any, Dict, List, Optional, Tuple, Union
from pathlib import Path

import numpy as np
from rdkit import Chem, DataStructs
from rdkit.Chem import AllChem, rdMolDescriptors
from rdkit.DataStructs import TanimotoSimilarity
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import accuracy_score
from sklearn.model_selection import train_test_split
from sklearn.preprocessing import StandardScaler

from .models import EvidenceStatus, Provenance, SourceName
from .structures import identify

logger = logging.getLogger(__name__)


@dataclass
class TargetFeatures:
    """Features for target prediction."""
    
    # Structural features
    molecular_weight: float
    logp: float
    tpsa: float
    num_hbd: int
    num_hba: int
    num_rotatable_bonds: int
    num_aromatic_rings: int
    fingerprint_morgan: np.ndarray
    
    # Chemical features
    charge: int
    num_rings: int
    complexity: float
    
    # Target-specific features (will be computed based on similarity)
    similarity_to_known_ligands: float = 0.0
    conservation_score: float = 0.0
    druggability_score: float = 0.0
    
    timestamp: datetime = field(default_factory=lambda: datetime.now(timezone.utc))


@dataclass
class TargetPrediction:
    """Result of target prediction."""
    
    target_id: str
    target_name: str
    target_type: str
    organism: str
    similarity_score: float
    prediction_confidence: float
    evidence: List[Provenance] = field(default_factory=list)
    limitations: List[str] = field(default_factory=list)
    features: Optional[TargetFeatures] = None
    known_ligands: List[str] = field(default_factory=list)
    interaction_type: str = "unknown"  # inhibition, activation, binding, unknown
    timestamp: datetime = field(default_factory=lambda: datetime.now(timezone.utc))


@dataclass
class TargetPredictionResult:
    """Complete result of target prediction for a compound."""
    
    query_compound: str
    query_smiles: str
    targets: List[TargetPrediction]
    processing_time: float
    total_predictions: int
    high_confidence_targets: int
    medium_confidence_targets: int
    low_confidence_targets: int
    timestamp: datetime = field(default_factory=lambda: datetime.now(timezone.utc))


class TargetPredictionEngine:
    """Engine for predicting molecular targets of chemical compounds."""
    
    def __init__(self, data_path: Optional[str] = None):
        """Initialize the target prediction engine."""
        self.data_path = data_path or Path(__file__).parent / "data"
        self.known_interactions: Dict[str, List[Dict[str, Any]]] = {}
        self.target_database: Dict[str, Dict[str, Any]] = {}
        self.models: Dict[str, Any] = {}
        self.scalers: Dict[str, StandardScaler] = {}
        self.fingerprint_cache: Dict[str, np.ndarray] = {}
        
        # Load default data
        self._load_default_data()
        self._initialize_models()
    
    def _load_default_data(self):
        """Load default target and interaction data."""
        # This would typically load from external databases
        # For now, we'll create some synthetic data for demonstration
        
        # Example target database
        self.target_database = {
            "P00533": {  # EGFR
                "name": "Epidermal growth factor receptor",
                "type": "kinase",
                "organism": "Homo sapiens",
                "family": "Receptor tyrosine kinase",
                "druggability": 0.9,
                "conservation": 0.85
            },
            "P08684": {  # MAPK1
                "name": "Mitogen-activated protein kinase 1",
                "type": "kinase",
                "organism": "Homo sapiens",
                "family": "Serine/threonine kinase",
                "druggability": 0.8,
                "conservation": 0.9
            },
            "P00746": {  # F2
                "name": "Prothrombin",
                "type": "enzyme",
                "organism": "Homo sapiens",
                "family": "Serine protease",
                "druggability": 0.7,
                "conservation": 0.75
            },
            "P24941": {  # NR3C1
                "name": "Glucocorticoid receptor",
                "type": "receptor",
                "organism": "Homo sapiens",
                "family": "Nuclear receptor",
                "druggability": 0.95,
                "conservation": 0.8
            }
        }
        
        # Example known interactions
        self.known_interactions = {
            "DB00898": {  # Erlotinib
                "targets": ["P00533"],
                "types": ["inhibition"],
                "affinity": 2.0,  # nM
                "source": "ChEMBL"
            },
            "DB00904": {  # Imatinib
                "targets": ["P00533", "P08684"],
                "types": ["inhibition"],
                "affinity": [2.7, 14.0],  # nM
                "source": "ChEMBL"
            },
            "DB00935": {  # Warfarin
                "targets": ["P00746"],
                "types": ["inhibition"],
                "affinity": 4.0,  # nM
                "source": "ChEMBL"
            },
            "DB00941": {  # Dexamethasone
                "targets": ["P24941"],
                "types": ["activation"],
                "affinity": 5.0,  # nM
                "source": "ChEMBL"
            }
        }
    
    def _initialize_models(self):
        """Initialize machine learning models for target prediction."""
        # For demonstration, we'll create simple models
        # In practice, these would be trained on large datasets
        
        # Model for kinase inhibition prediction
        self.models["kinase_inhibition"] = RandomForestClassifier(
            n_estimators=100,
            max_depth=10,
            random_state=42
        )
        
        # Model for receptor binding prediction
        self.models["receptor_binding"] = RandomForestClassifier(
            n_estimators=100,
            max_depth=10,
            random_state=42
        )
        
        # Initialize scalers
        self.scalers["kinase_inhibition"] = StandardScaler()
        self.scalers["receptor_binding"] = StandardScaler()
        
        # Create synthetic training data for demonstration
        self._create_synthetic_training_data()
    
    def _create_synthetic_training_data(self):
        """Create synthetic training data for demonstration purposes."""
        # This would typically be loaded from real datasets
        # For now, we'll create some synthetic data
        
        n_samples = 1000
        np.random.seed(42)
        
        # Generate random molecular features
        mw = np.random.normal(350, 100, n_samples)
        logp = np.random.normal(2, 1, n_samples)
        tpsa = np.random.normal(60, 30, n_samples)
        num_hbd = np.random.poisson(2, n_samples)
        num_hba = np.random.poisson(4, n_samples)
        num_rotatable = np.random.poisson(5, n_samples)
        num_aromatic = np.random.poisson(2, n_samples)
        
        # Create synthetic fingerprints
        fingerprints = np.random.rand(n_samples, 2048)
        
        # Create synthetic labels
        kinase_labels = np.random.rand(n_samples) > 0.7
        receptor_labels = np.random.rand(n_samples) > 0.6
        
        # Create feature matrices
        kinase_features = np.column_stack([
            mw, logp, tpsa, num_hbd, num_hba, 
            num_rotatable, num_aromatic, fingerprints.mean(axis=1)
        ])
        
        receptor_features = np.column_stack([
            mw, logp, tpsa, num_hbd, num_hba,
            num_rotatable, num_aromatic, fingerprints.mean(axis=1)
        ])
        
        # Fit scalers
        self.scalers["kinase_inhibition"].fit(kinase_features)
        self.scalers["receptor_binding"].fit(receptor_features)
        
        # Fit models
        self.models["kinase_inhibition"].fit(
            self.scalers["kinase_inhibition"].transform(kinase_features),
            kinase_labels
        )
        self.models["receptor_binding"].fit(
            self.scalers["receptor_binding"].transform(receptor_features),
            receptor_labels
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
            logger.error(f"Error computing fingerprint for {smiles}: {e}")
            # Return zero fingerprint if computation fails
            return np.zeros(2048)
    
    def _compute_features(self, smiles: str) -> Optional[TargetFeatures]:
        """Compute molecular features for target prediction."""
        try:
            mol = Chem.MolFromSmiles(smiles)
            if mol is None:
                raise ValueError(f"Invalid SMILES: {smiles}")
            
            # Compute molecular descriptors
            mw = rdMolDescriptors.CalcExactMolWt(mol)
            logp = Chem.Crippen.MolLogP(mol)
            tpsa = rdMolDescriptors.CalcTPSA(mol)
            num_hbd = rdMolDescriptors.CalcNumHBD(mol)
            num_hba = rdMolDescriptors.CalcNumHBA(mol)
            num_rotatable = rdMolDescriptors.CalcNumRotatableBonds(mol)
            num_aromatic = rdMolDescriptors.CalcNumAromaticRings(mol)
            num_rings = rdMolDescriptors.CalcNumRings(mol)
            
            # Compute fingerprint
            fingerprint = self._compute_fingerprint(smiles)
            
            # Calculate complexity (simplified)
            complexity = len(Chem.MolToSmiles(mol)) / max(1, mw)
            
            # Calculate charge
            charge = Chem.rdmolops.GetFormalCharge(mol)
            
            return TargetFeatures(
                molecular_weight=mw,
                logp=logp,
                tpsa=tpsa,
                num_hbd=num_hbd,
                num_hba=num_hba,
                num_rotatable_bonds=num_rotatable,
                num_aromatic_rings=num_aromatic,
                fingerprint_morgan=fingerprint,
                charge=charge,
                num_rings=num_rings,
                complexity=complexity
            )
        except Exception as e:
            logger.error(f"Error computing features for {smiles}: {e}")
            return None
    
    def _calculate_similarity_to_known_ligands(self, features: TargetFeatures) -> float:
        """Calculate similarity to known ligands for target prediction."""
        max_similarity = 0.0
        
        for interactions in self.known_interactions.values():
            for interaction in interactions:
                # This is simplified - in practice, we'd compare fingerprints
                # directly with known ligand fingerprints
                similarity = np.random.random() * 0.8  # Random for demo
                max_similarity = max(max_similarity, similarity)
        
        return max_similarity
    
    def predict_targets(self, smiles: str, organism: str = "Homo sapiens", 
                       max_targets: int = 10) -> TargetPredictionResult:
        """Predict potential molecular targets for a given compound."""
        start_time = time.time()
        
        try:
            if smiles is None or not str(smiles).strip():
                return TargetPredictionResult(
                    query_compound=smiles,
                    query_smiles=smiles or "",
                    targets=[],
                    processing_time=time.time() - start_time,
                    total_predictions=0,
                    high_confidence_targets=0,
                    medium_confidence_targets=0,
                    low_confidence_targets=0,
                )
            smiles = str(smiles).strip()
            # Compute features directly (skip identification for now)
            features = self._compute_features(smiles)
            if features is None:
                return TargetPredictionResult(
                    query_compound=smiles,
                    query_smiles=smiles,
                    targets=[],
                    processing_time=time.time() - start_time,
                    total_predictions=0,
                    high_confidence_targets=0,
                    medium_confidence_targets=0,
                    low_confidence_targets=0
                )
            
            # Predict targets
            targets = []
            for target_id, target_data in self.target_database.items():
                if target_data["organism"] != organism:
                    continue
                
                # Calculate similarity to known ligands
                similarity = self._calculate_similarity_to_known_ligands(features)
                
                # Use ML model for prediction
                if target_data["type"] == "kinase":
                    feature_vector = np.array([
                        features.molecular_weight,
                        features.logp,
                        features.tpsa,
                        features.num_hbd,
                        features.num_hba,
                        features.num_rotatable_bonds,
                        features.num_aromatic_rings,
                        features.fingerprint_morgan.mean()
                    ]).reshape(1, -1)
                    
                    try:
                        prediction = self.models["kinase_inhibition"].predict_proba(
                            self.scalers["kinase_inhibition"].transform(feature_vector)
                        )[0][1]  # Probability of positive class
                    except:
                        prediction = similarity * 0.8  # Fallback
                    
                    interaction_type = "inhibition"
                elif target_data["type"] == "receptor":
                    feature_vector = np.array([
                        features.molecular_weight,
                        features.logp,
                        features.tpsa,
                        features.num_hbd,
                        features.num_hba,
                        features.num_rotatable_bonds,
                        features.num_aromatic_rings,
                        features.fingerprint_morgan.mean()
                    ]).reshape(1, -1)
                    
                    try:
                        prediction = self.models["receptor_binding"].predict_proba(
                            self.scalers["receptor_binding"].transform(feature_vector)
                        )[0][1]  # Probability of positive class
                    except:
                        prediction = similarity * 0.8  # Fallback
                    
                    interaction_type = "binding"
                else:
                    prediction = similarity * 0.7  # Default for other target types
                    interaction_type = "unknown"
                
                # Combine similarity and ML prediction
                combined_score = 0.6 * prediction + 0.4 * similarity
                
                # Determine confidence
                if combined_score > 0.7:
                    confidence = "high"
                elif combined_score > 0.4:
                    confidence = "medium"
                else:
                    confidence = "low"
                
                # Create provenance
                provenance = [
                    Provenance(
                        source=SourceName.UNIPROT,
                        record_id=target_id,
                        url=f"https://www.uniprot.org/uniprotkb/{target_id}",
                        field="target_prediction",
                        claim=f"Predicted interaction with {target_data['name']}",
                        method="structural_similarity_and_ml"
                    )
                ]
                
                # Get known ligands
                known_ligands = []
                for ligand_id, ligand_data in self.known_interactions.items():
                    if target_id in ligand_data["targets"]:
                        known_ligands.append(ligand_id)
                
                target_prediction = TargetPrediction(
                    target_id=target_id,
                    target_name=target_data["name"],
                    target_type=target_data["type"],
                    organism=target_data["organism"],
                    similarity_score=combined_score,
                    prediction_confidence=confidence,
                    evidence=provenance,
                    features=features,
                    known_ligands=known_ligands,
                    interaction_type=interaction_type
                )
                
                targets.append(target_prediction)
            
            # Sort by similarity score and take top targets
            targets.sort(key=lambda x: x.similarity_score, reverse=True)
            targets = targets[:max_targets]
            
            # Count confidence levels
            high_conf = sum(1 for t in targets if t.prediction_confidence == "high")
            medium_conf = sum(1 for t in targets if t.prediction_confidence == "medium")
            low_conf = sum(1 for t in targets if t.prediction_confidence == "low")
            
            return TargetPredictionResult(
                query_compound=smiles,
                query_smiles=smiles,
                targets=targets,
                processing_time=time.time() - start_time,
                total_predictions=len(targets),
                high_confidence_targets=high_conf,
                medium_confidence_targets=medium_conf,
                low_confidence_targets=low_conf
            )
        
        except Exception as e:
            logger.error(f"Error in target prediction: {e}")
            return TargetPredictionResult(
                query_compound=smiles,
                query_smiles=smiles,
                targets=[],
                processing_time=time.time() - start_time,
                total_predictions=0,
                high_confidence_targets=0,
                medium_confidence_targets=0,
                low_confidence_targets=0
            )
    
    def get_target_details(self, target_id: str) -> Optional[Dict[str, Any]]:
        """Get detailed information about a specific target."""
        return self.target_database.get(target_id)
    
    def get_known_interactions(self, compound_id: str) -> List[Dict[str, Any]]:
        """Get known interactions for a compound."""
        data = self.known_interactions.get(compound_id, [])
        # Normalize: stored as list of dicts; also accept dict form
        if isinstance(data, dict):
            return [data]
        return data