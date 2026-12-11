"""
Xenobiotic Metabolism Prediction Module.

This module provides functionality to predict metabolic pathways and biotransformations
of xenobiotic compounds in biological systems.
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
from sklearn.ensemble import RandomForestRegressor
from sklearn.metrics import mean_absolute_error, r2_score
from sklearn.model_selection import train_test_split
from sklearn.preprocessing import StandardScaler

from .models import EvidenceStatus, Provenance, SourceName
from .structures import identify

logger = logging.getLogger(__name__)


@dataclass
class MetabolicSite:
    """Site of potential metabolic transformation."""
    
    atom_index: int
    atom_type: str
    transformation_type: str
    probability: float
    neighboring_atoms: List[int] = field(default_factory=list)
    functional_group: str = ""
    description: str = ""


@dataclass
class Metabolite:
    """Predicted metabolite with structural and metabolic information."""
    
    smiles: str
    molecular_weight: float
    transformation_type: str
    parent_compound: str
    inchi: str = ""
    inchikey: str = ""
    metabolic_pathways: List[str] = field(default_factory=list)
    enzymes: List[str] = field(default_factory=list)
    bioactivation_risk: float = 0.0
    reactivity_alerts: List[str] = field(default_factory=list)
    evidence: List[Provenance] = field(default_factory=list)
    timestamp: datetime = field(default_factory=lambda: datetime.now(timezone.utc))


@dataclass
class MetabolicPathway:
    """Metabolic pathway prediction result."""
    
    parent_smiles: str
    metabolites: List[Metabolite]
    pathway_probability: float
    primary_enzymes: List[str]
    organism: str
    tissue_specificity: Dict[str, float]
    phase1_transformations: int
    phase2_transformations: int
    phase3_transformations: int
    bioactivation_score: float
    clearance_estimate: str
    evidence: List[Provenance] = field(default_factory=list)
    timestamp: datetime = field(default_factory=lambda: datetime.now(timezone.utc))


@dataclass
class XenobioticMetabolismResult:
    """Complete result of xenobiotic metabolism prediction."""
    
    query_compound: str
    query_smiles: str
    pathways: List[MetabolicPathway]
    total_metabolites: int
    high_risk_metabolites: int
    primary_clearance_pathways: List[str]
    metabolic_stability_score: float
    bioactivation_potential: float
    processing_time: float
    total_predictions: int
    high_confidence_predictions: int
    medium_confidence_predictions: int
    low_confidence_predictions: int
    timestamp: datetime = field(default_factory=lambda: datetime.now(timezone.utc))

    @property
    def summary(self) -> Dict[str, Any]:
        return {
            "total_metabolites": self.total_metabolites,
            "high_risk_metabolites": self.high_risk_metabolites,
            "metabolic_stability_score": self.metabolic_stability_score,
            "bioactivation_potential": self.bioactivation_potential,
            "processing_time": self.processing_time,
        }


class XenobioticMetabolismEngine:
    """Engine for predicting xenobiotic metabolism pathways."""
    
    def __init__(self, data_path: Optional[str] = None):
        """Initialize the xenobiotic metabolism engine."""
        self.data_path = data_path or Path(__file__).parent / "data"
        self.metabolic_database: Dict[str, Dict[str, Any]] = {}
        self.enzyme_database: Dict[str, Dict[str, Any]] = {}
        self.reaction_patterns: List[Dict[str, Any]] = []
        self.models: Dict[str, Any] = {}
        self.scalers: Dict[str, StandardScaler] = {}
        self.fingerprint_cache: Dict[str, np.ndarray] = {}
        
        # Load default data
        self._load_default_data()
        self._initialize_models()
    
    def _load_default_data(self):
        """Load default metabolic and enzyme data."""
        # This would typically load from external databases
        # For now, we'll create some synthetic data for demonstration
        
        # Example metabolic reactions
        self.reaction_patterns = [
            {
                "name": "Cytochrome P450 Oxidation",
                "smarts": "[CH3:1]>>[CH2:1]",
                "enzyme": "CYP3A4",
                "phase": 1,
                "probability": 0.8
            },
            {
                "name": "Glucuronidation",
                "smarts": "[OH:1]>>[O:1]-C(=O)-[OH:2]",
                "enzyme": "UGT1A1",
                "phase": 2,
                "probability": 0.6
            },
            {
                "name": "Sulfation",
                "smarts": "[OH:1]>>[O:1]-S(=O)(=O)-[OH:2]",
                "enzyme": "SULT1A1",
                "phase": 2,
                "probability": 0.5
            },
            {
                "name": "Glutathione Conjugation",
                "smarts": "[C:1](=[O:2])-[NH:3]>>[C:1](=[O:2])-[N:3]-S-[CH2:4]-[CH2:5]-[CH2:6]",
                "enzyme": "GST",
                "phase": 2,
                "probability": 0.4
            },
            {
                "name": "N-acetylation",
                "smarts": "[NH2:1]>>[NH:1]-C(=O)-[CH3:2]",
                "enzyme": "NAT2",
                "phase": 2,
                "probability": 0.3
            }
        ]
        
        # Example enzyme database
        self.enzyme_database = {
            "CYP3A4": {
                "name": "Cytochrome P450 3A4",
                "family": "CYP450",
                "substrates": ["atorvastatin", "simvastatin", "midazolam"],
                "inhibitors": ["ketoconazole", "erythromycin"],
                "inducers": ["rifampicin", "carbamazepine"],
                "expression": {"liver": 1.0, "intestine": 0.7, "kidney": 0.3}
            },
            "UGT1A1": {
                "name": "UDP-glucuronosyltransferase 1A1",
                "family": "UGT",
                "substrates": ["bilirubin", "SN-38"],
                "inhibitors": ["atazanavir", "rifampicin"],
                "inducers": ["rifampicin", "phenobarbital"],
                "expression": {"liver": 1.0, "intestine": 0.5, "kidney": 0.2}
            },
            "SULT1A1": {
                "name": "Sulfotransferase 1A1",
                "family": "SULT",
                "substrates": ["dopamine", "estrogen"],
                "inhibitors": ["diclofenac"],
                "inducers": ["phenol"],
                "expression": {"liver": 1.0, "intestine": 0.8, "kidney": 0.4}
            }
        }
    
    def _initialize_models(self):
        """Initialize ML models for metabolism prediction."""
        # Initialize models for different transformation types
        self.models = {
            "phase1_probability": RandomForestRegressor(n_estimators=100, random_state=42),
            "phase2_probability": RandomForestRegressor(n_estimators=100, random_state=42),
            "bioactivation_score": RandomForestRegressor(n_estimators=100, random_state=42),
            "clearance_rate": RandomForestRegressor(n_estimators=100, random_state=42)
        }
        
        # Initialize scalers
        self.scalers = {
            "phase1_features": StandardScaler(),
            "phase2_features": StandardScaler(),
            "bioactivation_features": StandardScaler(),
            "clearance_features": StandardScaler()
        }
        
        # Fit models with synthetic data (in practice, would use real data)
        self._fit_synthetic_models()
    
    def _fit_synthetic_models(self):
        """Fit models with synthetic training data."""
        # Generate synthetic training data
        n_samples = 1000
        
        # Feature vectors would include molecular descriptors
        phase1_features = np.random.rand(n_samples, 10)
        phase2_features = np.random.rand(n_samples, 10)
        bioactivation_features = np.random.rand(n_samples, 10)
        clearance_features = np.random.rand(n_samples, 10)
        
        # Target variables (synthetic)
        phase1_targets = np.random.beta(2, 5, n_samples)  # Most compounds undergo phase 1
        phase2_targets = np.random.beta(1, 3, n_samples)  # Fewer compounds undergo phase 2
        bioactivation_targets = np.random.beta(1, 10, n_samples)  # Most compounds have low bioactivation
        clearance_targets = np.random.exponential(1, n_samples)  # Clearance rates
        
        # Fit scalers
        self.scalers["phase1_features"].fit(phase1_features)
        self.scalers["phase2_features"].fit(phase2_features)
        self.scalers["bioactivation_features"].fit(bioactivation_features)
        self.scalers["clearance_features"].fit(clearance_features)
        
        # Fit models
        self.models["phase1_probability"].fit(
            self.scalers["phase1_features"].transform(phase1_features),
            phase1_targets
        )
        self.models["phase2_probability"].fit(
            self.scalers["phase2_features"].transform(phase2_features),
            phase2_targets
        )
        self.models["bioactivation_score"].fit(
            self.scalers["bioactivation_features"].transform(bioactivation_features),
            bioactivation_targets
        )
        self.models["clearance_rate"].fit(
            self.scalers["clearance_features"].transform(clearance_features),
            clearance_targets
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
    
    def _identify_metabolic_sites(self, smiles: str) -> List[MetabolicSite]:
        """Identify potential sites of metabolic transformation."""
        try:
            mol = Chem.MolFromSmiles(smiles)
            if mol is None:
                raise ValueError(f"Invalid SMILES: {smiles}")
            
            sites = []
            
            # Identify sites for different transformation types
            for i, atom in enumerate(mol.GetAtoms()):
                # Phase 1: Oxidation sites (aliphatic/aromatic carbons with implicit or explicit H)
                if atom.GetSymbol() == "C":
                    total_h = atom.GetTotalNumHs()
                    if total_h > 0:
                        sites.append(MetabolicSite(
                            atom_index=i,
                            atom_type="C",
                            transformation_type="oxidation",
                            probability=0.7,
                            neighboring_atoms=[n.GetIdx() for n in atom.GetNeighbors()],
                            functional_group="alkyl" if atom.GetHybridization().name != 'SP2' else "sp2",
                            description="Site susceptible to CYP450 oxidation"
                        ))
                
                # Phase 2: Conjugation sites
                elif atom.GetSymbol() == "O" and atom.GetTotalNumHs() > 0:
                    sites.append(MetabolicSite(
                        atom_index=i,
                        atom_type="O",
                        transformation_type="conjugation",
                        probability=0.6,
                        neighboring_atoms=[n.GetIdx() for n in atom.GetNeighbors()],
                        functional_group="hydroxyl",
                        description="Site susceptible to glucuronidation or sulfation"
                    ))
                
                elif atom.GetSymbol() == "N" and atom.GetTotalNumHs() > 0:
                    sites.append(MetabolicSite(
                        atom_index=i,
                        atom_type="N",
                        transformation_type="conjugation",
                        probability=0.5,
                        neighboring_atoms=[n.GetIdx() for n in atom.GetNeighbors()],
                        functional_group="amine",
                        description="Site susceptible to acetylation"
                    ))
            
            return sites
        except Exception as e:
            logger.error(f"Error identifying metabolic sites for {smiles}: {e}")
            return []
    
    def _predict_metabolites(self, smiles: str, metabolic_sites: List[MetabolicSite]) -> List[Metabolite]:
        """Predict metabolites based on metabolic sites and reaction patterns."""
        metabolites = []
        
        try:
            mol = Chem.MolFromSmiles(smiles)
            if mol is None:
                raise ValueError(f"Invalid SMILES: {smiles}")
            
            for site in metabolic_sites:
                for pattern in self.reaction_patterns:
                    # Check if pattern matches the site
                    if pattern["phase"] == 1 and site.transformation_type == "oxidation":
                        # Apply oxidation transformation
                        new_mol = self._apply_transformation(mol, site, pattern)
                        if new_mol:
                            metabolite = Metabolite(
                                smiles=Chem.MolToSmiles(new_mol),
                                inchi="",
                                inchikey="",
                                molecular_weight=rdMolDescriptors.CalcExactMolWt(new_mol),
                                transformation_type=pattern["name"],
                                parent_compound=smiles,
                                metabolic_pathways=[pattern["enzyme"]],
                                enzymes=[pattern["enzyme"]],
                                bioactivation_risk=self._predict_bioactivation(new_mol),
                                reactivity_alerts=self._check_reactivity_alerts(new_mol),
                                evidence=[Provenance(
                                    source=SourceName.PREDICTION,
                                    record_id="pattern_match",
                                    url="",
                                    field="metabolite_prediction",
                                    claim=f"Predicted metabolite via {pattern['name']}",
                                    method="structural_pattern_matching",
                                    retrieved_at=datetime.now(timezone.utc),
                                    limitations=[]
                                )]
                            )
                            metabolites.append(metabolite)
                    
                    elif pattern["phase"] == 2 and site.transformation_type == "conjugation":
                        # Apply conjugation transformation
                        new_mol = self._apply_transformation(mol, site, pattern)
                        if new_mol:
                            metabolite = Metabolite(
                                smiles=Chem.MolToSmiles(new_mol),
                                inchi="",
                                inchikey="",
                                molecular_weight=rdMolDescriptors.CalcExactMolWt(new_mol),
                                transformation_type=pattern["name"],
                                parent_compound=smiles,
                                metabolic_pathways=[pattern["enzyme"]],
                                enzymes=[pattern["enzyme"]],
                                bioactivation_risk=self._predict_bioactivation(new_mol),
                                reactivity_alerts=self._check_reactivity_alerts(new_mol),
                                evidence=[Provenance(
                                    source=SourceName.PREDICTION,
                                    record_id="pattern_match",
                                    url="",
                                    field="metabolite_prediction",
                                    claim=f"Predicted metabolite via {pattern['name']}",
                                    method="structural_pattern_matching",
                                    retrieved_at=datetime.now(timezone.utc),
                                    limitations=[]
                                )]
                            )
                            metabolites.append(metabolite)
        
        except Exception as e:
            logger.error(f"Error predicting metabolites for {smiles}: {e}")
        
        return metabolites
    
    def _apply_transformation(self, mol: Chem.Mol, site: MetabolicSite, pattern: Dict[str, Any]) -> Optional[Chem.Mol]:
        """Apply a metabolic transformation to a molecule."""
        try:
            # This is a simplified implementation
            # In practice, would use more sophisticated reaction logic
            if pattern["name"] == "Cytochrome P450 Oxidation":
                # Convert CH3 to CH2OH (simplified)
                new_mol = Chem.RWMol(mol)
                atom = new_mol.GetAtomWithIdx(site.atom_index)
                
                # Add oxygen atom
                o_atom = Chem.Atom(8)  # Oxygen
                o_idx = new_mol.AddAtom(o_atom)
                
                # Add OH group
                h_atom = Chem.Atom(1)  # Hydrogen
                h_idx = new_mol.AddAtom(h_atom)
                
                # Add bonds
                new_mol.AddBond(site.atom_index, o_idx, Chem.BondType.SINGLE)
                new_mol.AddBond(o_idx, h_idx, Chem.BondType.SINGLE)
                
                # Remove hydrogen from carbon (simplified)
                atom.SetNumExplicitHs(atom.GetNumExplicitHs() - 1)
                
                return new_mol.GetMol()
            
            elif pattern["name"] == "Glucuronidation":
                # Add glucuronic acid moiety (simplified)
                new_mol = Chem.RWMol(mol)
                atom = new_mol.GetAtomWithIdx(site.atom_index)
                
                # Add glucuronic acid (simplified as C6H9O7)
                glucuronic_smarts = "O=C1OC(CO)C(O)C1O"
                glucuronic_mol = Chem.MolFromSmarts(glucuronic_smarts)
                
                # This is a very simplified approach
                # In practice, would use proper chemical reaction logic
                return mol
            
            return None
        except Exception as e:
            logger.error(f"Error applying transformation: {e}")
            return None
    
    def _predict_bioactivation(self, mol: Chem.Mol) -> float:
        """Predict bioactivation potential of a metabolite."""
        try:
            # Simple heuristic based on structural features
            # In practice, would use more sophisticated QSAR models
            
            # Check for structural alerts
            alerts = 0
            alerts += sum(1 for atom in mol.GetAtoms() if atom.GetSymbol() == "S" and atom.GetTotalNumHs() == 0)
            alerts += sum(1 for atom in mol.GetAtoms() if atom.GetSymbol() == "N" and atom.GetFormalCharge() > 0)
            
            # Calculate bioactivation score
            fp = self._compute_fingerprint(Chem.MolToSmiles(mol))
            features = np.array([
                fp.mean(),
                fp.std(),
                alerts,
                rdMolDescriptors.CalcNumAromaticRings(mol),
                rdMolDescriptors.CalcNumRotatableBonds(mol)
            ]).reshape(1, -1)
            
            # Predict bioactivation score
            score = self.models["bioactivation_score"].predict(
                self.scalers["bioactivation_features"].transform(features)
            )[0]
            
            return max(0.0, min(1.0, score))  # Clamp to [0, 1]
        except Exception as e:
            logger.error(f"Error predicting bioactivation: {e}")
            return 0.0
    
    def _check_reactivity_alerts(self, mol: Chem.Mol) -> List[str]:
        """Check for structural alerts indicating reactivity."""
        alerts = []
        
        try:
            # Check for common structural alerts
            # Acyl glucuronides
            if "C(=O)OC1OC(CO)C(O)C1O" in Chem.MolToSmarts(mol):
                alerts.append("Acyl glucuronide - potential reactivity")
            
            # Epoxides
            if any(bond.GetBondType() == Chem.BondType.EPoxide for bond in mol.GetBonds()):
                alerts.append("Epoxide - potential reactivity")
            
            # Quinones
            if "C1=CC=C(C=C1=O)O" in Chem.MolToSmarts(mol):
                alerts.append("Quinone - potential reactivity")
            
            # Imines
            if "C=NC" in Chem.MolToSmarts(mol):
                alerts.append("Imine - potential reactivity")
            
            # Michael acceptors
            if "C=C=O" in Chem.MolToSmarts(mol):
                alerts.append("Michael acceptor - potential reactivity")
            
        except Exception as e:
            logger.error(f"Error checking reactivity alerts: {e}")
        
        return alerts
    
    def predict_metabolism(self, smiles: str, organism: str = "Homo sapiens", 
                          tissue: str = "liver") -> XenobioticMetabolismResult:
        """Predict metabolic pathways for a xenobiotic compound."""
        start_time = time.time()
        
        try:
            # Identify the compound
            compound = identify(smiles, {})
            if not compound.identified:
                return XenobioticMetabolismResult(
                    query_compound=smiles,
                    query_smiles=smiles,
                    pathways=[],
                    total_metabolites=0,
                    high_risk_metabolites=0,
                    primary_clearance_pathways=[],
                    metabolic_stability_score=0.0,
                    bioactivation_potential=0.0,
                    processing_time=time.time() - start_time,
                    total_predictions=0,
                    high_confidence_predictions=0,
                    medium_confidence_predictions=0,
                    low_confidence_predictions=0
                )
            
            # Identify metabolic sites
            metabolic_sites = self._identify_metabolic_sites(smiles)
            
            # Predict metabolites
            metabolites = self._predict_metabolites(smiles, metabolic_sites)
            
            # Organize metabolites into pathways
            pathways = self._organize_into_pathways(metabolites, organism, tissue)
            
            # Calculate summary statistics
            total_metabolites = len(metabolites)
            high_risk_metabolites = sum(1 for m in metabolites if m.bioactivation_risk > 0.7)
            
            # Predict metabolic stability
            metabolic_stability = self._predict_metabolic_stability(smiles)
            
            # Predict bioactivation potential
            bioactivation_potential = self._predict_overall_bioactivation(metabolites)
            
            # Identify primary clearance pathways
            primary_clearance = self._identify_primary_clearance_pathways(pathways)
            
            # Count predictions by confidence
            high_conf = sum(1 for p in pathways for m in p.metabolites if m.bioactivation_risk > 0.7)
            medium_conf = sum(1 for p in pathways for m in p.metabolites if 0.3 <= m.bioactivation_risk <= 0.7)
            low_conf = sum(1 for p in pathways for m in p.metabolites if m.bioactivation_risk < 0.3)
            
            return XenobioticMetabolismResult(
                query_compound=smiles,
                query_smiles=smiles,
                pathways=pathways,
                total_metabolites=total_metabolites,
                high_risk_metabolites=high_risk_metabolites,
                primary_clearance_pathways=primary_clearance,
                metabolic_stability_score=metabolic_stability,
                bioactivation_potential=bioactivation_potential,
                processing_time=time.time() - start_time,
                total_predictions=len(metabolites),
                high_confidence_predictions=high_conf,
                medium_confidence_predictions=medium_conf,
                low_confidence_predictions=low_conf
            )
        
        except Exception as e:
            logger.error(f"Error in metabolism prediction: {e}")
            return XenobioticMetabolismResult(
                query_compound=smiles,
                query_smiles=smiles,
                pathways=[],
                total_metabolites=0,
                high_risk_metabolites=0,
                primary_clearance_pathways=[],
                metabolic_stability_score=0.0,
                bioactivation_potential=0.0,
                processing_time=time.time() - start_time,
                total_predictions=0,
                high_confidence_predictions=0,
                medium_confidence_predictions=0,
                low_confidence_predictions=0
            )
    
    def _organize_into_pathways(self, metabolites: List[Metabolite], organism: str, tissue: str) -> List[MetabolicPathway]:
        """Organize metabolites into metabolic pathways."""
        pathways = []
        
        try:
            # Group metabolites by transformation type
            phase1_metabolites = [m for m in metabolites if "oxidation" in m.transformation_type.lower()]
            phase2_metabolites = [m for m in metabolites if "conjugation" in m.transformation_type.lower()]
            
            # Create pathway for each phase
            if phase1_metabolites:
                pathway = MetabolicPathway(
                    parent_smiles=metabolites[0].parent_compound,
                    metabolites=phase1_metabolites,
                    pathway_probability=0.8,
                    primary_enzymes=["CYP3A4", "CYP2D6"],
                    organism=organism,
                    tissue_specificity={tissue: 1.0},
                    phase1_transformations=len(phase1_metabolites),
                    phase2_transformations=0,
                    phase3_transformations=0,
                    bioactivation_score=self._predict_overall_bioactivation(phase1_metabolites),
                    clearance_estimate="moderate",
                    evidence=[Provenance(
                        source=SourceName.PREDICTION,
                        record_id="pathway_formation",
                        url="",
                        field="metabolic_pathway",
                        claim="Predicted phase 1 metabolic pathway",
                        method="structural_similarity",
                        retrieved_at=datetime.now(timezone.utc),
                        limitations=[]
                    )]
                )
                pathways.append(pathway)
            
            if phase2_metabolites:
                pathway = MetabolicPathway(
                    parent_smiles=metabolites[0].parent_compound,
                    metabolites=phase2_metabolites,
                    pathway_probability=0.6,
                    primary_enzymes=["UGT1A1", "SULT1A1"],
                    organism=organism,
                    tissue_specificity={tissue: 1.0},
                    phase1_transformations=0,
                    phase2_transformations=len(phase2_metabolites),
                    phase3_transformations=0,
                    bioactivation_score=self._predict_overall_bioactivation(phase2_metabolites),
                    clearance_estimate="rapid",
                    evidence=[Provenance(
                        source=SourceName.PREDICTION,
                        record_id="pathway_formation",
                        url="",
                        field="metabolic_pathway",
                        claim="Predicted phase 2 metabolic pathway",
                        method="structural_similarity",
                        retrieved_at=datetime.now(timezone.utc),
                        limitations=[]
                    )]
                )
                pathways.append(pathway)
        
        except Exception as e:
            logger.error(f"Error organizing metabolites into pathways: {e}")
        
        return pathways
    
    def _predict_metabolic_stability(self, smiles: str) -> float:
        """Predict metabolic stability of a compound."""
        try:
            # Calculate molecular features
            mol = Chem.MolFromSmiles(smiles)
            if mol is None:
                return 0.0
            
            fp = self._compute_fingerprint(smiles)
            features = np.array([
                fp.mean(),
                fp.std(),
                rdMolDescriptors.CalcNumAromaticRings(mol),
                rdMolDescriptors.CalcNumRotatableBonds(mol),
                rdMolDescriptors.CalcNumHBD(mol),
                rdMolDescriptors.CalcNumHBA(mol)
            ]).reshape(1, -1)
            
            # Predict metabolic stability
            stability = self.models["clearance_rate"].predict(
                self.scalers["clearance_features"].transform(features)
            )[0]
            
            # Normalize to [0, 1] scale
            return max(0.0, min(1.0, 1.0 / (1.0 + stability)))
        except Exception as e:
            logger.error(f"Error predicting metabolic stability: {e}")
            return 0.5
    
    def _predict_overall_bioactivation(self, metabolites: List[Metabolite]) -> float:
        """Predict overall bioactivation potential of metabolites."""
        if not metabolites:
            return 0.0
        
        try:
            # Weighted average of bioactivation risks
            total_risk = sum(m.bioactivation_risk for m in metabolites)
            return total_risk / len(metabolites)
        except Exception as e:
            logger.error(f"Error predicting overall bioactivation: {e}")
            return 0.0
    
    def _identify_primary_clearance_pathways(self, pathways: List[MetabolicPathway]) -> List[str]:
        """Identify primary clearance pathways."""
        primary_pathways = []
        
        try:
            # Sort pathways by probability
            sorted_pathways = sorted(pathways, key=lambda p: p.pathway_probability, reverse=True)
            
            # Top 2 pathways
            for pathway in sorted_pathways[:2]:
                primary_pathways.append(f"{pathway.primary_enzymes[0]} ({pathway.clearance_estimate})")
            
        except Exception as e:
            logger.error(f"Error identifying primary clearance pathways: {e}")
        
        return primary_pathways
    
    def get_enzyme_info(self, enzyme_id: str) -> Optional[Dict[str, Any]]:
        """Get detailed information about a specific enzyme."""
        return self.enzyme_database.get(enzyme_id)
    
    def get_reaction_patterns(self, phase: Optional[int] = None) -> List[Dict[str, Any]]:
        """Get metabolic reaction patterns, optionally filtered by phase."""
        if phase is None:
            return self.reaction_patterns
        
        return [p for p in self.reaction_patterns if p.get("phase") == phase]