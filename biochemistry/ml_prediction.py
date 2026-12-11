"""
Machine learning and prediction module for biochemistry.

This module provides machine learning capabilities for:
- Pathway prediction
- Reaction feasibility prediction
- Network inference
- Metabolic engineering design
- Biomarker discovery
"""

from __future__ import annotations

import logging
from dataclasses import dataclass, field
from datetime import datetime, timezone
from typing import Any, Dict, List, Optional, Tuple, Union
from pydantic import Field

import numpy as np
import pandas as pd
from sklearn.ensemble import RandomForestClassifier, RandomForestRegressor
from sklearn.feature_extraction.text import TfidfVectorizer
from sklearn.metrics import accuracy_score, mean_squared_error
from sklearn.model_selection import train_test_split
from sklearn.preprocessing import StandardScaler
from sklearn.svm import SVC, SVR
from sklearn.neural_network import MLPClassifier, MLPRegressor

from .models import BiochemicalReaction, PathwayRecord, EvidenceStatus, SourceName
from .network import MetabolicNetwork as Network
from .balance import BalanceReport, balance_reaction
from .databases import ADAPTERS, SourceAdapter


logger = logging.getLogger(__name__)


@dataclass
class ReactionFeatures:
    """Features for reaction prediction."""
    
    # Stoichiometric features
    num_substrates: int
    num_products: int
    num_participants: int
    substrate_product_ratio: float
    is_balanced: bool
    
    # Chemical features
    avg_molecular_weight: float
    charge_balance: int
    has_currency_metabolites: bool
    
    # Network features
    degree_centrality: float
    betweenness_centrality: float
    closeness_centrality: float
    
    # Evidence features
    num_evidence_sources: int
    evidence_quality_score: float
    
    # Temporal features
    is_recent: bool
    has_curated_data: bool
    
    timestamp: datetime = field(default_factory=lambda: datetime.now(timezone.utc))


@dataclass
class PathwayFeatures:
    """Features for pathway prediction."""
    
    # Topological features
    num_reactions: int
    num_metabolites: int
    connectivity_score: float
    density: float
    
    # Direction features
    is_reversible: bool
    direction_consistency: float
    
    # Balance features
    balance_score: float
    completeness_score: float
    
    # Functional features
    pathway_type: str
    has_bottlenecks: bool
    robustness_score: float
    
    # Evidence features
    num_evidence_sources: int
    evidence_quality_score: float
    
    timestamp: datetime = field(default_factory=lambda: datetime.now(timezone.utc))


@dataclass
class PredictionResult:
    """Result of machine learning prediction."""
    
    prediction: Any
    confidence: float
    features: Union[ReactionFeatures, PathwayFeatures]
    explanation: str
    alternative_predictions: List[Tuple[Any, float]]
    model_info: Dict[str, Any]
    
    timestamp: datetime = field(default_factory=lambda: datetime.now(timezone.utc))


class BiochemistryML:
    """Machine learning for biochemistry."""
    
    def __init__(self, model_type: str = "random_forest"):
        """Initialize the ML system."""
        self.model_type = model_type
        self.models = {}
        self.scalers = {}
        self.feature_extractors = {}
        self.is_trained = False
        
        # Initialize models based on type
        self._initialize_models()
    
    def _initialize_models(self):
        """Initialize ML models."""
        if self.model_type == "random_forest":
            self.models["classifier"] = RandomForestClassifier(n_estimators=100, random_state=42)
            self.models["regressor"] = RandomForestRegressor(n_estimators=100, random_state=42)
        elif self.model_type == "svm":
            self.models["classifier"] = SVC(probability=True, random_state=42)
            self.models["regressor"] = SVR()
        elif self.model_type == "neural_network":
            self.models["classifier"] = MLPClassifier(hidden_layer_sizes=(100, 50), random_state=42)
            self.models["regressor"] = MLPRegressor(hidden_layer_sizes=(100, 50), random_state=42)
        else:
            raise ValueError(f"Unknown model type: {self.model_type}")
        
        # Initialize scalers
        self.scalers["feature_scaler"] = StandardScaler()
        self.scalers["target_scaler"] = StandardScaler()
        
        # Initialize feature extractors
        self.feature_extractors["equation"] = TfidfVectorizer(max_features=100)
    
    def extract_reaction_features(
        self,
        reaction: BiochemicalReaction,
        network: Optional[Network] = None
    ) -> ReactionFeatures:
        """Extract features from a reaction."""
        # Stoichiometric features
        num_substrates = len(reaction.substrates)
        num_products = len(reaction.products)
        num_participants = num_substrates + num_products
        substrate_product_ratio = num_substrates / num_products if num_products > 0 else 0
        
        # Balance features
        is_balanced = getattr(reaction, 'is_balanced', False)
        
        # Chemical features (simplified)
        avg_molecular_weight = self._estimate_molecular_weight(reaction)
        charge_balance = self._estimate_charge_balance(reaction)
        
        # Network features
        degree_centrality = 0.0
        betweenness_centrality = 0.0
        closeness_centrality = 0.0
        
        if network:
            # Calculate centrality measures
            degree_centrality = self._calculate_degree_centrality(reaction, network)
            betweenness_centrality = self._calculate_betweenness_centrality(reaction, network)
            closeness_centrality = self._calculate_closeness_centrality(reaction, network)
        
        # Evidence features
        num_evidence_sources = len(set(p.source for p in reaction.substrates + reaction.products))
        evidence_quality_score = self._calculate_evidence_quality(reaction)
        
        # Temporal features
        is_recent = self._is_recent_reaction(reaction)
        has_curated_data = self._has_curated_data(reaction)
        
        return ReactionFeatures(
            num_substrates=num_substrates,
            num_products=num_products,
            num_participants=num_participants,
            substrate_product_ratio=substrate_product_ratio,
            is_balanced=is_balanced,
            avg_molecular_weight=avg_molecular_weight,
            charge_balance=charge_balance,
            has_currency_metabolites=self._has_currency_metabolites(reaction),
            degree_centrality=degree_centrality,
            betweenness_centrality=betweenness_centrality,
            closeness_centrality=closeness_centrality,
            num_evidence_sources=num_evidence_sources,
            evidence_quality_score=evidence_quality_score,
            is_recent=is_recent,
            has_curated_data=has_curated_data
        )
    
    def extract_pathway_features(
        self,
        pathway: PathwayRecord,
        network: Optional[Network] = None
    ) -> PathwayFeatures:
        """Extract features from a pathway."""
        # Topological features
        num_reactions = len(pathway.reactions)
        num_metabolites = len(set(
            p.compound_id for r in pathway.reactions 
            for p in r.substrates + r.products
        ))
        
        # Connectivity features
        connectivity_score = self._calculate_pathway_connectivity(pathway)
        density = self._calculate_pathway_density(pathway)
        
        # Direction features
        is_reversible = pathway.direction.value == "bidirectional"
        direction_consistency = self._calculate_direction_consistency(pathway)
        
        # Balance features
        balance_score = self._calculate_pathway_balance_score(pathway)
        completeness_score = self._calculate_pathway_completeness(pathway)
        
        # Functional features
        pathway_type = self._classify_pathway_type(pathway)
        has_bottlenecks = self._has_pathway_bottlenecks(pathway)
        robustness_score = self._calculate_pathway_robustness(pathway)
        
        # Evidence features
        num_evidence_sources = len(set(
            r.source for r in pathway.reactions
        ))
        evidence_quality_score = self._calculate_pathway_evidence_quality(pathway)
        
        return PathwayFeatures(
            num_reactions=num_reactions,
            num_metabolites=num_metabolites,
            connectivity_score=connectivity_score,
            density=density,
            is_reversible=is_reversible,
            direction_consistency=direction_consistency,
            balance_score=balance_score,
            completeness_score=completeness_score,
            pathway_type=pathway_type,
            has_bottlenecks=has_bottlenecks,
            robustness_score=robustness_score,
            num_evidence_sources=num_evidence_sources,
            evidence_quality_score=evidence_quality_score
        )
    
    def train_reaction_classifier(
        self,
        reactions: List[BiochemicalReaction],
        labels: List[str],
        network: Optional[Network] = None
    ) -> Dict[str, float]:
        """Train a classifier for reaction prediction."""
        logger.info(f"Training reaction classifier with {len(reactions)} reactions")
        
        # Extract features
        features = []
        for reaction in reactions:
            feature_vector = self.extract_reaction_features(reaction, network)
            features.append(self._features_to_vector(feature_vector))
        
        # Split data
        X_train, X_test, y_train, y_test = train_test_split(
            features, labels, test_size=0.2, random_state=42
        )
        
        # Scale features
        X_train_scaled = self.scalers["feature_scaler"].fit_transform(X_train)
        X_test_scaled = self.scalers["feature_scaler"].transform(X_test)
        
        # Train model
        self.models["classifier"].fit(X_train_scaled, y_train)
        
        # Evaluate
        y_pred = self.models["classifier"].predict(X_test_scaled)
        accuracy = accuracy_score(y_test, y_pred)
        
        logger.info(f"Reaction classifier accuracy: {accuracy:.3f}")
        
        return {
            "accuracy": accuracy,
            "train_size": len(X_train),
            "test_size": len(X_test),
            "num_features": X_train.shape[1]
        }
    
    def train_reaction_regressor(
        self,
        reactions: List[BiochemicalReaction],
        targets: List[float],
        network: Optional[Network] = None
    ) -> Dict[str, float]:
        """Train a regressor for reaction property prediction."""
        logger.info(f"Training reaction regressor with {len(reactions)} reactions")
        
        # Extract features
        features = []
        for reaction in reactions:
            feature_vector = self.extract_reaction_features(reaction, network)
            features.append(self._features_to_vector(feature_vector))
        
        # Split data
        X_train, X_test, y_train, y_test = train_test_split(
            features, targets, test_size=0.2, random_state=42
        )
        
        # Scale features and targets
        X_train_scaled = self.scalers["feature_scaler"].fit_transform(X_train)
        X_test_scaled = self.scalers["feature_scaler"].transform(X_test)
        y_train_scaled = self.scalers["target_scaler"].fit_transform(y_train.reshape(-1, 1)).ravel()
        
        # Train model
        self.models["regressor"].fit(X_train_scaled, y_train_scaled)
        
        # Evaluate
        y_pred_scaled = self.models["regressor"].predict(X_test_scaled)
        y_pred = self.scalers["target_scaler"].inverse_transform(y_pred_scaled.reshape(-1, 1)).ravel()
        mse = mean_squared_error(y_test, y_pred)
        
        logger.info(f"Reaction regressor MSE: {mse:.3f}")
        
        return {
            "mse": mse,
            "rmse": np.sqrt(mse),
            "train_size": len(X_train),
            "test_size": len(X_test),
            "num_features": X_train.shape[1]
        }
    
    def predict_reaction_feasibility(
        self,
        reaction: BiochemicalReaction,
        network: Optional[Network] = None
    ) -> PredictionResult:
        """Predict reaction feasibility."""
        if not self.is_trained:
            raise ValueError("Model must be trained before making predictions")
        
        # Extract features
        features = self.extract_reaction_features(reaction, network)
        feature_vector = self._features_to_vector(features)
        feature_vector_scaled = self.scalers["feature_scaler"].transform([feature_vector])
        
        # Make prediction
        prediction_proba = self.models["classifier"].predict_proba(feature_vector_scaled)[0]
        prediction = self.models["classifier"].classes_[np.argmax(prediction_proba)]
        confidence = np.max(prediction_proba)
        
        # Get alternative predictions
        alternative_predictions = []
        for i, prob in enumerate(prediction_proba):
            if prob > 0.1:  # Only include predictions with > 10% probability
                alternative_predictions.append((self.models["classifier"].classes_[i], prob))
        
        # Generate explanation
        explanation = self._generate_reaction_explanation(reaction, features, prediction, confidence)
        
        return PredictionResult(
            prediction=prediction,
            confidence=confidence,
            features=features,
            explanation=explanation,
            alternative_predictions=alternative_predictions,
            model_info={
                "model_type": self.model_type,
                "trained": self.is_trained,
                "num_classes": len(self.models["classifier"].classes_)
            }
        )
    
    def predict_reaction_property(
        self,
        reaction: BiochemicalReaction,
        property_name: str,
        network: Optional[Network] = None
    ) -> PredictionResult:
        """Predict a specific reaction property."""
        if not self.is_trained:
            raise ValueError("Model must be trained before making predictions")
        
        # Extract features
        features = self.extract_reaction_features(reaction, network)
        feature_vector = self._features_to_vector(features)
        feature_vector_scaled = self.scalers["feature_scaler"].transform([feature_vector])
        
        # Make prediction
        prediction_scaled = self.models["regressor"].predict(feature_vector_scaled)[0]
        prediction = self.scalers["target_scaler"].inverse_transform([[prediction_scaled]])[0][0]
        
        # Calculate confidence (simplified)
        confidence = 0.7  # Placeholder for actual confidence calculation
        
        # Generate explanation
        explanation = f"Predicted {property_name}: {prediction:.3f}"
        
        return PredictionResult(
            prediction=prediction,
            confidence=confidence,
            features=features,
            explanation=explanation,
            alternative_predictions=[],  # Not applicable for regression
            model_info={
                "model_type": self.model_type,
                "trained": self.is_trained,
                "property_name": property_name
            }
        )
    
    def train_pathway_classifier(
        self,
        pathways: List[PathwayRecord],
        labels: List[str],
        network: Optional[Network] = None
    ) -> Dict[str, float]:
        """Train a classifier for pathway prediction."""
        logger.info(f"Training pathway classifier with {len(pathways)} pathways")
        
        # Extract features
        features = []
        for pathway in pathways:
            feature_vector = self.extract_pathway_features(pathway, network)
            features.append(self._features_to_vector(feature_vector))
        
        # Split data
        X_train, X_test, y_train, y_test = train_test_split(
            features, labels, test_size=0.2, random_state=42
        )
        
        # Scale features
        X_train_scaled = self.scalers["feature_scaler"].fit_transform(X_train)
        X_test_scaled = self.scalers["feature_scaler"].transform(X_test)
        
        # Train model
        self.models["classifier"].fit(X_train_scaled, y_train)
        
        # Evaluate
        y_pred = self.models["classifier"].predict(X_test_scaled)
        accuracy = accuracy_score(y_test, y_pred)
        
        logger.info(f"Pathway classifier accuracy: {accuracy:.3f}")
        
        return {
            "accuracy": accuracy,
            "train_size": len(X_train),
            "test_size": len(X_test),
            "num_features": X_train.shape[1]
        }
    
    def predict_pathway_function(
        self,
        pathway: PathwayRecord,
        network: Optional[Network] = None
    ) -> PredictionResult:
        """Predict pathway function."""
        if not self.is_trained:
            raise ValueError("Model must be trained before making predictions")
        
        # Extract features
        features = self.extract_pathway_features(pathway, network)
        feature_vector = self._features_to_vector(features)
        feature_vector_scaled = self.scalers["feature_scaler"].transform([feature_vector])
        
        # Make prediction
        prediction_proba = self.models["classifier"].predict_proba(feature_vector_scaled)[0]
        prediction = self.models["classifier"].classes_[np.argmax(prediction_proba)]
        confidence = np.max(prediction_proba)
        
        # Get alternative predictions
        alternative_predictions = []
        for i, prob in enumerate(prediction_proba):
            if prob > 0.1:  # Only include predictions with > 10% probability
                alternative_predictions.append((self.models["classifier"].classes_[i], prob))
        
        # Generate explanation
        explanation = self._generate_pathway_explanation(pathway, features, prediction, confidence)
        
        return PredictionResult(
            prediction=prediction,
            confidence=confidence,
            features=features,
            explanation=explanation,
            alternative_predictions=alternative_predictions,
            model_info={
                "model_type": self.model_type,
                "trained": self.is_trained,
                "num_classes": len(self.models["classifier"].classes_)
            }
        )
    
    def suggest_metabolic_engineering_targets(
        self,
        network: Network,
        objective: str = "yield"
    ) -> List[Tuple[str, float]]:
        """Suggest metabolic engineering targets."""
        logger.info(f"Suggesting engineering targets for objective: {objective}")
        
        # Calculate importance scores for all reactions
        importance_scores = []
        
        for reaction in network.reactions:
            # Extract features
            features = self.extract_reaction_features(reaction, network)
            feature_vector = self._features_to_vector(features)
            feature_vector_scaled = self.scalers["feature_scaler"].transform([feature_vector])
            
            # Predict impact
            if objective == "yield":
                # Predict reaction flux
                impact = self.models["regressor"].predict(feature_vector_scaled)[0]
            elif objective == "robustness":
                # Predict robustness contribution
                impact = features.degree_centrality + features.betweenness_centrality
            else:
                # Use default scoring
                impact = features.degree_centrality
            
            importance_scores.append((reaction.id, float(impact)))
        
        # Sort by importance
        importance_scores.sort(key=lambda x: x[1], reverse=True)
        
        return importance_scores[:10]  # Return top 10 targets
    
    def _features_to_vector(self, features: Union[ReactionFeatures, PathwayFeatures]) -> List[float]:
        """Convert features to vector format."""
        if isinstance(features, ReactionFeatures):
            return [
                features.num_substrates,
                features.num_products,
                features.num_participants,
                features.substrate_product_ratio,
                float(features.is_balanced),
                features.avg_molecular_weight,
                features.charge_balance,
                float(features.has_currency_metabolites),
                features.degree_centrality,
                features.betweenness_centrality,
                features.closeness_centrality,
                features.num_evidence_sources,
                features.evidence_quality_score,
                float(features.is_recent),
                float(features.has_curated_data)
            ]
        elif isinstance(features, PathwayFeatures):
            return [
                features.num_reactions,
                features.num_metabolites,
                features.connectivity_score,
                features.density,
                float(features.is_reversible),
                features.direction_consistency,
                features.balance_score,
                features.completeness_score,
                features.robustness_score,
                features.num_evidence_sources,
                features.evidence_quality_score
            ]
        else:
            raise ValueError("Unknown feature type")
    
    def _estimate_molecular_weight(self, reaction: BiochemicalReaction) -> float:
        """Estimate molecular weight of reaction participants."""
        # Simplified estimation
        total_weight = 0
        count = 0
        
        for participant in reaction.substrates + reaction.products:
            if participant.name:
                # Rough estimate based on name length
                weight = len(participant.name) * 10  # Very rough estimate
                total_weight += weight
                count += 1
        
        return total_weight / count if count > 0 else 0
    
    def _estimate_charge_balance(self, reaction: BiochemicalReaction) -> int:
        """Estimate charge balance of reaction."""
        # Simplified estimation
        total_charge = 0
        
        for participant in reaction.substrates + reaction.products:
            # Assume neutral if no charge info
            charge = getattr(participant, 'charge', 0)
            total_charge += charge
        
        return total_charge
    
    def _has_currency_metabolites(self, reaction: BiochemicalReaction) -> bool:
        """Check if reaction involves currency metabolites."""
        currency_metabolites = {"C00001", "C00002", "C00008", "C00009", "C00013"}
        
        for participant in reaction.substrates + reaction.products:
            if participant.compound_id in currency_metabolites:
                return True
        
        return False
    
    def _calculate_degree_centrality(self, reaction: BiochemicalReaction, network: Network) -> float:
        """Calculate degree centrality of reaction."""
        # Create a bipartite graph and project to reaction nodes
        reaction_nodes = [r.id for r in network.reactions]
        metabolite_nodes = [m for m in network.graph.nodes if m.startswith('m:')]
        
        if not reaction_nodes or not metabolite_nodes:
            return 0.0
        
        # Calculate degree centrality
        degrees = dict(network.graph.degree(reaction_nodes))
        max_degree = max(degrees.values()) if degrees else 1
        
        return degrees.get(reaction.id, 0) / max_degree
    
    def _calculate_betweenness_centrality(self, reaction: BiochemicalReaction, network: Network) -> float:
        """Calculate betweenness centrality of reaction."""
        # Simplified calculation
        centrality_values = nx.betweenness_centrality(network.graph)
        return centrality_values.get(reaction.id, 0.0)
    
    def _calculate_closeness_centrality(self, reaction: BiochemicalReaction, network: Network) -> float:
        """Calculate closeness centrality of reaction."""
        # Simplified calculation
        centrality_values = nx.closeness_centrality(network.graph)
        return centrality_values.get(reaction.id, 0.0)
    
    def _calculate_evidence_quality(self, reaction: BiochemicalReaction) -> float:
        """Calculate evidence quality score for reaction."""
        # Count different evidence sources
        sources = set()
        for participant in reaction.substrates + reaction.products:
            sources.add(participant.source)
        
        # Score based on number of sources and their quality
        quality_scores = {
            SourceName.KEGG: 0.8,
            SourceName.RHEA: 0.9,
            SourceName.UNIPROT: 0.7,
            SourceName.CHEBI: 0.6
        }
        
        total_score = 0
        for source in sources:
            total_score += quality_scores.get(source, 0.5)
        
        return total_score / len(sources) if sources else 0.0
    
    def _is_recent_reaction(self, reaction: BiochemicalReaction) -> bool:
        """Check if reaction is recent."""
        # Simplified check based on provenance
        for provenance in getattr(reaction, 'provenance', []):
            if "2023" in provenance.record_id or "2024" in provenance.record_id:
                return True
        
        return False
    
    def _has_curated_data(self, reaction: BiochemicalReaction) -> bool:
        """Check if reaction has curated data."""
        # Check if reaction has complete information
        return (hasattr(reaction, 'equation_complete') and reaction.equation_complete and
                hasattr(reaction, 'usable_for_stoichiometry') and reaction.usable_for_stoichiometry)
    
    def _calculate_pathway_connectivity(self, pathway: PathwayRecord) -> float:
        """Calculate connectivity score for pathway."""
        if not pathway.reactions:
            return 0.0
        
        # Create a graph of metabolites
        metabolites = set()
        edges = []
        
        for reaction in pathway.reactions:
            participants = set()
            for participant in reaction.substrates + reaction.products:
                participants.add(participant.compound_id)
                metabolites.add(participant.compound_id)
            
            if len(participants) >= 2:
                edges.append(tuple(sorted(participants)))
        
        if not metabolites or not edges:
            return 0.0
        
        # Calculate connectivity
        max_possible_edges = len(metabolites) * (len(metabolites) - 1) / 2
        actual_edges = len(set(edges))
        
        return actual_edges / max_possible_edges if max_possible_edges > 0 else 0.0
    
    def _calculate_pathway_density(self, pathway: PathwayRecord) -> float:
        """Calculate density of pathway."""
        if not pathway.reactions:
            return 0.0
        
        # Calculate number of possible connections
        num_metabolites = len(set(
            p.compound_id for r in pathway.reactions 
            for p in r.substrates + r.products
        ))
        
        max_possible_edges = num_metabolites * (num_metabolites - 1) / 2
        actual_edges = len(pathway.reactions)
        
        return actual_edges / max_possible_edges if max_possible_edges > 0 else 0.0
    
    def _calculate_direction_consistency(self, pathway: PathwayRecord) -> float:
        """Calculate direction consistency of pathway."""
        if not pathway.reactions:
            return 0.0
        
        consistent_reactions = 0
        pathway_direction = pathway.direction
        
        for reaction in pathway.reactions:
            if (pathway_direction == PhysiologicalDirection.LEFT_TO_RIGHT and
                reaction.equation_direction == EquationDirection.LEFT_TO_RIGHT):
                consistent_reactions += 1
            elif (pathway_direction == PhysiologicalDirection.RIGHT_TO_LEFT and
                  reaction.equation_direction == EquationDirection.RIGHT_TO_LEFT):
                consistent_reactions += 1
            elif (pathway_direction == PhysiologicalDirection.UNKNOWN or
                  reaction.equation_direction == EquationDirection.BIDIRECTIONAL):
                consistent_reactions += 1
        
        return consistent_reactions / len(pathway.reactions)
    
    def _calculate_pathway_balance_score(self, pathway: PathwayRecord) -> float:
        """Calculate balance score for pathway."""
        if not pathway.reactions:
            return 0.0
        
        balanced_reactions = 0
        for reaction in pathway.reactions:
            if getattr(reaction, 'is_balanced', False):
                balanced_reactions += 1
        
        return balanced_reactions / len(pathway.reactions)
    
    def _calculate_pathway_completeness(self, pathway: PathwayRecord) -> float:
        """Calculate completeness score for pathway."""
        if not pathway.reactions:
            return 0.0
        
        complete_reactions = 0
        for reaction in pathway.reactions:
            if (hasattr(reaction, 'equation_complete') and reaction.equation_complete and
                hasattr(reaction, 'usable_for_stoichiometry') and reaction.usable_for_stoichiometry):
                complete_reactions += 1
        
        return complete_reactions / len(pathway.reactions)
    
    def _classify_pathway_type(self, pathway: PathwayRecord) -> str:
        """Classify pathway type."""
        # Simple classification based on direction and reactions
        if pathway.direction.value == "biosynthesis":
            return "biosynthetic"
        elif pathway.direction.value == "degradation":
            return "degradative"
        elif pathway.direction.value == "bidirectional":
            return "bidirectional"
        else:
            return "unknown"
    
    def _has_pathway_bottlenecks(self, pathway: PathwayRecord) -> bool:
        """Check if pathway has bottlenecks."""
        # Simple check for reactions with many participants
        for reaction in pathway.reactions:
            if len(reaction.substrates) + len(reaction.products) >= 4:
                return True
        
        return False
    
    def _calculate_pathway_robustness(self, pathway: PathwayRecord) -> float:
        """Calculate robustness score for pathway."""
        # Simplified robustness calculation
        if not pathway.reactions:
            return 0.0
        
        # Count redundant reactions
        redundant_count = 0
        for i, reaction1 in enumerate(pathway.reactions):
            for reaction2 in pathway.reactions[i+1:]:
                if self._are_reactions_similar(reaction1, reaction2):
                    redundant_count += 1
                    break
        
        # Robustness increases with redundancy
        return min(1.0, redundant_count / len(pathway.reactions))
    
    def _are_reactions_similar(self, reaction1: BiochemicalReaction, reaction2: BiochemicalReaction) -> bool:
        """Check if two reactions are similar."""
        participants1 = {
            p.compound_id for p in reaction1.substrates + reaction1.products
        }
        participants2 = {
            p.compound_id for p in reaction2.substrates + reaction2.products
        }
        
        return participants1 == participants2
    
    def _calculate_pathway_evidence_quality(self, pathway: PathwayRecord) -> float:
        """Calculate evidence quality score for pathway."""
        if not pathway.reactions:
            return 0.0
        
        # Calculate average quality of reactions
        total_quality = 0
        for reaction in pathway.reactions:
            total_quality += self._calculate_evidence_quality(reaction)
        
        return total_quality / len(pathway.reactions)
    
    def _generate_reaction_explanation(
        self,
        reaction: BiochemicalReaction,
        features: ReactionFeatures,
        prediction: str,
        confidence: float
    ) -> str:
        """Generate explanation for reaction prediction."""
        explanation = f"Predicted {prediction} with {confidence:.1%} confidence. "
        
        if features.is_balanced:
            explanation += "The reaction is balanced. "
        
        if features.has_currency_metabolites:
            explanation += "The reaction involves currency metabolites. "
        
        if features.degree_centrality > 0.5:
            explanation += "The reaction has high connectivity in the network. "
        
        if features.num_evidence_sources > 1:
            evidence_text = "multiple evidence sources" if features.num_evidence_sources > 1 else "single evidence source"
            explanation += f"The prediction is supported by {evidence_text}. "
        
        return explanation
    
    def _generate_pathway_explanation(
        self,
        pathway: PathwayRecord,
        features: PathwayFeatures,
        prediction: str,
        confidence: float
    ) -> str:
        """Generate explanation for pathway prediction."""
        explanation = f"Predicted {prediction} pathway with {confidence:.1%} confidence. "
        
        if features.is_reversible:
            explanation += "The pathway is reversible. "
        
        if features.balance_score > 0.5:
            explanation += "The pathway has good balance. "
        
        if features.connectivity_score > 0.5:
            explanation += "The pathway has high connectivity. "
        
        if features.robustness_score > 0.5:
            explanation += "The pathway is robust. "
        
        return explanation


# Utility functions
def create_reaction_dataset(reactions: List[BiochemicalReaction]) -> pd.DataFrame:
    """Create a dataset from reactions for ML training."""
    ml_system = BiochemistryML()
    
    data = []
    for reaction in reactions:
        features = ml_system.extract_reaction_features(reaction)
        feature_vector = ml_system._features_to_vector(features)
        
        data.append({
            'reaction_id': reaction.id,
            'num_substrates': features.num_substrates,
            'num_products': features.num_products,
            'num_participants': features.num_participants,
            'substrate_product_ratio': features.substrate_product_ratio,
            'is_balanced': features.is_balanced,
            'avg_molecular_weight': features.avg_molecular_weight,
            'charge_balance': features.charge_balance,
            'has_currency_metabolites': features.has_currency_metabolites,
            'degree_centrality': features.degree_centrality,
            'betweenness_centrality': features.betweenness_centrality,
            'closeness_centrality': features.closeness_centrality,
            'num_evidence_sources': features.num_evidence_sources,
            'evidence_quality_score': features.evidence_quality_score,
            'is_recent': features.is_recent,
            'has_curated_data': features.has_curated_data
        })
    
    return pd.DataFrame(data)


def create_pathway_dataset(pathways: List[PathwayRecord]) -> pd.DataFrame:
    """Create a dataset from pathways for ML training."""
    ml_system = BiochemistryML()
    
    data = []
    for pathway in pathways:
        features = ml_system.extract_pathway_features(pathway)
        feature_vector = ml_system._features_to_vector(features)
        
        data.append({
            'pathway_id': pathway.id,
            'num_reactions': features.num_reactions,
            'num_metabolites': features.num_metabolites,
            'connectivity_score': features.connectivity_score,
            'density': features.density,
            'is_reversible': features.is_reversible,
            'direction_consistency': features.direction_consistency,
            'balance_score': features.balance_score,
            'completeness_score': features.completeness_score,
            'pathway_type': features.pathway_type,
            'has_bottlenecks': features.has_bottlenecks,
            'robustness_score': features.robustness_score,
            'num_evidence_sources': features.num_evidence_sources,
            'evidence_quality_score': features.evidence_quality_score
        })
    
    return pd.DataFrame(data)