"""
Integration module for enhanced biochemistry analysis.

This module provides a unified interface for all enhanced biochemistry functionality,
including advanced analysis, machine learning, and visualization capabilities.
"""

from __future__ import annotations

import asyncio
import logging
from dataclasses import dataclass, field
from datetime import datetime, timezone
from typing import Any, Dict, List, Optional, Tuple, Union
from pydantic import Field

import numpy as np
import pandas as pd
from concurrent.futures import ThreadPoolExecutor

from .models import (
    BiochemicalReaction,
    PathwayRecord,
    IdentifiedCompound,
    EvidenceStatus,
    SourceName,
)
from .databases import ADAPTERS, SourceAdapter
from .network import MetabolicNetwork as Network, find_routes
from .pathways import find_pathways
from .balance import balance_reaction
from .enhancements import BiochemistryEnhancer, PathwayAnalysisResult, NetworkOptimizationResult
from .network_analysis import NetworkAnalyzer, NetworkTopology, CentralityMeasures
from .ml_prediction import BiochemistryML, PredictionResult
from .visualization_enhanced import BiochemistryVisualizer, VisualizationConfig


logger = logging.getLogger(__name__)


@dataclass
class AnalysisSession:
    """Represents a complete biochemistry analysis session."""
    
    # Session info
    session_id: str
    created_at: datetime = field(default_factory=lambda: datetime.now(timezone.utc))
    
    # Input data
    compounds: List[IdentifiedCompound]
    pathways: List[PathwayRecord]
    networks: List[Network]
    
    # Analysis results
    pathway_analyses: List[PathwayAnalysisResult] = field(default_factory=list)
    network_analyses: List[Dict[str, Any]] = field(default_factory=list)
    ml_predictions: List[PredictionResult] = field(default_factory=list)
    optimizations: List[NetworkOptimizationResult] = field(default_factory=list)
    
    # Visualization results
    visualizations: List[Dict[str, Any]] = field(default_factory=list)
    
    # Configuration
    config: Dict[str, Any] = field(default_factory=dict)
    
    # Metadata
    metadata: Dict[str, Any] = field(default_factory=dict)


@dataclass
class AnalysisReport:
    """Comprehensive analysis report."""
    
    # Summary
    session_id: str
    generated_at: datetime = field(default_factory=lambda: datetime.now(timezone.utc))
    
    # Results summary
    total_pathways: int
    total_networks: int
    total_predictions: int
    total_optimizations: int
    
    # Key findings
    key_insights: List[str] = field(default_factory=list)
    recommendations: List[str] = field(default_factory=list)
    
    # Detailed results
    pathway_results: List[PathwayAnalysisResult] = field(default_factory=list)
    network_results: List[Dict[str, Any]] = field(default_factory=list)
    prediction_results: List[PredictionResult] = field(default_factory=list)
    optimization_results: List[NetworkOptimizationResult] = field(default_factory=list)
    
    # Visualizations
    visualization_links: List[str] = field(default_factory=list)
    
    # Metadata
    metadata: Dict[str, Any] = field(default_factory=dict)


class BiochemistryIntegrator:
    """Main integration class for enhanced biochemistry analysis."""
    
    def __init__(
        self,
        max_workers: int = 4,
        cache_ttl: int = 3600,
        ml_model: str = "random_forest",
        visualization_config: Optional[VisualizationConfig] = None
    ):
        """Initialize the integrator with configuration."""
        self.max_workers = max_workers
        self.cache_ttl = cache_ttl
        
        # Initialize components
        self.enhancer = BiochemistryEnhancer(max_workers, cache_ttl)
        self.analyzer = NetworkAnalyzer()
        self.ml_system = BiochemistryML(ml_model)
        self.visualizer = BiochemistryVisualizer(visualization_config)
        
        # Session management
        self.sessions: Dict[str, AnalysisSession] = {}
        self._executor = ThreadPoolExecutor(max_workers=max_workers)
        
        logger.info("BiochemistryIntegrator initialized")
    
    async def create_analysis_session(
        self,
        compound_queries: List[str],
        organism_id: Optional[str] = None,
        config: Optional[Dict[str, Any]] = None
    ) -> str:
        """Create a new analysis session."""
        logger.info("Creating new analysis session")
        
        # Generate session ID
        session_id = f"session_{datetime.now(timezone.utc).strftime('%Y%m%d_%H%M%S')}"
        
        # Identify compounds
        compounds = []
        for query in compound_queries:
            try:
                compound = await asyncio.get_event_loop().run_in_executor(
                    self._executor,
                    lambda: self._identify_compound(query)
                )
                compounds.append(compound)
            except Exception as e:
                logger.error(f"Failed to identify compound {query}: {e}")
        
        # Find pathways
        pathways = []
        for compound in compounds:
            try:
                found_pathways, _ = await asyncio.get_event_loop().run_in_executor(
                    self._executor,
                    lambda: find_pathways(
                        compound,
                        ADAPTERS,
                        max_pathways=config.get("max_pathways", 10) if config else 10,
                        max_reactions=config.get("max_reactions", 50) if config else 50
                    )
                )
                pathways.extend(found_pathways)
            except Exception as e:
                logger.error(f"Failed to find pathways for compound {compound.query}: {e}")
        
        # Remove duplicates
        pathways = list(set(pathways))
        
        # Build networks
        networks = []
        for pathway in pathways:
            try:
                network = await asyncio.get_event_loop().run_in_executor(
                    self._executor,
                    lambda: self._build_network(pathway, config)
                )
                networks.append(network)
            except Exception as e:
                logger.error(f"Failed to build network for pathway {pathway.id}: {e}")
        
        # Remove duplicates
        networks = list(set(networks))
        
        # Create session
        session = AnalysisSession(
            session_id=session_id,
            compounds=compounds,
            pathways=pathways,
            networks=networks,
            config=config or {}
        )
        
        self.sessions[session_id] = session
        
        logger.info(f"Created session {session_id} with {len(pathways)} pathways and {len(networks)} networks")
        return session_id
    
    async def run_comprehensive_analysis(
        self,
        session_id: str,
        ml_training: bool = False,
        visualization: bool = True
    ) -> AnalysisReport:
        """Run comprehensive analysis on a session."""
        logger.info(f"Running comprehensive analysis for session {session_id}")
        
        if session_id not in self.sessions:
            raise ValueError(f"Session {session_id} not found")
        
        session = self.sessions[session_id]
        
        # Analyze pathways
        pathway_tasks = []
        for pathway in session.pathways:
            task = self.enhancer.analyze_pathway_comprehensively(pathway, ADAPTERS)
            pathway_tasks.append(task)
        
        pathway_results = await asyncio.gather(*pathway_tasks)
        session.pathway_analyses.extend(pathway_results)
        
        # Analyze networks
        network_tasks = []
        for network in session.networks:
            task = asyncio.get_event_loop().run_in_executor(
                self._executor,
                self._analyze_network,
                network
            )
            network_tasks.append(task)
        
        network_results = await asyncio.gather(*network_tasks)
        session.network_analyses.extend(network_results)
        
        # Train ML models if requested
        if ml_training and session.pathways and session.networks:
            await self._train_ml_models(session)
        
        # Make predictions
        prediction_tasks = []
        for pathway in session.pathways:
            task = asyncio.get_event_loop().run_in_executor(
                self._executor,
                self._make_pathway_prediction,
                pathway
            )
            prediction_tasks.append(task)
        
        prediction_results = await asyncio.gather(*prediction_tasks)
        session.ml_predictions.extend(prediction_results)
        
        # Optimize networks
        optimization_tasks = []
        for network in session.networks:
            task = self.enhancer.optimize_network(network, "efficiency")
            optimization_tasks.append(task)
        
        optimization_results = await asyncio.gather(*optimization_tasks)
        session.optimizations.extend(optimization_results)
        
        # Create visualizations
        if visualization:
            await self._create_visualizations(session)
        
        # Generate report
        report = self._generate_report(session)
        
        logger.info(f"Completed comprehensive analysis for session {session_id}")
        return report
    
    async def run_pathway_analysis(
        self,
        session_id: str,
        pathway_ids: Optional[List[str]] = None
    ) -> List[PathwayAnalysisResult]:
        """Run detailed pathway analysis."""
        logger.info(f"Running pathway analysis for session {session_id}")
        
        if session_id not in self.sessions:
            raise ValueError(f"Session {session_id} not found")
        
        session = self.sessions[session_id]
        
        # Filter pathways if specified
        if pathway_ids:
            pathways = [p for p in session.pathways if p.id in pathway_ids]
        else:
            pathways = session.pathways
        
        # Analyze pathways
        pathway_tasks = []
        for pathway in pathways:
            task = self.enhancer.analyze_pathway_comprehensively(pathway, ADAPTERS)
            pathway_tasks.append(task)
        
        pathway_results = await asyncio.gather(*pathway_tasks)
        
        # Update session
        session.pathway_analyses.extend(pathway_results)
        
        return pathway_results
    
    async def run_network_analysis(
        self,
        session_id: str,
        network_ids: Optional[List[str]] = None
    ) -> List[Dict[str, Any]]:
        """Run detailed network analysis."""
        logger.info(f"Running network analysis for session {session_id}")
        
        if session_id not in self.sessions:
            raise ValueError(f"Session {session_id} not found")
        
        session = self.sessions[session_id]
        
        # Filter networks if specified
        if network_ids:
            networks = [n for n in session.networks if n.id in network_ids]
        else:
            networks = session.networks
        
        # Analyze networks
        network_tasks = []
        for network in networks:
            task = asyncio.get_event_loop().run_in_executor(
                self._executor,
                self._analyze_network,
                network
            )
            network_tasks.append(task)
        
        network_results = await asyncio.gather(*network_tasks)
        
        # Update session
        session.network_analyses.extend(network_results)
        
        return network_results
    
    async def run_ml_predictions(
        self,
        session_id: str,
        ml_training: bool = True
    ) -> List[PredictionResult]:
        """Run ML predictions."""
        logger.info(f"Running ML predictions for session {session_id}")
        
        if session_id not in self.sessions:
            raise ValueError(f"Session {session_id} not found")
        
        session = self.sessions[session_id]
        
        # Train models if requested
        if ml_training and session.pathways and session.networks:
            await self._train_ml_models(session)
        
        # Make predictions
        prediction_tasks = []
        for pathway in session.pathways:
            task = asyncio.get_event_loop().run_in_executor(
                self._executor,
                self._make_pathway_prediction,
                pathway
            )
            prediction_tasks.append(task)
        
        prediction_results = await asyncio.gather(*prediction_tasks)
        
        # Update session
        session.ml_predictions.extend(prediction_results)
        
        return prediction_results
    
    async def optimize_networks(
        self,
        session_id: str,
        objectives: List[str] = None
    ) -> List[NetworkOptimizationResult]:
        """Optimize networks."""
        logger.info(f"Optimizing networks for session {session_id}")
        
        if session_id not in self.sessions:
            raise ValueError(f"Session {session_id} not found")
        
        session = self.sessions[session_id]
        objectives = objectives or ["efficiency", "robustness", "coverage"]
        
        optimization_tasks = []
        for network in session.networks:
            for objective in objectives:
                task = self.enhancer.optimize_network(network, objective)
                optimization_tasks.append(task)
        
        optimization_results = await asyncio.gather(*optimization_tasks)
        
        # Update session
        session.optimizations.extend(optimization_results)
        
        return optimization_results
    
    async def create_visualizations(
        self,
        session_id: str,
        formats: List[str] = None
    ) -> List[str]:
        """Create visualizations for session."""
        logger.info(f"Creating visualizations for session {session_id}")
        
        if session_id not in self.sessions:
            raise ValueError(f"Session {session_id} not found")
        
        session = self.sessions[session_id]
        formats = formats or ["html", "png"]
        
        # Create visualizations
        visualization_links = await self._create_visualizations(session, formats)
        
        # Update session
        session.visualizations.extend([
            {"format": fmt, "link": link}
            for fmt, link in zip(formats, visualization_links)
        ])
        
        return visualization_links
    
    def get_session(self, session_id: str) -> Optional[AnalysisSession]:
        """Get analysis session by ID."""
        return self.sessions.get(session_id)
    
    def list_sessions(self) -> List[str]:
        """List all session IDs."""
        return list(self.sessions.keys())
    
    def delete_session(self, session_id: str) -> bool:
        """Delete analysis session."""
        if session_id in self.sessions:
            del self.sessions[session_id]
            return True
        return False
    
    def get_session_report(self, session_id: str) -> Optional[AnalysisReport]:
        """Get analysis report for session."""
        if session_id not in self.sessions:
            return None
        
        session = self.sessions[session_id]
        return self._generate_report(session)
    
    # Helper methods
    def _identify_compound(self, query: str) -> IdentifiedCompound:
        """Identify a compound."""
        from .structures import identify
        
        compound = identify(query, ADAPTERS)
        return compound
    
    def _build_network(self, pathway: PathwayRecord, config: Optional[Dict[str, Any]]) -> Network:
        """Build network from pathway."""
        from .network import build_network
        
        network = build_network(
            [pathway],
            ADAPTERS,
            max_reactions=config.get("max_reactions", 100) if config else 100
        )
        return network
    
    def _analyze_network(self, network: Network) -> Dict[str, Any]:
        """Analyze a network."""
        topology = self.analyzer.analyze_topology(network)
        centrality = self.analyzer.calculate_centrality(network)
        robustness = self.analyzer.assess_robustness(network)
        communities = self.analyzer.detect_communities(network)
        
        return {
            "topology": topology,
            "centrality": centrality,
            "robustness": robustness,
            "communities": communities
        }
    
    async def _train_ml_models(self, session: AnalysisSession):
        """Train ML models for session."""
        logger.info("Training ML models")
        
        # Prepare training data
        pathway_labels = [p.id for p in session.pathways]
        reaction_labels = [r.id for r in session.networks[0].reactions] if session.networks else []
        
        # Train pathway classifier
        if session.pathways:
            pathway_labels = [self._classify_pathway(p) for p in session.pathways]
            await asyncio.get_event_loop().run_in_executor(
                self._executor,
                self.ml_system.train_pathway_classifier,
                session.pathways,
                pathway_labels
            )
        
        # Train reaction classifier
        if session.networks and session.networks[0].reactions:
            reaction_labels = [self._classify_reaction(r) for r in session.networks[0].reactions]
            await asyncio.get_event_loop().run_in_executor(
                self._executor,
                self.ml_system.train_reaction_classifier,
                session.networks[0].reactions,
                reaction_labels,
                session.networks[0]
            )
    
    def _classify_pathway(self, pathway: PathwayRecord) -> str:
        """Classify pathway type."""
        if pathway.direction.value == "biosynthesis":
            return "biosynthetic"
        elif pathway.direction.value == "degradation":
            return "degradative"
        elif pathway.direction.value == "bidirectional":
            return "bidirectional"
        else:
            return "unknown"
    
    def _classify_reaction(self, reaction: BiochemicalReaction) -> str:
        """Classify reaction type."""
        num_substrates = len(reaction.substrates)
        num_products = len(reaction.products)
        
        if num_substrates == 1 and num_products == 1:
            return "isomerization"
        elif num_substrates == 1 and num_products > 1:
            return "decomposition"
        elif num_substrates > 1 and num_products == 1:
            return "synthesis"
        elif num_substrates > 1 and num_products > 1:
            return "transformation"
        else:
            return "unknown"
    
    def _make_pathway_prediction(self, pathway: PathwayRecord) -> PredictionResult:
        """Make pathway prediction."""
        return self.ml_system.predict_pathway_function(pathway)
    
    async def _create_visualizations(self, session: AnalysisSession, formats: List[str]) -> List[str]:
        """Create visualizations for session."""
        visualization_links = []
        
        # Create pathway visualizations
        for pathway in session.pathways:
            for fmt in formats:
                try:
                    viz = self.visualizer.visualize_pathway(pathway)
                    filename = f"session_{session.session_id}_pathway_{pathway.id}.{fmt}"
                    link = self.visualizer.export_visualization(viz, filename, fmt)
                    visualization_links.append(link)
                except Exception as e:
                    logger.error(f"Failed to create pathway visualization: {e}")
        
        # Create network visualizations
        for network in session.networks:
            for fmt in formats:
                try:
                    # Get network analysis results
                    network_analysis = next(
                        (na for na in session.network_analyses if na["network_id"] == network.id),
                        None
                    )
                    
                    viz = self.visualizer.visualize_network(
                        network,
                        network_analysis.get("topology") if network_analysis else None,
                        network_analysis.get("centrality") if network_analysis else None,
                        network_analysis.get("communities") if network_analysis else None
                    )
                    
                    filename = f"session_{session.session_id}_network_{network.id}.{fmt}"
                    link = self.visualizer.export_visualization(viz, filename, fmt)
                    visualization_links.append(link)
                except Exception as e:
                    logger.error(f"Failed to create network visualization: {e}")
        
        # Create dashboard
        try:
            dashboard = self.visualizer.create_dashboard(
                pathways=session.pathways[:5],  # Limit to first 5 pathways
                networks=session.networks[:2],  # Limit to first 2 networks
                topology=session.network_analyses[0].get("topology") if session.network_analyses else None,
                centrality=session.network_analyses[0].get("centrality") if session.network_analyses else None,
                communities=session.network_analyses[0].get("communities") if session.network_analyses else None
            )
            
            filename = f"session_{session.session_id}_dashboard.html"
            link = self.visualizer.export_visualization(dashboard, filename, "html")
            visualization_links.append(link)
        except Exception as e:
            logger.error(f"Failed to create dashboard: {e}")
        
        return visualization_links
    
    def _generate_report(self, session: AnalysisSession) -> AnalysisReport:
        """Generate analysis report."""
        logger.info(f"Generating report for session {session.session_id}")
        
        # Key insights
        key_insights = []
        recommendations = []
        
        # Analyze pathway results
        if session.pathway_analyses:
            avg_connectivity = np.mean([pa.connectivity_score for pa in session.pathway_analyses])
            avg_balance = np.mean([pa.balance_status["balanced"] / len(pa.balance_status) for pa in session.pathway_analyses])
            
            if avg_connectivity < 0.5:
                key_insights.append("Low connectivity in pathways suggests potential bottlenecks")
                recommendations.append("Consider adding alternative pathways to improve connectivity")
            
            if avg_balance < 0.7:
                key_insights.append("Many pathways have unbalanced reactions")
                recommendations.append("Focus on balancing reactions to improve pathway efficiency")
        
        # Analyze network results
        if session.network_analyses:
            for analysis in session.network_analyses:
                robustness = analysis.get("robustness", {})
                if robustness.get("connectivity_robustness", 0) < 0.5:
                    key_insights.append("Network has low connectivity robustness")
                    recommendations.append("Add redundant reactions to improve robustness")
                
                if robustness.get("critical_reactions", []):
                    key_insights.append(f"Found {len(robustness['critical_reactions'])} critical reactions")
                    recommendations.append("Protect critical reactions from perturbations")
        
        # Analyze ML predictions
        if session.ml_predictions:
            high_confidence = [p for p in session.ml_predictions if p.confidence > 0.8]
            if high_confidence:
                key_insights.append(f"High confidence predictions for {len(high_confidence)} pathways")
                recommendations.append("Use high-confidence predictions for experimental validation")
        
        # Analyze optimizations
        if session.optimizations:
            avg_improvement = np.mean([o.efficiency_gain for o in session.optimizations])
            if avg_improvement > 0.1:
                key_insights.append(f"Network optimization improved efficiency by {avg_improvement:.1%}")
                recommendations.append("Implement optimized networks for better performance")
        
        return AnalysisReport(
            session_id=session.session_id,
            total_pathways=len(session.pathways),
            total_networks=len(session.networks),
            total_predictions=len(session.ml_predictions),
            total_optimizations=len(session.optimizations),
            key_insights=key_insights,
            recommendations=recommendations,
            pathway_results=session.pathway_analyses,
            network_results=session.network_analyses,
            prediction_results=session.ml_predictions,
            optimization_results=session.optimizations,
            visualization_links=[v["link"] for v in session.visualizations],
            metadata={
                "created_at": session.created_at.isoformat(),
                "config": session.config,
                "compounds_count": len(session.compounds)
            }
        )


# Utility functions
def create_analysis_session(
    compound_queries: List[str],
    organism_id: Optional[str] = None,
    config: Optional[Dict[str, Any]] = None
) -> str:
    """Create a new analysis session."""
    integrator = BiochemistryIntegrator()
    return asyncio.run(integrator.create_analysis_session(compound_queries, organism_id, config))


def run_comprehensive_analysis(
    session_id: str,
    ml_training: bool = True,
    visualization: bool = True
) -> AnalysisReport:
    """Run comprehensive analysis on a session."""
    integrator = BiochemistryIntegrator()
    return asyncio.run(integrator.run_comprehensive_analysis(session_id, ml_training, visualization))


def get_analysis_report(session_id: str) -> Optional[AnalysisReport]:
    """Get analysis report for a session."""
    integrator = BiochemistryIntegrator()
    return integrator.get_session_report(session_id)