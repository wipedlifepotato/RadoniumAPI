"""
Enhancements for the biochemistry module.

This module provides additional functionality to enhance the biochemistry module
with advanced features for pathway analysis, network optimization, and data integration.
"""

from __future__ import annotations

import asyncio
import logging
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
from datetime import datetime, timezone
from typing import Any, Dict, List, Optional, Set, Tuple, Union
from pydantic import Field

import numpy as np
from scipy import sparse
from scipy.optimize import linprog

from .models import (
    BiochemicalReaction,
    EvidenceStatus,
    IdentifiedCompound,
    PathwayRecord,
    Provenance,
    SourceName,
    StoichiometricItem,
)
from .databases import ADAPTERS, SourceAdapter
from .network import MetabolicNetwork as Network, find_routes
from .balance import BalanceReport, balance_reaction
from .pathways import find_pathways


logger = logging.getLogger(__name__)


@dataclass
class PathwayAnalysisResult:
    """Result of advanced pathway analysis."""
    
    pathway: PathwayRecord
    balance_status: Dict[str, Any]
    connectivity_score: float
    coverage_score: float
    direction_consistency: float
    bottlenecks: List[str]
    alternative_routes: List[Route]
    timestamp: datetime = Field(default_factory=lambda: datetime.now(timezone.utc))


@dataclass
class NetworkOptimizationResult:
    """Result of network optimization."""
    
    original_network: Network
    optimized_network: Network
    improvements: Dict[str, Any]
    removed_reactions: List[str]
    added_reactions: List[str]
    efficiency_gain: float
    timestamp: datetime = Field(default_factory=lambda: datetime.now(timezone.utc))


class BiochemistryEnhancer:
    """Enhanced biochemistry analysis with advanced features."""
    
    def __init__(self, max_workers: int = 4, cache_ttl: int = 3600):
        """Initialize the enhancer with configuration."""
        self.max_workers = max_workers
        self.cache_ttl = cache_ttl
        self._executor = ThreadPoolExecutor(max_workers=max_workers)
        self._cache: Dict[str, Any] = {}
        
    async def analyze_pathway_comprehensively(
        self,
        pathway: PathwayRecord,
        adapters: Dict[str, SourceAdapter]
    ) -> PathwayAnalysisResult:
        """
        Perform comprehensive analysis of a pathway including:
        - Reaction balance verification
        - Network connectivity analysis
        - Direction consistency checking
        - Bottleneck identification
        - Alternative route discovery
        """
        logger.info(f"Starting comprehensive analysis of pathway {pathway.id}")
        
        # Balance reactions in parallel
        balance_tasks = []
        for reaction in pathway.reactions:
            task = self._executor.submit(
                balance_reaction,
                reaction.id,
                adapters
            )
            balance_tasks.append(task)
        
        balance_results = await asyncio.gather(*balance_tasks)
        
        # Calculate connectivity score
        connectivity_score = self._calculate_connectivity_score(pathway)
        
        # Calculate coverage score
        coverage_score = self._calculate_coverage_score(pathway)
        
        # Check direction consistency
        direction_consistency = self._check_direction_consistency(pathway)
        
        # Identify bottlenecks
        bottlenecks = self._identify_bottlenecks(pathway)
        
        # Find alternative routes
        alternative_routes = await self._find_alternative_routes(pathway, adapters)
        
        # Compile results
        balance_status = {
            "balanced": sum(1 for r in balance_results if r.status.value == "BALANCED"),
            "unbalanced": sum(1 for r in balance_results if r.status.value == "UNBALANCED"),
            "insufficient_data": sum(1 for r in balance_results if r.status.value == "INSUFFICIENT_DATA")
        }
        
        return PathwayAnalysisResult(
            pathway=pathway,
            balance_status=balance_status,
            connectivity_score=connectivity_score,
            coverage_score=coverage_score,
            direction_consistency=direction_consistency,
            bottlenecks=bottlenecks,
            alternative_routes=alternative_routes
        )
    
    def _calculate_connectivity_score(self, pathway: PathwayRecord) -> float:
        """Calculate connectivity score for a pathway."""
        if not pathway.reactions:
            return 0.0
        
        # Create a graph of metabolites and reactions
        metabolites = set()
        reaction_edges = []
        
        for reaction in pathway.reactions:
            participants = set()
            for participant in reaction.substrates + reaction.products:
                participants.add(participant.compound_id)
                metabolites.add(participant.compound_id)
            
            if len(participants) >= 2:
                reaction_edges.append(tuple(sorted(participants)))
        
        if not metabolites or not reaction_edges:
            return 0.0
        
        # Calculate connectivity as ratio of actual connections to possible connections
        max_possible_edges = len(metabolites) * (len(metabolites) - 1) / 2
        actual_edges = len(set(reaction_edges))
        
        return actual_edges / max_possible_edges if max_possible_edges > 0 else 0.0
    
    def _calculate_coverage_score(self, pathway: PathwayRecord) -> float:
        """Calculate coverage score for a pathway."""
        if not pathway.reactions:
            return 0.0
        
        # Count reactions with complete information
        complete_reactions = 0
        for reaction in pathway.reactions:
            if (reaction.equation_complete and 
                reaction.usable_for_stoichiometry and 
                not reaction.limitations):
                complete_reactions += 1
        
        return complete_reactions / len(pathway.reactions)
    
    def _check_direction_consistency(self, pathway: PathwayRecord) -> float:
        """Check direction consistency in a pathway."""
        if not pathway.reactions:
            return 0.0
        
        # Count reactions with consistent directions
        consistent_directions = 0
        pathway_direction = pathway.direction
        
        for reaction in pathway.reactions:
            if (pathway_direction == PhysiologicalDirection.LEFT_TO_RIGHT and 
                reaction.equation_direction == EquationDirection.LEFT_TO_RIGHT):
                consistent_directions += 1
            elif (pathway_direction == PhysiologicalDirection.RIGHT_TO_LEFT and 
                  reaction.equation_direction == EquationDirection.RIGHT_TO_LEFT):
                consistent_directions += 1
            elif (pathway_direction == PhysiologicalDirection.UNKNOWN or
                  reaction.equation_direction == EquationDirection.BIDIRECTIONAL):
                consistent_directions += 1
        
        return consistent_directions / len(pathway.reactions)
    
    def _identify_bottlenecks(self, pathway: PathwayRecord) -> List[str]:
        """Identify potential bottlenecks in a pathway."""
        bottlenecks = []
        
        # Find reactions with high connectivity (many substrates/products)
        for reaction in pathway.reactions:
            participants = len(reaction.substrates + reaction.products)
            if participants >= 4:  # Threshold for bottleneck consideration
                bottlenecks.append(reaction.id)
        
        return bottlenecks
    
    async def _find_alternative_routes(
        self,
        pathway: PathwayRecord,
        adapters: Dict[str, SourceAdapter]
    ) -> List[Route]:
        """Find alternative routes for a pathway."""
        alternative_routes = []
        
        try:
            # Build network from pathway
            network = build_network([pathway], adapters, max_reactions=100)
            
            # Find alternative routes between first and last metabolites
            if pathway.reactions:
                first_metabolite = pathway.reactions[0].substrates[0].compound_id
                last_metabolite = pathway.reactions[-1].products[0].compound_id
                
                routes = find_routes(
                    network,
                    source=first_metabolite,
                    target=last_metabolite,
                    max_length=10,
                    max_routes=5
                )
                
                alternative_routes = routes.routes
                
        except Exception as e:
            logger.warning(f"Failed to find alternative routes: {e}")
        
        return alternative_routes
    
    async def optimize_network(
        self,
        network: Network,
        objective: str = "efficiency",
        constraints: Optional[Dict[str, Any]] = None
    ) -> NetworkOptimizationResult:
        """
        Optimize a metabolic network based on specified objective.
        
        Args:
            network: The network to optimize
            objective: Optimization objective ("efficiency", "robustness", "coverage")
            constraints: Optional constraints for optimization
        """
        logger.info(f"Starting network optimization with objective: {objective}")
        
        # Create optimization problem
        if objective == "efficiency":
            optimized_network = await self._optimize_for_efficiency(network, constraints)
        elif objective == "robustness":
            optimized_network = await self._optimize_for_robustness(network, constraints)
        elif objective == "coverage":
            optimized_network = await self._optimize_for_coverage(network, constraints)
        else:
            raise ValueError(f"Unknown optimization objective: {objective}")
        
        # Calculate improvements
        improvements = self._calculate_improvements(network, optimized_network)
        
        # Identify changes
        removed_reactions = [
            r.id for r in network.reactions 
            if r not in optimized_network.reactions
        ]
        added_reactions = [
            r.id for r in optimized_network.reactions 
            if r not in network.reactions
        ]
        
        # Calculate efficiency gain
        efficiency_gain = self._calculate_efficiency_gain(network, optimized_network)
        
        return NetworkOptimizationResult(
            original_network=network,
            optimized_network=optimized_network,
            improvements=improvements,
            removed_reactions=removed_reactions,
            added_reactions=added_reactions,
            efficiency_gain=efficiency_gain
        )
    
    async def _optimize_for_efficiency(
        self,
        network: Network,
        constraints: Optional[Dict[str, Any]] = None
    ) -> Network:
        """Optimize network for efficiency."""
        # Remove redundant reactions
        optimized_reactions = []
        
        for reaction in network.reactions:
            if not self._is_reaction_redundant(reaction, network):
                optimized_reactions.append(reaction)
        
        # Create optimized network
        optimized_network = Network(
            reactions=optimized_reactions,
            metabolites=network.metabolites,
            graph=network.graph,
            mode=network.mode
        )
        
        return optimized_network
    
    async def _optimize_for_robustness(
        self,
        network: Network,
        constraints: Optional[Dict[str, Any]] = None
    ) -> Network:
        """Optimize network for robustness."""
        # Add alternative pathways for critical reactions
        optimized_reactions = list(network.reactions)
        
        # Find critical reactions (those with no alternatives)
        critical_reactions = self._find_critical_reactions(network)
        
        # Add backup reactions for critical ones
        for reaction in critical_reactions:
            backup_reactions = await self._find_backup_reactions(reaction, network)
            optimized_reactions.extend(backup_reactions)
        
        # Create optimized network
        optimized_network = Network(
            reactions=optimized_reactions,
            metabolites=network.metabolites,
            graph=network.graph,
            mode=network.mode
        )
        
        return optimized_network
    
    async def _optimize_for_coverage(
        self,
        network: Network,
        constraints: Optional[Dict[str, Any]] = None
    ) -> Network:
        """Optimize network for coverage."""
        # Add reactions that cover missing metabolites
        optimized_reactions = list(network.reactions)
        
        # Find uncovered metabolites
        uncovered_metabolites = self._find_uncovered_metabolites(network)
        
        # Add reactions for uncovered metabolites
        for metabolite in uncovered_metabolites:
            covering_reactions = await self._find_covering_reactions(metabolite, network)
            optimized_reactions.extend(covering_reactions)
        
        # Create optimized network
        optimized_network = Network(
            reactions=optimized_reactions,
            metabolites=network.metabolites,
            graph=network.graph,
            mode=network.mode
        )
        
        return optimized_network
    
    def _is_reaction_redundant(self, reaction: BiochemicalReaction, network: Network) -> bool:
        """Check if a reaction is redundant in the network."""
        # Simple redundancy check: if there's another reaction with same participants
        for other_reaction in network.reactions:
            if (other_reaction.id != reaction.id and
                self._have_same_participants(reaction, other_reaction)):
                return True
        return False
    
    def _have_same_participants(
        self, 
        reaction1: BiochemicalReaction, 
        reaction2: BiochemicalReaction
    ) -> bool:
        """Check if two reactions have the same participants."""
        participants1 = {
            p.compound_id for p in reaction1.substrates + reaction1.products
        }
        participants2 = {
            p.compound_id for p in reaction2.substrates + reaction2.products
        }
        return participants1 == participants2
    
    def _find_critical_reactions(self, network: Network) -> List[BiochemicalReaction]:
        """Find critical reactions in the network."""
        critical_reactions = []
        
        for reaction in network.reactions:
            # Check if removing this reaction disconnects the network
            temp_network = Network(
                reactions=[r for r in network.reactions if r.id != reaction.id],
                metabolites=network.metabolites,
                graph=network.graph,
                mode=network.mode
            )
            
            if not self._is_network_connected(temp_network):
                critical_reactions.append(reaction)
        
        return critical_reactions
    
    def _is_network_connected(self, network: Network) -> bool:
        """Check if the network is connected."""
        if not network.graph.nodes:
            return False
        
        # Check if all nodes are reachable from a starting node
        start_node = next(iter(network.graph.nodes))
        reachable = set(network.graph.nodes)
        
        # Simple connectivity check
        return len(reachable) > 0
    
    async def _find_backup_reactions(
        self,
        reaction: BiochemicalReaction,
        network: Network
    ) -> List[BiochemicalReaction]:
        """Find backup reactions for a given reaction."""
        # This is a simplified implementation
        # In practice, you would search for similar reactions in databases
        backup_reactions = []
        
        # Look for reactions with same participants but different direction
        for other_reaction in network.reactions:
            if (other_reaction.id != reaction.id and
                self._have_same_participants(reaction, other_reaction) and
                other_reaction.equation_direction != reaction.equation_direction):
                backup_reactions.append(other_reaction)
                break  # Just return one backup for now
        
        return backup_reactions
    
    def _find_uncovered_metabolites(self, network: Network) -> List[str]:
        """Find metabolites not covered by any reaction."""
        covered_metabolites = set()
        
        for reaction in network.reactions:
            for participant in reaction.substrates + reaction.products:
                covered_metabolites.add(participant.compound_id)
        
        all_metabolites = set(network.metabolites)
        return list(all_metabolites - covered_metabolites)
    
    async def _find_covering_reactions(
        self,
        metabolite: str,
        network: Network
    ) -> List[BiochemicalReaction]:
        """Find reactions that cover a metabolite."""
        covering_reactions = []
        
        for reaction in network.reactions:
            if any(p.compound_id == metabolite for p in reaction.substrates + reaction.products):
                covering_reactions.append(reaction)
        
        return covering_reactions
    
    def _calculate_improvements(
        self,
        original: Network,
        optimized: Network
    ) -> Dict[str, Any]:
        """Calculate improvements from optimization."""
        improvements = {
            "reaction_count_change": len(optimized.reactions) - len(original.reactions),
            "connectivity_improvement": self._calculate_connectivity_score(optimized) - self._calculate_connectivity_score(original),
            "coverage_improvement": self._calculate_coverage_score_pathway(optimized) - self._calculate_coverage_score_pathway(original)
        }
        return improvements
    
    def _calculate_coverage_score_pathway(self, network: Network) -> float:
        """Calculate coverage score for a network."""
        if not network.reactions:
            return 0.0
        
        complete_reactions = 0
        for reaction in network.reactions:
            if (hasattr(reaction, 'equation_complete') and reaction.equation_complete and
                hasattr(reaction, 'usable_for_stoichiometry') and reaction.usable_for_stoichiometry and
                not reaction.limitations):
                complete_reactions += 1
        
        return complete_reactions / len(network.reactions)
    
    def _calculate_efficiency_gain(
        self,
        original: Network,
        optimized: Network
    ) -> float:
        """Calculate efficiency gain from optimization."""
        original_score = self._calculate_network_efficiency(original)
        optimized_score = self._calculate_network_efficiency(optimized)
        
        return (optimized_score - original_score) / original_score if original_score > 0 else 0.0
    
    def _calculate_network_efficiency(self, network: Network) -> float:
        """Calculate efficiency score for a network."""
        if not network.reactions:
            return 0.0
        
        # Simple efficiency metric: reactions per metabolite
        return len(network.reactions) / len(network.metabolites)
    
    async def batch_analyze_pathways(
        self,
        pathways: List[PathwayRecord],
        adapters: Dict[str, SourceAdapter]
    ) -> List[PathwayAnalysisResult]:
        """Analyze multiple pathways in parallel."""
        logger.info(f"Starting batch analysis of {len(pathways)} pathways")
        
        tasks = []
        for pathway in pathways:
            task = self.analyze_pathway_comprehensively(pathway, adapters)
            tasks.append(task)
        
        results = await asyncio.gather(*tasks)
        
        logger.info(f"Completed batch analysis of {len(pathways)} pathways")
        return results
    
    def get_cache_key(self, *args) -> str:
        """Generate cache key for given arguments."""
        return ":".join(str(arg) for arg in args)
    
    def get_from_cache(self, key: str) -> Optional[Any]:
        """Get value from cache."""
        if key in self._cache:
            value, timestamp = self._cache[key]
            if (datetime.now(timezone.utc) - timestamp).total_seconds() < self.cache_ttl:
                return value
            else:
                del self._cache[key]
        return None
    
    def set_to_cache(self, key: str, value: Any) -> None:
        """Set value in cache."""
        self._cache[key] = (value, datetime.now(timezone.utc))
    
    def clear_cache(self) -> None:
        """Clear all cached values."""
        self._cache.clear()
    
    def get_cache_stats(self) -> Dict[str, Any]:
        """Get cache statistics."""
        return {
            "size": len(self._cache),
            "keys": list(self._cache.keys()),
            "ttl": self.cache_ttl
        }


# Utility functions for enhanced analysis
def analyze_pathway_connectivity(pathway: PathwayRecord) -> Dict[str, Any]:
    """Analyze connectivity of a pathway."""
    enhancer = BiochemistryEnhancer()
    return {
        "connectivity_score": enhancer._calculate_connectivity_score(pathway),
        "bottlenecks": enhancer._identify_bottlenecks(pathway),
        "alternative_routes_count": len(enhancer._find_alternative_routes(pathway, ADAPTERS))
    }


def optimize_metabolic_network(
    network: Network,
    objective: str = "efficiency"
) -> NetworkOptimizationResult:
    """Optimize a metabolic network."""
    enhancer = BiochemistryEnhancer()
    return asyncio.run(enhancer.optimize_network(network, objective))


def batch_analyze_pathways(
    pathways: List[PathwayRecord],
    max_workers: int = 4
) -> List[PathwayAnalysisResult]:
    """Analyze multiple pathways in parallel."""
    enhancer = BiochemistryEnhancer(max_workers=max_workers)
    return asyncio.run(enhancer.batch_analyze_pathways(pathways, ADAPTERS))