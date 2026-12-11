"""
Advanced network analysis for biochemistry module.

This module provides sophisticated network analysis capabilities including:
- Topological analysis
- Network robustness assessment
- Centrality measures
- Community detection
- Network comparison
"""

from __future__ import annotations

import itertools
import logging
from collections import defaultdict, deque
from dataclasses import dataclass, field
from datetime import datetime, timezone
from typing import Any, Dict, List, Optional, Set, Tuple, Union
from pydantic import Field

import networkx as nx
import numpy as np
from scipy import sparse
from scipy.sparse.csgraph import connected_components, laplacian

from .models import BiochemicalReaction, EvidenceStatus, SourceName
from .network import MetabolicNetwork as Network, DEFAULT_CURRENCY_METABOLITES

logger = logging.getLogger(__name__)


@dataclass
class NetworkTopology:
    """Network topology analysis results."""
    
    # Basic properties
    num_nodes: int
    num_edges: int
    density: float
    is_connected: bool
    num_connected_components: int
    largest_component_size: int
    
    # Advanced properties
    average_path_length: float
    diameter: int
    radius: int
    clustering_coefficient: float
    assortativity: float
    
    # Special properties
    num_bridges: int
    num_articulation_points: int
    num_triangles: int
    
    timestamp: datetime = field(default_factory=lambda: datetime.now(timezone.utc))


@dataclass
class CentralityMeasures:
    """Centrality measures for network nodes."""
    
    degree_centrality: Dict[str, float]
    betweenness_centrality: Dict[str, float]
    closeness_centrality: Dict[str, float]
    eigenvector_centrality: Dict[str, float]
    pagerank: Dict[str, float]
    
    # Metabolite-specific measures
    substrate_centrality: Dict[str, float]
    product_centrality: Dict[str, float]
    reaction_centrality: Dict[str, float]
    
    timestamp: datetime = field(default_factory=lambda: datetime.now(timezone.utc))


@dataclass
class RobustnessMetrics:
    """Network robustness metrics."""
    
    # Connectivity robustness
    connectivity_robustness: float
    fragmentation_threshold: float
    
    # Reaction importance
    critical_reactions: List[str]
    essential_reactions: List[str]
    redundant_reactions: List[str]
    
    # Resilience measures
    attack_tolerance: float
    error_tolerance: float
    
    # Recovery measures
    recovery_time: float
    recovery_probability: float
    
    timestamp: datetime = field(default_factory=lambda: datetime.now(timezone.utc))


@dataclass
class CommunityStructure:
    """Community structure analysis results."""
    
    # Community detection
    communities: List[Set[str]]
    num_communities: int
    modularity: float
    
    # Community properties
    community_sizes: List[int]
    community_density: List[float]
    community_connectivity: List[float]
    
    # Inter-community connections
    num_inter_community_edges: int
    inter_community_density: float
    
    timestamp: datetime = field(default_factory=lambda: datetime.now(timezone.utc))


@dataclass
class NetworkComparison:
    """Network comparison results."""
    
    # Basic comparison
    similarity_score: float
    num_common_nodes: int
    num_common_edges: int
    num_unique_nodes_1: int
    num_unique_nodes_2: int
    num_unique_edges_1: int
    num_unique_edges_2: int
    
    # Structural differences
    topology_difference: float
    centrality_difference: float
    robustness_difference: float
    
    # Functional differences
    functional_similarity: float
    pathway_overlap: float
    
    timestamp: datetime = field(default_factory=lambda: datetime.now(timezone.utc))


class NetworkAnalyzer:
    """Advanced network analysis capabilities."""
    
    def __init__(self, currency_metabolites: Optional[Set[str]] = None):
        """Initialize the analyzer."""
        self.currency_metabolites = currency_metabolites or DEFAULT_CURRENCY_METABOLITES
        
    def analyze_topology(self, network: Network) -> NetworkTopology:
        """Analyze network topology."""
        logger.info(f"Analyzing topology of network with {len(network.graph.nodes)} nodes")
        
        # Basic properties
        num_nodes = len(network.graph.nodes)
        num_edges = network.graph.number_of_edges()
        density = nx.density(network.graph)
        
        # Connectivity
        is_connected = nx.is_connected(network.graph)
        num_connected_components = nx.number_connected_components(network.graph)
        
        # Get largest component
        largest_component = max(nx.connected_components(network.graph), key=len)
        largest_component_size = len(largest_component)
        
        # Path properties
        if is_connected and num_nodes > 1:
            average_path_length = nx.average_shortest_path_length(network.graph)
            diameter = nx.diameter(network.graph)
            radius = nx.radius(network.graph)
        else:
            average_path_length = 0
            diameter = 0
            radius = 0
        
        # Clustering and assortativity
        clustering_coefficient = nx.average_clustering(network.graph)
        assortativity = nx.degree_assortativity_coefficient(network.graph)
        
        # Special structures
        bridges = list(nx.bridges(network.graph))
        articulation_points = list(nx.articulation_points(network.graph))
        triangles = sum(nx.triangles(network.graph).values()) // 3
        
        return NetworkTopology(
            num_nodes=num_nodes,
            num_edges=num_edges,
            density=density,
            is_connected=is_connected,
            num_connected_components=num_connected_components,
            largest_component_size=largest_component_size,
            average_path_length=average_path_length,
            diameter=diameter,
            radius=radius,
            clustering_coefficient=clustering_coefficient,
            assortativity=assortativity,
            num_bridges=len(bridges),
            num_articulation_points=len(articulation_points),
            num_triangles=triangles
        )
    
    def calculate_centrality(self, network: Network) -> CentralityMeasures:
        """Calculate centrality measures for network nodes."""
        logger.info("Calculating centrality measures")
        
        # Standard centrality measures
        degree_centrality = nx.degree_centrality(network.graph)
        betweenness_centrality = nx.betweenness_centrality(network.graph)
        closeness_centrality = nx.closeness_centrality(network.graph)
        eigenvector_centrality = nx.eigenvector_centrality(network.graph, max_iter=1000)
        pagerank = nx.pagerank(network.graph)
        
        # Metabolite-specific measures
        substrate_centrality = self._calculate_substrate_centrality(network)
        product_centrality = self._calculate_product_centrality(network)
        reaction_centrality = self._calculate_reaction_centrality(network)
        
        return CentralityMeasures(
            degree_centrality=degree_centrality,
            betweenness_centrality=betweenness_centrality,
            closeness_centrality=closeness_centrality,
            eigenvector_centrality=eigenvector_centrality,
            pagerank=pagerank,
            substrate_centrality=substrate_centrality,
            product_centrality=product_centrality,
            reaction_centrality=reaction_centrality
        )
    
    def _calculate_substrate_centrality(self, network: Network) -> Dict[str, float]:
        """Calculate centrality based on substrate roles."""
        substrate_centrality = defaultdict(float)
        
        for reaction in network.reactions:
            for participant in reaction.substrates:
                # Give higher centrality to substrates of important reactions
                reaction_importance = self._calculate_reaction_importance(reaction)
                substrate_centrality[participant.compound_id] += reaction_importance
        
        # Normalize
        max_centrality = max(substrate_centrality.values()) if substrate_centrality else 1
        return {k: v / max_centrality for k, v in substrate_centrality.items()}
    
    def _calculate_product_centrality(self, network: Network) -> Dict[str, float]:
        """Calculate centrality based on product roles."""
        product_centrality = defaultdict(float)
        
        for reaction in network.reactions:
            for participant in reaction.products:
                # Give higher centrality to products of important reactions
                reaction_importance = self._calculate_reaction_importance(reaction)
                product_centrality[participant.compound_id] += reaction_importance
        
        # Normalize
        max_centrality = max(product_centrality.values()) if product_centrality else 1
        return {k: v / max_centrality for k, v in product_centrality.items()}
    
    def _calculate_reaction_centrality(self, network: Network) -> Dict[str, float]:
        """Calculate centrality based on reaction importance."""
        reaction_centrality = {}
        
        for reaction in network.reactions:
            importance = self._calculate_reaction_importance(reaction)
            reaction_centrality[reaction.id] = importance
        
        return reaction_centrality
    
    def _calculate_reaction_importance(self, reaction: BiochemicalReaction) -> float:
        """Calculate importance of a reaction."""
        # Simple importance metric based on number of participants
        num_participants = len(reaction.substrates) + len(reaction.products)
        
        # Adjust for currency metabolites
        currency_participants = sum(
            1 for p in reaction.substrates + reaction.products 
            if p.compound_id in self.currency_metabolites
        )
        
        # Importance decreases with currency metabolites
        importance = num_participants - currency_participants * 0.5
        
        # Boost importance for balanced reactions
        if hasattr(reaction, 'is_balanced') and reaction.is_balanced:
            importance *= 1.2
        
        return importance
    
    def assess_robustness(self, network: Network) -> RobustnessMetrics:
        """Assess network robustness."""
        logger.info("Assessing network robustness")
        
        # Basic connectivity robustness
        connectivity_robustness = self._calculate_connectivity_robustness(network)
        
        # Find critical and essential reactions
        critical_reactions = self._find_critical_reactions(network)
        essential_reactions = self._find_essential_reactions(network)
        redundant_reactions = self._find_redundant_reactions(network)
        
        # Attack and error tolerance
        attack_tolerance = self._calculate_attack_tolerance(network)
        error_tolerance = self._calculate_error_tolerance(network)
        
        # Recovery measures
        recovery_time = self._estimate_recovery_time(network)
        recovery_probability = self._estimate_recovery_probability(network)
        
        # Fragmentation threshold
        fragmentation_threshold = self._calculate_fragmentation_threshold(network)
        
        return RobustnessMetrics(
            connectivity_robustness=connectivity_robustness,
            fragmentation_threshold=fragmentation_threshold,
            critical_reactions=critical_reactions,
            essential_reactions=essential_reactions,
            redundant_reactions=redundant_reactions,
            attack_tolerance=attack_tolerance,
            error_tolerance=error_tolerance,
            recovery_time=recovery_time,
            recovery_probability=recovery_probability
        )
    
    def _calculate_connectivity_robustness(self, network: Network) -> float:
        """Calculate connectivity robustness of the network."""
        if not network.graph.nodes:
            return 0.0
        
        # Calculate robustness as the ratio of connected nodes to total nodes
        # after removing random nodes
        
        original_components = nx.number_connected_components(network.graph)
        
        # Remove nodes one by one and check connectivity
        robustness_scores = []
        nodes = list(network.graph.nodes)
        
        for i in range(min(10, len(nodes))):  # Test removing up to 10 nodes
            temp_graph = network.graph.copy()
            temp_graph.remove_node(nodes[i])
            
            if temp_graph.nodes:
                components = nx.number_connected_components(temp_graph)
                robustness = 1 - (components - original_components) / original_components
                robustness_scores.append(max(0, robustness))
        
        return sum(robustness_scores) / len(robustness_scores) if robustness_scores else 0.0
    
    def _find_critical_reactions(self, network: Network) -> List[str]:
        """Find critical reactions in the network."""
        critical_reactions = []
        
        for reaction in network.reactions:
            # Check if removing this reaction disconnects the network
            temp_network = Network(
                reactions=[r for r in network.reactions if r.id != reaction.id],
                metabolites=network.metabolites,
                graph=network.graph.copy(),
                mode=network.mode
            )
            
            if not self._is_network_connected(temp_network):
                critical_reactions.append(reaction.id)
        
        return critical_reactions
    
    def _find_essential_reactions(self, network: Network) -> List[str]:
        """Find essential reactions in the network."""
        essential_reactions = []
        
        for reaction in network.reactions:
            # Check if removing this reaction makes some metabolites unreachable
            temp_network = Network(
                reactions=[r for r in network.reactions if r.id != reaction.id],
                metabolites=network.metabolites,
                graph=network.graph.copy(),
                mode=network.mode
            )
            
            # Check if all metabolites are still reachable
            if not self._are_all_metabolites_reachable(temp_network):
                essential_reactions.append(reaction.id)
        
        return essential_reactions
    
    def _find_redundant_reactions(self, network: Network) -> List[str]:
        """Find redundant reactions in the network."""
        redundant_reactions = []
        
        for reaction in network.reactions:
            # Check if there's another reaction that can compensate
            has_compensation = False
            
            for other_reaction in network.reactions:
                if (other_reaction.id != reaction.id and 
                    self._can_compensate(other_reaction, reaction)):
                    has_compensation = True
                    break
            
            if not has_compensation:
                redundant_reactions.append(reaction.id)
        
        return redundant_reactions
    
    def _can_compensate(self, reaction1: BiochemicalReaction, reaction2: BiochemicalReaction) -> bool:
        """Check if one reaction can compensate for another."""
        # Simple check: if they have the same participants
        participants1 = {
            p.compound_id for p in reaction1.substrates + reaction1.products
        }
        participants2 = {
            p.compound_id for p in reaction2.substrates + reaction2.products
        }
        
        return participants1 == participants2
    
    def _calculate_attack_tolerance(self, network: Network) -> float:
        """Calculate attack tolerance of the network."""
        # Remove high-degree nodes (targeted attack)
        temp_graph = network.graph.copy()
        
        # Remove top 10% of nodes by degree
        nodes_by_degree = sorted(temp_graph.degree(), key=lambda x: x[1], reverse=True)
        nodes_to_remove = nodes_by_degree[:max(1, len(nodes_by_degree) // 10)]
        
        for node, _ in nodes_to_remove:
            temp_graph.remove_node(node)
        
        # Calculate remaining connectivity
        if temp_graph.nodes:
            largest_component = max(nx.connected_components(temp_graph), key=len)
            return len(largest_component) / len(network.graph.nodes)
        
        return 0.0
    
    def _calculate_error_tolerance(self, network: Network) -> float:
        """Calculate error tolerance of the network."""
        # Remove random nodes (random failure)
        temp_graph = network.graph.copy()
        
        # Remove 10% of nodes randomly
        nodes_to_remove = list(temp_graph.nodes)[:max(1, len(temp_graph.nodes) // 10)]
        
        for node in nodes_to_remove:
            temp_graph.remove_node(node)
        
        # Calculate remaining connectivity
        if temp_graph.nodes:
            largest_component = max(nx.connected_components(temp_graph), key=len)
            return len(largest_component) / len(network.graph.nodes)
        
        return 0.0
    
    def _estimate_recovery_time(self, network: Network) -> float:
        """Estimate recovery time for network perturbations."""
        # Simple estimate based on network size and connectivity
        num_nodes = len(network.graph.nodes)
        num_edges = network.graph.number_of_edges()
        
        if num_nodes == 0:
            return 0.0
        
        # Recovery time increases with network size
        # but decreases with connectivity
        base_time = np.log(num_nodes)
        connectivity_factor = num_edges / (num_nodes * (num_nodes - 1)) if num_nodes > 1 else 0
        
        return base_time * (1 - connectivity_factor)
    
    def _estimate_recovery_probability(self, network: Network) -> float:
        """Estimate recovery probability for network perturbations."""
        # Higher connectivity increases recovery probability
        num_nodes = len(network.graph.nodes)
        num_edges = network.graph.number_of_edges()
        
        if num_nodes == 0:
            return 0.0
        
        connectivity = num_edges / (num_nodes * (num_nodes - 1)) if num_nodes > 1 else 0
        redundancy = len(self._find_redundant_reactions(network)) / len(network.reactions) if network.reactions else 0
        
        # Recovery probability increases with connectivity and redundancy
        return min(1.0, connectivity + redundancy * 0.5)
    
    def _calculate_fragmentation_threshold(self, network: Network) -> float:
        """Calculate fragmentation threshold for the network."""
        # Threshold at which the network becomes fragmented
        num_nodes = len(network.graph.nodes)
        
        if num_nodes <= 1:
            return 0.0
        
        # Simple estimate based on connectivity
        num_edges = network.graph.number_of_edges()
        max_possible_edges = num_nodes * (num_nodes - 1) / 2
        
        # Fragmentation occurs when connectivity drops below threshold
        threshold = 0.3 * max_possible_edges  # 30% of max edges
        
        return threshold / max_possible_edges if max_possible_edges > 0 else 0.0
    
    def detect_communities(self, network: Network) -> CommunityStructure:
        """Detect community structure in the network."""
        logger.info("Detecting community structure")
        
        # Use multiple community detection algorithms
        communities_louvain = nx.community.louvain_communities(network.graph)
        communities_greedy = nx.community.greedy_modularity_communities(network.graph)
        
        # Use best result based on modularity
        communities = communities_louvain  # Louvain usually gives better modularity
        modularity = nx.community.modularity(network.graph, communities)
        
        # Calculate community properties
        community_sizes = [len(c) for c in communities]
        community_density = [self._calculate_community_density(network.graph, c) for c in communities]
        community_connectivity = [self._calculate_community_connectivity(network.graph, c) for c in communities]
        
        # Inter-community connections
        num_inter_community_edges = self._count_inter_community_edges(network.graph, communities)
        inter_community_density = num_inter_community_edges / network.graph.number_of_edges() if network.graph.number_of_edges() > 0 else 0
        
        return CommunityStructure(
            communities=communities,
            num_communities=len(communities),
            modularity=modularity,
            community_sizes=community_sizes,
            community_density=community_density,
            community_connectivity=community_connectivity,
            num_inter_community_edges=num_inter_community_edges,
            inter_community_density=inter_community_density
        )
    
    def _calculate_community_density(self, graph: nx.Graph, community: Set[str]) -> float:
        """Calculate density of a community."""
        subgraph = graph.subgraph(community)
        return nx.density(subgraph)
    
    def _calculate_community_connectivity(self, graph: nx.Graph, community: Set[str]) -> float:
        """Calculate connectivity within a community."""
        subgraph = graph.subgraph(community)
        return nx.average_degree_connectivity(subgraph)
    
    def _count_inter_community_edges(self, graph: nx.Graph, communities: List[Set[str]]) -> int:
        """Count edges between communities."""
        inter_edges = 0
        
        for i, comm1 in enumerate(communities):
            for comm2 in communities[i+1:]:
                # Check all edges between communities
                for u, v in graph.edges():
                    if u in comm1 and v in comm2:
                        inter_edges += 1
        
        return inter_edges
    
    def compare_networks(self, network1: Network, network2: Network) -> NetworkComparison:
        """Compare two networks."""
        logger.info("Comparing two networks")
        
        # Basic comparison
        common_nodes = set(network1.graph.nodes) & set(network2.graph.nodes)
        unique_nodes_1 = set(network1.graph.nodes) - set(network2.graph.nodes)
        unique_nodes_2 = set(network2.graph.nodes) - set(network1.graph.nodes)
        
        # Edge comparison
        common_edges = set(network1.graph.edges()) & set(network2.graph.edges())
        unique_edges_1 = set(network1.graph.edges()) - set(network2.graph.edges())
        unique_edges_2 = set(network2.graph.edges()) - set(network1.graph.edges())
        
        # Similarity scores
        similarity_score = len(common_nodes) / max(len(network1.graph.nodes), len(network2.graph.nodes))
        topology_difference = self._calculate_topology_difference(network1, network2)
        centrality_difference = self._calculate_centrality_difference(network1, network2)
        robustness_difference = self._calculate_robustness_difference(network1, network2)
        
        # Functional similarity
        functional_similarity = self._calculate_functional_similarity(network1, network2)
        pathway_overlap = self._calculate_pathway_overlap(network1, network2)
        
        return NetworkComparison(
            similarity_score=similarity_score,
            num_common_nodes=len(common_nodes),
            num_common_edges=len(common_edges),
            num_unique_nodes_1=len(unique_nodes_1),
            num_unique_nodes_2=len(unique_nodes_2),
            num_unique_edges_1=len(unique_edges_1),
            num_unique_edges_2=len(unique_edges_2),
            topology_difference=topology_difference,
            centrality_difference=centrality_difference,
            robustness_difference=robustness_difference,
            functional_similarity=functional_similarity,
            pathway_overlap=pathway_overlap
        )
    
    def _calculate_topology_difference(self, network1: Network, network2: Network) -> float:
        """Calculate topological difference between networks."""
        topo1 = self.analyze_topology(network1)
        topo2 = self.analyze_topology(network2)
        
        # Compare topological properties
        differences = [
            abs(topo1.density - topo2.density),
            abs(topo1.clustering_coefficient - topo2.clustering_coefficient),
            abs(topo1.assortativity - topo2.assortativity),
            abs(topo1.average_path_length - topo2.average_path_length) if topo1.average_path_length > 0 and topo2.average_path_length > 0 else 0
        ]
        
        return sum(differences) / len(differences)
    
    def _calculate_centrality_difference(self, network1: Network, network2: Network) -> float:
        """Calculate centrality difference between networks."""
        cent1 = self.calculate_centrality(network1)
        cent2 = self.calculate_centrality(network2)
        
        # Compare centrality measures
        common_nodes = set(cent1.degree_centrality.keys()) & set(cent2.degree_centrality.keys())
        
        if not common_nodes:
            return 1.0
        
        differences = []
        for node in common_nodes:
            differences.append(abs(cent1.degree_centrality[node] - cent2.degree_centrality[node]))
        
        return sum(differences) / len(differences)
    
    def _calculate_robustness_difference(self, network1: Network, network2: Network) -> float:
        """Calculate robustness difference between networks."""
        robust1 = self.assess_robustness(network1)
        robust2 = self.assess_robustness(network2)
        
        # Compare robustness metrics
        differences = [
            abs(robust1.connectivity_robustness - robust2.connectivity_robustness),
            abs(robust1.attack_tolerance - robust2.attack_tolerance),
            abs(robust1.error_tolerance - robust2.error_tolerance)
        ]
        
        return sum(differences) / len(differences)
    
    def _calculate_functional_similarity(self, network1: Network, network2: Network) -> float:
        """Calculate functional similarity between networks."""
        # Compare reaction types and pathways
        reaction_types_1 = self._classify_reactions(network1)
        reaction_types_2 = self._classify_reactions(network2)
        
        common_types = set(reaction_types_1.keys()) & set(reaction_types_2.keys())
        
        if not common_types:
            return 0.0
        
        similarities = []
        for reaction_type in common_types:
            similarity = min(reaction_types_1[reaction_type], reaction_types_2[reaction_type])
            similarities.append(similarity)
        
        return sum(similarities) / len(similarities)
    
    def _calculate_pathway_overlap(self, network1: Network, network2: Network) -> float:
        """Calculate pathway overlap between networks."""
        # Find common pathways
        pathways_1 = self._extract_pathways(network1)
        pathways_2 = self._extract_pathways(network2)
        
        common_pathways = set(pathways_1) & set(pathways_2)
        
        if not pathways_1 or not pathways_2:
            return 0.0
        
        return len(common_pathways) / max(len(pathways_1), len(pathways_2))
    
    def _classify_reactions(self, network: Network) -> Dict[str, int]:
        """Classify reactions by type."""
        reaction_types = defaultdict(int)
        
        for reaction in network.reactions:
            # Simple classification based on participants
            num_substrates = len(reaction.substrates)
            num_products = len(reaction.products)
            
            if num_substrates == 1 and num_products == 1:
                reaction_types["isomerization"] += 1
            elif num_substrates == 1 and num_products > 1:
                reaction_types["decomposition"] += 1
            elif num_substrates > 1 and num_products == 1:
                reaction_types["synthesis"] += 1
            elif num_substrates > 1 and num_products > 1:
                reaction_types["transformation"] += 1
        
        return dict(reaction_types)
    
    def _extract_pathways(self, network: Network) -> List[str]:
        """Extract pathways from network."""
        # Simple pathway extraction based on connectivity
        pathways = []
        
        # Find linear pathways
        for node in network.graph.nodes:
            if node.startswith('m:'):  # Metabolite node
                # Check if it's part of a linear pathway
                path = self._find_linear_pathway(network, node)
                if path and len(path) > 2:  # Path with at least 3 metabolites
                    pathways.append(tuple(path))
        
        return pathways
    
    def _find_linear_pathway(self, network: Network, start_node: str) -> List[str]:
        """Find a linear pathway starting from a node."""
        pathway = [start_node]
        current_node = start_node
        
        # Follow the pathway until we can't go further
        while True:
            # Find next node in pathway
            neighbors = list(network.graph.neighbors(current_node))
            if not neighbors:
                break
            
            # Choose the neighbor that's not in the pathway yet
            next_node = None
            for neighbor in neighbors:
                if neighbor not in pathway:
                    next_node = neighbor
                    break
            
            if next_node is None:
                break
            
            pathway.append(next_node)
            current_node = next_node
        
        return pathway
    
    def _is_network_connected(self, network: Network) -> bool:
        """Check if the network is connected."""
        if not network.graph.nodes:
            return False
        
        return nx.is_connected(network.graph)
    
    def _are_all_metabolites_reachable(self, network: Network) -> bool:
        """Check if all metabolites are reachable in the network."""
        if not network.graph.nodes:
            return False
        
        # Check connectivity
        if not nx.is_connected(network.graph):
            return False
        
        # Check if all metabolites are in the largest component
        largest_component = max(nx.connected_components(network.graph), key=len)
        
        metabolites = [n for n in network.graph.nodes if n.startswith('m:')]
        return all(metabolite in largest_component for metabolite in metabolites)


# Utility functions
def analyze_network_comprehensively(network: Network) -> Dict[str, Any]:
    """Perform comprehensive network analysis."""
    analyzer = NetworkAnalyzer()
    
    topology = analyzer.analyze_topology(network)
    centrality = analyzer.calculate_centrality(network)
    robustness = analyzer.assess_robustness(network)
    communities = analyzer.detect_communities(network)
    
    return {
        "topology": topology,
        "centrality": centrality,
        "robustness": robustness,
        "communities": communities
    }


def compare_networks(network1: Network, network2: Network) -> NetworkComparison:
    """Compare two networks."""
    analyzer = NetworkAnalyzer()
    return analyzer.compare_networks(network1, network2)


def find_critical_reactions(network: Network) -> List[str]:
    """Find critical reactions in a network."""
    analyzer = NetworkAnalyzer()
    robustness = analyzer.assess_robustness(network)
    return robustness.critical_reactions


def find_optimal_reactions(network: Network) -> List[str]:
    """Find optimal reactions based on centrality."""
    analyzer = NetworkAnalyzer()
    centrality = analyzer.calculate_centrality(network)
    
    # Get reactions with highest centrality
    reaction_scores = centrality.reaction_centrality
    sorted_reactions = sorted(reaction_scores.items(), key=lambda x: x[1], reverse=True)
    
    return [reaction_id for reaction_id, _ in sorted_reactions[:10]]  # Top 10 reactions