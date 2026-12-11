"""
Enhanced visualization module for biochemistry.

This module provides advanced visualization capabilities including:
- Interactive pathway visualization
- Network visualization with layout options
- Multi-layer visualization
- Export to various formats
- Real-time updates
"""

from __future__ import annotations

import json
import logging
from dataclasses import dataclass, field
from datetime import datetime, timezone
from typing import Any, Dict, List, Optional, Tuple, Union
from pydantic import Field

import matplotlib.pyplot as plt
import matplotlib.patches as patches
import networkx as nx
import numpy as np
import pandas as pd
import plotly.graph_objects as go
import plotly.express as px
from plotly.subplots import make_subplots
import seaborn as sns
from Bio import Phylo
from PIL import Image

from .models import (
    BiochemicalReaction,
    PathwayRecord,
    EvidenceStatus,
    SourceName,
    PhysiologicalDirection,
    EquationDirection,
)
from .network import MetabolicNetwork as Network
from .network_analysis import NetworkTopology, CentralityMeasures, CommunityStructure


logger = logging.getLogger(__name__)


@dataclass
class VisualizationConfig:
    """Configuration for visualization."""
    
    # Layout settings
    layout: str = "spring"  # spring, circular, hierarchical, random
    node_size: int = 20
    edge_width: float = 1.0
    font_size: int = 10
    figure_size: Tuple[int, int] = (800, 600)
    
    # Color settings
    color_scheme: str = "viridis"  # viridis, plasma, inferno, magma, tab10
    node_color_by: str = "type"  # type, centrality, evidence
    edge_color_by: str = "type"  # type, weight, direction
    
    # Interactive settings
    interactive: bool = True
    show_labels: bool = True
    show_legend: bool = True
    show_toolbar: bool = True
    
    # Export settings
    export_format: str = "png"  # png, svg, pdf, html
    dpi: int = 300
    quality: str = "high"  # low, medium, high
    
    timestamp: datetime = field(default_factory=lambda: datetime.now(timezone.utc))


@dataclass
class PathwayVisualization:
    """Pathway visualization result."""
    
    figure: Any
    config: VisualizationConfig
    metadata: Dict[str, Any]
    interactive_elements: List[Dict[str, Any]]
    
    timestamp: datetime = field(default_factory=lambda: datetime.now(timezone.utc))


@dataclass
class NetworkVisualization:
    """Network visualization result."""
    
    figure: Any
    config: VisualizationConfig
    metadata: Dict[str, Any]
    interactive_elements: List[Dict[str, Any]]
    
    timestamp: datetime = field(default_factory=lambda: datetime.now(timezone.utc))


class BiochemistryVisualizer:
    """Enhanced visualization for biochemistry."""
    
    def __init__(self, config: Optional[VisualizationConfig] = None):
        """Initialize the visualizer."""
        self.config = config or VisualizationConfig()
        self.color_maps = {
            "viridis": plt.cm.viridis,
            "plasma": plt.cm.plasma,
            "inferno": plt.cm.inferno,
            "magma": plt.cm.magma,
            "tab10": plt.cm.tab10
        }
        
    def visualize_pathway(
        self,
        pathway: PathwayRecord,
        show_details: bool = True,
        highlight_reactions: Optional[List[str]] = None
    ) -> PathwayVisualization:
        """Create a pathway visualization."""
        logger.info(f"Creating visualization for pathway {pathway.id}")
        
        # Create figure
        if self.config.interactive:
            figure = self._create_interactive_pathway_visualization(
                pathway, show_details, highlight_reactions
            )
        else:
            figure = self._create_static_pathway_visualization(
                pathway, show_details, highlight_reactions
            )
        
        # Create metadata
        metadata = {
            "pathway_id": pathway.id,
            "pathway_name": pathway.name,
            "num_reactions": len(pathway.reactions),
            "num_metabolites": len(set(
                p.compound_id for r in pathway.reactions 
                for p in r.substrates + r.products
            )),
            "direction": pathway.direction.value,
            "source": pathway.source.value
        }
        
        # Create interactive elements
        interactive_elements = []
        if self.config.interactive:
            interactive_elements = self._create_pathway_interactive_elements(
                pathway, highlight_reactions
            )
        
        return PathwayVisualization(
            figure=figure,
            config=self.config,
            metadata=metadata,
            interactive_elements=interactive_elements
        )
    
    def _create_static_pathway_visualization(
        self,
        pathway: PathwayRecord,
        show_details: bool,
        highlight_reactions: Optional[List[str]]
    ) -> plt.Figure:
        """Create static pathway visualization using matplotlib."""
        fig, ax = plt.subplots(figsize=self.config.figure_size)
        
        # Create layout
        if self.config.layout == "spring":
            pos = nx.spring_layout(pathway_graph, k=1, iterations=50)
        elif self.config.layout == "circular":
            pos = nx.circular_layout(pathway_graph)
        elif self.config.layout == "hierarchical":
            pos = nx.multipartite_layout(pathway_graph, subset_key="layer")
        else:
            pos = nx.random_layout(pathway_graph)
        
        # Create pathway graph
        pathway_graph = self._create_pathway_graph(pathway)
        
        # Draw nodes
        node_colors = self._get_node_colors(pathway_graph, highlight_reactions)
        nx.draw_networkx_nodes(
            pathway_graph,
            pos,
            node_color=node_colors,
            node_size=self.config.node_size,
            ax=ax
        )
        
        # Draw edges
        edge_colors = self._get_edge_colors(pathway_graph)
        nx.draw_networkx_edges(
            pathway_graph,
            pos,
            edge_color=edge_colors,
            width=self.config.edge_width,
            ax=ax,
            arrows=True,
            arrowsize=20
        )
        
        # Draw labels
        if self.config.show_labels:
            labels = nx.get_node_attributes(pathway_graph, "label")
            nx.draw_networkx_labels(
                pathway_graph,
                pos,
                labels,
                font_size=self.config.font_size,
                ax=ax
            )
        
        # Add legend
        if self.config.show_legend:
            self._add_pathway_legend(ax, pathway)
        
        # Add title
        ax.set_title(f"Pathway: {pathway.name}", fontsize=14, fontweight="bold")
        
        # Remove axes
        ax.set_axis_off()
        
        plt.tight_layout()
        return fig
    
    def _create_interactive_pathway_visualization(
        self,
        pathway: PathwayRecord,
        show_details: bool,
        highlight_reactions: Optional[List[str]]
    ) -> go.Figure:
        """Create interactive pathway visualization using plotly."""
        # Create pathway graph
        pathway_graph = self._create_pathway_graph(pathway)
        
        # Get layout
        if self.config.layout == "spring":
            pos = nx.spring_layout(pathway_graph, k=1, iterations=50)
        elif self.config.layout == "circular":
            pos = nx.circular_layout(pathway_graph)
        elif self.config.layout == "hierarchical":
            pos = nx.multipartite_layout(pathway_graph, subset_key="layer")
        else:
            pos = nx.random_layout(pathway_graph)
        
        # Prepare node traces
        node_trace = self._create_node_trace(pathway_graph, pos, highlight_reactions)
        
        # Prepare edge traces
        edge_trace = self._create_edge_trace(pathway_graph, pos)
        
        # Create figure
        fig = go.Figure(data=[edge_trace, node_trace])
        
        # Update layout
        fig.update_layout(
            title=f"Pathway: {pathway.name}",
            showlegend=self.config.show_legend,
            hovermode="closest",
            margin=dict(b=20, l=5, r=5, t=40),
            annotations=[
                dict(
                    text=f"Direction: {pathway.direction.value}",
                    showarrow=False,
                    xref="paper",
                    yref="paper",
                    x=0.02,
                    y=0.98,
                    xanchor="left",
                    yanchor="top",
                    font=dict(size=12)
                )
            ]
        )
        
        return fig
    
    def _create_pathway_graph(self, pathway: PathwayRecord) -> nx.DiGraph:
        """Create a network graph from pathway."""
        graph = nx.DiGraph()
        
        # Add metabolites as nodes
        metabolites = set()
        for reaction in pathway.reactions:
            for participant in reaction.substrates + reaction.products:
                metabolites.add(participant.compound_id)
                graph.add_node(
                    participant.compound_id,
                    label=participant.name or participant.compound_id,
                    type="metabolite",
                    reaction_id=participant.compound_id
                )
        
        # Add reactions as nodes and connect to metabolites
        for reaction in pathway.reactions:
            graph.add_node(
                reaction.id,
                label=reaction.name or reaction.id,
                type="reaction",
                equation=reaction.equation
            )
            
            # Connect to substrates
            for substrate in reaction.substrates:
                graph.add_edge(substrate.compound_id, reaction.id)
            
            # Connect to products
            for product in reaction.products:
                graph.add_edge(reaction.id, product.compound_id)
        
        return graph
    
    def _get_node_colors(
        self,
        graph: nx.Graph,
        highlight_reactions: Optional[List[str]]
    ) -> List[str]:
        """Get node colors based on configuration."""
        color_map = self.color_maps[self.config.color_scheme]
        
        node_colors = []
        for node in graph.nodes():
            node_data = graph.nodes[node]
            
            if highlight_reactions and node in highlight_reactions:
                node_colors.append("red")
            elif node_data["type"] == "metabolite":
                node_colors.append(color_map(0.2))
            else:  # reaction
                node_colors.append(color_map(0.8))
        
        return node_colors
    
    def _get_edge_colors(self, graph: nx.Graph) -> List[str]:
        """Get edge colors based on configuration."""
        edge_colors = []
        
        for u, v in graph.edges():
            if graph.nodes[u]["type"] == "reaction" and graph.nodes[v]["type"] == "metabolite":
                edge_colors.append("blue")  # Reaction to product
            elif graph.nodes[u]["type"] == "metabolite" and graph.nodes[v]["type"] == "reaction":
                edge_colors.append("green")  # Substrate to reaction
            else:
                edge_colors.append("gray")  # Other edges
        
        return edge_colors
    
    def _create_node_trace(
        self,
        graph: nx.Graph,
        pos: Dict[str, Tuple[float, float]],
        highlight_reactions: Optional[List[str]]
    ) -> go.Scatter:
        """Create node trace for plotly visualization."""
        node_x = []
        node_y = []
        node_text = []
        node_color = []
        node_size = []
        
        for node in graph.nodes():
            x, y = pos[node]
            node_x.append(x)
            node_y.append(y)
            
            node_data = graph.nodes[node]
            node_text.append(f"{node_data['label']}<br>Type: {node_data['type']}")
            
            if highlight_reactions and node in highlight_reactions:
                node_color.append("red")
                node_size.append(self.config.node_size * 1.5)
            elif node_data["type"] == "metabolite":
                node_color.append("lightblue")
                node_size.append(self.config.node_size)
            else:  # reaction
                node_color.append("lightcoral")
                node_size.append(self.config.node_size * 0.8)
        
        return go.Scatter(
            x=node_x,
            y=node_y,
            mode="markers+text",
            text=node_text,
            textposition="middle center",
            marker=dict(
                size=node_size,
                color=node_color,
                line=dict(width=2, color="white")
            ),
            hoverinfo="text",
            name="Nodes"
        )
    
    def _create_edge_trace(
        self,
        graph: nx.Graph,
        pos: Dict[str, Tuple[float, float]]
    ) -> go.Scatter:
        """Create edge trace for plotly visualization."""
        edge_x = []
        edge_y = []
        
        for edge in graph.edges():
            x0, y0 = pos[edge[0]]
            x1, y1 = pos[edge[1]]
            
            edge_x.extend([x0, x1, None])
            edge_y.extend([y0, y1, None])
        
        return go.Scatter(
            x=edge_x,
            y=edge_y,
            mode="lines",
            line=dict(width=self.config.edge_width, color="gray"),
            hoverinfo="none",
            name="Edges"
        )
    
    def _add_pathway_legend(self, ax: plt.Axes, pathway: PathwayRecord):
        """Add legend to pathway visualization."""
        legend_elements = [
            patches.Patch(color="lightblue", label="Metabolites"),
            patches.Patch(color="lightcoral", label="Reactions"),
            patches.Patch(color="green", label="Substrates"),
            patches.Patch(color="blue", label="Products")
        ]
        
        ax.legend(handles=legend_elements, loc="upper right")
    
    def _create_pathway_interactive_elements(
        self,
        pathway: PathwayRecord,
        highlight_reactions: Optional[List[str]]
    ) -> List[Dict[str, Any]]:
        """Create interactive elements for pathway visualization."""
        elements = []
        
        # Add clickable reactions
        for reaction in pathway.reactions:
            if highlight_reactions and reaction.id in highlight_reactions:
                elements.append({
                    "type": "reaction",
                    "id": reaction.id,
                    "name": reaction.name,
                    "equation": reaction.equation,
                    "highlighted": True
                })
            else:
                elements.append({
                    "type": "reaction",
                    "id": reaction.id,
                    "name": reaction.name,
                    "equation": reaction.equation,
                    "highlighted": False
                })
        
        # Add metabolites
        metabolites = set()
        for reaction in pathway.reactions:
            for participant in reaction.substrates + reaction.products:
                metabolites.add(participant.compound_id)
        
        for metabolite_id in metabolites:
            elements.append({
                "type": "metabolite",
                "id": metabolite_id,
                "name": next(
                    (p.name for r in pathway.reactions 
                     for p in r.substrates + r.products 
                     if p.compound_id == metabolite_id),
                    metabolite_id
                ),
                "highlighted": False
            })
        
        return elements
    
    def visualize_network(
        self,
        network: Network,
        topology: Optional[NetworkTopology] = None,
        centrality: Optional[CentralityMeasures] = None,
        communities: Optional[CommunityStructure] = None,
        highlight_routes: Optional[List[Route]] = None
    ) -> NetworkVisualization:
        """Create a network visualization."""
        logger.info(f"Creating visualization for network with {len(network.graph.nodes)} nodes")
        
        # Create figure
        if self.config.interactive:
            figure = self._create_interactive_network_visualization(
                network, topology, centrality, communities, highlight_routes
            )
        else:
            figure = self._create_static_network_visualization(
                network, topology, centrality, communities, highlight_routes
            )
        
        # Create metadata
        metadata = {
            "num_nodes": len(network.graph.nodes),
            "num_edges": network.graph.number_of_edges(),
            "density": nx.density(network.graph),
            "is_connected": nx.is_connected(network.graph),
            "num_connected_components": nx.number_connected_components(network.graph)
        }
        
        if topology:
            metadata.update({
                "average_path_length": topology.average_path_length,
                "diameter": topology.diameter,
                "clustering_coefficient": topology.clustering_coefficient
            })
        
        # Create interactive elements
        interactive_elements = []
        if self.config.interactive:
            interactive_elements = self._create_network_interactive_elements(
                network, highlight_routes
            )
        
        return NetworkVisualization(
            figure=figure,
            config=self.config,
            metadata=metadata,
            interactive_elements=interactive_elements
        )
    
    def _create_static_network_visualization(
        self,
        network: Network,
        topology: Optional[NetworkTopology],
        centrality: Optional[CentralityMeasures],
        communities: Optional[CommunityStructure],
        highlight_routes: Optional[List[Route]]
    ) -> plt.Figure:
        """Create static network visualization using matplotlib."""
        fig, ax = plt.subplots(figsize=self.config.figure_size)
        
        # Create layout
        if self.config.layout == "spring":
            pos = nx.spring_layout(network.graph, k=1, iterations=50)
        elif self.config.layout == "circular":
            pos = nx.circular_layout(network.graph)
        elif self.config.layout == "hierarchical":
            pos = nx.multipartite_layout(network.graph, subset_key="layer")
        else:
            pos = nx.random_layout(network.graph)
        
        # Get node colors
        node_colors = self._get_network_node_colors(network, centrality, communities)
        
        # Get node sizes
        node_sizes = self._get_network_node_sizes(network, centrality)
        
        # Draw nodes
        nx.draw_networkx_nodes(
            network.graph,
            pos,
            node_color=node_colors,
            node_size=node_sizes,
            ax=ax
        )
        
        # Draw edges
        edge_colors = self._get_network_edge_colors(network, highlight_routes)
        nx.draw_networkx_edges(
            network.graph,
            pos,
            edge_color=edge_colors,
            width=self.config.edge_width,
            ax=ax,
            arrows=True,
            arrowsize=20
        )
        
        # Draw labels
        if self.config.show_labels:
            labels = {}
            for node in network.graph.nodes():
                if node.startswith('m:'):  # Metabolite
                    labels[node] = node[2:]  # Remove 'm:' prefix
                else:  # Reaction
                    labels[node] = node
            
            nx.draw_networkx_labels(
                network.graph,
                pos,
                labels,
                font_size=self.config.font_size,
                ax=ax
            )
        
        # Add legend
        if self.config.show_legend:
            self._add_network_legend(ax, communities)
        
        # Add title
        ax.set_title("Metabolic Network", fontsize=14, fontweight="bold")
        
        # Remove axes
        ax.set_axis_off()
        
        plt.tight_layout()
        return fig
    
    def _create_interactive_network_visualization(
        self,
        network: Network,
        topology: Optional[NetworkTopology],
        centrality: Optional[CentralityMeasures],
        communities: Optional[CommunityStructure],
        highlight_routes: Optional[List[Route]]
    ) -> go.Figure:
        """Create interactive network visualization using plotly."""
        # Create layout
        if self.config.layout == "spring":
            pos = nx.spring_layout(network.graph, k=1, iterations=50)
        elif self.config.layout == "circular":
            pos = nx.circular_layout(network.graph)
        elif self.config.layout == "hierarchical":
            pos = nx.multipartite_layout(network.graph, subset_key="layer")
        else:
            pos = nx.random_layout(network.graph)
        
        # Prepare node traces
        node_trace = self._create_network_node_trace(
            network, pos, centrality, communities
        )
        
        # Prepare edge traces
        edge_trace = self._create_network_edge_trace(
            network, pos, highlight_routes
        )
        
        # Create figure
        fig = go.Figure(data=[edge_trace, node_trace])
        
        # Update layout
        fig.update_layout(
            title="Metabolic Network",
            showlegend=self.config.show_legend,
            hovermode="closest",
            margin=dict(b=20, l=5, r=5, t=40)
        )
        
        return fig
    
    def _get_network_node_colors(
        self,
        network: Network,
        centrality: Optional[CentralityMeasures],
        communities: Optional[CommunityStructure]
    ) -> List[str]:
        """Get node colors for network visualization."""
        color_map = self.color_maps[self.config.color_scheme]
        
        node_colors = []
        for node in network.graph.nodes():
            if node.startswith('m:'):  # Metabolite
                node_colors.append(color_map(0.2))
            else:  # Reaction
                if communities:
                    # Color by community
                    community_id = next(
                        (i for i, comm in enumerate(communities.communities) 
                         if node in comm),
                        0
                    )
                    node_colors.append(color_map(community_id / len(communities.communities)))
                elif centrality:
                    # Color by centrality
                    centrality_value = centrality.degree_centrality.get(node, 0)
                    node_colors.append(color_map(centrality_value))
                else:
                    node_colors.append(color_map(0.8))
        
        return node_colors
    
    def _get_network_node_sizes(
        self,
        network: Network,
        centrality: Optional[CentralityMeasures]
    ) -> List[int]:
        """Get node sizes for network visualization."""
        node_sizes = []
        
        for node in network.graph.nodes():
            if centrality:
                # Size by centrality
                centrality_value = centrality.degree_centrality.get(node, 0)
                size = self.config.node_size * (1 + centrality_value * 2)
            else:
                # Default size
                size = self.config.node_size
            
            node_sizes.append(size)
        
        return node_sizes
    
    def _get_network_edge_colors(
        self,
        network: Network,
        highlight_routes: Optional[List[Route]]
    ) -> List[str]:
        """Get edge colors for network visualization."""
        edge_colors = []
        
        for u, v in network.graph.edges():
            if highlight_routes:
                # Check if edge is in highlighted routes
                in_highlighted = any(
                    edge in route.steps 
                    for route in highlight_routes 
                    for edge in [(step.source_metabolite, step.target_metabolite) 
                                for step in route.steps]
                )
                edge_colors.append("red" if in_highlighted else "gray")
            else:
                edge_colors.append("gray")
        
        return edge_colors
    
    def _create_network_node_trace(
        self,
        network: Network,
        pos: Dict[str, Tuple[float, float]],
        centrality: Optional[CentralityMeasures],
        communities: Optional[CommunityStructure]
    ) -> go.Scatter:
        """Create node trace for network visualization."""
        node_x = []
        node_y = []
        node_text = []
        node_color = []
        node_size = []
        
        for node in network.graph.nodes():
            x, y = pos[node]
            node_x.append(x)
            node_y.append(y)
            
            if node.startswith('m:'):
                node_type = "Metabolite"
                node_label = node[2:]  # Remove 'm:' prefix
            else:
                node_type = "Reaction"
                node_label = node
            
            node_text.append(f"{node_label}<br>Type: {node_type}")
            
            if communities:
                # Color by community
                community_id = next(
                    (i for i, comm in enumerate(communities.communities) 
                     if node in comm),
                    0
                )
                node_color.append(self.color_maps[self.config.color_scheme](
                    community_id / len(communities.communities)
                ))
            else:
                node_color.append("lightblue")
            
            # Size by centrality
            if centrality:
                centrality_value = centrality.degree_centrality.get(node, 0)
                size = self.config.node_size * (1 + centrality_value * 2)
            else:
                size = self.config.node_size
            
            node_size.append(size)
        
        return go.Scatter(
            x=node_x,
            y=node_y,
            mode="markers+text",
            text=node_text,
            textposition="middle center",
            marker=dict(
                size=node_size,
                color=node_color,
                line=dict(width=2, color="white")
            ),
            hoverinfo="text",
            name="Nodes"
        )
    
    def _create_network_edge_trace(
        self,
        network: Network,
        pos: Dict[str, Tuple[float, float]],
        highlight_routes: Optional[List[Route]]
    ) -> go.Scatter:
        """Create edge trace for network visualization."""
        edge_x = []
        edge_y = []
        edge_color = []
        
        for edge in network.graph.edges():
            x0, y0 = pos[edge[0]]
            x1, y1 = pos[edge[1]]
            
            edge_x.extend([x0, x1, None])
            edge_y.extend([y0, y1, None])
            
            if highlight_routes:
                # Check if edge is in highlighted routes
                in_highlighted = any(
                    (edge[0], edge[1]) in [(step.source_metabolite, step.target_metabolite) 
                                          for step in route.steps]
                    for route in highlight_routes
                )
                edge_color.append("red" if in_highlighted else "gray")
            else:
                edge_color.append("gray")
        
        return go.Scatter(
            x=edge_x,
            y=edge_y,
            mode="lines",
            line=dict(width=self.config.edge_width, color=edge_color[0] if edge_color else "gray"),
            hoverinfo="none",
            name="Edges"
        )
    
    def _add_network_legend(self, ax: plt.Axes, communities: Optional[CommunityStructure]):
        """Add legend to network visualization."""
        legend_elements = [
            patches.Patch(color="lightblue", label="Metabolites"),
            patches.Patch(color="lightcoral", label="Reactions")
        ]
        
        if communities:
            legend_elements.append(
                patches.Patch(color="gray", label=f"Communities ({communities.num_communities})")
            )
        
        ax.legend(handles=legend_elements, loc="upper right")
    
    def _create_network_interactive_elements(
        self,
        network: Network,
        highlight_routes: Optional[List[Route]]
    ) -> List[Dict[str, Any]]:
        """Create interactive elements for network visualization."""
        elements = []
        
        # Add nodes
        for node in network.graph.nodes():
            if node.startswith('m:'):
                node_type = "metabolite"
                node_label = node[2:]
            else:
                node_type = "reaction"
                node_label = node
            
            elements.append({
                "type": node_type,
                "id": node,
                "label": node_label,
                "highlighted": False
            })
        
        # Add edges
        for u, v in network.graph.edges():
            elements.append({
                "type": "edge",
                "source": u,
                "target": v,
                "highlighted": False
            })
        
        # Add highlighted routes
        if highlight_routes:
            for route in highlight_routes:
                for step in route.steps:
                    elements.append({
                        "type": "route",
                        "source": step.source_metabolite,
                        "target": step.target_metabolite,
                        "reaction_id": step.reaction_id,
                        "highlighted": True
                    })
        
        return elements
    
    def create_comparative_visualization(
        self,
        networks: List[Network],
        labels: List[str],
        topology_list: Optional[List[NetworkTopology]] = None,
        centrality_list: Optional[List[CentralityMeasures]] = None
    ) -> plt.Figure:
        """Create comparative visualization of multiple networks."""
        logger.info(f"Creating comparative visualization for {len(networks)} networks")
        
        # Create subplots
        fig, axes = plt.subplots(
            1, len(networks),
            figsize=(self.config.figure_size[0] * len(networks), self.config.figure_size[1])
        )
        
        if len(networks) == 1:
            axes = [axes]
        
        # Visualize each network
        for i, (network, label, ax) in enumerate(zip(networks, labels, axes)):
            # Create layout
            if self.config.layout == "spring":
                pos = nx.spring_layout(network.graph, k=1, iterations=50)
            elif self.config.layout == "circular":
                pos = nx.circular_layout(network.graph)
            else:
                pos = nx.random_layout(network.graph)
            
            # Get node colors
            node_colors = []
            for node in network.graph.nodes():
                if node.startswith('m:'):
                    node_colors.append("lightblue")
                else:
                    node_colors.append("lightcoral")
            
            # Draw network
            nx.draw_networkx_nodes(
                network.graph,
                pos,
                node_color=node_colors,
                node_size=self.config.node_size,
                ax=ax
            )
            
            nx.draw_networkx_edges(
                network.graph,
                pos,
                width=self.config.edge_width,
                ax=ax,
                arrows=True,
                arrowsize=20
            )
            
            # Add title
            ax.set_title(label, fontsize=12, fontweight="bold")
            
            # Remove axes
            ax.set_axis_off()
        
        plt.tight_layout()
        return fig
    
    def export_visualization(
        self,
        visualization: Union[PathwayVisualization, NetworkVisualization],
        filename: str,
        format: Optional[str] = None
    ) -> str:
        """Export visualization to file."""
        if format is None:
            format = self.config.export_format
        
        if self.config.interactive and format != "html":
            logger.warning("Interactive visualization can only be exported as HTML")
            format = "html"
        
        if format == "html":
            # Export as HTML
            if isinstance(visualization, PathwayVisualization):
                return self._export_pathway_html(visualization, filename)
            else:
                return self._export_network_html(visualization, filename)
        elif format in ["png", "svg", "pdf"]:
            # Export as static image
            if isinstance(visualization, PathwayVisualization):
                return self._export_pathway_static(visualization, filename, format)
            else:
                return self._export_network_static(visualization, filename, format)
        else:
            raise ValueError(f"Unsupported export format: {format}")
    
    def _export_pathway_html(
        self,
        visualization: PathwayVisualization,
        filename: str
    ) -> str:
        """Export pathway visualization as HTML."""
        # Create HTML content
        html_content = f"""
        <!DOCTYPE html>
        <html>
        <head>
            <title>Pathway Visualization</title>
            <script src="https://cdn.plot.ly/plotly-latest.min.js"></script>
        </head>
        <body>
            <h1>Pathway Visualization</h1>
            <div id="plot"></div>
            <script>
                var plotData = {json.dumps(visualization.figure.to_dict())};
                Plotly.newPlot('plot', plotData.data, plotData.layout);
            </script>
        </body>
        </html>
        """
        
        # Write to file
        with open(filename, 'w') as f:
            f.write(html_content)
        
        return filename
    
    def _export_network_html(
        self,
        visualization: NetworkVisualization,
        filename: str
    ) -> str:
        """Export network visualization as HTML."""
        # Create HTML content
        html_content = f"""
        <!DOCTYPE html>
        <html>
        <head>
            <title>Network Visualization</title>
            <script src="https://cdn.plot.ly/plotly-latest.min.js"></script>
        </head>
        <body>
            <h1>Network Visualization</h1>
            <div id="plot"></div>
            <script>
                var plotData = {json.dumps(visualization.figure.to_dict())};
                Plotly.newPlot('plot', plotData.data, plotData.layout);
            </script>
        </body>
        </html>
        """
        
        # Write to file
        with open(filename, 'w') as f:
            f.write(html_content)
        
        return filename
    
    def _export_pathway_static(
        self,
        visualization: PathwayVisualization,
        filename: str,
        format: str
    ) -> str:
        """Export pathway visualization as static image."""
        # Save figure
        visualization.figure.savefig(
            filename,
            format=format,
            dpi=self.config.dpi,
            quality=self.config.quality,
            bbox_inches='tight'
        )
        
        return filename
    
    def _export_network_static(
        self,
        visualization: NetworkVisualization,
        filename: str,
        format: str
    ) -> str:
        """Export network visualization as static image."""
        # Save figure
        visualization.figure.savefig(
            filename,
            format=format,
            dpi=self.config.dpi,
            quality=self.config.quality,
            bbox_inches='tight'
        )
        
        return filename
    
    def create_dashboard(
        self,
        pathway: Optional[PathwayRecord] = None,
        network: Optional[Network] = None,
        topology: Optional[NetworkTopology] = None,
        centrality: Optional[CentralityMeasures] = None,
        communities: Optional[CommunityStructure] = None
    ) -> go.Figure:
        """Create a comprehensive dashboard."""
        logger.info("Creating comprehensive dashboard")
        
        # Create subplots
        if pathway and network:
            fig = make_subplots(
                rows=2, cols=2,
                subplot_titles=("Pathway", "Network", "Topology", "Centrality"),
                specs=[[{"type": "scatter"}, {"type": "scatter"}],
                       [{"type": "bar"}, {"type": "bar"}]]
            )
            
            # Add pathway visualization
            pathway_viz = self.visualize_pathway(pathway)
            fig.add_trace(pathway_viz.figure.data[0], row=1, col=1)
            fig.add_trace(pathway_viz.figure.data[1], row=1, col=1)
            
            # Add network visualization
            network_viz = self.visualize_network(network, topology, centrality, communities)
            fig.add_trace(network_viz.figure.data[0], row=1, col=2)
            fig.add_trace(network_viz.figure.data[1], row=1, col=2)
            
            # Add topology metrics
            if topology:
                fig.add_trace(
                    go.Bar(
                        x=["Density", "Clustering", "Diameter"],
                        y=[topology.density, topology.clustering_coefficient, topology.diameter],
                        name="Topology"
                    ),
                    row=2, col=1
                )
            
            # Add centrality metrics
            if centrality:
                # Get top centrality values
                top_nodes = sorted(
                    centrality.degree_centrality.items(),
                    key=lambda x: x[1],
                    reverse=True
                )[:10]
                
                fig.add_trace(
                    go.Bar(
                        x=[node[0] for node in top_nodes],
                        y=[node[1] for node in top_nodes],
                        name="Degree Centrality"
                    ),
                    row=2, col=2
                )
            
        elif pathway:
            # Pathway only
            pathway_viz = self.visualize_pathway(pathway)
            fig = pathway_viz.figure
            
        elif network:
            # Network only
            network_viz = self.visualize_network(network, topology, centrality, communities)
            fig = network_viz.figure
        
        else:
            raise ValueError("Either pathway or network must be provided")
        
        # Update layout
        fig.update_layout(
            title="Biochemistry Dashboard",
            showlegend=True,
            height=800
        )
        
        return fig


# Utility functions
def create_pathway_visualization(
    pathway: PathwayRecord,
    config: Optional[VisualizationConfig] = None
) -> PathwayVisualization:
    """Create pathway visualization."""
    visualizer = BiochemistryVisualizer(config)
    return visualizer.visualize_pathway(pathway)


def create_network_visualization(
    network: Network,
    config: Optional[VisualizationConfig] = None
) -> NetworkVisualization:
    """Create network visualization."""
    visualizer = BiochemistryVisualizer(config)
    return visualizer.visualize_network(network)


def create_comparative_visualization(
    networks: List[Network],
    labels: List[str],
    config: Optional[VisualizationConfig] = None
) -> plt.Figure:
    """Create comparative visualization of multiple networks."""
    visualizer = BiochemistryVisualizer(config)
    return visualizer.create_comparative_visualization(networks, labels)