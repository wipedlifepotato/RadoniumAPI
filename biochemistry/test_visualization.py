"""
Тестовый модуль визуализации без внешних зависимостей.
"""

from __future__ import annotations

import logging
from dataclasses import dataclass, field
from datetime import datetime, timezone
from typing import Any, Dict, List, Optional, Tuple, Union

from .models import (
    BiochemicalReaction,
    PathwayRecord,
    EvidenceStatus,
    SourceName,
)
from .network import MetabolicNetwork as Network


logger = logging.getLogger(__name__)


@dataclass
class TestVisualizationConfig:
    """Тестовая конфигурация визуализации."""
    
    layout: str = "spring"
    node_size: int = 20
    edge_width: float = 1.0
    font_size: int = 10
    figure_size: Tuple[int, int] = (800, 600)
    color_scheme: str = "viridis"
    interactive: bool = False
    show_labels: bool = True
    show_legend: bool = True
    export_format: str = "png"
    dpi: int = 300
    
    timestamp: datetime = field(default_factory=lambda: datetime.now(timezone.utc))


@dataclass
class TestPathwayVisualization:
    """Результат визуализации пути."""
    
    pathway_id: str
    pathway_name: str
    num_nodes: int
    num_edges: int
    visualization_type: str
    config: TestVisualizationConfig
    metadata: Dict[str, Any]
    
    timestamp: datetime = field(default_factory=lambda: datetime.now(timezone.utc))


@dataclass
class TestNetworkVisualization:
    """Результат визуализации сети."""
    
    network_id: str
    num_nodes: int
    num_edges: int
    visualization_type: str
    config: TestVisualizationConfig
    metadata: Dict[str, Any]
    
    timestamp: datetime = field(default_factory=lambda: datetime.now(timezone.utc))


class TestBiochemistryVisualizer:
    """Тестовый класс визуализации."""
    
    def __init__(self, config: Optional[TestVisualizationConfig] = None):
        """Инициализация."""
        self.config = config or TestVisualizationConfig()
        
    def visualize_pathway(self, pathway: PathwayRecord, show_details: bool = True) -> TestPathwayVisualization:
        """Создать визуализацию пути."""
        logger.info(f"Создание визуализации пути: {pathway.name}")
        
        # Подсчет узлов и ребер
        metabolites = set()
        for reaction in pathway.reactions:
            for participant in reaction.substrates + reaction.products:
                metabolites.add(participant.compound_id)
        
        num_metabolites = len(metabolites)
        num_reactions = len(pathway.reactions)
        
        # Создаем результат
        viz = TestPathwayVisualization(
            pathway_id=pathway.id,
            pathway_name=pathway.name,
            num_nodes=num_metabolites + num_reactions,
            num_edges=num_reactions * 2,  # Приблизительно
            visualization_type="static",
            config=self.config,
            metadata={
                "num_reactions": num_reactions,
                "num_metabolites": num_metabolites,
                "direction": pathway.direction.value,
                "source": pathway.source.value
            }
        )
        
        logger.info(f"Визуализация пути создана: {viz.num_nodes} узлов, {viz.num_edges} ребер")
        return viz
    
    def visualize_network(self, network: Network, show_details: bool = True) -> TestNetworkVisualization:
        """Создать визуализацию сети."""
        logger.info(f"Создание визуализации сети: {len(network.reactions)} реакций")
        
        # Создаем результат
        viz = TestNetworkVisualization(
            network_id="test_network",
            num_nodes=len(network.metabolites),
            num_edges=network.stats.edges if network.stats else 0,
            visualization_type="static",
            config=self.config,
            metadata={
                "num_reactions": len(network.reactions),
                "num_metabolites": len(network.metabolites),
                "mode": network.mode,
                "stats": network.stats.__dict__ if network.stats else {}
            }
        )
        
        logger.info(f"Визуализация сети создана: {viz.num_nodes} узлов, {viz.num_edges} ребер")
        return viz
    
    def create_comparative_visualization(self, networks: List[Network], labels: List[str]) -> Dict[str, Any]:
        """Создать сравнительную визуализацию."""
        logger.info(f"Создание сравнительной визуализации для {len(networks)} сетей")
        
        comparative_data = []
        
        for i, (network, label) in enumerate(zip(networks, labels)):
            data = {
                "label": label,
                "num_nodes": len(network.metabolites),
                "num_edges": network.stats.edges if network.stats else 0,
                "num_reactions": len(network.reactions),
                "density": self._calculate_network_density(network)
            }
            comparative_data.append(data)
        
        return {
            "type": "comparative",
            "networks": comparative_data,
            "config": self.config.__dict__
        }
    
    def _calculate_network_density(self, network: Network) -> float:
        """Рассчитать плотность сети."""
        if len(network.metabolites) <= 1:
            return 0.0
        
        max_possible_edges = len(network.metabolites) * (len(network.metabolites) - 1) / 2
        actual_edges = network.stats.edges if network.stats else 0
        
        return actual_edges / max_possible_edges if max_possible_edges > 0 else 0.0
    
    def export_visualization(self, visualization: Union[TestPathwayVisualization, TestNetworkVisualization], 
                           filename: str, format: str = "png") -> str:
        """Экспортировать визуализацию."""
        logger.info(f"Экспорт визуализации в {format}: {filename}")
        
        # В реальном приложении здесь был бы код экспорта
        # Для теста просто возвращаем filename
        return filename


# Утилитарные функции
def create_test_pathways() -> List[PathwayRecord]:
    """Создать тестовые пути."""
    pathways = []
    
    # Создаем тестовые реакции
    reactions = []
    for i in range(3):
        reaction = BiochemicalReaction(
            id=f"R00{i+1:03d}",
            source=SourceName.KEGG,
            name=f"Test Reaction {i+1}",
            equation=f"A{i} + B{i} -> C{i}",
            equation_direction="LEFT_TO_RIGHT"
        )
        reactions.append(reaction)
    
    # Создаем путь
    pathway = PathwayRecord(
        id="map00010",
        name="Test Glycolysis Pathway",
        source=SourceName.KEGG,
        description="Test pathway for visualization",
        scope="reference",
        reactions=reactions
    )
    pathways.append(pathway)
    
    return pathways


def create_test_networks() -> List[Network]:
    """Создать тестовые сети."""
    networks = []
    
    # Создаем тестовые реакции
    reactions = []
    for i in range(5):
        reaction = BiochemicalReaction(
            id=f"R00{i+1:03d}",
            source=SourceName.KEGG,
            name=f"Test Reaction {i+1}",
            equation=f"A{i} + B{i} -> C{i}",
            equation_direction="LEFT_TO_RIGHT"
        )
        reactions.append(reaction)
    
    # Создаем сеть
    from .network import NetworkStats
    
    network = type('Network', (), {
        'reactions': reactions,
        'metabolites': [f"A{i}" for i in range(5)] + [f"B{i}" for i in range(5)] + [f"C{i}" for i in range(5)],
        'mode': 'REFERENCE',
        'stats': NetworkStats(
            reactions=len(reactions),
            metabolites=15,
            edges=10,
            projection_edges=10,
            components=1,
            cycles=0,
            dead_end_metabolites=0,
            unknown_direction_reactions=0,
            usable_reactions=len(reactions),
            incomplete_equations=0
        )
    })()
    networks.append(network)
    
    return networks


def test_visualization():
    """Тестирование визуализации."""
    print("=== Тестирование визуализации ===")
    
    # Создаем тестовые данные
    pathways = create_test_pathways()
    networks = create_test_networks()
    
    # Создаем визуализатор
    visualizer = TestBiochemistryVisualizer()
    
    # Тестирование визуализации путей
    print("\nВизуализация путей:")
    for pathway in pathways:
        viz = visualizer.visualize_pathway(pathway)
        print(f"  Путь {viz.pathway_name}: {viz.num_nodes} узлов, {viz.num_edges} ребер")
    
    # Тестирование визуализации сетей
    print("\nВизуализация сетей:")
    for network in networks:
        viz = visualizer.visualize_network(network)
        print(f"  Сеть: {viz.num_nodes} узлов, {viz.num_edges} ребер")
    
    # Тестирование сравнительной визуализации
    print("\nСравнительная визуализация:")
    comparative = visualizer.create_comparative_visualization(networks, ["Network 1", "Network 2"])
    print(f"  Тип: {comparative['type']}")
    print(f"  Сетей: {len(comparative['networks'])}")
    for net in comparative['networks']:
        print(f"    {net['label']}: {net['num_nodes']} узлов, {net['num_edges']} ребер")
    
    # Тестирование экспорта
    print("\nЭкспорт визуализаций:")
    for pathway in pathways:
        viz = visualizer.visualize_pathway(pathway)
        filename = visualizer.export_visualization(viz, f"test_pathway_{pathway.id}.png")
        print(f"  Экспортировано: {filename}")
    
    for network in networks:
        viz = visualizer.visualize_network(network)
        filename = visualizer.export_visualization(viz, f"test_network_{network.id}.png")
        print(f"  Экспортировано: {filename}")


if __name__ == "__main__":
    test_visualization()