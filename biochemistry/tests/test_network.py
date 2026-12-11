"""
Tests for biochemistry network analysis.

This module tests the metabolic network construction, route finding, and cycle detection.
"""

import pytest
from unittest.mock import Mock, patch
from biochemistry.network import (
    build_network,
    find_routes,
    find_cycles,
    Network,
    Route,
    Cycle,
    NetworkMode,
    DEFAULT_CURRENCY_METABOLITES,
)
from biochemistry.pathways import PathwayRecord, PhysiologicalDirection, SourceName
from biochemistry.models import EquationDirection, CompoundRole
from biochemistry.databases import ADAPTERS


class TestNetworkConstruction:
    """Test network construction functionality."""
    
    def test_build_network_basic(self):
        """Test basic network construction."""
        # Create mock pathways
        pathway1 = PathwayRecord(
            id="map00010",
            name="Glycolysis",
            source=SourceName.KEGG,
            description="Glycolysis pathway",
            scope="reference"
        )
        
        pathway2 = PathwayRecord(
            id="map00020",
            name="Citric acid cycle",
            source=SourceName.KEGG,
            description="Citric acid cycle",
            scope="reference"
        )
        
        # Mock adapter responses
        with patch('biochemistry.network.ADAPTERS', ADAPTERS):
            with patch.object(ADAPTERS['KEGG'], 'get_pathway') as mock_get:
                # Mock pathway data
                mock_get.side_effect = [
                    {
                        'pathway': {
                            'name': 'Glycolysis',
                            'reactions': ['R00001', 'R00002'],
                            'metabolites': ['C00001', 'C00031', 'C00002'],
                            'direction': 'LEFT_TO_RIGHT'
                        }
                    },
                    {
                        'pathway': {
                            'name': 'Citric acid cycle',
                            'reactions': ['R00003', 'R00004'],
                            'metabolites': ['C00002', 'C00003', 'C00004'],
                            'direction': 'REVERSIBLE'
                        }
                    }
                ]
                
                # Build network
                network = build_network(
                    [pathway1, pathway2],
                    ADAPTERS,
                    max_reactions=10
                )
                
                # Verify network properties
                assert isinstance(network, Network)
                assert network.mode == NetworkMode.REFERENCE
                assert len(network.reactions) == 4
                assert len(network.graph.nodes) > 0
                assert network.graph.number_of_edges() > 0
    
    def test_build_network_with_direction(self):
        """Test network construction with physiological direction."""
        pathway = PathwayRecord(
            id="map00010",
            name="Glycolysis",
            source=SourceName.KEGG,
            description="Glycolysis pathway",
            scope="reference",
            direction=PhysiologicalDirection.LEFT_TO_RIGHT
        )
        
        with patch('biochemistry.network.ADAPTERS', ADAPTERS):
            with patch.object(ADAPTERS['KEGG'], 'get_pathway') as mock_get:
                mock_get.return_value = {
                    'pathway': {
                        'name': 'Glycolysis',
                        'reactions': ['R00001', 'R00002'],
                        'metabolites': ['C00001', 'C00031', 'C00002'],
                        'direction': 'LEFT_TO_RIGHT'
                    }
                }
                
                network = build_network(
                    [pathway],
                    ADAPTERS,
                    max_reactions=10
                )
                
                # Verify direction is applied
                for reaction in network.reactions:
                    assert reaction.equation_direction == EquationDirection.LEFT_TO_RIGHT
    
    def test_build_network_with_currency_metabolites(self):
        """Test network construction with currency metabolites."""
        pathway = PathwayRecord(
            id="map00010",
            name="Glycolysis",
            source=SourceName.KEGG,
            description="Glycolysis pathway",
            scope="reference"
        )
        
        with patch('biochemistry.network.ADAPTERS', ADAPTERS):
            with patch.object(ADAPTERS['KEGG'], 'get_pathway') as mock_get:
                mock_get.return_value = {
                    'pathway': {
                        'name': 'Glycolysis',
                        'reactions': ['R00001', 'R00002'],
                        'metabolites': ['C00001', 'C00031', 'C00002'],
                        'direction': 'LEFT_TO_RIGHT'
                    }
                }
                
                network = build_network(
                    [pathway],
                    ADAPTERS,
                    max_reactions=10,
                    currency_metabolites=DEFAULT_CURRENCY_METABOLITES
                )
                
                # Verify currency metabolites are handled
                assert len(network.reactions) > 0
                # Currency metabolites should be present in the network
                for metabolite_id in DEFAULT_CURRENCY_METABOLITES:
                    assert metabolite_id in network.graph.nodes


class TestRouteFinding:
    """Test route finding functionality."""
    
    def test_find_routes_basic(self):
        """Test basic route finding."""
        # Create mock network
        network = Network(
            reactions=[],
            metabolites=[],
            graph=Mock(),
            mode=NetworkMode.REFERENCE
        )
        
        # Mock graph
        network.graph.nodes = ['C00001', 'C00031', 'C00002']
        network.graph.edges = [
            ('C00001', 'C00031', {'reaction': 'R00001'}),
            ('C00031', 'C00002', {'reaction': 'R00002'})
        ]
        
        # Mock shortest path
        with patch('networkx.shortest_path') as mock_shortest:
            mock_shortest.return_value = ['C00001', 'C00031', 'C00002']
            
            with patch('networkx.all_shortest_paths') as mock_all_paths:
                mock_all_paths.return_value = [['C00001', 'C00031', 'C00002']]
                
                # Find routes
                routes = find_routes(
                    network,
                    source='C00001',
                    target='C00002',
                    max_length=5,
                    max_routes=5
                )
                
                # Verify results
                assert len(routes.routes) == 1
                assert routes.routes[0].source_metabolite == 'C00001'
                assert routes.routes[0].target_metabolite == 'C00002'
                assert len(routes.routes[0].steps) == 2
    
    def test_find_routes_multiple_paths(self):
        """Test route finding with multiple paths."""
        network = Network(
            reactions=[],
            metabolites=[],
            graph=Mock(),
            mode=NetworkMode.REFERENCE
        )
        
        # Mock graph with multiple paths
        network.graph.nodes = ['C00001', 'C00031', 'C00002', 'C00003']
        network.graph.edges = [
            ('C00001', 'C00031', {'reaction': 'R00001'}),
            ('C00031', 'C00002', {'reaction': 'R00002'}),
            ('C00001', 'C00003', {'reaction': 'R00003'}),
            ('C00003', 'C00002', {'reaction': 'R00004'})
        ]
        
        with patch('networkx.all_shortest_paths') as mock_all_paths:
            mock_all_paths.return_value = [
                ['C00001', 'C00031', 'C00002'],
                ['C00001', 'C00003', 'C00002']
            ]
            
            routes = find_routes(
                network,
                source='C00001',
                target='C00002',
                max_length=5,
                max_routes=5
            )
            
            # Verify multiple routes found
            assert len(routes.routes) == 2
            assert routes.routes[0].source_metabolite == 'C00001'
            assert routes.routes[0].target_metabolite == 'C00002'
            assert routes.routes[1].source_metabolite == 'C00001'
            assert routes.routes[1].target_metabolite == 'C00002'
    
    def test_find_routes_no_path(self):
        """Test route finding when no path exists."""
        network = Network(
            reactions=[],
            metabolites=[],
            graph=Mock(),
            mode=NetworkMode.REFERENCE
        )
        
        # Mock disconnected graph
        network.graph.nodes = ['C00001', 'C00031', 'C00002']
        network.graph.edges = [
            ('C00001', 'C00031', {'reaction': 'R00001'})
        ]
        
        with patch('networkx.all_shortest_paths') as mock_all_paths:
            mock_all_paths.return_value = []
            
            routes = find_routes(
                network,
                source='C00001',
                target='C00002',
                max_length=5,
                max_routes=5
            )
            
            # Should return empty routes
            assert len(routes.routes) == 0


class TestCycleDetection:
    """Test cycle detection functionality."""
    
    def test_find_cycles_basic(self):
        """Test basic cycle detection."""
        network = Network(
            reactions=[],
            metabolites=[],
            graph=Mock(),
            mode=NetworkMode.REFERENCE
        )
        
        # Mock graph with a cycle
        network.graph.nodes = ['C00001', 'C00031', 'C00002']
        network.graph.edges = [
            ('C00001', 'C00031', {'reaction': 'R00001'}),
            ('C00031', 'C00002', {'reaction': 'R00002'}),
            ('C00002', 'C00001', {'reaction': 'R00003'})
        ]
        
        with patch('networkx.simple_cycles') as mock_cycles:
            mock_cycles.return_value = [['C00001', 'C00031', 'C00002']]
            
            cycles, truncated = find_cycles(
                network,
                max_cycles=5
            )
            
            # Verify cycle detection
            assert len(cycles) == 1
            assert not truncated
            assert cycles[0].metabolites == ['C00001', 'C00031', 'C00002']
            assert len(cycles[0].reactions) == 3
    
    def test_find_cycles_multiple_cycles(self):
        """Test cycle detection with multiple cycles."""
        network = Network(
            reactions=[],
            metabolites=[],
            graph=Mock(),
            mode=NetworkMode.REFERENCE
        )
        
        # Mock graph with multiple cycles
        network.graph.nodes = ['C00001', 'C00031', 'C00002', 'C00003']
        network.graph.edges = [
            ('C00001', 'C00031', {'reaction': 'R00001'}),
            ('C00031', 'C00002', {'reaction': 'R00002'}),
            ('C00002', 'C00001', {'reaction': 'R00003'}),
            ('C00001', 'C00003', {'reaction': 'R00004'}),
            ('C00003', 'C00002', {'reaction': 'R00005'})
        ]
        
        with patch('networkx.simple_cycles') as mock_cycles:
            mock_cycles.return_value = [
                ['C00001', 'C00031', 'C00002'],
                ['C00001', 'C00003', 'C00002']
            ]
            
            cycles, truncated = find_cycles(
                network,
                max_cycles=5
            )
            
            # Verify multiple cycles detected
            assert len(cycles) == 2
            assert not truncated
            assert cycles[0].metabolites == ['C00001', 'C00031', 'C00002']
            assert cycles[1].metabolites == ['C00001', 'C00003', 'C00002']
    
    def test_find_cycles_truncated(self):
        """Test cycle detection with truncation."""
        network = Network(
            reactions=[],
            metabolites=[],
            graph=Mock(),
            mode=NetworkMode.REFERENCE
        )
        
        # Mock graph with many cycles
        network.graph.nodes = ['C00001', 'C00031', 'C00002', 'C00003', 'C00004']
        network.graph.edges = [
            ('C00001', 'C00031', {'reaction': 'R00001'}),
            ('C00031', 'C00002', {'reaction': 'R00002'}),
            ('C00002', 'C00001', {'reaction': 'R00003'}),
            ('C00001', 'C00003', {'reaction': 'R00004'}),
            ('C00003', 'C00002', {'reaction': 'R00005'}),
            ('C00002', 'C00004', {'reaction': 'R00006'}),
            ('C00004', 'C00001', {'reaction': 'R00007'})
        ]
        
        with patch('networkx.simple_cycles') as mock_cycles:
            mock_cycles.return_value = [
                ['C00001', 'C00031', 'C00002'],
                ['C00001', 'C00003', 'C00002'],
                ['C00001', 'C00002', 'C00004'],
                ['C00001', 'C00031', 'C00002', 'C00004']
            ]
            
            cycles, truncated = find_cycles(
                network,
                max_cycles=2
            )
            
            # Verify truncation
            assert len(cycles) == 2
            assert truncated


class TestNetworkIntegration:
    """Test network analysis integration."""
    
    def test_network_analysis_workflow(self):
        """Test complete network analysis workflow."""
        # Create mock pathways
        pathway = PathwayRecord(
            id="map00010",
            name="Glycolysis",
            source=SourceName.KEGG,
            description="Glycolysis pathway",
            scope="reference"
        )
        
        # Mock adapter responses
        with patch('biochemistry.network.ADAPTERS', ADAPTERS):
            with patch.object(ADAPTERS['KEGG'], 'get_pathway') as mock_get:
                mock_get.return_value = {
                    'pathway': {
                        'name': 'Glycolysis',
                        'reactions': ['R00001', 'R00002', 'R00003'],
                        'metabolites': ['C00001', 'C00031', 'C00002'],
                        'direction': 'LEFT_TO_RIGHT'
                    }
                }
                
                # Build network
                network = build_network(
                    [pathway],
                    ADAPTERS,
                    max_reactions=10
                )
                
                # Find routes
                routes = find_routes(
                    network,
                    source='C00001',
                    target='C00002',
                    max_length=5,
                    max_routes=5
                )
                
                # Find cycles
                cycles, truncated = find_cycles(
                    network,
                    max_cycles=5
                )
                
                # Verify workflow results
                assert isinstance(network, Network)
                assert len(routes.routes) >= 0
                assert isinstance(cycles, list)
                assert isinstance(truncated, bool)


if __name__ == "__main__":
    pytest.main([__file__])