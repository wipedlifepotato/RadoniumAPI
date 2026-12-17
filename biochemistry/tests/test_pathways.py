"""
Tests for biochemistry pathway analysis.

This module tests the pathway discovery, ordering, and analysis functionality.
"""

import pytest
from unittest.mock import Mock, patch
from biochemistry.pathways import (
    find_pathways,
    pathway_reactions,
    pathway_direction,
    pathway_reachable,
    PathwayRecord,
    PhysiologicalDirection,
    SourceName,
    EquationDirection,
)
from biochemistry.structures import IdentifiedCompound, CompoundHit
from biochemistry.models import EvidenceStatus
from biochemistry.databases import ADAPTERS


class TestPathwayDiscovery:
    """Test pathway discovery functionality."""
    
    def test_find_pathways_basic(self):
        """Test basic pathway discovery."""
        # Mock compound identification
        compound = IdentifiedCompound(
            query="glucose",
            query_kind="name",
            hits=[
                CompoundHit(
                    source=SourceName.KEGG,
                    record_id="C00031",
                    name="Glucose",
                    url="https://example.com",
                    match_method="name lookup",
                    identification_status=EvidenceStatus.IDENTIFIED
                )
            ],
            identified=True
        )
        
        # Mock adapter responses
        with patch('biochemistry.pathways.ADAPTERS', ADAPTERS):
            with patch.object(ADAPTERS['KEGG'], 'find_pathways') as mock_find:
                # Mock pathway data
                mock_pathway1 = PathwayRecord(
                    id="map00010",
                    name="Glycolysis",
                    source=SourceName.KEGG,
                    description="Glycolysis pathway",
                    scope="reference"
                )
                
                mock_pathway2 = PathwayRecord(
                    id="map00020",
                    name="Citric acid cycle",
                    source=SourceName.KEGG,
                    description="Citric acid cycle",
                    scope="reference"
                )
                
                mock_find.return_value = [mock_pathway1, mock_pathway2]
                
                # Find pathways
                pathways, limitations = find_pathways(
                    compound,
                    ADAPTERS,
                    max_pathways=5,
                    max_reactions=10
                )
                
                # Verify results
                assert len(pathways) == 2
                assert pathways[0].id == "map00010"
                assert pathways[1].id == "map00020"
                assert limitations == []
    
    def test_find_pathways_with_limitations(self):
        """Test pathway discovery with limitations."""
        compound = IdentifiedCompound(
            query="unknown_compound",
            query_kind="name",
            hits=[],
            identified=False
        )
        
        with patch('biochemistry.pathways.ADAPTERS', ADAPTERS):
            pathways, limitations = find_pathways(
                compound,
                ADAPTERS,
                max_pathways=3,
                max_reactions=5
            )
            
            # Should return empty pathways with limitations
            assert len(pathways) == 0
            assert len(limitations) > 0
            assert "No compound identified" in limitations[0]


class TestPathwayReactions:
    """Test pathway reaction ordering and processing."""
    
    def test_pathway_reactions_basic(self):
        """Test basic pathway reaction processing."""
        # Create a mock pathway
        pathway = PathwayRecord(
            id="map00010",
            name="Glycolysis",
            source=SourceName.KEGG,
            description="Glycolysis pathway",
            scope="reference"
        )
        
        # Mock adapter
        with patch('biochemistry.pathways.ADAPTERS', ADAPTERS):
            with patch.object(ADAPTERS['KEGG'], 'get_pathway') as mock_get:
                mock_get.return_value = {
                    'pathway': {
                        'name': 'Glycolysis',
                        'reactions': ['R00001', 'R00002', 'R00003']
                    }
                }
                
                # Get pathway reactions
                reactions = pathway_reactions(pathway, ADAPTERS)
                
                # Verify results
                assert len(reactions) == 3
                assert reactions[0].id == "R00001"
                assert reactions[1].id == "R00002"
                assert reactions[2].id == "R00003"
    
    def test_pathway_reactions_with_direction(self):
        """Test pathway reaction processing with direction."""
        pathway = PathwayRecord(
            id="map00010",
            name="Glycolysis",
            source=SourceName.KEGG,
            description="Glycolysis pathway",
            scope="reference"
        )
        
        with patch('biochemistry.pathways.ADAPTERS', ADAPTERS):
            with patch.object(ADAPTERS['KEGG'], 'get_pathway') as mock_get:
                mock_get.return_value = {
                    'pathway': {
                        'name': 'Glycolysis',
                        'reactions': ['R00001', 'R00002', 'R00003'],
                        'direction': 'LEFT_TO_RIGHT'
                    }
                }
                
                reactions = pathway_reactions(pathway, ADAPTERS)
                
                # Verify direction is set
                for reaction in reactions:
                    assert reaction.equation_direction == EquationDirection.LEFT_TO_RIGHT


class TestPathwayDirection:
    """Test pathway direction analysis."""
    
    def test_pathway_direction_unknown(self):
        """Test pathway direction with unknown physiological direction."""
        pathway = PathwayRecord(
            id="map00010",
            name="Unknown Pathway",
            source=SourceName.KEGG,
            description="Unknown pathway",
            scope="reference"
        )
        
        with patch('biochemistry.pathways.ADAPTERS', ADAPTERS):
            with patch.object(ADAPTERS['KEGG'], 'get_pathway') as mock_get:
                mock_get.return_value = {
                    'pathway': {
                        'name': 'Unknown Pathway',
                        'reactions': ['R00001', 'R00002'],
                        'direction': 'UNKNOWN'
                    }
                }
                
                direction = pathway_direction(pathway, ADAPTERS)
                
                # Should return UNKNOWN
                assert direction == PhysiologicalDirection.UNKNOWN
    
    def test_pathway_direction_reversible(self):
        """Test pathway direction with reversible reactions."""
        pathway = PathwayRecord(
            id="map00010",
            name="Reversible Pathway",
            source=SourceName.KEGG,
            description="Reversible pathway",
            scope="reference"
        )
        
        with patch('biochemistry.pathways.ADAPTERS', ADAPTERS):
            with patch.object(ADAPTERS['KEGG'], 'get_pathway') as mock_get:
                mock_get.return_value = {
                    'pathway': {
                        'name': 'Reversible Pathway',
                        'reactions': ['R00001', 'R00002'],
                        'direction': 'REVERSIBLE'
                    }
                }
                
                direction = pathway_direction(pathway, ADAPTERS)
                
                # Should return REVERSIBLE
                assert direction == PhysiologicalDirection.REVERSIBLE


class TestPathwayReachability:
    """Test pathway reachability analysis."""
    
    def test_pathway_reachable_true(self):
        """Test pathway reachability when metabolite is reachable."""
        pathway = PathwayRecord(
            id="map00010",
            name="Glycolysis",
            source=SourceName.KEGG,
            description="Glycolysis pathway",
            scope="reference"
        )
        
        with patch('biochemistry.pathways.ADAPTERS', ADAPTERS):
            with patch.object(ADAPTERS['KEGG'], 'get_pathway') as mock_get:
                mock_get.return_value = {
                    'pathway': {
                        'name': 'Glycolysis',
                        'reactions': ['R00001', 'R00002'],
                        'metabolites': ['C00001', 'C00031']
                    }
                }
                
                # Check if glucose (C00031) is reachable
                is_reachable = pathway_reachable(
                    pathway,
                    "C00031",
                    ADAPTERS,
                    max_depth=5
                )
                
                # Should return True
                assert is_reachable == True
    
    def test_pathway_reachable_false(self):
        """Test pathway reachability when metabolite is not reachable."""
        pathway = PathwayRecord(
            id="map00010",
            name="Glycolysis",
            source=SourceName.KEGG,
            description="Glycolysis pathway",
            scope="reference"
        )
        
        with patch('biochemistry.pathways.ADAPTERS', ADAPTERS):
            with patch.object(ADAPTERS['KEGG'], 'get_pathway') as mock_get:
                mock_get.return_value = {
                    'pathway': {
                        'name': 'Glycolysis',
                        'reactions': ['R00001', 'R00002'],
                        'metabolites': ['C00001', 'C00002']
                    }
                }
                
                # Check if glucose (C00031) is reachable
                is_reachable = pathway_reachable(
                    pathway,
                    "C00031",
                    ADAPTERS,
                    max_depth=5
                )
                
                # Should return False
                assert is_reachable == False


class TestPathwayIntegration:
    """Test pathway analysis integration."""
    
    def test_pathway_analysis_workflow(self):
        """Test complete pathway analysis workflow."""
        # Mock compound
        compound = IdentifiedCompound(
            query="glucose",
            query_kind="name",
            hits=[
                CompoundHit(
                    source=SourceName.KEGG,
                    record_id="C00031",
                    name="Glucose",
                    url="https://example.com",
                    match_method="name lookup",
                    identification_status=EvidenceStatus.IDENTIFIED
                )
            ],
            identified=True
        )
        
        # Mock adapter responses
        with patch('biochemistry.pathways.ADAPTERS', ADAPTERS):
            with patch.object(ADAPTERS['KEGG'], 'find_pathways') as mock_find:
                with patch.object(ADAPTERS['KEGG'], 'get_pathway') as mock_get:
                    # Mock pathway data
                    mock_pathway = PathwayRecord(
                        id="map00010",
                        name="Glycolysis",
                        source=SourceName.KEGG,
                        description="Glycolysis pathway",
                        scope="reference"
                    )
                    
                    mock_find.return_value = [mock_pathway]
                    
                    mock_get.return_value = {
                        'pathway': {
                            'name': 'Glycolysis',
                            'reactions': ['R00001', 'R00002', 'R00003'],
                            'direction': 'LEFT_TO_RIGHT',
                            'metabolites': ['C00001', 'C00031', 'C00002']
                        }
                    }
                    
                    # Find pathways
                    pathways, limitations = find_pathways(
                        compound,
                        ADAPTERS,
                        max_pathways=3,
                        max_reactions=10
                    )
                    
                    # Get pathway reactions
                    reactions = pathway_reactions(pathways[0], ADAPTERS)
                    
                    # Get pathway direction
                    direction = pathway_direction(pathways[0], ADAPTERS)
                    
                    # Check reachability
                    is_reachable = pathway_reachable(
                        pathways[0],
                        "C00002",
                        ADAPTERS,
                        max_depth=5
                    )
                    
                    # Verify results
                    assert len(pathways) == 1
                    assert len(reactions) == 3
                    assert direction == PhysiologicalDirection.LEFT_TO_RIGHT
                    assert is_reachable == True
                    assert limitations == []


if __name__ == "__main__":
    pytest.main([__file__])