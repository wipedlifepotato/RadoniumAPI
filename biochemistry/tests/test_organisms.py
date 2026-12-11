"""
Tests for biochemistry organism-specific networks.

This module tests the organism-specific network building and analysis functionality.
"""

import pytest
from unittest.mock import Mock, patch
from biochemistry.organism_network import (
    OrganismNetworkService,
    OrganismNetworkBuild,
    OrganismNetworkQuality,
    OrganismEvidence,
    OrganismReaction,
    OrganismProteinLink,
)
from biochemistry.models import (
    Organism,
    OrganismBuildStatus,
    EvidenceStatus,
    EvidenceClaim,
    Provenance,
    SourceName,
)
from biochemistry.databases import ADAPTERS


class TestOrganismNetworkService:
    """Test OrganismNetworkService functionality."""
    
    def test_service_creation(self):
        """Test service creation."""
        service = OrganismNetworkService(store=None)
        
        assert service.store is None
        assert service.organisms == {}
        assert service.builds == {}
        assert self.current_build == {}
    
    def test_build_network_basic(self):
        """Test basic network building."""
        service = OrganismNetworkService(store=None)
        
        # Mock adapter responses
        with patch('biochemistry.organism_network.ADAPTERS', ADAPTERS):
            with patch.object(ADAPTERS['KEGG'], 'list_pathways') as mock_list:
                with patch.object(ADAPTERS['KEGG'], 'get_pathway') as mock_get:
                    # Mock pathway listing
                    mock_list.return_value = ['map00010', 'map00020']
                    
                    # Mock pathway data
                    mock_get.side_effect = [
                        {
                            'pathway': {
                                'name': 'Glycolysis',
                                'reactions': ['R00001', 'R00002'],
                                'genes': ['hsa:1', 'hsa:2'],
                                'direction': 'LEFT_TO_RIGHT'
                            }
                        },
                        {
                            'pathway': {
                                'name': 'Citric acid cycle',
                                'reactions': ['R00003', 'R00004'],
                                'genes': ['hsa:3', 'hsa:4'],
                                'direction': 'REVERSIBLE'
                            }
                        }
                    ]
                    
                    # Build network
                    build = service.build(
                        'hsa',
                        ADAPTERS,
                        max_pathways=10,
                        max_genes_per_pathway=100,
                        max_reactions=200
                    )
                    
                    # Verify build
                    assert isinstance(build, OrganismNetworkBuild)
                    assert build['organism_id'] == 'hsa'
                    assert build['status'] == OrganismBuildStatus.BUILT
                    assert build['counts']['reactions'] == 4
                    assert build['counts']['genes'] == 4
                    assert build['version'] == 1
    
    def test_build_network_with_limitations(self):
        """Test network building with limitations."""
        service = OrganismNetworkService(store=None)
        
        # Mock adapter with limited pathways
        with patch('biochemistry.organism_network.ADAPTERS', ADAPTERS):
            with patch.object(ADAPTERS['KEGG'], 'list_pathways') as mock_list:
                mock_list.return_value = ['map00010']  # Only one pathway
                
                with patch.object(ADAPTERS['KEGG'], 'get_pathway') as mock_get:
                    mock_get.return_value = {
                        'pathway': {
                            'name': 'Glycolysis',
                            'reactions': ['R00001', 'R00002'],
                            'genes': ['hsa:1', 'hsa:2'],
                            'direction': 'LEFT_TO_RIGHT'
                        }
                    }
                    
                    # Build network
                    build = service.build(
                        'hsa',
                        ADAPTERS,
                        max_pathways=1,
                        max_genes_per_pathway=2,
                        max_reactions=2
                    )
                    
                    # Verify limitations are recorded
                    assert 'limitations' in build
                    assert len(build['limitations']) > 0
    
    def test_get_network_basic(self):
        """Test basic network retrieval."""
        service = OrganismNetworkService(store=None)
        
        # First build a network
        with patch('biochemistry.organism_network.ADAPTERS', ADAPTERS):
            with patch.object(ADAPTERS['KEGG'], 'list_pathways') as mock_list:
                mock_list.return_value = ['map00010']
                
                with patch.object(ADAPTERS['KEGG'], 'get_pathway') as mock_get:
                    mock_get.return_value = {
                        'pathway': {
                            'name': 'Glycolysis',
                            'reactions': ['R00001', 'R00002'],
                            'genes': ['hsa:1', 'hsa:2'],
                            'direction': 'LEFT_TO_RIGHT'
                        }
                    }
                    
                    service.build('hsa', ADAPTERS)
                    
                    # Get network
                    network = service.get_network(
                        'hsa',
                        ADAPTERS,
                        evidence_level='EXPERIMENTALLY_CONFIRMED',
                        limit=10
                    )
                    
                    # Verify network
                    assert 'reactions' in network
                    assert 'genes' in network
                    assert 'compounds' in network
                    assert len(network['reactions']) > 0
    
    def test_get_network_with_filters(self):
        """Test network retrieval with filters."""
        service = OrganismNetworkService(store=None)
        
        # Build network first
        with patch('biochemistry.organism_network.ADAPTERS', ADAPTERS):
            with patch.object(ADAPTERS['KEGG'], 'list_pathways') as mock_list:
                mock_list.return_value = ['map00010']
                
                with patch.object(ADAPTERS['KEGG'], 'get_pathway') as mock_get:
                    mock_get.return_value = {
                        'pathway': {
                            'name': 'Glycolysis',
                            'reactions': ['R00001', 'R00002'],
                            'genes': ['hsa:1', 'hsa:2'],
                            'direction': 'LEFT_TO_RIGHT'
                        }
                    }
                    
                    service.build('hsa', ADAPTERS)
                    
                    # Get network with filters
                    network = service.get_network(
                        'hsa',
                        ADAPTERS,
                        evidence_level='EXPERIMENTALLY_CONFIRMED',
                        limit=5
                    )
                    
                    # Verify filters are applied
                    assert len(network['reactions']) <= 5
                    # All reactions should have the required evidence level
                    for reaction in network['reactions']:
                        assert reaction['evidence_status'] == EvidenceStatus.EXPERIMENTALLY_CONFIRMED
    
    def test_quality_assessment(self):
        """Test network quality assessment."""
        service = OrganismNetworkService(store=None)
        
        # Build network first
        with patch('biochemistry.organism_network.ADAPTERS', ADAPTERS):
            with patch.object(ADAPTERS['KEGG'], 'list_pathways') as mock_list:
                mock_list.return_value = ['map00010']
                
                with patch.object(ADAPTERS['KEGG'], 'get_pathway') as mock_get:
                    mock_get.return_value = {
                        'pathway': {
                            'name': 'Glycolysis',
                            'reactions': ['R00001', 'R00002'],
                            'genes': ['hsa:1', 'hsa:2'],
                            'direction': 'LEFT_TO_RIGHT'
                        }
                    }
                    
                    service.build('hsa', ADAPTERS)
                    
                    # Assess quality
                    quality = service.quality('hsa')
                    
                    # Verify quality assessment
                    assert isinstance(quality, OrganismNetworkQuality)
                    assert quality['reaction_count'] > 0
                    assert quality['metabolite_count'] > 0
                    assert 'association_status_counts' in quality
                    assert len(quality['association_status_counts']) > 0
    
    def test_multiple_build_versions(self):
        """Test multiple build versions."""
        service = OrganismNetworkService(store=None)
        
        # Build first version
        with patch('biochemistry.organism_network.ADAPTERS', ADAPTERS):
            with patch.object(ADAPTERS['KEGG'], 'list_pathways') as mock_list:
                mock_list.return_value = ['map00010']
                
                with patch.object(ADAPTERS['KEGG'], 'get_pathway') as mock_get:
                    mock_get.return_value = {
                        'pathway': {
                            'name': 'Glycolysis',
                            'reactions': ['R00001', 'R00002'],
                            'genes': ['hsa:1', 'hsa:2'],
                            'direction': 'LEFT_TO_RIGHT'
                        }
                    }
                    
                    build1 = service.build('hsa', ADAPTERS)
                    assert build1['version'] == 1
                    
                    # Build second version
                    build2 = service.build('hsa', ADAPTERS)
                    assert build2['version'] == 2
                    
                    # Verify both builds exist
                    assert len(service.builds['hsa']) == 2
                    assert service.current_build['hsa'] == 2


class TestOrganismModels:
    """Test organism-specific models."""
    
    def test_organism_creation(self):
        """Test organism creation."""
        organism = Organism(
            organism_id='hsa',
            scientific_name='Homo sapiens',
            taxonomy_id=9606,
            kegg_organism_code='hsa',
            source=SourceName.KEGG
        )
        
        assert organism.organism_id == 'hsa'
        assert organism.scientific_name == 'Homo sapiens'
        assert organism.taxonomy_id == 9606
        assert organism.kegg_organism_code == 'hsa'
        assert organism.source == SourceName.KEGG
    
    def test_organism_evidence(self):
        """Test organism evidence."""
        evidence = OrganismEvidence(
            organism_id='hsa',
            reaction_id='R00001',
            protein_id='P00533',
            evidence_status=EvidenceStatus.EXPERIMENTALLY_CONFIRMED,
            source=SourceName.KEGG,
            provenance=Provenance(
                source=SourceName.KEGG,
                record_id='R00001',
                url='https://example.com',
                field='REACTION',
                claim='Evidence claim',
                method='Evidence method'
            )
        )
        
        assert evidence.organism_id == 'hsa'
        assert evidence.reaction_id == 'R00001'
        assert evidence.protein_id == 'P00533'
        assert evidence.evidence_status == EvidenceStatus.EXPERIMENTALLY_CONFIRMED
        assert evidence.source == SourceName.KEGG
    
    def test_organism_reaction(self):
        """Test organism reaction."""
        reaction = OrganismReaction(
            organism_id='hsa',
            reaction_id='R00001',
            equation='A + B -> C',
            evidence_status=EvidenceStatus.EXPERIMENTALLY_CONFIRMED,
            protein_links=[
                OrganismProteinLink(
                    protein_id='P00533',
                    ec_numbers=['1.1.1.1'],
                    source=SourceName.KEGG
                )
            ],
            provenance=[
                Provenance(
                    source=SourceName.KEGG,
                    record_id='R00001',
                    url='https://example.com',
                    field='REACTION',
                    claim='Evidence claim',
                    method='Evidence method'
                )
            ]
        )
        
        assert reaction.organism_id == 'hsa'
        assert reaction.reaction_id == 'R00001'
        assert reaction.equation == 'A + B -> C'
        assert reaction.evidence_status == EvidenceStatus.EXPERIMENTALLY_CONFIRMED
        assert len(reaction.protein_links) == 1
        assert reaction.protein_links[0].protein_id == 'P00533'
        assert len(reaction.provenance) == 1
    
    def test_organism_protein_link(self):
        """Test organism protein link."""
        link = OrganismProteinLink(
            protein_id='P00533',
            ec_numbers=['1.1.1.1'],
            source=SourceName.KEGG
        )
        
        assert link.protein_id == 'P00533'
        assert link.ec_numbers == ['1.1.1.1']
        assert link.source == SourceName.KEGG


class TestOrganismIntegration:
    """Test organism network integration."""
    
    def test_complete_workflow(self):
        """Test complete organism network workflow."""
        service = OrganismNetworkService(store=None)
        
        # Mock adapter responses
        with patch('biochemistry.organism_network.ADAPTERS', ADAPTERS):
            with patch.object(ADAPTERS['KEGG'], 'list_pathways') as mock_list:
                with patch.object(ADAPTERS['KEGG'], 'get_pathway') as mock_get:
                    # Mock pathway listing
                    mock_list.return_value = ['map00010', 'map00020']
                    
                    # Mock pathway data
                    mock_get.side_effect = [
                        {
                            'pathway': {
                                'name': 'Glycolysis',
                                'reactions': ['R00001', 'R00002'],
                                'genes': ['hsa:1', 'hsa:2'],
                                'direction': 'LEFT_TO_RIGHT'
                            }
                        },
                        {
                            'pathway': {
                                'name': 'Citric acid cycle',
                                'reactions': ['R00003', 'R00004'],
                                'genes': ['hsa:3', 'hsa:4'],
                                'direction': 'REVERSIBLE'
                            }
                        }
                    ]
                    
                    # Build network
                    build = service.build(
                        'hsa',
                        ADAPTERS,
                        max_pathways=10,
                        max_genes_per_pathway=100,
                        max_reactions=200
                    )
                    
                    # Get network
                    network = service.get_network(
                        'hsa',
                        ADAPTERS,
                        evidence_level='EXPERIMENTALLY_CONFIRMED',
                        limit=10
                    )
                    
                    # Assess quality
                    quality = service.quality('hsa')
                    
                    # Verify workflow
                    assert build['status'] == OrganismBuildStatus.BUILT
                    assert len(network['reactions']) > 0
                    assert quality['reaction_count'] > 0
                    assert 'association_status_counts' in quality
    
    def test_error_handling(self):
        """Test error handling in organism networks."""
        service = OrganismNetworkService(store=None)
        
        # Test with invalid organism
        with pytest.raises(Exception):
            service.build('invalid', ADAPTERS)
        
        # Test getting network for non-existent organism
        with pytest.raises(Exception):
            service.get_network('invalid', ADAPTERS)
        
        # Test quality assessment for non-existent organism
        with pytest.raises(Exception):
            service.quality('invalid')


if __name__ == "__main__":
    pytest.main([__file__])