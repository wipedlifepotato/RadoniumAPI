"""
Tests for biochemistry database adapters.

This module tests the adapter classes for different biochemical databases
including KEGG, Rhea, UniProt, and ChEBI.
"""

import pytest
from unittest.mock import Mock, patch
from biochemistry.databases.base import SourceAdapter, SourceUnavailable
from biochemistry.databases.kegg import KEGGAdapter
from biochemistry.databases.rhea import RheaAdapter
from biochemistry.databases.uniprot import UniProtAdapter
from biochemistry.databases.chebi import ChEBIAdapter
from biochemistry.models import SourceName, EquationDirection


class TestSourceAdapter:
    """Test base SourceAdapter class."""
    
    def test_adapter_creation(self):
        """Test basic adapter creation."""
        adapter = SourceAdapter()
        assert adapter.name is None
        assert adapter.base_url == ""
        assert adapter.capabilities == frozenset()
        assert adapter.default_ttl == 86400
        assert adapter.enabled == True
    
    def test_adapter_disabled(self):
        """Test adapter with BIOCHEM_OFFLINE."""
        with patch.dict('os.environ', {'BIOCHEM_OFFLINE': '1'}):
            adapter = SourceAdapter()
            assert adapter.enabled == False
    
    def test_adapter_specific_sources(self):
        """Test adapter with BIOCHEM_SOURCES."""
        with patch.dict('os.environ', {'BIOCHEM_SOURCES': 'KEGG,Rhea'}):
            adapter = SourceAdapter()
            adapter.name = SourceName.KEGG
            assert adapter.enabled == True
            
            adapter.name = SourceName.UNIPROT
            assert adapter.enabled == False
    
    def test_adapter_supports(self):
        """Test adapter capability checking."""
        adapter = SourceAdapter()
        adapter.capabilities = frozenset(['reactions', 'compounds'])
        
        assert adapter.supports('reactions') == True
        assert adapter.supports('pathways') == False
    
    def test_circuit_breaker(self):
        """Test circuit breaker functionality."""
        adapter = SourceAdapter()
        
        # Initially circuit is closed
        assert adapter._circuit_open() == False
        
        # Simulate failures
        for _ in range(3):
            adapter._record_failure()
        
        # Now circuit should be open
        assert adapter._circuit_open() == True
        
        # Reset should close circuit
        adapter._record_success()
        assert adapter._circuit_open() == False


class TestKEGGAdapter:
    """Test KEGG adapter."""
    
    def test_kegg_adapter_creation(self):
        """Test KEGG adapter creation."""
        adapter = KEGGAdapter()
        assert adapter.name == SourceName.KEGG
        assert adapter.base_url == "https://rest.kegg.jp"
        assert adapter.supports('compounds') == True
        assert adapter.supports('reactions') == True
        assert adapter.supports('pathways') == True
    
    def test_kegg_compound_lookup(self):
        """Test KEGG compound lookup."""
        adapter = KEGGAdapter()
        
        # Mock response
        mock_response = Mock()
        mock_response.text = "ENTRY       C00001\nNAME        Water\nFORMULA     H2O\n"
        adapter._get = Mock(return_value=mock_response)
        
        result = adapter.get_compound("C00001")
        assert result['id'] == "C00001"
        assert result['name'] == "Water"
        assert result['formula'] == "H2O"
    
    def test_kegg_reaction_lookup(self):
        """Test KEGG reaction lookup."""
        adapter = KEGGAdapter()
        
        # Mock response
        mock_response = Mock()
        mock_response.text = "ENTRY       R00001\nNAME        Test Reaction\nEQUATION    A + B <=> C\n"
        adapter._get = Mock(return_value=mock_response)
        
        result = adapter.get_reaction("R00001")
        assert result['id'] == "R00001"
        assert result['name'] == "Test Reaction"
        assert result['equation'] == "A + B <=> C"
    
    def test_kegg_pathway_lookup(self):
        """Test KEGG pathway lookup."""
        adapter = KEGGAdapter()
        
        # Mock response
        mock_response = Mock()
        mock_response.text = "ENTRY       map00010\nNAME        Glycolysis / Gluconeogenesis\n"
        adapter._get = Mock(return_value=mock_response)
        
        result = adapter.get_pathway("map00010")
        assert result['id'] == "map00010"
        assert result['name'] == "Glycolysis / Gluconeogenesis"
    
    def test_kegg_compound_search(self):
        """Test KEGG compound search."""
        adapter = KEGGAdapter()
        
        # Mock response
        mock_response = Mock()
        mock_response.text = "C00001\tWater\nC00002\tHydrogen\n"
        adapter._get = Mock(return_value=mock_response)
        
        results = adapter.find_compound("water")
        assert len(results) == 2
        assert results[0]['id'] == "C00001"
        assert results[0]['name'] == "Water"


class TestRheaAdapter:
    """Test Rhea adapter."""
    
    def test_rhea_adapter_creation(self):
        """Test Rhea adapter creation."""
        adapter = RheaAdapter()
        assert adapter.name == SourceName.RHEA
        assert adapter.base_url == "https://www.ebi.ac.uk/rhea/rest"
        assert adapter.supports('reactions') == True
        assert adapter.supports('compounds') == True
        assert adapter.supports('pathways') == False
    
    def test_rhea_reaction_lookup(self):
        """Test Rhea reaction lookup."""
        adapter = RheaAdapter()
        
        # Mock response
        mock_response = Mock()
        mock_response.json.return_value = {
            'rheaId': '10001',
            'reactionName': 'Test reaction',
            'equation': 'A + B -> C',
            'status': 'CURATION_COMPLETE'
        }
        adapter._request_json = Mock(return_value=mock_response.json.return_value)
        
        result = adapter.get_reaction("10001")
        assert result['rheaId'] == '10001'
        assert result['reactionName'] == 'Test reaction'
        assert result['equation'] == 'A + B -> C'
    
    def test_rhea_participants_lookup(self):
        """Test Rhea participants lookup."""
        adapter = RheaAdapter()
        
        # Mock response
        mock_response = Mock()
        mock_response.json.return_value = [
            {
                'accession': 'CHEBI:15377',
                'name': 'Water',
                'role': 'substrate',
                'coefficient': '2'
            },
            {
                'accession': 'CHEBI:15378',
                'name': 'Hydrogen',
                'role': 'product',
                'coefficient': '2'
            }
        ]
        adapter._request_json = Mock(return_value=mock_response.json.return_value)
        
        result = adapter.participants("10001")
        assert len(result) == 2
        assert result[0]['accession'] == 'CHEBI:15377'
        assert result[0]['role'] == 'substrate'
        assert result[1]['role'] == 'product'


class TestUniProtAdapter:
    """Test UniProt adapter."""
    
    def test_uniprot_adapter_creation(self):
        """Test UniProt adapter creation."""
        adapter = UniProtAdapter()
        assert adapter.name == SourceName.UNIPROT
        assert adapter.base_url == "https://rest.uniprot.org"
        assert adapter.supports('proteins') == True
        assert adapter.supports('reactions') == False
        assert adapter.supports('compounds') == False
    
    def test_uniprot_search_by_ec(self):
        """Test UniProt search by EC number."""
        adapter = UniProtAdapter()
        
        # Mock response
        mock_response = Mock()
        mock_response.json.return_value = {
            'results': [
                {
                    'accession': 'P00533',
                    'proteinName': 'Hexokinase',
                    'organism': 'Homo sapiens',
                    'ecNumbers': ['2.7.1.1']
                }
            ]
        }
        adapter._request_json = Mock(return_value=mock_response.json.return_value)
        
        results = adapter.search_by_ec("2.7.1.1")
        assert len(results) == 1
        assert results[0]['accession'] == 'P00533'
        assert results[0]['proteinName'] == 'Hexokinase'
    
    def test_uniprotein_protein_lookup(self):
        """Test UniProt protein lookup."""
        adapter = UniProtAdapter()
        
        # Mock response
        mock_response = Mock()
        mock_response.json.return_value = {
            'accession': 'P00533',
            'proteinName': 'Hexokinase',
            'organism': 'Homo sapiens',
            'ecNumbers': ['2.7.1.1'],
            'reviewed': True
        }
        adapter._request_json = Mock(return_value=mock_response.json.return_value)
        
        result = adapter.get("P00533")
        assert result['accession'] == 'P00533'
        assert result['proteinName'] == 'Hexokinase'
        assert result['reviewed'] == True


class TestChEBIAdapter:
    """Test ChEBI adapter."""
    
    def test_chebi_adapter_creation(self):
        """Test ChEBI adapter creation."""
        adapter = ChEBIAdapter()
        assert adapter.name == SourceName.CHEBI
        assert adapter.base_url == "https://www.ebi.ac.uk/chebi/searchId"
        assert adapter.supports('compounds') == True
        assert adapter.supports('classification') == True
        assert adapter.supports('reactions') == False
    
    def test_chebi_compound_lookup(self):
        """Test ChEBI compound lookup."""
        adapter = ChEBIAdapter()
        
        # Mock response
        mock_response = Mock()
        mock_response.json.return_value = {
            'chebiId': '15377',
            'name': 'Water',
            'formula': 'H2O',
            'charge': 0
        }
        adapter._request_json = Mock(return_value=mock_response.json.return_value)
        
        result = adapter.get_compound("CHEBI:15377")
        assert result['chebiId'] == '15377'
        assert result['name'] == 'Water'
        assert result['formula'] == 'H2O'
        assert result['charge'] == 0


class TestAdapterIntegration:
    """Test adapter integration and error handling."""
    
    def test_adapter_error_handling(self):
        """Test adapter error handling."""
        adapter = KEGGAdapter()
        
        # Simulate API error
        adapter._get = Mock(side_effect=Exception("API Error"))
        
        with pytest.raises(Exception):
            adapter.get_compound("INVALID")
    
    def test_adapter_circuit_breaker(self):
        """Test circuit breaker functionality."""
        adapter = KEGGAdapter()
        
        # Simulate multiple failures
        adapter._get = Mock(side_effect=Exception("API Error"))
        
        # Should raise after 3 failures
        with pytest.raises(SourceUnavailable):
            for _ in range(3):
                adapter.get_compound("INVALID")
        
        # Should still be unavailable
        with pytest.raises(SourceUnavailable):
            adapter.get_compound("VALID")
    
    def test_adapter_cache(self):
        """Test adapter caching."""
        adapter = KEGGAdapter()
        
        # Mock response
        mock_response = Mock()
        mock_response.text = "ENTRY       C00001\nNAME        Water\n"
        
        # First call should hit the network
        adapter._get = Mock(return_value=mock_response)
        result1 = adapter.get_compound("C00001")
        
        # Second call should use cache
        adapter._get = Mock()
        result2 = adapter.get_compound("C00001")
        
        # Results should be the same
        assert result1 == result2


if __name__ == "__main__":
    pytest.main([__file__])