"""
Tests for biochemistry reaction balancing.

This module tests the reaction balancing functionality including element and charge balancing.
"""

import pytest
from unittest.mock import Mock, patch
from biochemistry.balance import (
    balance_reaction,
    BalanceStatus,
    BalanceReport,
    ElementBalance,
    parse_equation_detailed,
    _count_elements,
    _count_charge,
)
from biochemistry.models import SourceName, EquationDirection, CompoundRole
from biochemistry.databases import ADAPTERS


class TestReactionBalancing:
    """Test reaction balancing functionality."""
    
    def test_balance_reaction_basic(self):
        """Test basic reaction balancing."""
        with patch('biochemistry.balance.ADAPTERS', ADAPTERS):
            with patch.object(ADAPTERS['KEGG'], 'get_reaction') as mock_get:
                # Mock reaction data
                mock_get.return_value = {
                    'id': 'R00001',
                    'name': 'Water formation',
                    'equation': '2 H2 + O2 -> 2 H2O',
                    'substrates': [
                        {
                            'id': 'C00002',
                            'name': 'Hydrogen',
                            'coefficient': 2.0,
                            'role': 'substrate'
                        },
                        {
                            'id': 'C00003',
                            'name': 'Oxygen',
                            'coefficient': 1.0,
                            'role': 'product'
                        }
                    ],
                    'products': [
                        {
                            'id': 'C00001',
                            'name': 'Water',
                            'coefficient': 2.0,
                            'role': 'product'
                        }
                    ]
                }
                
                # Balance reaction
                report = balance_reaction('R00001', ADAPTERS)
                
                # Verify report
                assert isinstance(report, BalanceReport)
                assert report.reaction_id == 'R00001'
                assert report.source == SourceName.KEGG
                assert report.equation == '2 H2 + O2 -> 2 H2O'
                assert report.equation_complete == True
                assert report.usable_for_stoichiometry == True
                assert report.status == BalanceStatus.BALANCED
    
    def test_balance_reaction_unbalanced(self):
        """Test reaction balancing with unbalanced equation."""
        with patch('biochemistry.balance.ADAPTERS', ADAPTERS):
            with patch.object(ADAPTERS['KEGG'], 'get_reaction') as mock_get:
                # Mock unbalanced reaction data
                mock_get.return_value = {
                    'id': 'R00002',
                    'name': 'Unbalanced reaction',
                    'equation': 'H2 + O2 -> H2O',
                    'substrates': [
                        {
                            'id': 'C00002',
                            'name': 'Hydrogen',
                            'coefficient': 1.0,
                            'role': 'substrate'
                        },
                        {
                            'id': 'C00003',
                            'name': 'Oxygen',
                            'coefficient': 1.0,
                            'role': 'substrate'
                        }
                    ],
                    'products': [
                        {
                            'id': 'C00001',
                            'name': 'Water',
                            'coefficient': 1.0,
                            'role': 'product'
                        }
                    ]
                }
                
                # Balance reaction
                report = balance_reaction('R00002', ADAPTERS)
                
                # Should be unbalanced
                assert report.status == BalanceStatus.UNBALANCED
                assert report.element_balance is not None
                assert 'H' in report.element_balance
                assert 'O' in report.element_balance
    
    def test_balance_reaction_insufficient_data(self):
        """Test reaction balancing with insufficient data."""
        with patch('biochemistry.balance.ADAPTERS', ADAPTERS):
            with patch.object(ADAPTERS['KEGG'], 'get_reaction') as mock_get:
                # Mock reaction with incomplete data
                mock_get.return_value = {
                    'id': 'R00003',
                    'name': 'Incomplete reaction',
                    'equation': 'A + B -> C',
                    'substrates': [
                        {
                            'id': 'C00004',
                            'name': 'Compound A',
                            'coefficient': 1.0,
                            'role': 'substrate'
                        },
                        {
                            'id': 'C00005',
                            'name': 'Compound B',
                            'coefficient': 1.0,
                            'role': 'substrate'
                        }
                    ],
                    'products': [
                        {
                            'id': 'C00006',
                            'name': 'Compound C',
                            'coefficient': 1.0,
                            'role': 'product'
                        }
                    ]
                }
                
                # Balance reaction
                report = balance_reaction('R00003', ADAPTERS)
                
                # Should have insufficient data
                assert report.status == BalanceStatus.INSUFFICIENT_DATA
                assert report.element_balance is None
                assert report.charge_balance is None
    
    def test_balance_reaction_not_applicable(self):
        """Test reaction balancing when not applicable."""
        with patch('biochemistry.balance.ADAPTERS', ADAPTERS):
            with patch.object(ADAPTERS['KEGG'], 'get_reaction') as mock_get:
                # Mock reaction with no equation
                mock_get.return_value = {
                    'id': 'R00004',
                    'name': 'No equation',
                    'equation': '',
                    'substrates': [],
                    'products': []
                }
                
                # Balance reaction
                report = balance_reaction('R00004', ADAPTERS)
                
                # Should not be applicable
                assert report.status == BalanceStatus.NOT_APPLICABLE
                assert report.equation == ''
                assert report.equation_complete == False
                assert report.usable_for_stoichiometry == False


class TestElementCounting:
    """Test element counting functionality."""
    
    def test_count_elements_simple(self):
        """Test element counting for simple formula."""
        formula = "H2O"
        element_counts = _count_elements(formula)
        
        assert element_counts['H'] == 2
        assert element_counts['O'] == 1
        assert len(element_counts) == 2
    
    def test_count_elements_complex(self):
        """Test element counting for complex formula."""
        formula = "C6H12O6"
        element_counts = _count_elements(formula)
        
        assert element_counts['C'] == 6
        assert element_counts['H'] == 12
        assert element_counts['O'] == 6
        assert len(element_counts) == 3
    
    def test_count_elements_with_parentheses(self):
        """Test element counting with parentheses."""
        formula = "Ca(OH)2"
        element_counts = _count_elements(formula)
        
        assert element_counts['Ca'] == 1
        assert element_counts['O'] == 2
        assert element_counts['H'] == 2
        assert len(element_counts) == 3
    
    def test_count_elements_invalid_formula(self):
        """Test element counting with invalid formula."""
        formula = "H2O@"
        element_counts = _count_elements(formula)
        
        # Should return empty for invalid formula
        assert len(element_counts) == 0
    
    def test_count_charge_simple(self):
        """Test charge counting for simple ion."""
        formula = "Na+"
        charge = _count_charge(formula)
        
        assert charge == 1
    
    def test_count_charge_complex(self):
        """Test charge counting for complex ion."""
        formula = "SO4-2"
        charge = _count_charge(formula)
        
        assert charge == -2
    
    def test_count_charge_neutral(self):
        """Test charge counting for neutral molecule."""
        formula = "H2O"
        charge = _count_charge(formula)
        
        assert charge == 0
    
    def test_count_charge_invalid(self):
        """Test charge counting with invalid charge."""
        formula = "Na+@"
        charge = _count_charge(formula)
        
        # Should return None for invalid charge
        assert charge is None


class TestEquationParsing:
    """Test equation parsing functionality."""
    
    def test_parse_equation_detailed_basic(self):
        """Test basic equation parsing."""
        equation = "2 H2 + O2 -> 2 H2O"
        result = parse_equation_detailed(equation)
        
        # Verify result structure
        assert result.substrates is not None
        assert result.products is not None
        assert result.direction is not None
        
        # Verify substrates
        assert len(result.substrates) == 2
        assert result.substrates[0].compound == "H2"
        assert result.substrates[0].coefficient == 2.0
        assert result.substrates[1].compound == "O2"
        assert result.substrates[1].coefficient == 1.0
        
        # Verify products
        assert len(result.products) == 1
        assert result.products[0].compound == "H2O"
        assert result.products[0].coefficient == 2.0
        
        # Verify direction
        assert result.direction.value == "LEFT_TO_RIGHT"
    
    def test_parse_equation_detailed_bidirectional(self):
        """Test bidirectional equation parsing."""
        equation = "H2O <=> H2 + O2"
        result = parse_equation_detailed(equation)
        
        assert result.direction.value == "BIDIRECTIONAL"
        assert len(result.substrates) == 1
        assert len(result.products) == 2
    
    def test_parse_equation_detailed_reversible(self):
        """Test reversible equation parsing."""
        equation = "H2 + O2 <-> H2O"
        result = parse_equation_detailed(equation)
        
        assert result.direction.value == "BIDIRECTIONAL"
        assert len(result.substrates) == 2
        assert len(result.products) == 1
    
    def test_parse_equation_detailed_invalid(self):
        """Test invalid equation parsing."""
        equation = "Invalid equation"
        result = parse_equation_detailed(equation)
        
        # Should return empty result for invalid equation
        assert len(result.substrates) == 0
        assert len(result.products) == 0
        assert result.direction.value == "UNKNOWN"


class TestBalanceIntegration:
    """Test reaction balancing integration."""
    
    def test_balance_workflow(self):
        """Test complete balance workflow."""
        with patch('biochemistry.balance.ADAPTERS', ADAPTERS):
            with patch.object(ADAPTERS['KEGG'], 'get_reaction') as mock_get:
                # Mock complete reaction data
                mock_get.return_value = {
                    'id': 'R00005',
                    'name': 'Complete reaction',
                    'equation': '2 H2 + O2 -> 2 H2O',
                    'substrates': [
                        {
                            'id': 'C00002',
                            'name': 'Hydrogen',
                            'coefficient': 2.0,
                            'role': 'substrate'
                        },
                        {
                            'id': 'C00003',
                            'name': 'Oxygen',
                            'coefficient': 1.0,
                            'role': 'substrate'
                        }
                    ],
                    'products': [
                        {
                            'id': 'C00001',
                            'name': 'Water',
                            'coefficient': 2.0,
                            'role': 'product'
                        }
                    ]
                }
                
                # Balance reaction
                report = balance_reaction('R00005', ADAPTERS)
                
                # Verify workflow
                assert isinstance(report, BalanceReport)
                assert report.status == BalanceStatus.BALANCED
                assert report.element_balance is not None
                assert report.charge_balance == 0  # Neutral reaction
                assert len(report.participants) == 3
                assert report.limitations == []
    
    def test_balance_with_limitations(self):
        """Test reaction balancing with limitations."""
        with patch('biochemistry.balance.ADAPTERS', ADAPTERS):
            with patch.object(ADAPTERS['KEGG'], 'get_reaction') as mock_get:
                # Mock reaction with limitations
                mock_get.return_value = {
                    'id': 'R00006',
                    'name': 'Limited reaction',
                    'equation': 'H2 + O2 -> H2O',
                    'substrates': [
                        {
                            'id': 'C00002',
                            'name': 'Hydrogen',
                            'coefficient': 1.0,
                            'role': 'substrate'
                        },
                        {
                            'id': 'C00003',
                            'name': 'Oxygen',
                            'coefficient': 1.0,
                            'role': 'substrate'
                        }
                    ],
                    'products': [
                        {
                            'id': 'C00001',
                            'name': 'Water',
                            'coefficient': 1.0,
                            'role': 'product'
                        }
                    ],
                    'limitations': ['Insufficient hydrogen atoms']
                }
                
                # Balance reaction
                report = balance_reaction('R00006', ADAPTERS)
                
                # Should have limitations
                assert len(report.limitations) > 0
                assert 'Insufficient hydrogen atoms' in report.limitations


if __name__ == "__main__":
    pytest.main([__file__])