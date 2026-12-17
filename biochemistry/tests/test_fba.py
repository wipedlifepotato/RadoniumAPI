"""
Tests for biochemistry FBA (Flux Balance Analysis).

This module tests the flux balance analysis functionality including model building,
optimization, and flux variability analysis.
"""

import pytest
from unittest.mock import Mock, patch
from biochemistry.fba import (
    FBAService,
    FBARequest,
    FBAResult,
    FVAResult,
    FBAModel,
    FBAMetabolite,
    FBAReaction,
    FBAObjective,
    SolverStatus,
    BoundSource,
    BoundProvenance,
    FBAValidationIssue,
    FBAValidationResult,
)
from biochemistry.fba.models import (
    FBAAnalysisResult,
    FBAMatrix,
    FBAObjectiveTerm,
)
from biochemistry.organism_network import OrganismNetworkService
from biochemistry.databases import ADAPTERS


class TestFBAService:
    """Test FBAService functionality."""
    
    def test_service_creation(self):
        """Test service creation."""
        service = FBAService()
        
        assert service.organism_store is None
        assert service._results == {}
        assert service._max_results == 50
    
    def test_service_with_store(self):
        """Test service with organism store."""
        mock_store = Mock()
        service = FBAService(organism_store=mock_store)
        
        assert service.organism_store == mock_store
    
    def test_store_result(self):
        """Test result storage."""
        service = FBAService()
        
        # Mock result
        mock_result = Mock()
        mock_result.model_dump.return_value = {"test": "data"}
        
        # Store result
        rid = service._store_result("test", None, mock_result)
        
        # Verify storage
        assert rid in service._results
        assert service._results[rid]["kind"] == "test"
        assert service._results[rid]["result"] == {"test": "data"}
        assert "created_at" in service._results[rid]
    
    def test_get_result(self):
        """Test result retrieval."""
        service = FBAService()
        
        # Store a result
        mock_result = Mock()
        mock_result.model_dump.return_value = {"test": "data"}
        rid = service._store_result("test", None, mock_result)
        
        # Retrieve result
        result = service.get_result(rid)
        
        # Verify retrieval
        assert result == mock_result
    
    def test_get_result_not_found(self):
        """Test result retrieval for non-existent result."""
        service = FBAService()
        
        with pytest.raises(KeyError):
            service.get_result("non_existent")
    
    def test_list_results(self):
        """Test result listing."""
        service = FBAService()
        
        # Store multiple results
        for i in range(3):
            mock_result = Mock()
            mock_result.model_dump.return_value = {"test": f"data_{i}"}
            service._store_result(f"test_{i}", None, mock_result)
        
        # List results
        results = service.list_results()
        
        # Verify listing
        assert len(results) == 3
        assert all("test" in rid for rid in results)
    
    def test_clear_results(self):
        """Test result clearing."""
        service = FBAService()
        
        # Store results
        for i in range(3):
            mock_result = Mock()
            mock_result.model_dump.return_value = {"test": f"data_{i}"}
            service._store_result(f"test_{i}", None, mock_result)
        
        # Clear results
        service.clear_results()
        
        # Verify clearing
        assert len(service._results) == 0


class TestFBARequest:
    """Test FBARequest functionality."""
    
    def test_request_creation(self):
        """Test basic request creation."""
        request = FBARequest(
            organism_id="hsa",
            objective={
                "direction": "maximize",
                "terms": [
                    {"reaction_id": "R00001", "coefficient": 1.0}
                ]
            }
        )
        
        assert request.organism_id == "hsa"
        assert request.objective.direction == "maximize"
        assert len(request.objective.terms) == 1
        assert request.objective.terms[0].reaction_id == "R00001"
        assert request.objective.terms[0].coefficient == 1.0
    
    def test_request_with_bounds(self):
        """Test request with bounds."""
        request = FBARequest(
            organism_id="hsa",
            objective={
                "direction": "maximize",
                "terms": [
                    {"reaction_id": "R00001", "coefficient": 1.0}
                ]
            },
            bounds={
                "R00001": {"lower_bound": 0.0, "upper_bound": 10.0},
                "R00002": {"lower_bound": -5.0, "upper_bound": None}
            }
        )
        
        assert len(request.bounds) == 2
        assert request.bounds["R00001"].lower_bound == 0.0
        assert request.bounds["R00001"].upper_bound == 10.0
        assert request.bounds["R00002"].lower_bound == -5.0
        assert request.bounds["R00002"].upper_bound is None
    
    def test_request_with_fraction_of_optimum(self):
        """Test request with fraction of optimum."""
        request = FBARequest(
            organism_id="hsa",
            objective={
                "direction": "maximize",
                "terms": [
                    {"reaction_id": "R00001", "coefficient": 1.0}
                ]
            },
            fraction_of_optimum=0.9
        )
        
        assert request.fraction_of_optimum == 0.9


class TestFBAModel:
    """Test FBAModel functionality."""
    
    def test_model_creation(self):
        """Test basic model creation."""
        # Create metabolites
        metabolite1 = FBAMetabolite(id="M1", name="Metabolite 1")
        metabolite2 = FBAMetabolite(id="M2", name="Metabolite 2")
        
        # Create reactions
        reaction1 = FBAReaction(
            id="R1",
            name="Reaction 1",
            metabolites={"M1": -1.0, "M2": 1.0},
            lower_bound=0.0,
            upper_bound=10.0
        )
        
        reaction2 = FBAReaction(
            id="R2",
            name="Reaction 2",
            metabolites={"M2": -1.0, "M1": 1.0},
            lower_bound=None,
            upper_bound=None
        )
        
        # Create model
        model = FBAModel(
            organism_id="hsa",
            metabolites=[metabolite1, metabolite2],
            reactions=[reaction1, reaction2]
        )
        
        assert model.organism_id == "hsa"
        assert len(model.metabolites) == 2
        assert len(model.reactions) == 2
        assert model.metabolites[0].id == "M1"
        assert model.reactions[0].id == "R1"
    
    def test_model_with_excluded_reactions(self):
        """Test model with excluded reactions."""
        metabolite = FBAMetabolite(id="M1", name="Metabolite 1")
        reaction = FBAReaction(
            id="R1",
            name="Reaction 1",
            metabolites={"M1": -1.0},
            excluded=True
        )
        
        model = FBAModel(
            organism_id="hsa",
            metabolites=[metabolite],
            reactions=[reaction]
        )
        
        assert model.reactions[0].excluded == True


class TestFBAObjective:
    """Test FBAObjective functionality."""
    
    def test_objective_creation(self):
        """Test basic objective creation."""
        objective = FBAObjective(
            direction="maximize",
            terms=[
                FBAObjectiveTerm(
                    reaction_id="R1",
                    coefficient=1.0
                ),
                FBAObjectiveTerm(
                    reaction_id="R2",
                    coefficient=-0.5
                )
            ]
        )
        
        assert objective.direction == "maximize"
        assert len(objective.terms) == 2
        assert objective.terms[0].reaction_id == "R1"
        assert objective.terms[0].coefficient == 1.0
        assert objective.terms[1].reaction_id == "R2"
        assert objective.terms[1].coefficient == -0.5
    
    def test_objective_minimization(self):
        """Test minimization objective."""
        objective = FBAObjective(
            direction="minimize",
            terms=[
                FBAObjectiveTerm(
                    reaction_id="R1",
                    coefficient=1.0
                )
            ]
        )
        
        assert objective.direction == "minimize"


class TestFBAValidation:
    """Test FBA validation functionality."""
    
    def test_validation_result(self):
        """Test validation result creation."""
        issues = [
            FBAValidationIssue(
                severity="error",
                code="MISSING_METABOLITE",
                message="Metabolite M1 not found",
                metabolite_id="M1"
            ),
            FBAValidationIssue(
                severity="warning",
                code="EMPTY_REACTION",
                message="Reaction R1 has no metabolites",
                reaction_id="R1"
            )
        ]
        
        validation = FBAValidationResult(
            valid=False,
            can_run_fba=False,
            issues=issues
        )
        
        assert validation.valid == False
        assert validation.can_run_fba == False
        assert len(validation.issues) == 2
        assert validation.issues[0].severity == "error"
        assert validation.issues[1].severity == "warning"
    
    def test_validation_success(self):
        """Test successful validation."""
        validation = FBAValidationResult(
            valid=True,
            can_run_fba=True,
            issues=[]
        )
        
        assert validation.valid == True
        assert validation.can_run_fba == True
        assert len(validation.issues) == 0


class TestFBAAnalysis:
    """Test FBA analysis functionality."""
    
    def test_fba_result(self):
        """Test FBA result creation."""
        result = FBAResult(
            status=SolverStatus.OPTIMAL,
            objective_value=10.5,
            solve_time_seconds=0.1,
            n_variables=100,
            n_constraints=50,
            fluxes=[
                Mock(
                    reaction_id="R1",
                    flux=5.0
                ),
                Mock(
                    reaction_id="R2",
                    flux=-2.5
                )
            ],
            limitations=[]
        )
        
        assert result.status == SolverStatus.OPTIMAL
        assert result.objective_value == 10.5
        assert result.solve_time_seconds == 0.1
        assert result.n_variables == 100
        assert result.n_constraints == 50
        assert len(result.fluxes) == 2
        assert result.fluxes[0].reaction_id == "R1"
        assert result.fluxes[0].flux == 5.0
        assert result.fluxes[1].reaction_id == "R2"
        assert result.fluxes[1].flux == -2.5
    
    def test_fva_result(self):
        """Test FVA result creation."""
        result = FVAResult(
            status=SolverStatus.OPTIMAL,
            intervals=[
                Mock(
                    reaction_id="R1",
                    minimum=0.0,
                    maximum=10.0
                ),
                Mock(
                    reaction_id="R2",
                    minimum=-5.0,
                    maximum=5.0
                )
            ],
            limitations=[]
        )
        
        assert result.status == SolverStatus.OPTIMAL
        assert len(result.intervals) == 2
        assert result.intervals[0].reaction_id == "R1"
        assert result.intervals[0].minimum == 0.0
        assert result.intervals[0].maximum == 10.0
        assert result.intervals[1].reaction_id == "R2"
        assert result.intervals[1].minimum == -5.0
        assert result.intervals[1].maximum == 5.0


class TestFBAIntegration:
    """Test FBA integration."""
    
    def test_fba_workflow(self):
        """Test complete FBA workflow."""
        service = FBAService()
        
        # Create request
        request = FBARequest(
            organism_id="hsa",
            objective={
                "direction": "maximize",
                "terms": [
                    {"reaction_id": "R00001", "coefficient": 1.0}
                ]
            }
        )
        
        # Mock organism store
        mock_store = Mock()
        mock_store.get_network.return_value = {
            "reactions": [
                {
                    "id": "R00001",
                    "name": "Reaction 1",
                    "equation": "A -> B",
                    "metabolites": {"A": -1.0, "B": 1.0},
                    "evidence_status": "EXPERIMENTALLY_CONFIRMED"
                }
            ],
            "metabolites": [
                {
                    "id": "A",
                    "name": "Metabolite A",
                    "compartment": "c",
                    "formula": "C1",
                    "charge": 0
                },
                {
                    "id": "B",
                    "name": "Metabolite B",
                    "compartment": "c",
                    "formula": "C1",
                    "charge": 0
                }
            ]
        }
        
        service.organism_store = mock_store
        
        # Mock solver
        with patch('biochemistry.fba.service.run_fba') as mock_run:
            mock_run.return_value = FBAResult(
                status=SolverStatus.OPTIMAL,
                objective_value=10.5,
                solve_time_seconds=0.1,
                n_variables=100,
                n_constraints=50,
                fluxes=[
                    Mock(
                        reaction_id="R00001",
                        flux=10.5
                    )
                ],
                limitations=[]
            )
            
            # Run FBA
            result = service.run(request)
            
            # Verify result
            assert result.status == SolverStatus.OPTIMAL
            assert result.objective_value == 10.5
            assert result.solve_time_seconds == 0.1
            assert len(result.fluxes) == 1
            assert result.fluxes[0].reaction_id == "R00001"
            assert result.fluxes[0].flux == 10.5
    
    def test_fva_workflow(self):
        """Test FVA workflow."""
        service = FBAService()
        
        # Create model
        metabolite1 = FBAMetabolite(id="M1", name="Metabolite 1")
        metabolite2 = FBAMetabolite(id="M2", name="Metabolite 2")
        
        reaction1 = FBAReaction(
            id="R1",
            name="Reaction 1",
            metabolites={"M1": -1.0, "M2": 1.0},
            lower_bound=0.0,
            upper_bound=10.0
        )
        
        model = FBAModel(
            organism_id="hsa",
            metabolites=[metabolite1, metabolite2],
            reactions=[reaction1]
        )
        
        # Mock solver
        with patch('biochemistry.fba.service.run_fva') as mock_run:
            mock_run.return_value = FVAResult(
                status=SolverStatus.OPTIMAL,
                intervals=[
                    Mock(
                        reaction_id="R1",
                        minimum=0.0,
                        maximum=10.0
                    )
                ],
                limitations=[]
            )
            
            # Run FVA
            result = service.run_fva(model)
            
            # Verify result
            assert result.status == SolverStatus.OPTIMAL
            assert len(result.intervals) == 1
            assert result.intervals[0].reaction_id == "R1"
            assert result.intervals[0].minimum == 0.0
            assert result.intervals[0].maximum == 10.0
    
    def test_error_handling(self):
        """Test error handling in FBA."""
        service = FBAService()
        
        # Create invalid request
        request = FBARequest(
            organism_id="hsa",
            objective={
                "direction": "maximize",
                "terms": []
            }
        )
        
        # Mock organism store
        mock_store = Mock()
        mock_store.get_network.return_value = {
            "reactions": [],
            "metabolites": []
        }
        
        service.organism_store = mock_store
        
        # Mock solver returning infeasible
        with patch('biochemistry.fba.service.run_fba') as mock_run:
            mock_run.return_value = FBAResult(
                status=SolverStatus.INFEASIBLE,
                objective_value=None,
                solve_time_seconds=0.1,
                n_variables=0,
                n_constraints=0,
                fluxes=[],
                limitations=["Model is infeasible"]
            )
            
            # Run FBA
            result = service.run(request)
            
            # Verify error handling
            assert result.status == SolverStatus.INFEASIBLE
            assert result.objective_value is None
            assert len(result.limitations) > 0
            assert "infeasible" in result.limitations[0].lower()


if __name__ == "__main__":
    pytest.main([__file__])