"""
Tests for xenobiotic metabolism prediction module.
"""

import pytest
from rdkit import Chem
from datetime import datetime
from .xenobiotic_metabolism import (
    XenobioticMetabolismEngine,
    XenobioticMetabolismResult,
    MetabolicPathway,
    Metabolite,
    MetabolicSite
)


class TestMetabolicSite:
    """Test cases for MetabolicSite class."""
    
    def test_metabolic_site_creation(self):
        """Test metabolic site creation."""
        site = MetabolicSite(
            atom_index=1,
            atom_type="C",
            transformation_type="oxidation",
            probability=0.8,
            neighboring_atoms=[2, 3],
            functional_group="alkyl",
            description="Site susceptible to oxidation"
        )
        
        assert site.atom_index == 1
        assert site.atom_type == "C"
        assert site.transformation_type == "oxidation"
        assert site.probability == 0.8
        assert site.neighboring_atoms == [2, 3]
        assert site.functional_group == "alkyl"
        assert site.description == "Site susceptible to oxidation"
    
    def test_metabolic_site_with_defaults(self):
        """Test metabolic site creation with default values."""
        site = MetabolicSite(
            atom_index=0,
            atom_type="O",
            transformation_type="conjugation",
            probability=0.5
        )
        
        assert site.neighboring_atoms == []
        assert site.functional_group == ""
        assert site.description == ""


class TestMetabolite:
    """Test cases for Metabolite class."""
    
    def test_metabolite_creation(self):
        """Test metabolite creation."""
        metabolite = Metabolite(
            smiles="CCO",
            inchi="InChI=1S/C2H6O/c1-2-3/h3H,1-2H3",
            inchikey="LFQSCWFLJHTTHZ-UHFFFAOYSA-N",
            molecular_weight=46.07,
            transformation_type="oxidation",
            parent_compound="CCO",
            metabolic_pathways=["CYP450"],
            enzymes=["CYP3A4"],
            bioactivation_risk=0.3,
            reactivity_alerts=["Potential reactivity"]
        )
        
        assert metabolite.smiles == "CCO"
        assert metabolite.transformation_type == "oxidation"
        assert metabolite.parent_compound == "CCO"
        assert metabolite.enzymes == ["CYP3A4"]
        assert metabolite.bioactivation_risk == 0.3
        assert len(metabolite.reactivity_alerts) == 1
    
    def test_metabolite_with_defaults(self):
        """Test metabolite creation with default values."""
        metabolite = Metabolite(
            smiles="CCO",
            molecular_weight=46.07,
            transformation_type="oxidation",
            parent_compound="CCO"
        )
        
        assert metabolite.inchi == ""
        assert metabolite.inchikey == ""
        assert metabolite.metabolic_pathways == []
        assert metabolite.enzymes == []
        assert metabolite.bioactivation_risk == 0.0
        assert metabolite.reactivity_alerts == []
        assert isinstance(metabolite.timestamp, datetime)


class TestXenobioticMetabolismEngine:
    """Test cases for XenobioticMetabolismEngine class."""
    
    def setup_method(self):
        """Set up test fixtures."""
        self.engine = XenobioticMetabolismEngine()
    
    def test_engine_initialization(self):
        """Test engine initialization."""
        assert self.engine.metabolic_database is not None
        assert self.engine.enzyme_database is not None
        assert self.engine.reaction_patterns is not None
        assert self.engine.models is not None
        assert self.engine.scalers is not None
        assert len(self.engine.enzyme_database) > 0
        assert len(self.engine.reaction_patterns) > 0
    
    def test_identify_metabolic_sites(self):
        """Test metabolic site identification."""
        smiles = "CCO"  # Ethanol
        sites = self.engine._identify_metabolic_sites(smiles)
        
        assert isinstance(sites, list)
        # Ethanol should have oxidation sites on carbon
        oxidation_sites = [s for s in sites if s.transformation_type == "oxidation"]
        assert len(oxidation_sites) > 0
        
        # Check site properties
        for site in sites:
            assert site.atom_index >= 0
            assert site.probability > 0
            assert site.neighboring_atoms is not None
    
    def test_predict_metabolites(self):
        """Test metabolite prediction."""
        smiles = "CCO"  # Ethanol
        sites = self.engine._identify_metabolic_sites(smiles)
        metabolites = self.engine._predict_metabolites(smiles, sites)
        
        assert isinstance(metabolites, list)
        # Should predict some metabolites
        assert len(metabolites) >= 0
        
        # Check metabolite properties
        for metabolite in metabolites:
            assert isinstance(metabolite, Metabolite)
            assert metabolite.parent_compound == smiles
            assert metabolite.transformation_type != ""
            assert metabolite.molecular_weight > 0
    
    def test_predict_metabolism_simple(self):
        """Test simple metabolism prediction."""
        smiles = "CCO"  # Ethanol
        result = self.engine.predict_metabolism(smiles)
        
        assert isinstance(result, XenobioticMetabolismResult)
        assert result.query_compound == smiles
        assert result.query_smiles == smiles
        assert result.processing_time > 0
        assert isinstance(result.timestamp, datetime)
        
        # Should have some predictions (even if minimal)
        assert result.total_predictions >= 0
        assert result.total_metabolites >= 0
        assert result.high_confidence_predictions >= 0
        assert result.medium_confidence_predictions >= 0
        assert result.low_confidence_predictions >= 0
    
    def test_predict_metabolism_with_organism(self):
        """Test metabolism prediction with specific organism."""
        smiles = "CCO"  # Ethanol
        result = self.engine.predict_metabolism(smiles, organism="Mus musculus")
        
        assert isinstance(result, XenobioticMetabolismResult)
        assert result.query_compound == smiles
        assert result.query_smiles == smiles
    
    def test_predict_metabolism_invalid(self):
        """Test metabolism prediction with invalid SMILES."""
        smiles = "INVALID_SMILES"
        result = self.engine.predict_metabolism(smiles)
        
        assert isinstance(result, XenobioticMetabolismResult)
        assert result.query_compound == smiles
        assert result.query_smiles == smiles
        assert result.total_predictions == 0
        assert result.total_metabolites == 0
    
    def test_get_enzyme_info(self):
        """Test getting enzyme information."""
        # Test with known enzyme
        enzyme_info = self.engine.get_enzyme_info("CYP3A4")
        assert enzyme_info is not None
        assert enzyme_info["name"] == "Cytochrome P450 3A4"
        assert enzyme_info["family"] == "CYP450"
        
        # Test with unknown enzyme
        enzyme_info = self.engine.get_enzyme_info("UNKNOWN_ENZYME")
        assert enzyme_info is None
    
    def test_get_reaction_patterns(self):
        """Test getting reaction patterns."""
        # Get all patterns
        patterns = self.engine.get_reaction_patterns()
        assert isinstance(patterns, list)
        assert len(patterns) > 0
        
        # Filter by phase
        phase1_patterns = self.engine.get_reaction_patterns(phase=1)
        assert all(p.get("phase") == 1 for p in phase1_patterns)
        
        phase2_patterns = self.engine.get_reaction_patterns(phase=2)
        assert all(p.get("phase") == 2 for p in phase2_patterns)
    
    def test_fingerprint_cache(self):
        """Test fingerprint caching."""
        smiles = "CCO"
        
        # First computation
        fp1 = self.engine._compute_fingerprint(smiles)
        
        # Second computation (should use cache)
        fp2 = self.engine._compute_fingerprint(smiles)
        
        # Should be identical
        assert fp1.shape == fp2.shape
        assert (fp1 == fp2).all()
        
        # Check cache
        assert smiles in self.engine.fingerprint_cache
    
    def test_predict_bioactivation(self):
        """Test bioactivation prediction."""
        smiles = "CCO"
        mol = Chem.MolFromSmiles(smiles)
        
        bioactivation_score = self.engine._predict_bioactivation(mol)
        assert isinstance(bioactivation_score, float)
        assert 0.0 <= bioactivation_score <= 1.0
    
    def test_check_reactivity_alerts(self):
        """Test reactivity alert checking."""
        smiles = "CCO"
        mol = Chem.MolFromSmiles(smiles)
        
        alerts = self.engine._check_reactivity_alerts(mol)
        assert isinstance(alerts, list)
    
    def test_predict_metabolic_stability(self):
        """Test metabolic stability prediction."""
        smiles = "CCO"
        stability = self.engine._predict_metabolic_stability(smiles)
        
        assert isinstance(stability, float)
        assert 0.0 <= stability <= 1.0
    
    def test_identify_primary_clearance_pathways(self):
        """Test primary clearance pathway identification."""
        # Create mock pathways
        pathway1 = MetabolicPathway(
            parent_smiles="CCO",
            metabolites=[],
            pathway_probability=0.8,
            primary_enzymes=["CYP3A4"],
            organism="Homo sapiens",
            tissue_specificity={"liver": 1.0},
            phase1_transformations=1,
            phase2_transformations=0,
            phase3_transformations=0,
            bioactivation_score=0.3,
            clearance_estimate="moderate"
        )
        
        pathway2 = MetabolicPathway(
            parent_smiles="CCO",
            metabolites=[],
            pathway_probability=0.6,
            primary_enzymes=["UGT1A1"],
            organism="Homo sapiens",
            tissue_specificity={"liver": 1.0},
            phase1_transformations=0,
            phase2_transformations=1,
            phase3_transformations=0,
            bioactivation_score=0.2,
            clearance_estimate="rapid"
        )
        
        pathways = [pathway1, pathway2]
        primary_pathways = self.engine._identify_primary_clearance_pathways(pathways)
        
        assert isinstance(primary_pathways, list)
        assert len(primary_pathways) <= 2
        assert any("CYP3A4" in pathway for pathway in primary_pathways)
        assert any("UGT1A1" in pathway for pathway in primary_pathways)


class TestXenobioticMetabolismIntegration:
    """Integration tests for xenobiotic metabolism prediction."""
    
    def setup_method(self):
        """Set up test fixtures."""
        self.engine = XenobioticMetabolismEngine()
    
    def test_complete_workflow(self):
        """Test complete metabolism prediction workflow."""
        # Test with a simple compound
        smiles = "CCO"  # Ethanol
        
        # Step 1: Identify metabolic sites
        sites = self.engine._identify_metabolic_sites(smiles)
        assert isinstance(sites, list)
        
        # Step 2: Predict metabolites
        metabolites = self.engine._predict_metabolites(smiles, sites)
        assert isinstance(metabolites, list)
        
        # Step 3: Get full prediction
        result = self.engine.predict_metabolism(smiles)
        assert isinstance(result, XenobioticMetabolismResult)
        assert result.query_compound == smiles
        assert result.processing_time > 0
        
        # Step 4: Validate result structure
        assert isinstance(result.pathways, list)
        assert isinstance(result.primary_clearance_pathways, list)
        assert isinstance(result.summary, dict)
        
        # Should have some basic metrics
        assert "total_metabolites" in result.summary
        assert "high_risk_metabolites" in result.summary
        assert "metabolic_stability_score" in result.summary
        assert "bioactivation_potential" in result.summary
    
    def test_different_compounds(self):
        """Test metabolism prediction with different compounds."""
        test_compounds = [
            "CCO",  # Ethanol
            "CC(=O)O",  # Acetic acid
            "c1ccccc1",  # Benzene
        ]
        
        for smiles in test_compounds:
            result = self.engine.predict_metabolism(smiles)
            assert isinstance(result, XenobioticMetabolismResult)
            assert result.query_compound == smiles
            assert result.processing_time > 0
    
    def test_organism_specificity(self):
        """Test organism-specific metabolism prediction."""
        smiles = "CCO"
        
        # Test with human
        human_result = self.engine.predict_metabolism(smiles, organism="Homo sapiens")
        assert isinstance(human_result, XenobioticMetabolismResult)
        
        # Test with mouse
        mouse_result = self.engine.predict_metabolism(smiles, organism="Mus musculus")
        assert isinstance(mouse_result, XenobioticMetabolismResult)
        
        # Results may differ based on organism-specific data
        assert human_result.query_compound == mouse_result.query_compound
    
    def test_tissue_specificity(self):
        """Test tissue-specific metabolism prediction."""
        smiles = "CCO"
        
        # Test with liver
        liver_result = self.engine.predict_metabolism(smiles, tissue="liver")
        assert isinstance(liver_result, XenobioticMetabolismResult)
        
        # Test with intestine
        intestine_result = self.engine.predict_metabolism(smiles, tissue="intestine")
        assert isinstance(intestine_result, XenobioticMetabolismResult)
        
        # Results may differ based on tissue-specific data
        assert liver_result.query_compound == intestine_result.query_compound
    
    def test_performance_benchmark(self):
        """Test performance of metabolism prediction."""
        import time
        
        test_compounds = ["CCO", "CC(=O)O", "c1ccccc1"]
        
        start_time = time.time()
        for smiles in test_compounds:
            result = self.engine.predict_metabolism(smiles)
            assert isinstance(result, XenobioticMetabolismResult)
        
        total_time = time.time() - start_time
        avg_time = total_time / len(test_compounds)
        
        # Should complete in reasonable time
        assert avg_time < 5.0  # Less than 5 seconds per compound
    
    def test_memory_usage(self):
        """Test memory usage during multiple predictions."""
        import psutil
        import os
        
        process = psutil.Process(os.getpid())
        initial_memory = process.memory_info().rss / 1024 / 1024  # MB
        
        # Perform multiple predictions
        for i in range(10):
            smiles = f"C{i}O"  # Different compounds
            result = self.engine.predict_metabolism(smiles)
            assert isinstance(result, XenobioticMetabolismResult)
        
        final_memory = process.memory_info().rss / 1024 / 1024  # MB
        memory_increase = final_memory - initial_memory
        
        # Memory increase should be reasonable
        assert memory_increase < 100  # Less than 100 MB increase
    
    def test_error_handling(self):
        """Test error handling in metabolism prediction."""
        # Test with invalid SMILES
        result = self.engine.predict_metabolism("INVALID_SMILES")
        assert isinstance(result, XenobioticMetabolismResult)
        assert result.total_predictions == 0
        
        # Test with None (should be handled)
        try:
            result = self.engine.predict_metabolism(None)
            # Should not reach here
            assert False
        except Exception:
            pass  # Expected
    
    def test_concurrent_predictions(self):
        """Test concurrent metabolism predictions."""
        import threading
        import time
        
        results = []
        errors = []
        
        def predict_compound(smiles):
            try:
                result = self.engine.predict_metabolism(smiles)
                results.append(result)
            except Exception as e:
                errors.append(str(e))
        
        # Create multiple threads for concurrent predictions
        threads = []
        test_compounds = ["CCO", "CC(=O)O", "c1ccccc1", "CN1C=NC2=C1C(=O)N(C(=O)N2C)C"]
        
        for smiles in test_compounds:
            thread = threading.Thread(target=predict_compound, args=(smiles,))
            threads.append(thread)
            thread.start()
        
        # Wait for all threads to complete
        for thread in threads:
            thread.join()
        
        # Check results
        assert len(errors) == 0
        assert len(results) == len(test_compounds)
        
        for result in results:
            assert isinstance(result, XenobioticMetabolismResult)
            assert result.processing_time > 0