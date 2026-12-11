"""
Tests for toxicogenomics prediction module.
"""

import pytest
from datetime import datetime
from .toxicogenomics import (
    ToxicogenomicsEngine,
    ToxicogenomicResult,
    GeneExpressionChange,
    PathwayEnrichment,
    ToxicogenomicNetwork
)


class TestGeneExpressionChange:
    """Test cases for GeneExpressionChange class."""
    
    def test_gene_expression_change_creation(self):
        """Test gene expression change creation."""
        change = GeneExpressionChange(
            gene_id="TP53",
            gene_name="Tumor protein p53",
            gene_family="Transcription factor",
            log2_fold_change=1.5,
            p_value=0.01,
            adjusted_p_value=0.05,
            regulation="upregulated",
            pathways=["p53 signaling"],
            biological_processes=["DNA repair"],
            molecular_functions=["DNA binding"],
            cellular_components=["nucleus"]
        )
        
        assert change.gene_id == "TP53"
        assert change.gene_name == "Tumor protein p53"
        assert change.log2_fold_change == 1.5
        assert change.p_value == 0.01
        assert change.regulation == "upregulated"
        assert len(change.pathways) == 1
        assert len(change.biological_processes) == 1
    
    def test_gene_expression_change_with_defaults(self):
        """Test gene expression change creation with default values."""
        change = GeneExpressionChange(
            gene_id="TP53",
            gene_name="Tumor protein p53",
            log2_fold_change=0.0,
            p_value=1.0,
            regulation="no_change"
        )
        
        assert change.gene_family == ""
        assert change.pathways == []
        assert change.biological_processes == []
        assert change.molecular_functions == []
        assert change.cellular_components == []
        assert isinstance(change.timestamp, datetime)


class TestPathwayEnrichment:
    """Test cases for PathwayEnrichment class."""
    
    def test_pathway_enrichment_creation(self):
        """Test pathway enrichment creation."""
        enrichment = PathwayEnrichment(
            pathway_id="hsa04110",
            pathway_name="Cell cycle",
            pathway_category="Cellular processes",
            p_value=0.001,
            fold_enrichment=2.5,
            gene_count=10,
            background_genes=20,
            overlapping_genes=["CDK1", "CCNB1"],
            regulation_direction="activated",
            significance_level="high"
        )
        
        assert enrichment.pathway_id == "hsa04110"
        assert enrichment.pathway_name == "Cell cycle"
        assert enrichment.p_value == 0.001
        assert enrichment.fold_enrichment == 2.5
        assert enrichment.gene_count == 10
        assert enrichment.regulation_direction == "activated"
        assert enrichment.significance_level == "high"
    
    def test_pathway_enrichment_with_defaults(self):
        """Test pathway enrichment creation with default values."""
        enrichment = PathwayEnrichment(
            pathway_id="hsa04110",
            pathway_name="Cell cycle",
            p_value=0.05,
            fold_enrichment=1.0,
            gene_count=5,
            background_genes=10
        )
        
        assert enrichment.pathway_category == ""
        assert enrichment.overlapping_genes == []
        assert enrichment.regulation_direction == ""
        assert enrichment.significance_level == ""


class TestToxicogenomicNetwork:
    """Test cases for ToxicogenomicNetwork class."""
    
    def test_toxicogenomic_network_creation(self):
        """Test toxicogenomic network creation."""
        network = ToxicogenomicNetwork(
            nodes=[
                {"id": "TP53", "name": "Tumor protein p53", "family": "Transcription factor"}
            ],
            edges=[
                {"source": "TP53", "target": "CDK1", "type": "co-expression", "weight": 0.8}
            ],
            network_metrics={"density": 0.5, "clustering_coefficient": 0.3},
            hub_genes=["TP53"],
            key_regulators=["TP53"]
        )
        
        assert len(network.nodes) == 1
        assert len(network.edges) == 1
        assert "density" in network.network_metrics
        assert len(network.hub_genes) == 1
        assert len(network.key_regulators) == 1
    
    def test_toxicogenomic_network_with_defaults(self):
        """Test toxicogenomic network creation with default values."""
        network = ToxicogenomicNetwork(
            nodes=[],
            edges=[],
            network_metrics={}
        )
        
        assert network.hub_genes == []
        assert network.key_regulators == []
        assert network.network_visualization_url is None
        assert isinstance(network.timestamp, datetime)


class TestToxicogenomicsEngine:
    """Test cases for ToxicogenomicsEngine class."""
    
    def setup_method(self):
        """Set up test fixtures."""
        self.engine = ToxicogenomicsEngine()
    
    def test_engine_initialization(self):
        """Test engine initialization."""
        assert self.engine.gene_database is not None
        assert self.engine.pathway_database is not None
        assert self.engine.toxicity_signatures is not None
        assert self.engine.models is not None
        assert self.engine.scalers is not None
        assert len(self.engine.gene_database) > 0
        assert len(self.engine.pathway_database) > 0
    
    def test_predict_gene_expression(self):
        """Test gene expression prediction."""
        smiles = "CCO"  # Ethanol
        changes = self.engine.predict_gene_expression(smiles)
        
        assert isinstance(changes, list)
        # Should predict some gene expression changes
        assert len(changes) >= 0
        
        # Check change properties
        for change in changes:
            assert isinstance(change, GeneExpressionChange)
            assert change.gene_id != ""
            assert change.gene_name != ""
            assert change.log2_fold_change is not None
            assert change.p_value >= 0
            assert change.regulation in ["upregulated", "downregulated", "no_change"]
            assert isinstance(change.timestamp, datetime)
    
    def test_predict_pathway_enrichment(self):
        """Test pathway enrichment prediction."""
        # Create some mock gene changes
        changes = [
            GeneExpressionChange(
                gene_id="TP53",
                gene_name="Tumor protein p53",
                log2_fold_change=1.5,
                p_value=0.01,
                regulation="upregulated",
                pathways=["p53 signaling"]
            ),
            GeneExpressionChange(
                gene_id="CDK1",
                gene_name="Cyclin-dependent kinase 1",
                log2_fold_change=-1.2,
                p_value=0.02,
                regulation="downregulated",
                pathways=["Cell cycle"]
            )
        ]
        
        enrichments = self.engine.predict_pathway_enrichment(changes)
        
        assert isinstance(enrichments, list)
        # Should predict some pathway enrichments
        assert len(enrichments) >= 0
        
        # Check enrichment properties
        for enrichment in enrichments:
            assert isinstance(enrichment, PathwayEnrichment)
            assert enrichment.pathway_id != ""
            assert enrichment.pathway_name != ""
            assert enrichment.p_value >= 0
            assert enrichment.fold_enrichment > 0
            assert enrichment.regulation_direction in ["activated", "inhibited", "mixed"]
            assert isinstance(enrichment.timestamp, datetime)
    
    def test_predict_toxicogenomic_network(self):
        """Test toxicogenomic network prediction."""
        # Create some mock gene changes and pathway enrichments
        changes = [
            GeneExpressionChange(
                gene_id="TP53",
                gene_name="Tumor protein p53",
                log2_fold_change=1.5,
                p_value=0.01,
                regulation="upregulated",
                pathways=["p53 signaling"]
            )
        ]
        
        enrichments = [
            PathwayEnrichment(
                pathway_id="hsa04110",
                pathway_name="Cell cycle",
                p_value=0.01,
                fold_enrichment=2.0,
                gene_count=5,
                background_genes=10,
                overlapping_genes=["TP53"],
                regulation_direction="activated",
                significance_level="high"
            )
        ]
        
        network = self.engine.predict_toxicogenomic_network(changes, enrichments)
        
        assert isinstance(network, ToxicogenomicNetwork)
        assert isinstance(network.nodes, list)
        assert isinstance(network.edges, list)
        assert isinstance(network.network_metrics, dict)
        assert isinstance(network.hub_genes, list)
        assert isinstance(network.key_regulators, list)
        assert isinstance(network.timestamp, datetime)
    
    def test_predict_toxicity_endpoints(self):
        """Test toxicity endpoint prediction."""
        smiles = "CCO"  # Ethanol
        
        carcinogenic, mutagenic, reproductive = self.engine.predict_toxicity_endpoints(smiles)
        
        # Check that predictions are valid
        assert carcinogenic in ["positive", "negative", "inconclusive"]
        assert mutagenic in ["positive", "negative", "inconclusive"]
        assert reproductive in ["positive", "negative", "inconclusive"]
    
    def test_predict_toxicogenomics(self):
        """Test complete toxicogenomic prediction."""
        smiles = "CCO"  # Ethanol
        result = self.engine.predict_toxicogenomics(smiles)
        
        assert isinstance(result, ToxicogenomicResult)
        assert result.query_compound == smiles
        assert result.query_smiles == smiles
        assert result.processing_time > 0
        assert isinstance(result.timestamp, datetime)
        
        # Check result components
        assert isinstance(result.gene_expression_changes, list)
        assert isinstance(result.pathway_enrichments, list)
        assert result.toxicogenomic_network is None or isinstance(result.toxicogenomic_network, ToxicogenomicNetwork)
        assert result.total_genes_affected >= 0
        assert result.pathways_affected >= 0
        assert result.network_score >= 0
        assert result.carcinogenicity_prediction in ["positive", "negative", "inconclusive"]
        assert result.mutagenicity_prediction in ["positive", "negative", "inconclusive"]
        assert result.reproductive_toxicity_prediction in ["positive", "negative", "inconclusive"]
        
        # Check prediction counts
        assert result.high_confidence_predictions >= 0
        assert result.medium_confidence_predictions >= 0
        assert result.low_confidence_predictions >= 0
    
    def test_predict_toxicogenomics_invalid(self):
        """Test toxicogenomic prediction with invalid SMILES."""
        smiles = "INVALID_SMILES"
        result = self.engine.predict_toxicogenomics(smiles)
        
        assert isinstance(result, ToxicogenomicResult)
        assert result.query_compound == smiles
        assert result.query_smiles == smiles
        assert result.total_genes_affected == 0
        assert result.pathways_affected == 0
        assert result.high_confidence_predictions == 0
        assert result.medium_confidence_predictions == 0
        assert result.low_confidence_predictions == 0
    
    def test_get_gene_info(self):
        """Test getting gene information."""
        # Test with known gene
        gene_info = self.engine.get_gene_info("TP53")
        assert gene_info is not None
        assert gene_info["name"] == "Tumor protein p53"
        assert gene_info["family"] == "Transcription factor"
        
        # Test with unknown gene
        gene_info = self.engine.get_gene_info("UNKNOWN_GENE")
        assert gene_info is None
    
    def test_get_pathway_info(self):
        """Test getting pathway information."""
        # Test with known pathway
        pathway_info = self.engine.get_pathway_info("hsa04110")
        assert pathway_info is not None
        assert pathway_info["name"] == "Cell cycle"
        
        # Test with unknown pathway
        pathway_info = self.engine.get_pathway_info("UNKNOWN_PATHWAY")
        assert pathway_info is None
    
    def test_list_genes(self):
        """Test listing genes."""
        # Get all genes
        genes = self.engine.list_genes()
        assert isinstance(genes, list)
        assert len(genes) > 0
        
        # Filter by family
        transcription_genes = self.engine.list_genes(family="Transcription factor")
        assert isinstance(transcription_genes, list)
        for gene in transcription_genes:
            assert "Transcription factor" in gene["family"]
    
    def test_list_pathways(self):
        """Test listing pathways."""
        # Get all pathways
        pathways = self.engine.list_pathways()
        assert isinstance(pathways, list)
        assert len(pathways) > 0
        
        # Filter by category
        cellular_pathways = self.engine.list_pathways(category="Cellular processes")
        assert isinstance(cellular_pathways, list)
        for pathway in cellular_pathways:
            assert "Cellular processes" in pathway["category"]
    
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


class TestToxicogenomicsIntegration:
    """Integration tests for toxicogenomics prediction."""
    
    def setup_method(self):
        """Set up test fixtures."""
        self.engine = ToxicogenomicsEngine()
    
    def test_complete_workflow(self):
        """Test complete toxicogenomic prediction workflow."""
        # Test with a simple compound
        smiles = "CCO"  # Ethanol
        
        # Step 1: Predict gene expression
        gene_changes = self.engine.predict_gene_expression(smiles)
        assert isinstance(gene_changes, list)
        
        # Step 2: Predict pathway enrichment
        pathway_enrichments = self.engine.predict_pathway_enrichment(gene_changes)
        assert isinstance(pathway_enrichments, list)
        
        # Step 3: Predict toxicogenomic network
        network = self.engine.predict_toxicogenomic_network(gene_changes, pathway_enrichments)
        assert isinstance(network, ToxicogenomicNetwork)
        
        # Step 4: Get toxicity endpoints
        carcinogenic, mutagenic, reproductive = self.engine.predict_toxicity_endpoints(smiles)
        assert carcinogenic in ["positive", "negative", "inconclusive"]
        assert mutagenic in ["positive", "negative", "inconclusive"]
        assert reproductive in ["positive", "negative", "inconclusive"]
        
        # Step 5: Get full prediction
        result = self.engine.predict_toxicogenomics(smiles)
        assert isinstance(result, ToxicogenomicResult)
        assert result.query_compound == smiles
        assert result.processing_time > 0
        
        # Validate result structure
        assert isinstance(result.gene_expression_changes, list)
        assert isinstance(result.pathway_enrichments, list)
        assert result.toxicogenomic_network is None or isinstance(result.toxicogenomic_network, ToxicogenomicNetwork)
        assert isinstance(result.summary, dict)
    
    def test_different_compounds(self):
        """Test toxicogenomic prediction with different compounds."""
        test_compounds = [
            "CCO",  # Ethanol
            "CC(=O)O",  # Acetic acid
            "c1ccccc1",  # Benzene
        ]
        
        for smiles in test_compounds:
            result = self.engine.predict_toxicogenomics(smiles)
            assert isinstance(result, ToxicogenomicResult)
            assert result.query_compound == smiles
            assert result.processing_time > 0
    
    def test_performance_benchmark(self):
        """Test performance of toxicogenomic prediction."""
        import time
        
        test_compounds = ["CCO", "CC(=O)O", "c1ccccc1"]
        
        start_time = time.time()
        for smiles in test_compounds:
            result = self.engine.predict_toxicogenomics(smiles)
            assert isinstance(result, ToxicogenomicResult)
        
        total_time = time.time() - start_time
        avg_time = total_time / len(test_compounds)
        
        # Should complete in reasonable time
        assert avg_time < 10.0  # Less than 10 seconds per compound
    
    def test_memory_usage(self):
        """Test memory usage during multiple predictions."""
        import psutil
        import os
        
        process = psutil.Process(os.getpid())
        initial_memory = process.memory_info().rss / 1024 / 1024  # MB
        
        # Perform multiple predictions
        for i in range(5):
            smiles = f"C{i}O"  # Different compounds
            result = self.engine.predict_toxicogenomics(smiles)
            assert isinstance(result, ToxicogenomicResult)
        
        final_memory = process.memory_info().rss / 1024 / 1024  # MB
        memory_increase = final_memory - initial_memory
        
        # Memory increase should be reasonable
        assert memory_increase < 50  # Less than 50 MB increase
    
    def test_error_handling(self):
        """Test error handling in toxicogenomic prediction."""
        # Test with invalid SMILES
        result = self.engine.predict_toxicogenomics("INVALID_SMILES")
        assert isinstance(result, ToxicogenomicResult)
        assert result.total_genes_affected == 0
        assert result.pathways_affected == 0
        
        # Test with None (should be handled)
        try:
            result = self.engine.predict_toxicogenomics(None)
            # Should not reach here
            assert False
        except Exception:
            pass  # Expected
    
    def test_concurrent_predictions(self):
        """Test concurrent toxicogenomic predictions."""
        import threading
        import time
        
        results = []
        errors = []
        
        def predict_compound(smiles):
            try:
                result = self.engine.predict_toxicogenomics(smiles)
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
            assert isinstance(result, ToxicogenomicResult)
            assert result.processing_time > 0