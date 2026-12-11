"""
Tests for biochemistry data models.

This module tests the core data models including biochemical reactions,
pathways, enzymes, compounds, and evidence tracking.
"""

import pytest
from datetime import datetime, timezone
from biochemistry.models import (
    BiochemicalReaction,
    PathwayRecord,
    EnzymeRecord,
    IdentifiedCompound,
    CompoundHit,
    Provenance,
    SourceName,
    EvidenceStatus,
    EquationDirection,
    PhysiologicalDirection,
    CompoundRole,
    StoichiometricItem,
    BalanceStatus,
    Organism,
    OrganismReaction,
    CobraReadyModel,
    CobraReadyReaction,
    CobraReadyMetabolite,
)


class TestProvenance:
    """Test Provenance model."""
    
    def test_provenance_creation(self):
        """Test basic provenance creation."""
        provenance = Provenance(
            source=SourceName.KEGG,
            record_id="C00001",
            url="https://example.com",
            field="FORMULA",
            claim="Test claim",
            method="Test method"
        )
        
        assert provenance.source == SourceName.KEGG
        assert provenance.record_id == "C00001"
        assert provenance.url == "https://example.com"
        assert provenance.field == "FORMULA"
        assert provenance.claim == "Test claim"
        assert provenance.method == "Test method"
        assert isinstance(provenance.retrieved_at, datetime)
        assert provenance.ec_codes == []
        assert provenance.limitations == []


class TestStoichiometricItem:
    """Test StoichiometricItem model."""
    
    def test_stoichiometric_item_creation(self):
        """Test basic stoichiometric item creation."""
        item = StoichiometricItem(
            compound_id="C00001",
            name="Water",
            coefficient=2.0,
            role=CompoundRole.SUBSTRATE,
            source=SourceName.KEGG
        )
        
        assert item.compound_id == "C00001"
        assert item.name == "Water"
        assert item.coefficient == 2.0
        assert item.role == CompoundRole.SUBSTRATE
        assert item.source == SourceName.KEGG


class TestBiochemicalReaction:
    """Test BiochemicalReaction model."""
    
    def test_reaction_creation(self):
        """Test basic reaction creation."""
        reaction = BiochemicalReaction(
            id="R00001",
            source=SourceName.KEGG,
            name="Test Reaction",
            equation="A + B <=> C",
            equation_direction=EquationDirection.BIDIRECTIONAL
        )
        
        assert reaction.id == "R00001"
        assert reaction.source == SourceName.KEGG
        assert reaction.name == "Test Reaction"
        assert reaction.equation == "A + B <=> C"
        assert reaction.equation_direction == EquationDirection.BIDIRECTIONAL
        assert reaction.substrates == []
        assert reaction.products == []
        assert reaction.limitations == []
    
    def test_reaction_with_participants(self):
        """Test reaction with substrates and products."""
        substrate = StoichiometricItem(
            compound_id="C00001",
            name="Water",
            coefficient=2.0,
            role=CompoundRole.SUBSTRATE,
            source=SourceName.KEGG
        )
        
        product = StoichiometricItem(
            compound_id="C00002",
            name="Hydrogen",
            coefficient=2.0,
            role=CompoundRole.PRODUCT,
            source=SourceName.KEGG
        )
        
        reaction = BiochemicalReaction(
            id="R00001",
            source=SourceName.KEGG,
            name="Test Reaction",
            equation="2 H2O -> 2 H2 + O2",
            substrates=[substrate],
            products=[product],
            equation_direction=EquationDirection.LEFT_TO_RIGHT
        )
        
        assert len(reaction.substrates) == 1
        assert len(reaction.products) == 1
        assert reaction.substrates[0].compound_id == "C00001"
        assert reaction.products[0].compound_id == "C00002"


class TestPathwayRecord:
    """Test PathwayRecord model."""
    
    def test_pathway_creation(self):
        """Test basic pathway creation."""
        pathway = PathwayRecord(
            id="map00010",
            name="Glycolysis",
            source=SourceName.KEGG,
            description="Glycolysis pathway",
            scope="reference"
        )
        
        assert pathway.id == "map00010"
        assert pathway.name == "Glycolysis"
        assert pathway.source == SourceName.KEGG
        assert pathway.description == "Glycolysis pathway"
        assert pathway.scope == "reference"
        assert pathway.reactions == []
        assert pathway.direction == PhysiologicalDirection.UNKNOWN


class TestEnzymeRecord:
    """Test EnzymeRecord model."""
    
    def test_enzyme_creation(self):
        """Test basic enzyme creation."""
        enzyme = EnzymeRecord(
            accession="P00533",
            name="Hexokinase",
            organism="Homo sapiens",
            ec_numbers=["2.7.1.1"],
            url="https://www.uniprot.org/uniprot/P00533"
        )
        
        assert enzyme.accession == "P00533"
        assert enzyme.name == "Hexokinase"
        assert enzyme.organism == "Homo sapiens"
        assert enzyme.ec_numbers == ["2.7.1.1"]
        assert enzyme.url == "https://www.uniprot.org/uniprot/P00533"
        assert enzyme.catalytic_claims == []


class TestIdentifiedCompound:
    """Test IdentifiedCompound model."""
    
    def test_compound_identification(self):
        """Test compound identification result."""
        hit = CompoundHit(
            source=SourceName.KEGG,
            record_id="C00001",
            name="Water",
            url="https://example.com",
            match_method="name lookup",
            identification_status=EvidenceStatus.IDENTIFIED
        )
        
        compound = IdentifiedCompound(
            query="water",
            query_kind="name",
            hits=[hit],
            identified=True
        )
        
        assert compound.query == "water"
        assert compound.query_kind == "name"
        assert compound.identified == True
        assert len(compound.hits) == 1
        assert compound.hits[0].source == SourceName.KEGG


class TestOrganism:
    """Test Organism model."""
    
    def test_organism_creation(self):
        """Test basic organism creation."""
        organism = Organism(
            organism_id="hsa",
            scientific_name="Homo sapiens",
            taxonomy_id=9606,
            kegg_organism_code="hsa",
            source=SourceName.KEGG
        )
        
        assert organism.organism_id == "hsa"
        assert organism.scientific_name == "Homo sapiens"
        assert organism.taxonomy_id == 9606
        assert organism.kegg_organism_code == "hsa"
        assert organism.source == SourceName.KEGG


class TestCobraModels:
    """Test COBRA-ready models."""
    
    def test_cobra_metabolite(self):
        """Test CobraReadyMetabolite model."""
        metabolite = CobraReadyMetabolite(
            id="C00001",
            name="Water",
            compartment="c",
            formula="H2O",
            charge=0
        )
        
        assert metabolite.id == "C00001"
        assert metabolite.name == "Water"
        assert metabolite.compartment == "c"
        assert metabolite.formula == "H2O"
        assert metabolite.charge == 0
    
    def test_cobra_reaction(self):
        """Test CobraReadyReaction model."""
        reaction = CobraReadyReaction(
            id="R00001",
            name="Test Reaction",
            equation="A + B -> C",
            metabolites={"A": -1.0, "B": -1.0, "C": 1.0},
            organism_id="hsa"
        )
        
        assert reaction.id == "R00001"
        assert reaction.name == "Test Reaction"
        assert reaction.equation == "A + B -> C"
        assert reaction.metabolites == {"A": -1.0, "B": -1.0, "C": 1.0}
        assert reaction.organism_id == "hsa"
    
    def test_cobra_model(self):
        """Test CobraReadyModel model."""
        metabolite = CobraReadyMetabolite(id="C00001", name="Water")
        reaction = CobraReadyReaction(
            id="R00001",
            name="Test Reaction",
            equation="A + B -> C",
            metabolites={"A": -1.0, "B": -1.0, "C": 1.0},
            organism_id="hsa"
        )
        
        model = CobraReadyModel(
            organism_id="hsa",
            build_id="test_build",
            version=1,
            metabolites=[metabolite],
            reactions=[reaction]
        )
        
        assert model.organism_id == "hsa"
        assert model.build_id == "test_build"
        assert model.version == 1
        assert len(model.metabolites) == 1
        assert len(model.reactions) == 1


class TestEnums:
    """Test enum values."""
    
    def test_source_name_values(self):
        """Test SourceName enum values."""
        assert SourceName.KEGG == "KEGG"
        assert SourceName.RHEA == "Rhea"
        assert SourceName.UNIPROT == "UniProt"
        assert SourceName.CHEBI == "ChEBI"
    
    def test_equation_direction_values(self):
        """Test EquationDirection enum values."""
        assert EquationDirection.LEFT_TO_RIGHT == "LEFT_TO_RIGHT"
        assert EquationDirection.RIGHT_TO_LEFT == "RIGHT_TO_LEFT"
        assert EquationDirection.BIDIRECTIONAL == "BIDIRECTIONAL"
        assert EquationDirection.UNKNOWN == "UNKNOWN"
    
    def test_evidence_status_values(self):
        """Test EvidenceStatus enum values."""
        assert EvidenceStatus.EXPERIMENTALLY_CONFIRMED == "EXPERIMENTALLY_CONFIRMED"
        assert EvidenceStatus.DATABASE_CURATED == "DATABASE_CURATED"
        assert EvidenceStatus.MODEL_PREDICTED == "MODEL_PREDICTED"
        assert EvidenceStatus.HYPOTHETICAL == "HYPOTHETICAL"
        assert EvidenceStatus.UNKNOWN == "UNKNOWN"
        assert EvidenceStatus.IDENTIFIED == "IDENTIFIED"
    
    def test_compound_role_values(self):
        """Test CompoundRole enum values."""
        assert CompoundRole.SUBSTRATE == "substrate"
        assert CompoundRole.PRODUCT == "product"
        assert CompoundRole.BOTH == "both"
        assert CompoundRole.UNKNOWN == "unknown"
    
    def test_balance_status_values(self):
        """Test BalanceStatus enum values."""
        assert BalanceStatus.BALANCED == "BALANCED"
        assert BalanceStatus.UNBALANCED == "UNBALANCED"
        assert BalanceStatus.INSUFFICIENT_DATA == "INSUFFICIENT_DATA"
        assert BalanceStatus.NOT_APPLICABLE == "NOT_APPLICABLE"


if __name__ == "__main__":
    pytest.main([__file__])