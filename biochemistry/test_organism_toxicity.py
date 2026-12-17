import pytest
from rdkit import Chem

from .organism_toxicity import OrganismToxicityEngine, OrganismToxicityResult


class TestOrganismToxicityEngine:
    def setup_method(self):
        self.engine = OrganismToxicityEngine()

    def test_list_organisms(self):
        orgs = self.engine.list_organisms()
        assert isinstance(orgs, list)
        assert len(orgs) >= 4
        names = {o["organism"] for o in orgs}
        assert "Homo sapiens" in names
        assert "Rattus norvegicus" in names

    def test_predict_basic(self):
        result = self.engine.predict("CCO", "Homo sapiens")
        assert isinstance(result, OrganismToxicityResult)
        assert result.query_smiles == "CCO"
        assert result.organism == "Homo sapiens"
        assert 0.0 <= result.overall_hazard_score <= 1.0
        assert result.risk_category in {"very_low", "low", "moderate", "high"}
        assert len(result.endpoints) >= 3
        names = {e.name for e in result.endpoints}
        assert "oral_ld50" in names
        assert "noael_estimate" in names
        assert result.processing_time >= 0
        assert result.summary["organism"] == "Homo sapiens"

    def test_predict_common_name(self):
        result = self.engine.predict("CCO", "rat")
        assert result.organism == "Rattus norvegicus"

    def test_invalid_smiles(self):
        with pytest.raises(ValueError):
            self.engine.predict("INVALID_SMILES", "Homo sapiens")

    def test_empty_smiles(self):
        with pytest.raises(ValueError):
            self.engine.predict("", "Homo sapiens")

    def test_unsupported_organism(self):
        with pytest.raises(ValueError):
            self.engine.predict("CCO", "Martian")

    def test_compare(self):
        res = self.engine.compare("CCO", organisms=["Homo sapiens", "Rattus norvegicus", "Mus musculus"])
        assert res["query_smiles"] == "CCO"
        assert len(res["results"]) == 3
        assert res["most_sensitive_organism"] in res["organisms_compared"]
        assert res["least_sensitive_organism"] in res["organisms_compared"]
        for r in res["results"]:
            assert "summary" in r
            assert "endpoints" in r

    def test_metabolism_adjustment_affects_ld50(self):
        # Aromatic amine - bioactivation-prone; species factors should produce some difference
        smiles = "c1ccccc1N"
        human = self.engine.predict(smiles, "Homo sapiens")
        mouse = self.engine.predict(smiles, "Mus musculus")
        human_ld50 = next(e.value for e in human.endpoints if e.name == "oral_ld50")
        mouse_ld50 = next(e.value for e in mouse.endpoints if e.name == "oral_ld50")
        assert human_ld50 > 0
        assert mouse_ld50 > 0
        # They may differ due to metabolism/sensitivity factors
        assert human_ld50 != mouse_ld50 or human.metabolism_adjustment != mouse.metabolism_adjustment

    def test_structural_alerts_detected(self):
        # Aniline should trigger aromatic_amine alert
        result = self.engine.predict("c1ccccc1N", "Homo sapiens")
        names = {a["name"] for a in result.structural_alerts}
        assert "aromatic_amine" in names
