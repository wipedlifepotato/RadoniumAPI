import pytest

from .mechanistic_prediction import MechanisticPredictionEngine, MechanisticResult


class TestMechanisticPredictionEngine:
    def setup_method(self):
        self.engine = MechanisticPredictionEngine()

    def test_list_alerts(self):
        alerts = self.engine.list_alerts()
        assert isinstance(alerts, list)
        assert len(alerts) >= 5
        ids = {a["alert_id"] for a in alerts}
        assert "A001" in ids

    def test_predict_epoxide(self):
        # styrene oxide-like
        result = self.engine.predict("C1OC1c1ccccc1")
        assert isinstance(result, MechanisticResult)
        assert result.query_smiles
        assert len(result.alerts) >= 1
        names = {a.name for a in result.alerts}
        assert "epoxide" in names
        assert len(result.aop_links) >= 1
        link = next(l for l in result.aop_links if l.alert_name == "epoxide")
        assert link.mie
        assert len(link.key_events) >= 2
        assert link.adverse_outcome
        assert result.overall_mechanistic_score > 0
        assert result.risk_category in {"very_low", "low", "moderate", "high"}

    def test_predict_no_alerts(self):
        result = self.engine.predict("CCO")
        assert isinstance(result, MechanisticResult)
        assert len(result.alerts) == 0
        assert len(result.aop_links) == 0
        assert result.overall_mechanistic_score == 0.0
        assert result.risk_category == "very_low"

    def test_predict_invalid_smiles(self):
        with pytest.raises(ValueError):
            self.engine.predict("NOT_A_SMILES")

    def test_predict_empty(self):
        with pytest.raises(ValueError):
            self.engine.predict("")

    def test_to_dict(self):
        result = self.engine.predict("C=CC(=O)OC")  # methyl acrylate (Michael acceptor)
        d = self.engine.to_dict(result)
        assert d["query_smiles"]
        assert "summary" in d
        assert "alerts" in d
        assert "aop_links" in d
        assert "evidence" in d
        assert isinstance(d["aop_links"], list)
        if d["aop_links"]:
            link = d["aop_links"][0]
            assert "mie" in link
            assert "key_events" in link
            assert "adverse_outcome" in link

    def test_aromatic_amine_alert(self):
        result = self.engine.predict("c1ccccc1N")
        names = {a.name for a in result.alerts}
        assert "aromatic_primary_amine" in names
