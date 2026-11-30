from __future__ import annotations

from fastapi import FastAPI
from fastapi.testclient import TestClient

from biochemistry.router import router, set_adapters


def _client():
    app = FastAPI()
    for route in router.routes:
        app.routes.append(route)
    set_adapters(None)
    return TestClient(app)


def test_fba_run_and_store_result():
    with _client() as client:
        req = {
            "reactions": [
                {"id": "EX_A", "metabolites": {"A": -1}, "lower_bound": -10, "upper_bound": 0},
                {"id": "R1", "metabolites": {"A": -1, "B": 1}, "lower_bound": 0, "upper_bound": 10},
                {"id": "EX_B", "metabolites": {"B": -1}, "lower_bound": 0, "upper_bound": 1000},
            ],
            "objective": {"direction": "maximize", "terms": [{"reaction_id": "EX_B", "coefficient": 1}]},
        }
        r = client.post("/api/biochemistry/fba/run", json=req)
        assert r.status_code == 200
        payload = r.json()
        assert payload["result"]["status"] == "OPTIMAL"
        assert abs(payload["result"]["objective_value"] - 10.0) < 1e-6
        rid = payload["result_id"]
        assert rid
        g = client.get(f"/api/biochemistry/fba/results/{rid}")
        assert g.status_code == 200
        assert g.json()["kind"] == "fba"


def test_fba_validate_matrix_fva_endpoints():
    with _client() as client:
        req = {
            "reactions": [
                {"id": "EX_A", "metabolites": {"A": -1}, "lower_bound": -10, "upper_bound": 0},
                {"id": "R1", "metabolites": {"A": -1, "B": 1}, "lower_bound": 0, "upper_bound": 10},
                {"id": "R2", "metabolites": {"A": -1, "B": 1}, "lower_bound": 0, "upper_bound": 10},
                {"id": "EX_B", "metabolites": {"B": -1}, "lower_bound": 0, "upper_bound": 1000},
            ],
            "objective": {"direction": "maximize", "terms": [{"reaction_id": "EX_B", "coefficient": 1}]},
        }
        v = client.post("/api/biochemistry/fba/validate", json=req)
        assert v.status_code == 200
        assert v.json()["validation"]["can_run_fba"] is True
        m = client.post("/api/biochemistry/fba/matrix", json=req)
        assert m.status_code == 200
        assert m.json()["matrix"]["shape"] == [2, 4]
        f = client.post("/api/biochemistry/fba/fva", json=req)
        assert f.status_code == 200
        assert f.json()["result"]["status"] == "OPTIMAL"
        intervals = {i["reaction_id"]: i for i in f.json()["result"]["intervals"]}
        assert intervals["R1"]["variable"] is True
