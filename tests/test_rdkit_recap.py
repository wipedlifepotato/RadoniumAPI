from fastapi import FastAPI
from fastapi.testclient import TestClient

import rdkit_router


def recap_client():
    app = FastAPI()
    app.include_router(rdkit_router.router)
    return TestClient(app)


def test_recap_reports_terminal_fragments_for_one_cleavage():
    body = recap_client().get(
        "/rdkit/api/retrosynthesis", params={"smiles": "CC(=O)OCC"}
    ).json()

    assert body["decomposable"] is True
    assert body["method"] == "RECAP"
    assert body["result_type"] == "rule_based_fragmentation"
    assert {fragment["smiles"] for fragment in body["fragments"]} == {
        "*C(C)=O",
        "*OCC",
    }


def test_recap_reports_only_leaves_for_multiple_cleavages():
    body = recap_client().get(
        "/rdkit/api/retrosynthesis", params={"smiles": "CC(=O)NCC(=O)OCC"}
    ).json()

    assert body["fragments_count"] == 3
    assert {fragment["smiles"] for fragment in body["fragments"]} == {
        "*C(C)=O",
        "*OCC",
        "*NCC(*)=O",
    }
    assert "route" not in body["result_type"]
    assert "feasib" in body["note"] or "realiz" in body["note"]


def test_recap_reports_non_decomposable_structure_explicitly():
    body = recap_client().get(
        "/rdkit/api/retrosynthesis", params={"smiles": "CCO"}
    ).json()

    assert body["decomposable"] is False
    assert body["method"] == "RECAP"
    assert body["fragments"] == []
