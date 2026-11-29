"""API tests: additive routes, per-source status and graceful degradation."""
from __future__ import annotations

import pytest
from fastapi import FastAPI
from fastapi.testclient import TestClient

from biochemistry.router import router, set_adapters


@pytest.fixture()
def api_client(biochem_offline_sources):
    app = FastAPI()
    for route in router.routes:
        app.routes.append(route)
    set_adapters(biochem_offline_sources)
    with TestClient(app) as client:
        yield client
    set_adapters(None)


def test_status_reports_every_source(api_client):
    response = api_client.get("/api/biochemistry/status")
    assert response.status_code == 200
    payload = response.json()
    names = {item["source"] for item in payload["sources"]}
    assert names == {"KEGG", "Rhea", "UniProt", "ChEBI"}
    assert all(item["enabled"] and item["available"] for item in payload["sources"])
    assert payload["incomplete"] is False


def test_identify_reuses_the_existing_identification_logic(api_client):
    response = api_client.get("/api/biochemistry/identify", params={"q": "glucose"})
    assert response.status_code == 200
    payload = response.json()
    assert payload["compound"]["query"] == "glucose"
    assert payload["compound"]["identified"] is True
    hit = next(
        hit for hit in payload["compound"]["hits"]
        if hit["identification_status"] == "IDENTIFIED"
    )
    assert hit["match_method"] == "InChIKey equality"
    assert len(payload["sources"]) == 4


def test_pathways_are_returned_with_explicit_incompleteness(api_client):
    response = api_client.get("/api/biochemistry/pathways", params={"q": "glucose"})
    assert response.status_code == 200
    payload = response.json()
    assert payload["incomplete"] is True
    assert payload["limitations"]
    pathway = next(item for item in payload["pathways"] if item["id"] == "map00010")
    assert "R01786" in {reaction["id"] for reaction in pathway["reactions"]}
    assert all(item["available"] for item in payload["sources"])


def test_uniprot_failure_does_not_abort_pathway_response(
    api_client, biochem_offline_sources, monkeypatch
):
    def unavailable(*args, **kwargs):
        raise RuntimeError("UniProt mock failure")

    monkeypatch.setattr(biochem_offline_sources["UniProt"], "search_by_ec", unavailable)
    monkeypatch.setattr(biochem_offline_sources["UniProt"], "get", unavailable)

    response = api_client.get("/api/biochemistry/pathways", params={"q": "glucose"})
    assert response.status_code == 200
    payload = response.json()
    assert payload["incomplete"] is True
    assert any("UniProt unavailable" in item for item in payload["limitations"])
    pathway = next(item for item in payload["pathways"] if item["id"] == "map00010")
    reaction = next(item for item in pathway["reactions"] if item["id"] == "R01786")
    assert reaction["enzymes"] == []
    assert reaction["physiological_direction"] == "UNKNOWN"


def test_per_source_disable_is_visible(api_client, monkeypatch):
    monkeypatch.setenv("BIOCHEM_SOURCES", "KEGG,Rhea")
    response = api_client.get("/api/biochemistry/pathways", params={"q": "glucose"})
    assert response.status_code == 200
    payload = response.json()
    by_name = {item["source"]: item for item in payload["sources"]}
    assert by_name["KEGG"]["enabled"] is True
    assert by_name["Rhea"]["enabled"] is True
    assert by_name["UniProt"]["enabled"] is False
    assert by_name["ChEBI"]["enabled"] is False
    assert payload["incomplete"] is True
    assert any(item["id"] == "map00010" for item in payload["pathways"])


def test_invalid_smiles_is_a_client_error(api_client):
    response = api_client.get(
        "/api/biochemistry/pathways", params={"q": "not-a-valid-smiles["}
    )
    assert response.status_code == 400
    assert "invalid SMILES" in response.json()["detail"]


@pytest.mark.parametrize("lang", ["en", "ru", "uk", "es"])
def test_labels_are_localized(api_client, lang):
    response = api_client.get("/api/biochemistry/labels", params={"lang": lang})
    assert response.status_code == 200
    labels = response.json()
    assert labels["biochemistry.title"]
    assert labels["biochemistry.physiological_direction"]
    assert labels["biochemistry.title"] != "biochemistry.title"
