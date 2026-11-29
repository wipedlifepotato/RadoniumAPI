"""SVG safety, stable identifiers and detail-transition endpoints."""
from __future__ import annotations

import re

import pytest
from fastapi import FastAPI
from fastapi.testclient import TestClient

from biochemistry.models import (
    BiochemicalReaction,
    CompoundRole,
    PathwayRecord,
    SourceName,
    StoichiometricItem,
)
from biochemistry.pathways import find_pathways
from biochemistry.router import router, set_adapters
from biochemistry.structures import identify
from biochemistry.visualization import render_pathway_svg


@pytest.fixture()
def api_client(biochem_offline_sources):
    app = FastAPI()
    for route in router.routes:
        app.routes.append(route)
    set_adapters(biochem_offline_sources)
    with TestClient(app) as client:
        yield client
    set_adapters(None)


def test_svg_has_stable_node_and_edge_ids(biochem_offline_sources):
    adapters = biochem_offline_sources
    compound = identify("glucose", adapters)
    pathway = next(
        item for item in find_pathways(compound, adapters)[0] if item.id == "map00010"
    )
    svg = render_pathway_svg(pathway)
    assert 'id="biochem-node-map00010-metabolite-C00267"' in svg
    assert 'id="biochem-node-map00010-reaction-R01786"' in svg
    assert 'id="biochem-edge-map00010-c_C00267-r_R01786"' in svg
    assert svg.count('data-kind="metabolite"') >= 2
    assert svg.count('data-kind="reaction"') >= 3
    ids = re.findall(r'\bid="([^"]+)"', svg)
    assert len(ids) == len(set(ids))


def test_svg_escapes_external_data():
    reaction = BiochemicalReaction(
        id="R<script>",
        source=SourceName.KEGG,
        name='"><img src=x onerror=alert(1)>',
        equation='C00001 => "><script>alert(2)</script>',
        substrates=[
            StoichiometricItem(
                compound_id='C<img src=x onerror=alert(3)>',
                name='"><script>alert(4)</script>',
                role=CompoundRole.SUBSTRATE,
                source=SourceName.KEGG,
            )
        ],
        products=[
            StoichiometricItem(
                compound_id="C00002",
                role=CompoundRole.PRODUCT,
                source=SourceName.KEGG,
            )
        ],
    )
    pathway = PathwayRecord(
        id="map<script>",
        name='"><script>alert(5)</script>',
        source=SourceName.KEGG,
        reactions=[reaction],
    )
    svg = render_pathway_svg(pathway)
    assert "<script>" not in svg
    assert "<img" not in svg
    assert "&lt;script&gt;" in svg
    assert "data-id=\"R&lt;script&gt;\"" in svg
    assert "data-id=\"C&lt;img src=x onerror=alert(3)&gt;\"" in svg


def test_api_includes_svg_with_clickable_attributes(api_client):
    response = api_client.get("/api/biochemistry/pathways", params={"q": "glucose"})
    assert response.status_code == 200
    pathway = next(
        item for item in response.json()["pathways"] if item["id"] == "map00010"
    )
    assert 'data-kind="reaction"' in pathway["svg"]
    assert 'data-id="R01786"' in pathway["svg"]


def test_node_transitions_open_real_details(api_client):
    reaction = api_client.get(
        "/api/biochemistry/reaction", params={"q": "glucose", "id": "R01786"}
    )
    assert reaction.status_code == 200
    payload = reaction.json()["reaction"]
    assert payload["id"] == "R01786"
    assert payload["enzymes"][0]["accession"] == "P19367"

    # The first request exhausted mocked sources unrelated to map00010;
    # reset the in-memory breaker to isolate the second transition.
    from biochemistry.databases import base as adapter_base

    adapter_base._failures.clear()
    compound = api_client.get(
        "/api/biochemistry/compound", params={"q": "glucose", "id": "C00267"}
    )
    assert compound.status_code == 200
    assert compound.json()["compound"]["compound_id"] == "C00267"

    missing = api_client.get(
        "/api/biochemistry/compound", params={"q": "glucose", "id": "C99999"}
    )
    assert missing.status_code == 404
