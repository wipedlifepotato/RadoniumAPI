"""Static page integration and XSS-safe frontend wiring."""
from __future__ import annotations

from fastapi.testclient import TestClient

from app import app


def test_biochemistry_page_is_served():
    with TestClient(app) as client:
        response = client.get("/biochemistry")
    assert response.status_code == 200
    html = response.text
    for hook in (
        'id="biochemQuery"',
        'id="biochemAnalyze"',
        'id="biochemStatus"',
        'id="biochemPathways"',
        'id="biochemModal"',
        "/api/biochemistry",
    ):
        assert hook in html


def test_frontend_uses_safe_dom_updates():
    with TestClient(app) as client:
        html = client.get("/biochemistry").text
    assert "textContent" in html
    assert "sanitizeSvg" in html
    assert "DOMParser" in html
    assert "innerHTML" not in html
    assert "data-detail" not in html
    assert "encodeURIComponent(state.query)" in html
    assert "dataset.kind" in html and "dataset.id" in html


def test_existing_index_links_the_new_page():
    with TestClient(app) as client:
        html = client.get("/").text
    assert "biochemistryPage" in html
    assert "/biochemistry" in html


def test_api_is_registered_on_the_main_app():
    paths = {route.path for route in app.routes}
    assert "/api/biochemistry/status" in paths
    assert "/api/biochemistry/pathways" in paths
    assert "/api/biochemistry/reaction" in paths
    assert "/api/biochemistry/compound" in paths
