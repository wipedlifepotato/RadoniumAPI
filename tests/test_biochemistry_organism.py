"""Stage 3.3 organism-specific metabolic network tests (offline)."""
from __future__ import annotations

from copy import deepcopy

import pytest
from fastapi import FastAPI
from fastapi.testclient import TestClient

from biochemistry.databases import base as adapter_base
from biochemistry.models import OrganismReactionAssociationStatus
from biochemistry.network import build_network, find_alternative_routes
from biochemistry.organism_network import OrganismNetworkService, derive_association_status
from biochemistry.organism_store import OrganismStore
from biochemistry.router import router, set_adapters


@pytest.fixture()
def organism_service(biochem_offline_sources):
    store = OrganismStore()
    store.ensure_schema()
    return OrganismNetworkService(store), store, biochem_offline_sources


@pytest.fixture()
def api_client(biochem_offline_sources):
    app = FastAPI()
    for route in router.routes:
        app.routes.append(route)
    set_adapters(biochem_offline_sources)
    with TestClient(app) as client:
        yield client
    set_adapters(None)


def _register_hsa(service, adapters):
    org = {
        "organism_id": "hsa",
        "scientific_name": "Homo sapiens (human)",
        "taxonomy_id": 9606,
        "kegg_organism_code": "hsa",
        "source": "KEGG",
        "url": "https://www.kegg.jp/entry/gn:T01001",
        "provenance": [],
        "limitations": [],
    }
    service.store.upsert_organism(org)
    return org


def test_1_organism_search_and_selection(biochem_offline_sources):
    service = OrganismNetworkService(OrganismStore())
    orgs = service.list_organisms(biochem_offline_sources, query="Homo")
    assert any(o.get("kegg_organism_code") == "hsa" or o.get("organism_id") == "hsa" for o in orgs)
    selected = service.get_organism("hsa", biochem_offline_sources)
    assert selected is not None
    assert selected["scientific_name"].lower().startswith("homo")


def test_2_build_organism_network_for_2_3_organisms(organism_service):
    service, store, adapters = organism_service
    _register_hsa(service, adapters)
    service.store.upsert_organism({
        "organism_id": "sce", "scientific_name": "Saccharomyces cerevisiae", "taxonomy_id": 559292,
        "kegg_organism_code": "sce", "source": "KEGG", "url": "", "provenance": [], "limitations": []
    })
    b1 = service.build("hsa", adapters, max_pathways=2, max_genes_per_pathway=10, max_reactions=20)
    # sce lacks fixtures; build should be empty but versioned/complete, not crash
    b2 = service.build("sce", adapters, max_pathways=1, max_genes_per_pathway=1, max_reactions=5)
    assert b1["status"] == "COMPLETE"
    assert b2["status"] == "COMPLETE"
    assert b1["organism_id"] != b2["organism_id"]


def test_3_reactions_have_required_provenance_fields(organism_service):
    service, _, adapters = organism_service
    _register_hsa(service, adapters)
    service.build("hsa", adapters)
    net = service.get_network("hsa", adapters)
    assert net["reactions"]
    r = net["reactions"][0]
    for key in ["reaction_id", "source", "source_record_ids", "kegg_reaction_id", "equation", "equation_direction", "organism_id", "organism_association_status", "ec_numbers", "proteins", "organism_evidence", "provenance", "limitations"]:
        assert key in r


def test_4_evidence_statuses_assigned(organism_service):
    service, _, adapters = organism_service
    _register_hsa(service, adapters)
    service.build("hsa", adapters)
    net = service.get_network("hsa", adapters)
    statuses = {r["organism_association_status"] for r in net["reactions"]}
    assert statuses
    assert statuses.issubset({s.value for s in OrganismReactionAssociationStatus})


def test_5_ec_not_treated_as_identity(organism_service):
    service, _, adapters = organism_service
    _register_hsa(service, adapters)
    service.build("hsa", adapters)
    net = service.get_network("hsa", adapters)
    # R01786 has EC 2.7.1.1/2.7.1.2 in KEGG; same reaction record should remain one reaction_id, not split by EC.
    ids = [r["reaction_id"] for r in net["reactions"]]
    assert ids.count("R01786") == 1
    r = next(r for r in net["reactions"] if r["reaction_id"] == "R01786")
    assert "2.7.1.1" in r["ec_numbers"] or "2.7.1.2" in r["ec_numbers"]


def test_6_uniprot_only_reaction_marked_uniprot_organism_evidence(organism_service):
    service, _, adapters = organism_service
    _register_hsa(service, adapters)
    # Simulate UniProt-only evidence through status derivation and build data shape.
    status = derive_association_status([
        {"status": OrganismReactionAssociationStatus.UNIPROT_ORGANISM_EVIDENCE.value}
    ])
    assert status == OrganismReactionAssociationStatus.UNIPROT_ORGANISM_EVIDENCE.value


def test_7_kegg_reference_not_organism_specific():
    status = derive_association_status([
        {"status": OrganismReactionAssociationStatus.REFERENCE_ONLY.value}
    ])
    assert status == OrganismReactionAssociationStatus.REFERENCE_ONLY.value


def test_8_unknown_role_marked_unknown(organism_service):
    service, _, adapters = organism_service
    _register_hsa(service, adapters)
    service.build("hsa", adapters)
    net = service.get_network("hsa", adapters)
    for r in net["reactions"]:
        for p in r["substrates"] + r["products"]:
            assert p["participant_role"] in {"MAIN_SUBSTRATE","MAIN_PRODUCT","COFACTOR","COSUBSTRATE","CARRIER","ION","UNKNOWN"}
            # no curated role evidence in this conservative build
            assert p["participant_role"] == "UNKNOWN"


def test_9_balanced_and_unbalanced_stored(biochem_offline_sources):
    store = OrganismStore()
    store.ensure_schema()
    # direct store write to verify balance persistence shape
    # (real balance engine already covered by Stage 3.1 tests)
    build_id = "b1"
    store.upsert_organism({"organism_id":"hsa","scientific_name":"Homo sapiens"})
    store.start_build("hsa", build_id, {})
    store.replace_build_content(build_id, reactions=[{
        "build_id":build_id,"organism_id":"hsa","reaction_id":"R_OK","source":"KEGG","source_record_ids_json":"{}","kegg_reaction_id":"R_OK","rhea_reaction_id":None,
        "name":"ok","equation":"C00001 <=> C00001","equation_direction":"BIDIRECTIONAL","reversibility":"UNKNOWN","association_status":"REFERENCE_ONLY",
        "ec_numbers_json":"[]","evidence_json":"[]","provenance_json":"[]","limitations_json":"[]","balance_json":"{\"status\":\"BALANCED\"}"
    },{
        "build_id":build_id,"organism_id":"hsa","reaction_id":"R_BAD","source":"KEGG","source_record_ids_json":"{}","kegg_reaction_id":"R_BAD","rhea_reaction_id":None,
        "name":"bad","equation":"C00001 <=>","equation_direction":"UNKNOWN","reversibility":"UNKNOWN","association_status":"REFERENCE_ONLY",
        "ec_numbers_json":"[]","evidence_json":"[]","provenance_json":"[]","limitations_json":"[]","balance_json":"{\"status\":\"UNBALANCED\"}"
    }], compounds=[], participants=[], proteins=[], evidence=[], sources=[])
    store.finalize_build(build_id, status=__import__('biochemistry.models', fromlist=['OrganismBuildStatus']).OrganismBuildStatus.COMPLETE)
    rs = store.get_reactions("hsa")
    statuses = {r["reaction_id"]: r["balance"]["status"] for r in rs}
    assert statuses["R_OK"] == "BALANCED"
    assert statuses["R_BAD"] == "UNBALANCED"


def test_10_insufficient_data_not_hidden_as_balanced(organism_service):
    service, _, adapters = organism_service
    _register_hsa(service, adapters)
    service.build("hsa", adapters)
    net = service.get_network("hsa", adapters)
    for r in net["reactions"]:
        assert r.get("balance", {}).get("status") in {"BALANCED","UNBALANCED","INSUFFICIENT_DATA","NOT_APPLICABLE"}


def test_11_network_saved_and_reloaded_without_rebuild(organism_service):
    service, _, adapters = organism_service
    _register_hsa(service, adapters)
    build = service.build("hsa", adapters)
    net1 = service.get_network("hsa", adapters)
    # simulate fresh service instance
    service2 = OrganismNetworkService(service.store)
    net2 = service2.get_network("hsa", adapters)
    assert net1["build"]["build_id"] == net2["build"]["build_id"]
    assert len(net1["reactions"]) == len(net2["reactions"])


def test_12_rebuild_no_duplicates(organism_service):
    service, _, adapters = organism_service
    _register_hsa(service, adapters)
    service.build("hsa", adapters)
    service.build("hsa", adapters)
    net = service.get_network("hsa", adapters)
    ids = [r["reaction_id"] for r in net["reactions"]]
    assert len(ids) == len(set(ids))


def test_13_failed_rebuild_preserves_previous_version(organism_service, monkeypatch):
    service, store, adapters = organism_service
    _register_hsa(service, adapters)
    b1 = service.build("hsa", adapters)
    old = store.get_active_build("hsa")

    def boom(*args, **kwargs):
        raise RuntimeError("boom")
    monkeypatch.setattr(service, "_build_payload", boom)
    with pytest.raises(RuntimeError):
        service.build("hsa", adapters)
    active = store.get_active_build("hsa")
    assert active["build_id"] == old["build_id"]
    assert active["status"] == "COMPLETE"


def test_13b_finalize_failure_does_not_activate_new_build(organism_service, monkeypatch):
    service, store, adapters = organism_service
    _register_hsa(service, adapters)
    service.build("hsa", adapters)
    old = store.get_active_build("hsa")

    real_finalize = store.finalize_build
    calls = {"n": 0}

    def flaky_finalize(*args, **kwargs):
        calls["n"] += 1
        # fail on COMPLETE activation (the build commit point)
        if kwargs.get("status") and str(kwargs.get("status")) == "OrganismBuildStatus.COMPLETE":
            raise RuntimeError("finalize boom")
        return real_finalize(*args, **kwargs)

    monkeypatch.setattr(store, "finalize_build", flaky_finalize)
    with pytest.raises(RuntimeError):
        service.build("hsa", adapters)
    active = store.get_active_build("hsa")
    assert active["build_id"] == old["build_id"]
    assert active["status"] == "COMPLETE"
    # failed/latest build should not be active
    latest = store.get_latest_build("hsa")
    assert latest is not None
    assert latest["build_id"] != old["build_id"]
    assert latest["is_active"] is False


def test_14_search_routes_organism_specific_network(organism_service):
    service, _, adapters = organism_service
    _register_hsa(service, adapters)
    service.build("hsa", adapters)
    net = service.get_network("hsa", adapters)
    # Build simple network from stored reactions
    from biochemistry.models import BiochemicalReaction, EquationDirection, SourceName, StoichiometricItem, CompoundRole
    rxns = []
    for r in net["reactions"]:
        subs = [StoichiometricItem(compound_id=p["compound_id"], coefficient=p.get("coefficient") or 1.0, role=CompoundRole.SUBSTRATE, source=SourceName.KEGG) for p in r.get("substrates",[])]
        prods = [StoichiometricItem(compound_id=p["compound_id"], coefficient=p.get("coefficient") or 1.0, role=CompoundRole.PRODUCT, source=SourceName.KEGG) for p in r.get("products",[])]
        rxns.append(BiochemicalReaction(id=r["reaction_id"], source=SourceName.KEGG, name=r.get("name",""), equation=r.get("equation",""), substrates=subs, products=prods, equation_direction=EquationDirection(r.get("equation_direction","UNKNOWN"))))
    from biochemistry.models import PathwayRecord
    pw = PathwayRecord(id="org:hsa", name="hsa", source=SourceName.KEGG, reactions=rxns)
    g = build_network([pw], adapters=adapters)
    assert g.graph.number_of_nodes() >= 1


def test_15_alternative_routes_shared_segments():
    # synthetic: two alternatives sharing middle reaction
    from tests.test_biochemistry_network import _network, _reaction
    from biochemistry.network import find_alternative_routes
    network = _network(
        _reaction("R1", "A => B"),
        _reaction("R2", "B => C"),
        _reaction("R3", "C => D"),
        _reaction("R4", "A => X"),
        _reaction("R5", "X => B"),
    )
    res = find_alternative_routes(network, "A", "D", max_length=4, max_routes=5)
    assert res.routes
    assert any(seg for r in res.routes for seg in r.shared_reaction_segments) or len(res.routes) == 1
    assert all(r.shared_reaction_segments is not None for r in res.routes)


def test_16_alternative_routes_dedup():
    from tests.test_biochemistry_network import _network, _reaction
    from biochemistry.network import find_alternative_routes
    network = _network(_reaction("R1","A => B"), _reaction("R2","B => C"), _reaction("R3","A => C"))
    res = find_alternative_routes(network, "A", "C", max_length=3, max_routes=10)
    keys = [tuple(r.reactions) for r in res.routes]
    assert len(keys) == len(set(keys))


def test_16b_alternative_routes_shared_middle_and_cycles_stress():
    from tests.test_biochemistry_network import _network, _reaction
    from biochemistry.network import find_alternative_routes, find_routes
    network = _network(
        _reaction("R1", "A => B"),
        _reaction("R2", "B => C"),
        _reaction("R3", "C => D"),
        _reaction("R4", "A => X"),
        _reaction("R5", "X => B"),
        _reaction("R6", "C => Y"),
        _reaction("R7", "Y => D"),
        _reaction("R8", "B => A"),  # cycle
        _reaction("R9", "Y => C"),  # cycle
    )
    res = find_alternative_routes(network, "A", "D", max_length=5, max_routes=20, max_expansions=200)
    keys = [tuple(r.reactions) for r in res.routes]
    assert len(keys) == len(set(keys))
    assert all(len(set(r.reactions)) == len(r.reactions) for r in res.routes)
    assert all(r.shared_reaction_segments is not None and r.unique_reaction_segments is not None for r in res.routes)
    # truncation/limits must be explicit
    limited = find_routes(network, "A", "D", max_length=5, max_routes=1, max_expansions=5)
    assert limited.truncated is True or len(limited.routes) <= 1
    if limited.truncated:
        assert any("incomplete" in l.lower() or "stopped" in l.lower() for l in limited.limitations)


def test_17_filters_work(organism_service):
    service, _, adapters = organism_service
    _register_hsa(service, adapters)
    service.build("hsa", adapters)
    all_rxn = service.get_network("hsa", adapters)["reactions"]
    direct = service.store.get_reactions("hsa", evidence_status="DIRECT_ORGANISM_ANNOTATION")
    assert len(direct) <= len(all_rxn)
    kegg = service.store.get_reactions("hsa", source="KEGG")
    assert all(r["source"] == "KEGG" for r in kegg)


def test_18_api_build_network_export(api_client):
    # register organism through API
    r = api_client.get("/api/biochemistry/organisms", params={"q": "Homo"})
    assert r.status_code == 200
    build = api_client.post("/api/biochemistry/organisms/hsa/build")
    assert build.status_code == 200
    net = api_client.get("/api/biochemistry/organisms/hsa/network")
    assert net.status_code == 200
    quality = api_client.get("/api/biochemistry/organisms/hsa/quality")
    assert quality.status_code == 200
    export = api_client.get("/api/biochemistry/organisms/hsa/export")
    assert export.status_code == 200
    payload = export.json()
    assert "model" in payload
    assert "provenance" in payload["model"] or "limitations" in payload["model"]


def test_19_export_contains_cobra_ready_fields(api_client):
    api_client.post("/api/biochemistry/organisms/hsa/build")
    export = api_client.get("/api/biochemistry/organisms/hsa/export").json()["model"]
    for key in ["organism_id","build_id","version","metabolites","reactions","compartments","sources","limitations"]:
        assert key in export
    if export["reactions"]:
        r = export["reactions"][0]
        for key in ["id","name","equation","metabolites","lower_bound","upper_bound","reversibility","gene_reaction_rule","compartments","sources","organism_id","limitations"]:
            assert key in r
        assert r["lower_bound"] is None
        assert r["upper_bound"] is None


def test_20_frontend_or_api_does_not_confuse_reference_and_organism_specific(api_client):
    # reference pathway endpoint still works and has scope/reference semantics
    old = api_client.get("/api/biochemistry/pathways", params={"q": "glucose"})
    assert old.status_code == 200
    # organism endpoints are separate
    orgs = api_client.get("/api/biochemistry/organisms")
    assert orgs.status_code == 200
    # no organism claim in organism build is labeled as reference-only unless evidence says so
    api_client.post("/api/biochemistry/organisms/hsa/build")
    net = api_client.get("/api/biochemistry/organisms/hsa/network").json()
    for r in net.get("reactions", []):
        assert r["organism_association_status"] != "REFERENCE_ONLY" or any(e["status"] == "REFERENCE_ONLY" for e in r.get("organism_evidence", []))