"""Shared pytest fixtures, including fully offline biochemistry sources."""
from __future__ import annotations

import json
from pathlib import Path

import httpx
import pytest
from sqlalchemy import create_engine
from sqlalchemy.orm import sessionmaker

FIXTURES = Path(__file__).parent / "fixtures" / "biochemistry"


@pytest.fixture()
def biochem_offline_sources(monkeypatch):
    """Build adapters backed by real downloaded responses, never by network."""

    from biochemistry.databases import (
        ADAPTERS,
        ChEBIAdapter,
        KEGGAdapter,
        RheaAdapter,
        UniProtAdapter,
        set_session_factory,
    )
    from biochemistry.databases import base as adapter_base

    engine = create_engine(
        "sqlite://", connect_args={"check_same_thread": False}
    )
    adapter_base.Base.metadata.create_all(bind=engine)
    session_factory = sessionmaker(bind=engine)
    set_session_factory(session_factory)
    adapter_base._failures.clear()
    monkeypatch.delenv("BIOCHEM_OFFLINE", raising=False)
    monkeypatch.delenv("BIOCHEM_SOURCES", raising=False)

    responses = {}

    def text(name):
        return (FIXTURES / name).read_text(encoding="utf-8")

    def js(name):
        return json.loads(text(name))

    kegg_files = {
        "/find/compound/glucose": "kegg_find_compound_glucose.txt",
        "/get/cpd:C00031": "kegg_compound_C00031.txt",
        "/get/cpd:C00267": "kegg_compound_C00267.txt",
        "/get/cpd:C00221": "kegg_compound_C00221.txt",
        "/get/cpd:C00002": "kegg_compound_C00002.txt",
        "/get/cpd:C00008": "kegg_compound_C00008.txt",
        "/get/cpd:C00668": "kegg_compound_C00668.txt",
        "/get/cpd:C00020": "kegg_compound_C00020.txt",
        "/get/cpd:C00404": "kegg_compound_C00404.txt",
        "/link/pathway/cpd:C00031": "kegg_link_pathway_C00031.txt",
        "/get/path:map00010": "kegg_pathway_map00010.txt",
        "/link/module/path:map00010": "kegg_link_module_map00010.txt",
        "/get/md:M00001": "kegg_module_M00001.txt",
        "/get/md:M00002": "kegg_module_M00002.txt",
        "/get/md:M00003": "kegg_module_M00003.txt",
        "/get/md:M00307": "kegg_module_M00307.txt",
        "/get/rn:R01786": "kegg_reaction_R01786.txt",
        "/get/rn:R02189": "kegg_reaction_R02189.txt",
        "/get/rn:R09085": "kegg_reaction_R09085.txt",
        "/get/rn:R00307": "kegg_reaction_R00307.txt",
        "/get/cpd:C22502": "kegg_compound_C22502.txt",
        "/list/organism": "kegg_list_organism.txt",
        "/list/pathway/hsa": "kegg_list_pathway_hsa.txt",
        "/link/hsa/hsa00010": "kegg_link_hsa_hsa00010.txt",
        "/link/reaction/hsa:3098": "kegg_link_reaction_hsa3098.txt",
        "/link/enzyme/hsa:3098": "kegg_link_enzyme_hsa3098.txt",
        "/link/reaction/hsa:2645": "kegg_link_reaction_hsa2645.txt",
        "/link/enzyme/hsa:2645": "kegg_link_enzyme_hsa2645.txt",
    }
    for path, filename in kegg_files.items():
        responses[("KEGG", path)] = text(filename)

    responses[("UniProt", "/uniprotkb/P19367")] = js("uniprot_P19367.json")
    responses[("UniProt", "/uniprotkb/search")] = js(
        "uniprot_search_ec_2.7.1.1.json"
    )
    responses[("ChEBI", "/compound/17234/")] = js("chebi_17234.json")
    for chebi_id in (
        "15378", "15422", "16761", "17665", "17925", "229467",
        "30616", "37720", "4194", "456216",
    ):
        responses[("ChEBI", f"/compound/{chebi_id}/")] = js(
            f"chebi_{chebi_id}.json"
        )
    responses[("Rhea", "/sparql")] = js("rhea_22741.json")
    responses[("Rhea", "/sparql/28549")] = js("rhea_28549.json")
    responses[("Rhea", "/sparql/participants")] = js(
        "rhea_22740_participants.json"
    )
    responses[("Rhea", "/sparql/28549/participants")] = js(
        "rhea_28549_participants.json"
    )
    tsvs = {
        "rhea2ec.tsv": "rhea2ec.tsv",
        "rhea-directions.tsv": "rhea-directions.tsv",
        "rhea-chebi-smiles.tsv": "rhea-chebi-smiles.tsv",
        "chebiId_name.tsv": "chebiId_name.tsv",
    }
    for filename, fixture in tsvs.items():
        responses[("Rhea", filename)] = text(fixture)

    def handler(request: httpx.Request) -> httpx.Response:
        url = request.url
        if url.host == "rest.kegg.jp":
            key = ("KEGG", url.path)
        elif url.host == "rest.uniprot.org":
            key = ("UniProt", url.path)
        elif url.host == "www.ebi.ac.uk":
            key = ("ChEBI", url.path.replace("/chebi/backend/api/public", ""))
        elif url.host == "sparql.rhea-db.org":
            decoded = request.url.params.get("query") or request.content.decode(
                "utf-8", "replace"
            )
            if "28549" in decoded:
                key = (
                    ("Rhea", "/sparql/28549/participants")
                    if "substratesOrProducts" in decoded
                    else ("Rhea", "/sparql/28549")
                )
            elif "substratesOrProducts" in decoded:
                key = ("Rhea", "/sparql/participants")
            else:
                key = ("Rhea", url.path)
        elif url.host == "ftp.expasy.org":
            key = ("Rhea", url.path.rsplit("/", 1)[-1])
        else:
            raise AssertionError(f"unexpected offline request: {url}")
        if key not in responses:
            raise AssertionError(f"missing offline fixture for {key} ({url})")
        payload = responses[key]
        return httpx.Response(
            200,
            text=payload if isinstance(payload, str) else json.dumps(payload),
            headers={"content-type": "application/json"},
        )

    client = httpx.Client(transport=httpx.MockTransport(handler))
    adapters = {
        "KEGG": KEGGAdapter(client),
        "Rhea": RheaAdapter(client),
        "UniProt": UniProtAdapter(client),
        "ChEBI": ChEBIAdapter(client),
    }
    try:
        yield adapters
    finally:
        for adapter in adapters.values():
            adapter.close()
        client.close()
        set_session_factory(None)
        adapter_base._failures.clear()
        engine.dispose()
