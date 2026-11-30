"""Offline benchmark for the biochemistry module.

Run from the repository root:

    /tmp/opencode/venv/bin/python benchmarks/biochemistry_benchmark.py

All HTTP is served from tests/fixtures/biochemistry through MockTransport, so
"transport" below is the fixture handler, not the public internet.  The goal is
to separate local work (RDKit, parsing, NetworkX, SVG) from request overhead.
"""
from __future__ import annotations

import json
import sys
import time
from collections import defaultdict
from contextlib import contextmanager
from pathlib import Path
from typing import Any, Callable, Dict

import httpx
from sqlalchemy import create_engine
from sqlalchemy.orm import sessionmaker

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from biochemistry import balance as balance_module
from biochemistry import network as network_module
from biochemistry import pathways as pathways_module
from biochemistry import reactions as reactions_module
from biochemistry import router as router_module
from biochemistry import structures as structures_module
from biochemistry import visualization as visualization_module
from biochemistry.databases import ADAPTERS, set_session_factory
from biochemistry.databases import base as adapter_base
from biochemistry.models import (
    BiochemicalReaction,
    EquationDirection,
    PathwayRecord,
    PhysiologicalDirection,
    Provenance,
    SourceName,
)
from biochemistry.network import DirectionMode
from biochemistry.organism_network import OrganismNetworkService
from biochemistry.organism_store import OrganismStore
from biochemistry.router import _store_analysis, analysis_snapshot
from biochemistry.structures import identify

FIXTURES = ROOT / "tests" / "fixtures" / "biochemistry"


class Stats:
    def __init__(self) -> None:
        self.values: Dict[str, list] = defaultdict(lambda: [0.0, 0])

    def add(self, bucket: str, seconds: float) -> None:
        self.values[bucket][0] += seconds
        self.values[bucket][1] += 1

    def report(self, title: str) -> None:
        print(title)
        for bucket, (seconds, calls) in sorted(self.values.items()):
            print(f"  {bucket}: {seconds:.4f}s total, {calls} calls")
        print("  NOTE: transport time is included in the callable buckets.")


def _fixtures(stats: Stats | None = None) -> httpx.Client:
    def text(name: str) -> str:
        return (FIXTURES / name).read_text(encoding="utf-8")

    def js(name: str) -> Any:
        return json.loads(text(name))

    responses: Dict[Any, Any] = {}
    kegg = {
        "/find/compound/glucose": "kegg_find_compound_glucose.txt",
        "/get/cpd:C00031": "kegg_compound_C00031.txt",
        "/get/cpd:C00267": "kegg_compound_C00267.txt",
        "/get/cpd:C00221": "kegg_compound_C00221.txt",
        "/get/cpd:C22502": "kegg_compound_C22502.txt",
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
        "/get/rn:R00307": "kegg_reaction_R00307.txt",
        "/get/rn:R01786": "kegg_reaction_R01786.txt",
        "/get/rn:R02189": "kegg_reaction_R02189.txt",
        "/get/rn:R09085": "kegg_reaction_R09085.txt",
    }
    for path, filename in kegg.items():
        responses[("KEGG", path)] = text(filename)

    responses[("UniProt", "/uniprotkb/P19367")] = js("uniprot_P19367.json")
    responses[("UniProt", "/uniprotkb/search")] = js(
        "uniprot_search_ec_2.7.1.1.json"
    )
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
    for filename in (
        "rhea2ec.tsv",
        "rhea-directions.tsv",
        "rhea-chebi-smiles.tsv",
        "chebiId_name.tsv",
    ):
        responses[("Rhea", filename)] = text(filename)

    def handler(request: httpx.Request) -> httpx.Response:
        started = time.perf_counter()
        try:
            url = request.url
            if url.host == "rest.kegg.jp":
                key = ("KEGG", url.path)
            elif url.host == "rest.uniprot.org":
                key = ("UniProt", url.path)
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
            elif url.host == "www.ebi.ac.uk":
                key = ("ChEBI", url.path)
            else:
                raise AssertionError(f"unexpected request: {url}")
            if key not in responses:
                raise AssertionError(f"missing fixture: {key}")
            payload = responses[key]
            return httpx.Response(
                200,
                text=payload if isinstance(payload, str) else json.dumps(payload),
                headers={"content-type": "application/json"},
            )
        finally:
            if stats is not None:
                stats.add("transport", time.perf_counter() - started)

    return httpx.Client(transport=httpx.MockTransport(handler))


def measured(label: str, fn: Callable[..., Any]) -> Any:
    started = time.perf_counter()
    value = fn()
    print(f"{label}: {time.perf_counter() - started:.4f}s")
    return value


@contextmanager
def timed(module: Any, name: str, stats: Stats, bucket: str):
    original = getattr(module, name)

    def wrapper(*args: Any, **kwargs: Any) -> Any:
        started = time.perf_counter()
        try:
            return original(*args, **kwargs)
        finally:
            stats.add(bucket, time.perf_counter() - started)

    setattr(module, name, wrapper)
    try:
        yield
    finally:
        setattr(module, name, original)


def _synthetic_pathway(size: int) -> PathwayRecord:
    """Explicitly artificial scalable graph; never presented as biochemistry."""

    from datetime import datetime, timezone

    reactions = []
    for index in range(size):
        identifier = f"SYN{index:04d}"
        reaction = BiochemicalReaction(
            id=identifier,
            source=SourceName.KEGG,
            name=identifier,
            equation=f"M{index:04d} <=> M{index + 1:04d}",
            equation_direction=EquationDirection.BIDIRECTIONAL,
            physiological_direction=PhysiologicalDirection.UNKNOWN,
            limitations=["artificial benchmark graph"],
            provenance=[
                Provenance(
                    source=SourceName.KEGG,
                    record_id=identifier,
                    url="https://example.invalid/synthetic",
                    field="EQUATION",
                    claim=f"M{index:04d} <=> M{index + 1:04d}",
                    method="artificial benchmark graph",
                    retrieved_at=datetime.now(timezone.utc),
                )
            ],
        )
        reactions.append(reaction)
    return PathwayRecord(
        id="SYNTHETIC",
        name="artificial benchmark graph",
        source=SourceName.KEGG,
        reactions=reactions,
    )


def main() -> None:
    engine = create_engine("sqlite://", connect_args={"check_same_thread": False})
    adapter_base.Base.metadata.create_all(bind=engine)
    set_session_factory(sessionmaker(bind=engine))
    adapter_base._failures.clear()
    stats = Stats()
    client = _fixtures(stats)
    adapters = {name: cls(client) for name, cls in ADAPTERS.items()}
    rhea = adapters["Rhea"]
    key = "UYJVBSQSVQHGLO-UHFFFAOYSA-N"

    print("Stage 3.0/3.1/3.2 offline benchmark (fixture transport)")
    measured("cold inchikey index", lambda: rhea.match_chebi_by_inchikey(key))
    measured("warm inchikey index", lambda: rhea.match_chebi_by_inchikey(key))
    measured("name lookup", lambda: rhea.find_chebi_by_name("glucose"))

    with (
        timed(structures_module, "describe_mol", stats, "rdkit/descriptors"),
        timed(reactions_module, "parse_equation_detailed", stats, "equation parsing"),
        timed(pathways_module, "_order_reactions", stats, "graph ordering"),
        timed(visualization_module, "render_pathway_svg", stats, "svg rendering"),
        timed(balance_module, "balance_reaction", stats, "balance verification"),
        timed(network_module, "build_network", stats, "network build"),
        timed(network_module, "connected_components", stats, "component search"),
        timed(network_module, "find_cycles", stats, "cycle search"),
        timed(network_module, "find_routes", stats, "route search"),
        timed(network_module, "find_dead_ends", stats, "dead-end analysis"),
        timed(network_module, "network_stats", stats, "network statistics"),
        timed(visualization_module, "render_network_svg", stats, "network svg"),
    ):
        compound = measured("identification", lambda: identify("glucose", adapters))
        records = measured(
            "pathway discovery",
            lambda: pathways_module.find_pathways(
                compound, adapters, max_pathways=1
            )[0],
        )
        rendered = measured(
            "SVG render", lambda: visualization_module.render_pathways(records)
        )
        analysis_id = _store_analysis(
            {"pathways": rendered, "sources": [], "limitations": []}
        )
        measured(
            "reaction details snapshot",
            lambda: analysis_snapshot(analysis_id, kind="reaction", id="R01786"),
        )
        measured(
            "balance KEGG R00307",
            lambda: balance_module.balance_reaction("R00307", adapters),
        )
        measured(
            "balance Rhea RHEA:28549",
            lambda: balance_module.balance_reaction("RHEA:28549", adapters),
        )

        network = measured(
            "network build (real fixtures)",
            lambda: network_module.build_network(
                records, adapters=adapters, verify_balance=True
            ),
        )
        measured(
            "components (real fixtures)",
            lambda: network_module.connected_components(network),
        )
        measured(
            "cycles (real fixtures)",
            lambda: network_module.find_cycles(network, max_length=6),
        )
        measured(
            "routes C00267 -> C00668 (real fixtures)",
            lambda: network_module.find_routes(
                network, "C00267", "C00668", max_length=2, max_routes=10
            ),
        )
        measured(
            "dead ends (real fixtures)",
            lambda: network_module.find_dead_ends(network),
        )
        measured(
            "network stats (real fixtures)",
            lambda: network_module.network_stats(network),
        )
        svg_data = network_module.network_visualization_data(
            network,
            cycle_reactions=["R01786"],
            dead_end_metabolites=["C00668"],
        )
        measured(
            "network SVG (real fixtures)",
            lambda: visualization_module.render_network_svg(svg_data),
        )

        router_module._analyses.clear()
        router_module._network_cache.clear()
        router_module._source_cache.clear()
        router_module.set_adapters(adapters)
        measured(
            "network request cold (source+graph cache)",
            lambda: router_module._get_network(
                "glucose",
                None,
                adapters,
                DirectionMode.REVERSIBLE,
                80,
                True,
            ),
        )
        measured(
            "network request warm (source+graph cache)",
            lambda: router_module._get_network(
                "glucose",
                None,
                adapters,
                DirectionMode.REVERSIBLE,
                80,
                True,
            ),
        )

        # Stage 3.3 organism build/export benchmark (offline fixtures)
        organism_store = OrganismStore()
        organism_store.ensure_schema()
        organism_service = OrganismNetworkService(organism_store)
        organism_service.store.upsert_organism({
            "organism_id": "hsa",
            "scientific_name": "Homo sapiens (human)",
            "taxonomy_id": 9606,
            "kegg_organism_code": "hsa",
            "source": "KEGG",
            "url": "https://www.kegg.jp/entry/gn:T01001",
            "provenance": [],
            "limitations": [],
        })
        measured(
            "organism build hsa (fixtures)",
            lambda: organism_service.build("hsa", adapters, max_pathways=2, max_genes_per_pathway=10, max_reactions=20),
        )
        measured(
            "organism rebuild hsa no-dup (fixtures)",
            lambda: organism_service.build("hsa", adapters, max_pathways=2, max_genes_per_pathway=10, max_reactions=20),
        )
        measured(
            "organism network filtered query",
            lambda: organism_store.get_reactions("hsa", evidence_status="DIRECT_ORGANISM_ANNOTATION", limit=200),
        )
        measured(
            "organism export cobra-ready",
            lambda: organism_service.export("hsa"),
        )
        router_module.set_adapters(None)

        synthetic = _synthetic_pathway(120)
        synthetic_network = measured(
            "network build (synthetic 120 reactions)",
            lambda: network_module.build_network(
                [synthetic], verify_balance=False, max_reactions=200
            ),
        )
        measured(
            "components (synthetic)",
            lambda: network_module.connected_components(synthetic_network),
        )
        measured(
            "cycles (synthetic, bounded)",
            lambda: network_module.find_cycles(
                synthetic_network, max_cycles=20, max_length=6
            ),
        )
        measured(
            "routes (synthetic, bounded)",
            lambda: network_module.find_routes(
                synthetic_network,
                "M0000",
                "M0008",
                max_length=8,
                max_routes=5,
            ),
        )
        measured(
            "dead ends (synthetic)",
            lambda: network_module.find_dead_ends(synthetic_network),
        )

    stats.report("Phase split during the operations above")

    for adapter in adapters.values():
        adapter.close()
    client.close()
    set_session_factory(None)
    engine.dispose()


if __name__ == "__main__":
    main()
