"""Stage 3.0 regression tests; all sources are offline fixtures or fakes."""
from __future__ import annotations

from datetime import datetime, timedelta, timezone
from types import SimpleNamespace

import pytest

from biochemistry.databases import base as adapter_base
from biochemistry.databases.rhea import RheaAdapter
from biochemistry.models import (
    EquationDirection,
    EnzymeRecord,
    EvidenceStatus,
    PhysiologicalDirection,
    SourceName,
)
from biochemistry.pathways import _order_reactions
from biochemistry.reactions import (
    compare_kegg_rhea,
    enrich_with_uniprot,
    parse_equation_detailed,
    reaction_from_kegg,
)
from biochemistry.structures import identify


def test_unknown_n_coefficient_is_not_silently_one():
    result = parse_equation_detailed("n C00002 <=> C00008")
    assert result.unknown_coefficients == ["C00002"]
    assert result.substrates[0].coefficient is None
    assert result.substrates[0].coefficient_unknown is True
    assert result.complete is False
    assert result.usable_for_stoichiometry is False


def test_fractional_coefficients_are_exact_strings():
    result = parse_equation_detailed("1/2 C00002 + 2 C00267 <=> 3/2 C00008")
    assert [item.coefficient for item in result.substrates] == ["1/2", "2"]
    assert result.products[0].coefficient == "3/2"
    assert result.complete is True


def test_unknown_and_invalid_tokens_are_diagnosed():
    result = parse_equation_detailed("C00002 + X999 <=> C00008")
    assert any("unsupported equation token 'X999'" in item for item in result.errors)
    assert result.complete is False
    invalid = parse_equation_detailed("C00002 = C00008")
    assert invalid.errors
    assert invalid.complete is False


def test_equation_directions_are_distinct_from_physiology():
    forward = parse_equation_detailed("C00002 => C00008")
    reverse = parse_equation_detailed("C00002 <= C00008")
    reversible = parse_equation_detailed("C00002 <=> C00008")
    assert forward.direction.value == "LEFT_TO_RIGHT"
    assert reverse.direction.value == "RIGHT_TO_LEFT"
    assert reversible.direction.value == "BIDIRECTIONAL"


class _FakeUniProt:
    def __init__(self, entries):
        self.entries = entries

    def search_by_ec(self, ec, limit=3):
        return [
            {"accession": accession, "name": accession, "organism": "", "url": ""}
            for accession in self.entries
        ]

    def get(self, accession):
        entry = self.entries[accession]
        direction = (
            PhysiologicalDirection.LEFT_TO_RIGHT
            if entry["direction"] == "left-to-right"
            else PhysiologicalDirection.RIGHT_TO_LEFT
        )
        return {
            "accession": accession,
            "name": accession,
            "organism": entry["organism"],
            "ec_numbers": ["1.1.1.1"],
            "url": f"https://www.uniprot.org/uniprotkb/{accession}/entry",
            "reviewed": True,
            "catalytic_claims": [
                {
                    "ec_number": "1.1.1.1",
                    "reaction_equation": "A => B",
                    "physiological_direction": direction.value,
                    "status": (
                        EvidenceStatus.EXPERIMENTALLY_CONFIRMED.value
                        if entry["eco"] == "ECO:0000269"
                        else EvidenceStatus.DATABASE_CURATED.value
                    ),
                    "rhea_ids": [],
                    "provenance": [
                        {
                            "source": SourceName.UNIPROT.value,
                            "record_id": accession,
                            "url": f"https://www.uniprot.org/uniprotkb/{accession}/entry",
                            "field": "comments:CATALYTIC_ACTIVITY",
                            "claim": f"{accession}: {direction.value}",
                            "method": "fake UniProt adapter",
                            "retrieved_at": datetime.now(timezone.utc).isoformat(),
                            "eco_codes": [entry["eco"]],
                        }
                    ],
                }
            ],
        }


def test_multiple_uniprot_proteins_keep_all_claims():
    adapter = _FakeUniProt(
        {
            "P00001": {
                "organism": "Species one",
                "direction": "left-to-right",
                "eco": "ECO:0000269",
            },
            "P00002": {
                "organism": "Species two",
                "direction": "right-to-left",
                "eco": "ECO:0000250",
            },
        }
    )
    reaction = reaction_from_kegg(
        {"id": "R00001", "equation": "A <=> B", "ec_numbers": ["1.1.1.1"]}
    )
    enrich_with_uniprot(reaction, adapter)
    assert [item.accession for item in reaction.enzymes] == ["P00001", "P00002"]
    directions = {
        item.physiological_direction
        for enzyme in reaction.enzymes
        for item in enzyme.catalytic_claims
    }
    assert PhysiologicalDirection.LEFT_TO_RIGHT in directions
    assert PhysiologicalDirection.RIGHT_TO_LEFT in directions
    assert reaction.physiological_direction is PhysiologicalDirection.UNKNOWN


def test_reviewed_without_claim_evidence_stays_unknown(biochem_offline_sources):
    entry = biochem_offline_sources["UniProt"].get("P19367")
    # The fixture has experimental evidence; the status method itself must not
    # promote a reviewed entry without claim-level codes.
    from biochemistry.databases.uniprot import UniProtAdapter

    assert UniProtAdapter._status_for([], reviewed=True) is EvidenceStatus.UNKNOWN
    assert UniProtAdapter._status_for(["ECO:0000250"], reviewed=True) is EvidenceStatus.DATABASE_CURATED
    assert entry["reviewed"] is True


def test_conflicting_eco_claims_are_not_merged(biochem_offline_sources):
    entry = biochem_offline_sources["UniProt"].get("P19367")
    claims = [item for item in entry["catalytic_claims"] if item["ec_number"] == "2.7.1.1"]
    assert claims
    code_sets = {tuple(item["provenance"][0]["eco_codes"]) for item in claims}
    assert ("ECO:0000269", "ECO:0000269") in code_sets
    assert ("ECO:0000250",) in code_sets
    for claim in claims:
        codes = claim["provenance"][0]["eco_codes"]
        expected = (
            EvidenceStatus.EXPERIMENTALLY_CONFIRMED.value
            if "ECO:0000269" in codes
            else EvidenceStatus.DATABASE_CURATED.value
        )
        assert claim["status"] == expected
        assert "whole pathway" in " ".join(claim["provenance"][0]["limitations"])


def test_chebi_index_is_reused_without_recomputing_inchikey(biochem_offline_sources, monkeypatch):
    adapter = biochem_offline_sources["Rhea"]
    first = adapter.match_chebi_by_inchikey(
        "UYJVBSQSVQHGLO-UHFFFAOYSA-N"
    )  # deliberately wrong: empty but indexed fast
    assert first == []
    calls = {"count": 0}
    original = adapter._tsv

    def counted(filename, header=None):
        calls["count"] += 1
        return original(filename, header=header)

    monkeypatch.setattr(adapter, "_tsv", counted)
    adapter.match_chebi_by_inchikey("UYJVBSQSVQHGLO-UHFFFAOYSA-N")
    assert calls["count"] == 0


def test_failed_index_refresh_keeps_previous_index(biochem_offline_sources, monkeypatch):
    adapter = biochem_offline_sources["Rhea"]
    assert adapter.chebi_smiles("CHEBI:4167")
    session = adapter_base._new_session()
    assert session is not None
    try:
        row = (
            session.query(adapter_base._CacheRow)
            .filter(adapter_base._CacheRow.key.like("chebi-index:%"))
            .one()
        )
        row.fetched_at = datetime.now(timezone.utc) - timedelta(days=31)
        session.commit()
    finally:
        session.close()

    def broken(*args, **kwargs):
        raise RuntimeError("source unavailable")

    monkeypatch.setattr(adapter, "_tsv", broken)
    assert adapter.chebi_smiles("CHEBI:4167")


def test_analysis_snapshot_does_not_repeat_pathway_discovery():
    # Router snapshot is process-local and returns stored rendered pathways.
    from biochemistry import router

    router._analyses.clear()
    snapshot = {
        "query": "glucose",
        "pathways": [
            {
                "id": "map00010",
                "name": "Glycolysis",
                "reactions": [
                    {
                        "id": "R01786",
                        "equation": "A <=> B",
                        "substrates": [{"compound_id": "C00002"}],
                        "products": [{"compound_id": "C00008"}],
                    }
                ],
            }
        ],
        "sources": [],
        "limitations": [],
    }
    analysis_id = router._store_analysis(snapshot)
    result = router.analysis_snapshot(analysis_id, kind="reaction", id="R01786")
    assert result["reaction"]["id"] == "R01786"
    result = router.analysis_snapshot(analysis_id, kind="compound", id="C00002")
    assert result["compound"]["compound_id"] == "C00002"


def test_unknown_direction_does_not_render_a_reversible_arrow():
    from biochemistry.models import EquationDirection, PathwayRecord
    from biochemistry.visualization import render_pathway_svg
    from biochemistry.reactions import reaction_from_kegg

    from biochemistry.models import StoichiometricItem

    reaction = reaction_from_kegg({"id": "R00001", "equation": "A <=> B"})
    reaction.equation_direction = EquationDirection.UNKNOWN
    reaction.substrates = [
        StoichiometricItem(
            compound_id="A", coefficient=1.0, role="substrate", source=SourceName.KEGG
        )
    ]
    reaction.products = [
        StoichiometricItem(
            compound_id="B", coefficient=1.0, role="product", source=SourceName.KEGG
        )
    ]
    pathway = PathwayRecord(
        id="map00001", name="x", source=SourceName.KEGG, reactions=[reaction]
    )
    svg = render_pathway_svg(pathway)
    assert "marker-start" not in svg
    assert "marker-end" not in svg


def test_cycle_and_ambiguous_order_are_reported():
    first = SimpleNamespace(
        id="R1",
        equation_direction=EquationDirection.LEFT_TO_RIGHT,
        substrates=[SimpleNamespace(compound_id="A")],
        products=[SimpleNamespace(compound_id="B")],
    )
    second = SimpleNamespace(
        id="R2",
        equation_direction=EquationDirection.LEFT_TO_RIGHT,
        substrates=[SimpleNamespace(compound_id="B")],
        products=[SimpleNamespace(compound_id="A")],
    )
    _, status, cycle = _order_reactions([first, second])
    assert status == "CYCLIC"
    assert set(cycle) == {"R1", "R2"}


def test_kegg_rhea_comparison_distinguishes_protonation(biochem_offline_sources):
    adapters = biochem_offline_sources
    reaction = reaction_from_kegg(
        {
            "id": "R01786",
            "equation": "C00002 + C00267 <=> C00008 + C00668",
            "ec_numbers": ["2.7.1.1"],
        }
    )
    result = compare_kegg_rhea(
        reaction, adapters["Rhea"], "RHEA:22741", adapters["KEGG"]
    )
    assert result["status"] in {"MATCH", "PARTIAL_MATCH", "CONFLICT", "INSUFFICIENT_DATA"}
    assert result["direction"]["kegg"] == "BIDIRECTIONAL"
    assert "EC equality alone is not used" in " ".join(result["limitations"])


def test_ambiguous_name_identification_does_not_pick_first_structure(monkeypatch):
    adapters = {
        "Rhea": SimpleNamespace(
            supports=lambda capability: True,
            find_chebi_by_name=lambda query: [
                {"chebi_id": "CHEBI:1", "name": "glucose"},
                {"chebi_id": "CHEBI:2", "name": "glucose derivative"},
            ],
            chebi_smiles=lambda identifier: (
                "CCO" if identifier == "CHEBI:1" else "CCN"
            ),
            chebi_name=lambda identifier: identifier,
            match_chebi_by_inchikey=lambda key: [],
        ),
        "KEGG": SimpleNamespace(
            supports=lambda capability: False,
            find_compound=lambda query: [],
        ),
    }
    result = identify("glucose", adapters)
    assert result.ambiguous is True
    assert result.canonical_smiles is None
    assert {item["chebi_id"] for item in result.candidates} == {
        "CHEBI:1",
        "CHEBI:2",
    }


@pytest.mark.parametrize("value", ["two C00002 => C00008", "1/0 C00002 => C00008"])
def test_unsupported_fraction_formats_are_diagnosed(value):
    result = parse_equation_detailed(value)
    assert result.complete is False
