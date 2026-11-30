"""Offline tests for the curated biochemistry subsystem."""
from __future__ import annotations

import pytest

from biochemistry.models import (
    Capability,
    EquationDirection,
    EvidenceStatus,
    PhysiologicalDirection,
    SOURCE_CAPABILITIES,
    SourceName,
)
from biochemistry.databases import SourceUnavailable, sources_status
from biochemistry.databases.base import CacheResult, set_session_factory
from biochemistry.pathways import find_pathways
from biochemistry.reactions import (
    enrich_with_rhea,
    enrich_with_uniprot,
    equation_direction,
    parse_equation,
    reaction_from_kegg,
    target_role,
)
from biochemistry.structures import identify
from tests.conftest import FIXTURES


def test_capabilities_are_source_specific():
    assert SOURCE_CAPABILITIES[SourceName.KEGG] == frozenset(
        {Capability.COMPOUNDS, Capability.REACTIONS, Capability.PATHWAYS}
    )
    assert Capability.PROTEINS not in SOURCE_CAPABILITIES[SourceName.KEGG]
    assert Capability.REACTIONS not in SOURCE_CAPABILITIES[SourceName.UNIPROT]
    assert Capability.PATHWAYS not in SOURCE_CAPABILITIES[SourceName.RHEA]
    assert SOURCE_CAPABILITIES[SourceName.CHEBI] == frozenset(
        {Capability.COMPOUNDS, Capability.CLASSIFICATION}
    )
    assert EvidenceStatus.IDENTIFIED != EvidenceStatus.MODEL_PREDICTED


def test_offline_adapter_status_does_not_make_requests(biochem_offline_sources, monkeypatch):
    statuses = {item.source: item for item in sources_status()}
    assert all(status.enabled for status in statuses.values())
    monkeypatch.setenv("BIOCHEM_OFFLINE", "1")
    assert all(not status.enabled for status in sources_status())


def test_disabled_source_raises_instead_of_returning_data(biochem_offline_sources, monkeypatch):
    kegg = biochem_offline_sources["KEGG"]
    monkeypatch.setenv("BIOCHEM_OFFLINE", "1")
    with pytest.raises(SourceUnavailable):
        kegg.find_compound("glucose")


def test_kegg_compound_and_module_parsing(biochem_offline_sources):
    kegg = biochem_offline_sources["KEGG"]
    compound = kegg.get_compound("C00031")
    assert compound["id"] == "C00031"
    assert "C00267" in compound["related_ids"]
    assert any(item["id"] == "map00010" for item in compound["pathways"])

    hits = kegg.find_compound("glucose")
    assert any(hit["id"] == "C00031" for hit in hits)

    module = kegg.get_module("M00001")
    assert "glucose => pyruvate" in module["name"]
    assert module["reactions"][0]["reaction_ids"] == ["R01786"]
    assert "2.7.1.1" in module["reactions"][0]["ec_numbers"]
    assert module["complete_organisms"][0]["code"] == "hsa"


def test_rhea_direction_variants_are_equation_only(biochem_offline_sources):
    rhea = biochem_offline_sources["Rhea"]
    assert rhea.direction("RHEA:22741").value == "LEFT_TO_RIGHT"
    assert rhea.direction("RHEA:22742").value == "RIGHT_TO_LEFT"
    assert rhea.direction("RHEA:22743").value == "BIDIRECTIONAL"
    assert rhea.direction("RHEA:22740").value == "UNKNOWN"
    evidence = rhea.direction_evidence("RHEA:22741")
    assert evidence is not None
    assert "no physiological flux direction" in " ".join(evidence.limitations)
    assert rhea.reaction_ec("RHEA:22740")[0]["ec_number"] == "2.7.1.1"


def test_uniprot_keeps_eco_on_the_specific_claim(biochem_offline_sources):
    uniprot = biochem_offline_sources["UniProt"]
    entry = uniprot.get("P19367")
    assert entry["accession"] == "P19367"
    assert entry["organism"] == "Homo sapiens"
    claim = next(
        claim
        for claim in entry["catalytic_claims"]
        if claim["ec_number"] == "2.7.1.1"
    )
    assert claim["physiological_direction"] == "LEFT_TO_RIGHT"
    assert "RHEA:22741" in claim["rhea_ids"]
    provenance = claim["provenance"][0]
    assert "ECO:0000269" in provenance["eco_codes"]
    assert provenance["url"].startswith("https://www.uniprot.org/uniprotkb/P19367")
    assert "whole pathway" in " ".join(provenance["limitations"])


def test_chebi_classification_is_not_reaction_evidence(biochem_offline_sources):
    chebi = biochem_offline_sources["ChEBI"]
    compound = chebi.get_compound("CHEBI:17234")
    assert compound["id"] == "CHEBI:17234"
    assert compound["name"]
    assert compound["roles"]
    assert all(
        prov.source is SourceName.CHEBI for prov in compound["provenance"]
    )


def test_structure_identity_uses_inchikey_not_model_prediction(biochem_offline_sources):
    adapters = biochem_offline_sources
    smiles = "OC[C@H]1OC(O)[C@H](O)[C@@H](O)[C@@H]1O"
    result = identify(smiles, adapters)
    assert result.query_kind == "smiles"
    assert result.inchikey == "WQZGKKKJIJFFOK-GASJEMHNSA-N"
    assert result.identified
    hit = next(
        hit for hit in result.hits
        if hit.identification_status is EvidenceStatus.IDENTIFIED
    )
    assert hit.record_id == "CHEBI:4167"
    assert hit.match_method == "InChIKey equality"
    assert "structure identity only" in " ".join(hit.limitations)
    assert all(
        hit.identification_status is not EvidenceStatus.MODEL_PREDICTED
        for hit in result.hits
    )


def test_name_query_prefers_the_actual_metabolite(biochem_offline_sources):
    result = identify("glucose", biochem_offline_sources)
    kegg_hit = next(hit for hit in result.hits if hit.source is SourceName.KEGG)
    assert kegg_hit.record_id == "C00031"
    assert kegg_hit.identification_status is EvidenceStatus.UNKNOWN
    assert any("name match is not structure identity" in item for item in kegg_hit.limitations)


def test_equation_parsing_and_target_role():
    substrates, products = parse_equation("C00002 + C00267 <=> C00008 + C00668")
    assert [item.compound_id for item in substrates] == ["C00002", "C00267"]
    assert all(item.role.value == "product" for item in products)
    assert equation_direction("C00002 + C00267 <=> C00008") is EquationDirection.BIDIRECTIONAL
    reaction = reaction_from_kegg(
        {
            "id": "R01786",
            "equation": "C00002 + C00267 <=> C00008 + C00668",
            "ec_numbers": ["2.7.1.1"],
        }
    )
    assert target_role(reaction, "C00267").value == "substrate"
    assert target_role(reaction, "C00668").value == "product"
    assert reaction.physiological_direction.value == "UNKNOWN"


def test_reaction_enrichment_separates_equation_and_physiology(biochem_offline_sources):
    adapters = biochem_offline_sources
    reaction = reaction_from_kegg(
        {
            "id": "R01786",
            "equation": "C00002 + C00267 <=> C00008 + C00668",
            "ec_numbers": ["2.7.1.1"],
        }
    )
    enrich_with_uniprot(reaction, adapters["UniProt"])
    enrich_with_rhea(reaction, adapters["Rhea"])
    assert reaction.enzymes[0].accession == "P19367"
    # A single arbitrary protein cannot define reaction physiology.
    assert reaction.physiological_direction is PhysiologicalDirection.UNKNOWN
    assert reaction.equation_direction.value == "LEFT_TO_RIGHT"
    claim = reaction.enzymes[0].catalytic_claims[0]
    assert claim.physiological_direction is PhysiologicalDirection.LEFT_TO_RIGHT
    claim = reaction.physiological_claims[0]
    assert claim.provenance[0].eco_codes == ["ECO:0000269", "ECO:0000269"]
    assert claim.status is EvidenceStatus.EXPERIMENTALLY_CONFIRMED
    assert any("equation notation only" in item for item in reaction.limitations)
    assert any(
        "protein-specific" in item for item in reaction.limitations
    )


def test_pathway_discovery_uses_curated_references(biochem_offline_sources):
    adapters = biochem_offline_sources
    compound = identify("glucose", adapters)
    pathways, limitations = find_pathways(compound, adapters)
    # Unmocked reference maps are reported as unavailable, never invented.
    assert all("unavailable" in item for item in limitations)
    pathway = next(item for item in pathways if item.id == "map00010")
    assert "Glycolysis" in pathway.name
    assert pathway.direction.value == "degradation"
    assert pathway.target_role.value == "substrate"
    assert {"R01786", "R02189", "R09085"}.issubset(
        {reaction.id for reaction in pathway.reactions}
    )
    assert "C00668" in pathway.intermediates
    assert any(
        claim.status is EvidenceStatus.DATABASE_CURATED
        and "glucose => pyruvate" in claim.claim
        for claim in pathway.direction_claims
    )
    assert any("Homo sapiens" in claim.claim for claim in pathway.organism_claims)
    assert all(
        prov.url.startswith("https://www.kegg.jp/entry/")
        for prov in pathway.provenance
    )
    assert any(
        "organism-independent" in item for item in pathway.limitations
    )
