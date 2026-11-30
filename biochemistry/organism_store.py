"""Persistent SQLite store for organism-specific metabolic networks.

Stage 3.3 requirements:
- organisms, reactions, compounds, participants, protein links, evidence/sources,
  build versions, balance and completeness metadata
- indexes on organism_id, reaction_id, compound_id, EC, Rhea ID
- transactional versioned builds; failed builds do not replace active version
- no duplicate records; rebuildable from source data
"""
from __future__ import annotations

import json
from datetime import datetime, timezone
from typing import Any, Dict, Iterable, List, Optional

from sqlalchemy import (
    Boolean,
    Column,
    DateTime,
    Float,
    ForeignKey,
    Index,
    Integer,
    String,
    Text,
    UniqueConstraint,
    create_engine,
    delete,
    select,
    text,
)
from sqlalchemy.orm import declarative_base, sessionmaker

import database as _database

from .databases import base as adapter_base
from .models import OrganismBuildStatus


StoreBase = declarative_base()


def _utcnow() -> datetime:
    return datetime.now(timezone.utc)


def _dump(value: Any) -> str:
    return json.dumps(value, ensure_ascii=False, default=str)


def _load(value: Optional[str], default: Any) -> Any:
    if value is None or value == "":
        return default
    try:
        return json.loads(value)
    except Exception:
        return default


class OrganismRow(StoreBase):
    __tablename__ = "biochem_organisms"

    organism_id = Column(String(64), primary_key=True)
    scientific_name = Column(String(256), nullable=False, default="")
    taxonomy_id = Column(Integer, nullable=True, index=True)
    kegg_organism_code = Column(String(32), nullable=True, index=True)
    source = Column(String(32), nullable=False, default="KEGG")
    url = Column(Text, nullable=True)
    provenance_json = Column(Text, nullable=False, default="[]")
    limitations_json = Column(Text, nullable=False, default="[]")
    updated_at = Column(DateTime, nullable=False, default=_utcnow)


class OrganismBuildRow(StoreBase):
    __tablename__ = "biochem_organism_builds"
    __table_args__ = (
        UniqueConstraint("organism_id", "version", name="uq_biochem_org_build_version"),
        Index("ix_biochem_org_build_active", "organism_id", "is_active"),
    )

    build_id = Column(String(64), primary_key=True)
    organism_id = Column(String(64), ForeignKey("biochem_organisms.organism_id"), index=True)
    version = Column(Integer, nullable=False)
    status = Column(String(16), nullable=False, index=True)
    is_active = Column(Boolean, nullable=False, default=False)
    started_at = Column(DateTime, nullable=False, default=_utcnow)
    finished_at = Column(DateTime, nullable=True)
    source_versions_json = Column(Text, nullable=False, default="{}")
    parameters_json = Column(Text, nullable=False, default="{}")
    counts_json = Column(Text, nullable=False, default="{}")
    limitations_json = Column(Text, nullable=False, default="[]")
    error = Column(Text, nullable=True)


class OrganismReactionRow(StoreBase):
    __tablename__ = "biochem_organism_reactions"
    __table_args__ = (
        UniqueConstraint(
            "build_id", "reaction_id", name="uq_biochem_org_reaction_build"
        ),
        Index("ix_biochem_org_reaction_org", "organism_id", "reaction_id"),
        Index("ix_biochem_org_reaction_rhea", "rhea_reaction_id"),
        Index("ix_biochem_org_reaction_kegg", "kegg_reaction_id"),
    )

    id = Column(Integer, primary_key=True, autoincrement=True)
    build_id = Column(String(64), ForeignKey("biochem_organism_builds.build_id"), index=True)
    organism_id = Column(String(64), index=True, nullable=False)
    reaction_id = Column(String(128), index=True, nullable=False)
    source = Column(String(32), nullable=False, default="")
    source_record_ids_json = Column(Text, nullable=False, default="{}")
    kegg_reaction_id = Column(String(32), nullable=True)
    rhea_reaction_id = Column(String(32), nullable=True)
    name = Column(Text, nullable=False, default="")
    equation = Column(Text, nullable=False, default="")
    equation_direction = Column(String(32), nullable=False, default="UNKNOWN")
    reversibility = Column(String(32), nullable=False, default="UNKNOWN")
    association_status = Column(String(64), nullable=False, default="UNKNOWN", index=True)
    ec_numbers_json = Column(Text, nullable=False, default="[]")
    evidence_json = Column(Text, nullable=False, default="[]")
    provenance_json = Column(Text, nullable=False, default="[]")
    limitations_json = Column(Text, nullable=False, default="[]")
    balance_json = Column(Text, nullable=False, default="{}")


class OrganismReactionECRow(StoreBase):
    __tablename__ = "biochem_organism_reaction_ec"
    __table_args__ = (
        UniqueConstraint("build_id", "reaction_id", "ec_number", name="uq_biochem_org_ec"),
        Index("ix_biochem_org_ec_lookup", "organism_id", "ec_number"),
    )

    id = Column(Integer, primary_key=True, autoincrement=True)
    build_id = Column(String(64), index=True, nullable=False)
    organism_id = Column(String(64), index=True, nullable=False)
    reaction_id = Column(String(128), index=True, nullable=False)
    ec_number = Column(String(64), index=True, nullable=False)


class OrganismCompoundRow(StoreBase):
    __tablename__ = "biochem_organism_compounds"
    __table_args__ = (
        UniqueConstraint("build_id", "compound_id", name="uq_biochem_org_compound_build"),
        Index("ix_biochem_org_compound_org", "organism_id", "compound_id"),
    )

    id = Column(Integer, primary_key=True, autoincrement=True)
    build_id = Column(String(64), index=True, nullable=False)
    organism_id = Column(String(64), index=True, nullable=False)
    compound_id = Column(String(128), index=True, nullable=False)
    name = Column(Text, nullable=True)
    formula = Column(String(128), nullable=True)
    charge = Column(Integer, nullable=True)
    source_ids_json = Column(Text, nullable=False, default="{}")
    provenance_json = Column(Text, nullable=False, default="[]")
    limitations_json = Column(Text, nullable=False, default="[]")


class OrganismParticipantRow(StoreBase):
    __tablename__ = "biochem_organism_participants"
    __table_args__ = (
        Index("ix_biochem_org_participant_org_rxn", "organism_id", "reaction_id"),
        Index("ix_biochem_org_participant_compound", "organism_id", "compound_id"),
        UniqueConstraint(
            "build_id",
            "reaction_id",
            "compound_id",
            "side",
            "coefficient_text",
            name="uq_biochem_org_participant",
        ),
    )

    id = Column(Integer, primary_key=True, autoincrement=True)
    build_id = Column(String(64), index=True, nullable=False)
    organism_id = Column(String(64), index=True, nullable=False)
    reaction_id = Column(String(128), index=True, nullable=False)
    compound_id = Column(String(128), index=True, nullable=False)
    side = Column(String(16), nullable=False)  # substrate/product
    coefficient = Column(Float, nullable=True)
    coefficient_text = Column(String(64), nullable=False, default="1")
    role = Column(String(32), nullable=False, default="UNKNOWN")
    participant_role = Column(String(32), nullable=False, default="UNKNOWN")
    source = Column(String(32), nullable=False, default="")
    role_evidence_json = Column(Text, nullable=False, default="[]")
    role_provenance_json = Column(Text, nullable=False, default="[]")
    role_limitations_json = Column(Text, nullable=False, default="[]")


class OrganismProteinLinkRow(StoreBase):
    __tablename__ = "biochem_organism_protein_links"
    __table_args__ = (
        Index("ix_biochem_org_protein_org_rxn", "organism_id", "reaction_id"),
        Index("ix_biochem_org_protein_acc", "organism_id", "accession"),
        UniqueConstraint(
            "build_id", "reaction_id", "accession", "claim", name="uq_biochem_org_protein"
        ),
    )

    id = Column(Integer, primary_key=True, autoincrement=True)
    build_id = Column(String(64), index=True, nullable=False)
    organism_id = Column(String(64), index=True, nullable=False)
    reaction_id = Column(String(128), index=True, nullable=False)
    accession = Column(String(64), nullable=False)
    name = Column(Text, nullable=False, default="")
    reviewed = Column(Boolean, nullable=False, default=False)
    ec_numbers_json = Column(Text, nullable=False, default="[]")
    source = Column(String(32), nullable=False, default="UniProt")
    url = Column(Text, nullable=False, default="")
    claim = Column(Text, nullable=False, default="")
    evidence_status = Column(String(32), nullable=False, default="UNKNOWN")
    provenance_json = Column(Text, nullable=False, default="[]")
    limitations_json = Column(Text, nullable=False, default="[]")


class OrganismEvidenceRow(StoreBase):
    __tablename__ = "biochem_organism_evidence"
    __table_args__ = (
        Index("ix_biochem_org_evidence_org_rxn", "organism_id", "reaction_id"),
        Index("ix_biochem_org_evidence_status", "organism_id", "status"),
    )

    id = Column(Integer, primary_key=True, autoincrement=True)
    build_id = Column(String(64), index=True, nullable=False)
    organism_id = Column(String(64), index=True, nullable=False)
    reaction_id = Column(String(128), index=True, nullable=False)
    status = Column(String(64), nullable=False)
    claim = Column(Text, nullable=False, default="")
    evidence_status = Column(String(32), nullable=False, default="UNKNOWN")
    source = Column(String(32), nullable=False, default="")
    record_id = Column(String(128), nullable=False, default="")
    url = Column(Text, nullable=False, default="")
    eco_codes_json = Column(Text, nullable=False, default="[]")
    provenance_json = Column(Text, nullable=False, default="[]")
    limitations_json = Column(Text, nullable=False, default="[]")


class OrganismBuildSourceRow(StoreBase):
    __tablename__ = "biochem_organism_build_sources"
    __table_args__ = (
        UniqueConstraint("build_id", "source_name", name="uq_biochem_org_build_source"),
    )

    id = Column(Integer, primary_key=True, autoincrement=True)
    build_id = Column(String(64), index=True, nullable=False)
    organism_id = Column(String(64), index=True, nullable=False)
    source_name = Column(String(64), nullable=False)
    source_version = Column(Text, nullable=True)
    retrieved_at = Column(DateTime, nullable=True)
    url = Column(Text, nullable=True)
    metadata_json = Column(Text, nullable=False, default="{}")


class OrganismStore:
    def __init__(self, session_factory=None):
        self._session_factory = session_factory
        self._ensured_for = None

    def _factory(self):
        return (
            self._session_factory
            or getattr(adapter_base, "_session_factory", None)
            or getattr(_database, "SessionLocal", None)
        )

    def session(self):
        self.ensure_schema()
        factory = self._factory()
        if factory is not None:
            return factory()
        session = adapter_base._new_session()
        if session is None:
            raise RuntimeError("database session factory is not initialized")
        return session

    def _engine(self):
        factory = self._factory()
        if factory is None:
            return None
        session = factory()
        try:
            return session.get_bind()
        finally:
            session.close()

    def ensure_schema(self) -> None:
        engine = self._engine()
        if engine is None or engine is self._ensured_for:
            return
        StoreBase.metadata.create_all(bind=engine)
        self._ensured_for = engine

    def session(self):
        self.ensure_schema()
        factory = self._factory()
        if factory is not None:
            return factory()
        session = adapter_base._new_session()
        if session is None:
            raise RuntimeError("database session factory is not initialized")
        return session

    # ---- organism registry ----

    def upsert_organism(self, organism: Dict[str, Any]) -> None:
        with self.session() as db:
            row = db.get(OrganismRow, organism["organism_id"])
            if row is None:
                row = OrganismRow(organism_id=organism["organism_id"])
                db.add(row)
            row.scientific_name = organism.get("scientific_name", "") or ""
            row.taxonomy_id = organism.get("taxonomy_id")
            row.kegg_organism_code = organism.get("kegg_organism_code")
            row.source = organism.get("source", "KEGG")
            row.url = organism.get("url")
            row.provenance_json = _dump(organism.get("provenance", []))
            row.limitations_json = _dump(organism.get("limitations", []))
            row.updated_at = _utcnow()
            db.commit()

    def list_organisms(self, limit: int = 200, query: Optional[str] = None) -> List[Dict[str, Any]]:
        with self.session() as db:
            stmt = select(OrganismRow).order_by(OrganismRow.scientific_name, OrganismRow.organism_id)
            if query:
                q = f"%{query.lower()}%"
                stmt = stmt.where(
                    (OrganismRow.organism_id.ilike(q))
                    | (OrganismRow.scientific_name.ilike(q))
                    | (OrganismRow.kegg_organism_code.ilike(q))
                )
            rows = db.execute(stmt.limit(limit)).scalars().all()
            return [self._organism_dict(r) for r in rows]

    def get_organism(self, organism_id: str) -> Optional[Dict[str, Any]]:
        with self.session() as db:
            row = db.get(OrganismRow, organism_id)
            return self._organism_dict(row) if row else None

    def _organism_dict(self, row: OrganismRow) -> Dict[str, Any]:
        return {
            "organism_id": row.organism_id,
            "scientific_name": row.scientific_name,
            "taxonomy_id": row.taxonomy_id,
            "kegg_organism_code": row.kegg_organism_code,
            "source": row.source,
            "url": row.url,
            "provenance": _load(row.provenance_json, []),
            "limitations": _load(row.limitations_json, []),
        }

    # ---- builds ----

    def get_active_build(self, organism_id: str) -> Optional[Dict[str, Any]]:
        with self.session() as db:
            row = db.execute(
                select(OrganismBuildRow)
                .where(
                    OrganismBuildRow.organism_id == organism_id,
                    OrganismBuildRow.is_active.is_(True),
                    OrganismBuildRow.status == OrganismBuildStatus.COMPLETE.value,
                )
                .order_by(OrganismBuildRow.version.desc())
            ).scalars().first()
            return self._build_dict(row) if row else None

    def get_latest_build(self, organism_id: str) -> Optional[Dict[str, Any]]:
        with self.session() as db:
            row = db.execute(
                select(OrganismBuildRow)
                .where(OrganismBuildRow.organism_id == organism_id)
                .order_by(OrganismBuildRow.version.desc())
            ).scalars().first()
            return self._build_dict(row) if row else None

    def start_build(self, organism_id: str, build_id: str, parameters: Dict[str, Any]) -> Dict[str, Any]:
        with self.session() as db:
            org = db.get(OrganismRow, organism_id)
            if org is None:
                raise KeyError(f"unknown organism {organism_id}")
            current = db.execute(
                select(OrganismBuildRow.version)
                .where(OrganismBuildRow.organism_id == organism_id)
                .order_by(OrganismBuildRow.version.desc())
            ).scalars().first()
            version = int(current or 0) + 1
            row = OrganismBuildRow(
                build_id=build_id,
                organism_id=organism_id,
                version=version,
                status=OrganismBuildStatus.BUILDING.value,
                is_active=False,
                started_at=_utcnow(),
                parameters_json=_dump(parameters),
            )
            db.add(row)
            db.commit()
            return self._build_dict(row)

    def finalize_build(
        self,
        build_id: str,
        *,
        status: OrganismBuildStatus,
        counts: Optional[Dict[str, int]] = None,
        source_versions: Optional[Dict[str, Any]] = None,
        limitations: Optional[List[str]] = None,
        error: Optional[str] = None,
    ) -> Dict[str, Any]:
        with self.session() as db:
            row = db.get(OrganismBuildRow, build_id)
            if row is None:
                raise KeyError(f"unknown build {build_id}")
            row.status = status.value
            row.finished_at = _utcnow()
            row.counts_json = _dump(counts or _load(row.counts_json, {}))
            row.source_versions_json = _dump(source_versions or _load(row.source_versions_json, {}))
            row.limitations_json = _dump(limitations or _load(row.limitations_json, []))
            row.error = error
            if status == OrganismBuildStatus.COMPLETE:
                # deactivate previous active builds for organism
                db.execute(
                    text(
                        "UPDATE biochem_organism_builds SET is_active = 0 "
                        "WHERE organism_id = :org AND build_id != :bid"
                    ),
                    {"org": row.organism_id, "bid": build_id},
                )
                row.is_active = True
            db.commit()
            return self._build_dict(row)

    def fail_build(self, build_id: str, error: str, limitations: Optional[List[str]] = None) -> None:
        try:
            self.finalize_build(
                build_id,
                status=OrganismBuildStatus.FAILED,
                limitations=limitations,
                error=error,
            )
        except Exception:
            pass

    def _build_dict(self, row: OrganismBuildRow) -> Dict[str, Any]:
        return {
            "build_id": row.build_id,
            "organism_id": row.organism_id,
            "version": row.version,
            "status": row.status,
            "is_active": bool(row.is_active),
            "started_at": row.started_at,
            "finished_at": row.finished_at,
            "source_versions": _load(row.source_versions_json, {}),
            "parameters": _load(row.parameters_json, {}),
            "counts": _load(row.counts_json, {}),
            "limitations": _load(row.limitations_json, []),
            "error": row.error,
        }

    # ---- write build content ----

    def replace_build_content(
        self,
        build_id: str,
        *,
        reactions: List[Dict[str, Any]],
        compounds: List[Dict[str, Any]],
        participants: List[Dict[str, Any]],
        proteins: List[Dict[str, Any]],
        evidence: List[Dict[str, Any]],
        sources: List[Dict[str, Any]],
    ) -> None:
        with self.session() as db:
            for model in (
                OrganismEvidenceRow,
                OrganismProteinLinkRow,
                OrganismParticipantRow,
                OrganismReactionECRow,
                OrganismCompoundRow,
                OrganismReactionRow,
                OrganismBuildSourceRow,
            ):
                db.execute(delete(model).where(model.build_id == build_id))
            db.flush()
            db.add_all([OrganismReactionRow(**r) for r in reactions])
            db.add_all([OrganismCompoundRow(**c) for c in compounds])
            db.add_all([OrganismParticipantRow(**p) for p in participants])
            db.add_all([OrganismProteinLinkRow(**p) for p in proteins])
            db.add_all([OrganismEvidenceRow(**e) for e in evidence])
            db.add_all([OrganismBuildSourceRow(**s) for s in sources])
            # EC normalized table
            ec_rows = []
            for r in reactions:
                for ec in _load(r.get("ec_numbers_json"), []):
                    ec_rows.append(
                        {
                            "build_id": build_id,
                            "organism_id": r["organism_id"],
                            "reaction_id": r["reaction_id"],
                            "ec_number": str(ec),
                        }
                    )
            # dedupe
            seen = set()
            deduped = []
            for row in ec_rows:
                key = (row["build_id"], row["reaction_id"], row["ec_number"])
                if key in seen:
                    continue
                seen.add(key)
                deduped.append(OrganismReactionECRow(**row))
            db.add_all(deduped)
            db.commit()

    # ---- reads ----

    def get_reactions(
        self,
        organism_id: str,
        *,
        build_id: Optional[str] = None,
        evidence_status: Optional[str] = None,
        source: Optional[str] = None,
        direction: Optional[str] = None,
        balance_status: Optional[str] = None,
        enzyme: Optional[str] = None,
        limit: int = 500,
    ) -> List[Dict[str, Any]]:
        build = self._resolve_build(organism_id, build_id)
        if build is None:
            return []
        with self.session() as db:
            stmt = select(OrganismReactionRow).where(OrganismReactionRow.build_id == build["build_id"])
            if evidence_status:
                stmt = stmt.where(OrganismReactionRow.association_status == evidence_status)
            if source:
                stmt = stmt.where(OrganismReactionRow.source == source)
            if direction:
                stmt = stmt.where(OrganismReactionRow.equation_direction == direction)
            rows = db.execute(stmt.order_by(OrganismReactionRow.reaction_id).limit(limit)).scalars().all()
            result = []
            for row in rows:
                item = self._reaction_dict(row)
                if balance_status:
                    if str(item.get("balance", {}).get("status", "")) != balance_status:
                        continue
                if enzyme:
                    e = enzyme.lower()
                    ecs = [str(x).lower() for x in item.get("ec_numbers", [])]
                    prots = item.get("proteins", [])
                    if e not in ecs and not any(e in str(p.get("accession", "")).lower() or e in str(p.get("name", "")).lower() for p in prots):
                        continue
                result.append(item)
            # attach participants/proteins/evidence
            self._attach_details(db, build["build_id"], result)
            return result

    def get_network_export(self, organism_id: str, build_id: Optional[str] = None) -> Optional[Dict[str, Any]]:
        build = self._resolve_build(organism_id, build_id)
        if build is None:
            return None
        reactions = self.get_reactions(organism_id, build_id=build["build_id"], limit=5000)
        with self.session() as db:
            compounds = db.execute(
                select(OrganismCompoundRow).where(OrganismCompoundRow.build_id == build["build_id"])
            ).scalars().all()
            compound_dicts = [self._compound_dict(c) for c in compounds]
        return {"build": build, "reactions": reactions, "compounds": compound_dicts}

    def _resolve_build(self, organism_id: str, build_id: Optional[str]) -> Optional[Dict[str, Any]]:
        if build_id:
            with self.session() as db:
                row = db.get(OrganismBuildRow, build_id)
                if row is None or row.organism_id != organism_id:
                    return None
                return self._build_dict(row)
        return self.get_active_build(organism_id)

    def _attach_details(self, db, build_id: str, reactions: List[Dict[str, Any]]) -> None:
        ids = [r["reaction_id"] for r in reactions]
        if not ids:
            return
        participants = db.execute(
            select(OrganismParticipantRow).where(
                OrganismParticipantRow.build_id == build_id,
                OrganismParticipantRow.reaction_id.in_(ids),
            )
        ).scalars().all()
        proteins = db.execute(
            select(OrganismProteinLinkRow).where(
                OrganismProteinLinkRow.build_id == build_id,
                OrganismProteinLinkRow.reaction_id.in_(ids),
            )
        ).scalars().all()
        evidence = db.execute(
            select(OrganismEvidenceRow).where(
                OrganismEvidenceRow.build_id == build_id,
                OrganismEvidenceRow.reaction_id.in_(ids),
            )
        ).scalars().all()
        pmap: Dict[str, List[Dict[str, Any]]] = {}
        for p in participants:
            pmap.setdefault(p.reaction_id, []).append(self._participant_dict(p))
        prmap: Dict[str, List[Dict[str, Any]]] = {}
        for p in proteins:
            prmap.setdefault(p.reaction_id, []).append(self._protein_dict(p))
        emap: Dict[str, List[Dict[str, Any]]] = {}
        for e in evidence:
            emap.setdefault(e.reaction_id, []).append(self._evidence_dict(e))
        for r in reactions:
            plist = pmap.get(r["reaction_id"], [])
            r["substrates"] = [p for p in plist if p["side"] == "substrate"]
            r["products"] = [p for p in plist if p["side"] == "product"]
            r["proteins"] = prmap.get(r["reaction_id"], [])
            r["organism_evidence"] = emap.get(r["reaction_id"], [])

    def _reaction_dict(self, row: OrganismReactionRow) -> Dict[str, Any]:
        return {
            "reaction_id": row.reaction_id,
            "source": row.source,
            "source_record_ids": _load(row.source_record_ids_json, {}),
            "kegg_reaction_id": row.kegg_reaction_id,
            "rhea_reaction_id": row.rhea_reaction_id,
            "name": row.name,
            "equation": row.equation,
            "equation_direction": row.equation_direction,
            "reversibility": row.reversibility,
            "organism_id": row.organism_id,
            "organism_association_status": row.association_status,
            "ec_numbers": _load(row.ec_numbers_json, []),
            "evidence": _load(row.evidence_json, []),
            "provenance": _load(row.provenance_json, []),
            "limitations": _load(row.limitations_json, []),
            "balance": _load(row.balance_json, {}),
        }

    def _compound_dict(self, row: OrganismCompoundRow) -> Dict[str, Any]:
        return {
            "compound_id": row.compound_id,
            "name": row.name,
            "formula": row.formula,
            "charge": row.charge,
            "source_ids": _load(row.source_ids_json, {}),
            "provenance": _load(row.provenance_json, []),
            "limitations": _load(row.limitations_json, []),
        }

    def _participant_dict(self, row: OrganismParticipantRow) -> Dict[str, Any]:
        return {
            "compound_id": row.compound_id,
            "side": row.side,
            "coefficient": row.coefficient,
            "coefficient_text": row.coefficient_text,
            "role": row.role,
            "participant_role": row.participant_role,
            "source": row.source,
            "role_evidence": _load(row.role_evidence_json, []),
            "role_provenance": _load(row.role_provenance_json, []),
            "role_limitations": _load(row.role_limitations_json, []),
        }

    def _protein_dict(self, row: OrganismProteinLinkRow) -> Dict[str, Any]:
        return {
            "accession": row.accession,
            "name": row.name,
            "reviewed": bool(row.reviewed),
            "ec_numbers": _load(row.ec_numbers_json, []),
            "source": row.source,
            "url": row.url,
            "claim": row.claim,
            "evidence_status": row.evidence_status,
            "provenance": _load(row.provenance_json, []),
            "limitations": _load(row.limitations_json, []),
        }

    def _evidence_dict(self, row: OrganismEvidenceRow) -> Dict[str, Any]:
        return {
            "organism_id": row.organism_id,
            "reaction_id": row.reaction_id,
            "status": row.status,
            "claim": row.claim,
            "evidence_status": row.evidence_status,
            "source": row.source,
            "record_id": row.record_id,
            "url": row.url,
            "eco_codes": _load(row.eco_codes_json, []),
            "provenance": _load(row.provenance_json, []),
            "limitations": _load(row.limitations_json, []),
        }
