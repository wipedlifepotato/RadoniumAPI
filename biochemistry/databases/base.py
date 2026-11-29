"""Shared adapter infrastructure: timeouts, caching, circuit breaking."""
from __future__ import annotations

import json
import os
import time
from dataclasses import dataclass
from datetime import datetime, timezone
from typing import Any, Callable, Dict, Optional, Tuple
from urllib.parse import urlencode

import httpx
from sqlalchemy import Column, DateTime, String, Text, UniqueConstraint

import database as _database
from database import Base

from ..models import Capability, SourceName, SourceStatus


class SourceUnavailable(RuntimeError):
    """Raised when a source is disabled, unreachable or repeatedly failing."""


class _CacheRow(Base):
    __tablename__ = "biochem_cache"
    __table_args__ = (UniqueConstraint("source", "key", name="uq_biochem_source_key"),)

    source = Column(String(32), primary_key=True)
    key = Column(String(512), primary_key=True)
    payload = Column(Text, nullable=False)
    status = Column(String(16), nullable=False, default="ok")
    fetched_at = Column(DateTime, nullable=False)


@dataclass
class CacheResult:
    data: Any
    retrieved_at: datetime
    stale: bool = False


_session_factory: Optional[Callable[[], Any]] = None
_cached_engine: Optional[Any] = None
_failures: Dict[str, Tuple[int, float]] = {}
_FAILURE_LIMIT = 3
_COOLDOWN_SECONDS = 300.0


def set_session_factory(factory: Optional[Callable[[], Any]]) -> None:
    """Override the SQLAlchemy session factory (used by offline tests)."""

    global _session_factory
    _session_factory = factory


def _new_session():
    global _cached_engine
    engine = getattr(_database, "engine", None)
    if _session_factory is None and engine is not None and engine is not _cached_engine:
        # The biochemistry module can be imported after init_db(); make sure
        # its cache table exists without touching the application's models.
        Base.metadata.create_all(bind=engine)
        _cached_engine = engine
    factory = _session_factory or getattr(_database, "SessionLocal", None)
    return factory() if factory is not None else None


def _utcnow() -> datetime:
    return datetime.now(timezone.utc)


class SourceAdapter:
    name: SourceName
    base_url: str
    capabilities: frozenset = frozenset()
    default_ttl: int = 86400

    def __init__(self, client: Optional[httpx.Client] = None, timeout: float = 15.0):
        self._client = client or httpx.Client(
            timeout=timeout, follow_redirects=True,
            headers={"User-Agent": "chem-biochemistry/1.0"},
        )
        self._owns_client = client is None

    @property
    def enabled(self) -> bool:
        if os.environ.get("BIOCHEM_OFFLINE") == "1":
            return False
        configured = os.environ.get("BIOCHEM_SOURCES")
        if configured is None:
            return True
        return self.name.value.lower() in {
            item.strip().lower() for item in configured.split(",") if item.strip()
        }

    def supports(self, capability: Capability) -> bool:
        return capability in self.capabilities

    def _circuit_open(self) -> bool:
        count, last = _failures.get(self.name.value, (0, 0.0))
        return count >= _FAILURE_LIMIT and time.monotonic() - last < _COOLDOWN_SECONDS

    def _record_success(self) -> None:
        _failures.pop(self.name.value, None)

    def _record_failure(self) -> None:
        count, _ = _failures.get(self.name.value, (0, 0.0))
        _failures[self.name.value] = (count + 1, time.monotonic())

    def cached(
        self, key: str, fetcher: Callable[[], Any], ttl_seconds: Optional[int] = None
    ) -> CacheResult:
        """Return cached JSON-serialisable data, or fetch and store it."""

        if not self.enabled:
            raise SourceUnavailable(f"{self.name.value} is disabled")
        if self._circuit_open():
            raise SourceUnavailable(
                f"{self.name.value} temporarily unavailable after repeated failures"
            )
        ttl = self.default_ttl if ttl_seconds is None else ttl_seconds
        session = _new_session()
        row = None
        if session is not None:
            try:
                row = (
                    session.query(_CacheRow)
                    .filter(_CacheRow.source == self.name.value, _CacheRow.key == key)
                    .one_or_none()
                )
            except Exception:
                row = None  # cache unusable; fall back to direct requests
            finally:
                session.close()
        stored_at = None
        if row is not None:
            stored_at = row.fetched_at
            if stored_at.tzinfo is None:
                stored_at = stored_at.replace(tzinfo=timezone.utc)
            age = (_utcnow() - stored_at).total_seconds()
            if age < ttl:
                return CacheResult(json.loads(row.payload), stored_at, False)

        try:
            data = fetcher()
        except Exception:
            self._record_failure()
            if row is not None and stored_at is not None:
                return CacheResult(json.loads(row.payload), stored_at, True)
            raise
        self._record_success()

        stored_at = _utcnow()
        session = _new_session()
        if session is not None:
            try:
                existing = (
                    session.query(_CacheRow)
                    .filter(_CacheRow.source == self.name.value, _CacheRow.key == key)
                    .one_or_none()
                )
                if existing is None:
                    existing = _CacheRow(
                        source=self.name.value, key=key, payload=""
                    )
                    session.add(existing)
                existing.payload = json.dumps(data, ensure_ascii=False)
                existing.status = "ok"
                existing.fetched_at = stored_at
                session.commit()
            except Exception:
                session.rollback()
            finally:
                session.close()
        return CacheResult(data, stored_at, False)

    def _get(self, path: str, params: Optional[Dict[str, Any]] = None) -> CacheResult:
        suffix = ("?" + urlencode(params)) if params else ""
        key = path + suffix

        def fetch() -> str:
            response = self._client.get(self.base_url + path, params=params)
            response.raise_for_status()
            return response.text

        return self.cached(key, fetch)

    def get_text(
        self, path: str, params: Optional[Dict[str, Any]] = None,
        ttl_seconds: Optional[int] = None,
    ) -> CacheResult:
        if ttl_seconds is None:
            return self._get(path, params)
        suffix = ("?" + urlencode(params)) if params else ""
        return self.cached(
            path + suffix,
            lambda: self._request_text(path, params),
            ttl_seconds,
        )

    def _request_text(
        self, path: str, params: Optional[Dict[str, Any]] = None
    ) -> str:
        response = self._client.get(self.base_url + path, params=params)
        response.raise_for_status()
        return response.text

    def get_json(
        self, path: str, params: Optional[Dict[str, Any]] = None,
        ttl_seconds: Optional[int] = None,
    ) -> CacheResult:
        suffix = ("?" + urlencode(params)) if params else ""
        return self.cached(
            path + suffix,
            lambda: self._request_json(path, params),
            ttl_seconds,
        )

    def _request_json(
        self, path: str, params: Optional[Dict[str, Any]] = None
    ) -> Any:
        response = self._client.get(self.base_url + path, params=params)
        response.raise_for_status()
        return response.json()

    def status(self) -> SourceStatus:
        session = _new_session()
        count = 0
        if session is not None:
            try:
                count = (
                    session.query(_CacheRow)
                    .filter(_CacheRow.source == self.name.value)
                    .count()
                )
            except Exception:
                count = 0
            finally:
                session.close()
        detail = "enabled"
        if not self.enabled:
            detail = "disabled by BIOCHEM_OFFLINE/BIOCHEM_SOURCES"
        elif self._circuit_open():
            detail = "temporarily unavailable after repeated failures"
        return SourceStatus(
            source=self.name,
            enabled=self.enabled,
            available=self.enabled and not self._circuit_open(),
            detail=detail,
            cached_records=count,
        )

    def close(self) -> None:
        if self._owns_client:
            self._client.close()
