"""Catalogue = observed objects + the selection function that produced them.

The central idea of selcheck: when you cut the data, the selection model must be
cut in the same way, otherwise apparent instability can be an artefact.
"""
from __future__ import annotations

import csv
import hashlib
from dataclasses import dataclass, field
from typing import Dict, Optional

import numpy as np

Arrays = Dict[str, np.ndarray]
_KEEP = object()


def _as_arrays(d: Optional[dict]) -> Optional[Arrays]:
    if d is None:
        return None
    out = {k: np.asarray(v) for k, v in d.items()}
    lengths = {len(v) for v in out.values()}
    if len(lengths) > 1:
        raise ValueError(f"all columns must have equal length, got {sorted(lengths)}")
    return out


@dataclass
class Catalogue:
    """Detected objects plus (optionally) injections describing detectability.

    events      : dict of equal-length arrays (e.g. id, time, mass, stat).
    injections  : dict of arrays for simulated signals; must include a boolean
                  ``found`` column. Used by estimators to learn p(detect).
    obs_segments: optional (k, 2) array of observing intervals; clipped by time cuts
                  so rate-type estimators can use ``obs_time``.
    """

    events: Arrays
    injections: Optional[Arrays] = None
    obs_segments: Optional[np.ndarray] = None
    meta: dict = field(default_factory=dict)

    def __post_init__(self):
        self.events = _as_arrays(self.events)
        self.injections = _as_arrays(self.injections)
        if "id" not in self.events:
            n = len(next(iter(self.events.values())))
            self.events["id"] = np.arange(n)
        if self.obs_segments is not None:
            self.obs_segments = np.atleast_2d(np.asarray(self.obs_segments, float))

    # -- sizes -------------------------------------------------------------
    @property
    def n_events(self) -> int:
        return len(next(iter(self.events.values())))

    @property
    def n_injections(self) -> int:
        return 0 if self.injections is None else len(next(iter(self.injections.values())))

    @property
    def n_found(self) -> int:
        if self.injections is None or "found" not in self.injections:
            return 0
        return int(np.sum(self.injections["found"]))

    @property
    def obs_time(self) -> Optional[float]:
        if self.obs_segments is None:
            return None
        return float(np.sum(self.obs_segments[:, 1] - self.obs_segments[:, 0]))

    # -- constructors / transforms ---------------------------------------------
    def _copy(self, events=None, injections=_KEEP, obs_segments=_KEEP) -> "Catalogue":
        return Catalogue(
            events=self.events if events is None else events,
            injections=self.injections if injections is _KEEP else injections,
            obs_segments=self.obs_segments if obs_segments is _KEEP else obs_segments,
            meta=dict(self.meta),
        )

    def select_events(self, mask) -> "Catalogue":
        mask = np.asarray(mask, bool)
        return self._copy(events={k: v[mask] for k, v in self.events.items()})

    def select_injections(self, mask) -> "Catalogue":
        if self.injections is None:
            raise ValueError("catalogue has no injections")
        mask = np.asarray(mask, bool)
        return self._copy(injections={k: v[mask] for k, v in self.injections.items()})

    def with_injections(self, injections) -> "Catalogue":
        return self._copy(injections=injections)

    def with_segments(self, segments) -> "Catalogue":
        return self._copy(obs_segments=segments)

    def resample_events(self, rng: np.random.Generator) -> "Catalogue":
        idx = rng.integers(0, self.n_events, self.n_events)
        return self._copy(events={k: v[idx] for k, v in self.events.items()})

    # -- provenance --------------------------------------------------------------
    def fingerprint(self) -> str:
        """SHA-256 over all arrays, so a claim card pins the exact data used."""
        h = hashlib.sha256()
        for name, block in (("events", self.events), ("injections", self.injections)):
            if block is None:
                continue
            for k in sorted(block):
                h.update(f"{name}:{k}".encode())
                h.update(np.ascontiguousarray(block[k]).tobytes())
        if self.obs_segments is not None:
            h.update(np.ascontiguousarray(self.obs_segments).tobytes())
        return h.hexdigest()

    # -- I/O ---------------------------------------------------------------------
    @staticmethod
    def _read_csv(path: str) -> Arrays:
        with open(path, newline="") as f:
            rows = list(csv.DictReader(f))
        if not rows:
            raise ValueError(f"{path} is empty")
        out: Arrays = {}
        for key in rows[0]:
            col = [r[key] for r in rows]
            try:
                out[key] = np.array([float(c) if c.strip() else np.nan for c in col])
            except ValueError:
                if all(c.strip().lower() in ("true", "false", "0", "1") for c in col):
                    out[key] = np.array([c.strip().lower() in ("true", "1") for c in col])
                else:
                    out[key] = np.array(col)
        return out

    @classmethod
    def from_csv(cls, events_csv: str, injections_csv: Optional[str] = None, **kw) -> "Catalogue":
        """Load an events file and optional injections file (header row required)."""
        ev = cls._read_csv(events_csv)
        inj = cls._read_csv(injections_csv) if injections_csv else None
        if inj is not None and "found" in inj:
            inj["found"] = inj["found"].astype(bool)
        return cls(events=ev, injections=inj, **kw)

    def __repr__(self) -> str:
        return (f"Catalogue(n_events={self.n_events}, n_injections={self.n_injections}, "
                f"n_found={self.n_found}, obs_time={self.obs_time})")
