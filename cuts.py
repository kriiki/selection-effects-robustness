"""Selection-consistent cuts.

Every cut transforms the events AND (when ``consistent=True``) the selection
model (injections, observing segments) together. Passing ``consistent=False``
reproduces what a generic tool would do (cut the data only) and is useful to
demonstrate how much apparent instability that creates.
"""
from __future__ import annotations

from typing import Callable, Optional, Sequence

import numpy as np

from .catalogue import Catalogue


class Cut:
    """One concrete variant of a cut family."""

    family: str = "cut"
    label: str = ""
    x: Optional[float] = None  # numeric position for plotting, if meaningful

    def apply(self, cat: Catalogue, consistent: bool = True) -> Catalogue:  # pragma: no cover
        raise NotImplementedError

    def describe(self) -> dict:
        return {"family": self.family, "label": self.label}

    def __repr__(self):
        return f"<{self.family}: {self.label}>"


class TimeWindow(Cut):
    family = "time"

    def __init__(self, start: float, end: float, column: str = "time", x: Optional[float] = None):
        self.start, self.end, self.column = float(start), float(end), column
        self.label = f"{start:g}-{end:g}"
        self.x = x

    def apply(self, cat, consistent=True):
        t = cat.events[self.column]
        out = cat.select_events((t >= self.start) & (t <= self.end))
        if consistent and cat.injections is not None:
            ti = cat.injections[self.column]
            out = out.select_injections((ti >= self.start) & (ti <= self.end))
        if consistent and cat.obs_segments is not None:
            seg = cat.obs_segments.copy()
            seg[:, 0] = np.clip(seg[:, 0], self.start, self.end)
            seg[:, 1] = np.clip(seg[:, 1], self.start, self.end)
            out = out.with_segments(seg[seg[:, 1] > seg[:, 0]])
        return out

    def describe(self):
        return {**super().describe(), "start": self.start, "end": self.end}


class Threshold(Cut):
    """Tighten a detection statistic (e.g. SNR >= v, FAR <= v).

    Events failing the cut are removed. Consistently, injections failing the cut
    are marked not-found (they stay in the denominator of the selection function).
    """

    family = "threshold"

    def __init__(self, column: str, value: float, direction: str = ">="):
        if direction not in (">=", "<="):
            raise ValueError("direction must be '>=' or '<='")
        self.column, self.value, self.direction = column, float(value), direction
        self.label = f"{column}{direction}{value:g}"
        self.x = float(value)

    def _pass(self, arr):
        return arr >= self.value if self.direction == ">=" else arr <= self.value

    def apply(self, cat, consistent=True):
        out = cat.select_events(self._pass(cat.events[self.column]))
        if consistent and cat.injections is not None:
            inj = {k: v.copy() for k, v in cat.injections.items()}
            inj["found"] = inj["found"].astype(bool) & self._pass(inj[self.column])
            out = out.with_injections(inj)
        return out

    def describe(self):
        return {**super().describe(), "column": self.column, "value": self.value,
                "direction": self.direction}


class DropOne(Cut):
    """Remove a single object. The selection function does not depend on which
    event was seen, so injections are untouched."""

    family = "drop_one"

    def __init__(self, obj_id, by: str = "id"):
        self.obj_id, self.by = obj_id, by
        self.label = f"drop {obj_id}"

    def apply(self, cat, consistent=True):
        return cat.select_events(cat.events[self.by] != self.obj_id)

    def describe(self):
        return {**super().describe(), "by": self.by, "id": str(self.obj_id)}


class RandomSubset(Cut):
    family = "subset"

    def __init__(self, fraction: float, seed: int, index: int = 0):
        if not 0 < fraction < 1:
            raise ValueError("fraction must be in (0, 1)")
        self.fraction, self.seed = float(fraction), int(seed)
        self.label = f"{fraction:.0%} subset #{index}"

    def apply(self, cat, consistent=True):
        if cat.n_events == 0:
            return cat
        rng = np.random.default_rng(self.seed)
        k = max(1, int(round(self.fraction * cat.n_events)))
        keep = np.zeros(cat.n_events, bool)
        keep[rng.choice(cat.n_events, k, replace=False)] = True
        return cat.select_events(keep)

    def describe(self):
        return {**super().describe(), "fraction": self.fraction, "seed": self.seed}


class Category(Cut):
    """Keep (or exclude) objects by a categorical column, e.g. survey or facility.

    Consistently, injections carrying the same column are filtered the same way,
    so the detection efficiency is learned only from the surveys still in the sample.
    """

    family = "category"

    def __init__(self, column: str, values: Sequence, mode: str = "keep", label: Optional[str] = None,
                 x: Optional[float] = None, family: Optional[str] = None):
        if mode not in ("keep", "exclude"):
            raise ValueError("mode must be 'keep' or 'exclude'")
        self.column, self.values, self.mode = column, list(values), mode
        self.label = label or f"{mode} {column} in {self.values}"
        self.x = x
        if family:
            self.family = family

    def _mask(self, arr):
        m = np.isin(arr, self.values)
        return m if self.mode == "keep" else ~m

    def apply(self, cat, consistent=True):
        out = cat.select_events(self._mask(cat.events[self.column]))
        if consistent and cat.injections is not None and self.column in cat.injections:
            out = out.select_injections(self._mask(cat.injections[self.column]))
        return out

    def describe(self):
        return {**super().describe(), "column": self.column, "values": [str(v) for v in self.values],
                "mode": self.mode}


class Custom(Cut):
    """Wrap your own function ``f(catalogue, consistent) -> catalogue``."""

    family = "custom"

    def __init__(self, func: Callable, label: str, family: str = "custom", x: Optional[float] = None):
        self.func, self.label, self.family, self.x = func, label, family, x

    def apply(self, cat, consistent=True):
        return self.func(cat, consistent)


def build_family(kind: str, cat: Catalogue, **kw) -> Sequence[Cut]:
    """Turn ``add_cut("time", windows=[...])``-style calls into a list of Cuts."""
    if kind == "time":
        col = kw.get("column", "time")
        return [TimeWindow(a, b, column=col, x=i) for i, (a, b) in enumerate(kw["windows"])]
    if kind == "threshold":
        d = kw.get("direction", ">=")
        return [Threshold(kw["column"], v, d) for v in kw["values"]]
    if kind == "drop_one":
        by = kw.get("by", "id")
        ids = kw.get("ids")
        ids = np.unique(cat.events[by]) if ids is None else ids
        return [DropOne(i, by=by) for i in ids]
    if kind == "subset":
        n = int(kw.get("n", 20))
        base = int(kw.get("seed", 0))
        return [RandomSubset(kw["fraction"], seed=base + i, index=i) for i in range(n)]
    if kind == "category":
        col = kw["column"]
        groups = [("keep", g) for g in kw.get("keep", [])] + [("exclude", g) for g in kw.get("exclude", [])]
        if not groups:
            raise ValueError("category cut needs keep=[[...], ...] and/or exclude=[[...], ...]")
        fam = kw.get("family", col)
        return [Category(col, g, mode=m, family=fam, x=i,
                         label=f"{m} {'/'.join(map(str, g))}") for i, (m, g) in enumerate(groups)]
    raise ValueError(f"unknown cut kind {kind!r}; use time/threshold/drop_one/subset/category "
                     "or Study.add_family() with your own Cut objects")
