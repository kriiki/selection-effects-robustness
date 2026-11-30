"""Study: declare cuts, run them against any estimator, get a Report."""
from __future__ import annotations

import itertools
import traceback
from typing import Callable, Dict, List, Optional, Sequence, Tuple

import numpy as np

from .catalogue import Catalogue
from .cuts import Cut, build_family
from .report import Report

Estimator = Callable[[Catalogue], Tuple[float, float]]


class Study:
    """
    study = Study(data=cat, estimator=fit, seed=42)
    study.add_cut("time", windows=[(2015, 2018), (2018, 2021)])
    study.add_cut("drop_one", by="id")
    study.bootstrap(n=500)
    report = study.run()

    Parameters
    ----------
    consistent : bool
        True (default) -> cuts also transform the selection model (injections,
        observing segments). False mimics a generic tool that cuts data only.
    estimators : dict name -> estimator, optional
        Alternative estimators; their baseline spread forms the "model" term.
    max_combined : int
        Cap on randomly sampled *combined* specifications (e.g. time window AND
        drop-one). Single-family variants are always all run.
    """

    def __init__(self, data: Catalogue, estimator: Estimator, seed: int = 0,
                 consistent: bool = True, estimators: Optional[Dict[str, Estimator]] = None,
                 min_events: int = 8, max_combined: int = 60,
                 extremal_column: Optional[str] = None, paired: bool = True, max_paired_specs: int = 200):
        self.data, self.estimator, self.seed = data, estimator, int(seed)
        self.consistent = consistent
        self.alt_estimators = dict(estimators or {})
        self.min_events, self.max_combined = min_events, max_combined
        self.extremal_column = extremal_column
        self.paired, self.max_paired_specs = paired, max_paired_specs
        self.families: List[Tuple[str, List[Cut]]] = []
        self._boot_n = 0
        self._log: List[str] = []

    # -- declaring ------------------------------------------------------------
    def add_cut(self, kind: str, name: Optional[str] = None, **kw) -> "Study":
        cuts = list(build_family(kind, self.data, **kw))
        return self.add_family(name or kind, cuts, _config={"kind": kind, **{
            k: (v if isinstance(v, (int, float, str, list, tuple)) else str(v)) for k, v in kw.items()}})

    def add_family(self, name: str, cuts: Sequence[Cut], _config: Optional[dict] = None) -> "Study":
        if any(n == name for n, _ in self.families):
            raise ValueError(f"family {name!r} already added")
        self.families.append((name, list(cuts)))
        self._cfg = getattr(self, "_cfg", {})
        self._cfg[name] = _config or {"kind": "custom", "n_variants": len(cuts)}
        return self

    def bootstrap(self, n: int = 500, seed: Optional[int] = None) -> "Study":
        """Resample events with replacement (selection model held fixed)."""
        self._boot_n = int(n)
        if seed is not None:
            self.seed = int(seed)
        return self

    # -- running -----------------------------------------------------------------
    def _apply(self, cuts: Sequence[Cut]) -> Catalogue:
        cat = self.data
        for c in cuts:
            cat = c.apply(cat, self.consistent)
        return cat

    def _apply_to(self, cat: Catalogue, cuts) -> Catalogue:
        for c in cuts:
            cat = c.apply(cat, self.consistent)
        return cat

    def _fit(self, est: Estimator, cat: Catalogue):
        if cat.n_events < self.min_events:
            return None, None, f"only {cat.n_events} events (< min_events={self.min_events})"
        try:
            e, s = est(cat)
            e, s = float(e), float(s)
            if not (np.isfinite(e) and np.isfinite(s) and s > 0):
                return None, None, f"non-finite or non-positive result ({e}, {s})"
            return e, s, None
        except Exception as exc:  # keep going; record why
            return None, None, f"{type(exc).__name__}: {exc}"

    def _specs(self):
        """Single-family variants + a capped random sample of combined ones."""
        specs = [("single", (c,)) for _, cuts in self.families for c in cuts]
        pools = [cuts for _, cuts in self.families]
        if len(pools) >= 2 and self.max_combined > 0:
            rng = np.random.default_rng(self.seed)
            space = int(np.prod([len(p) + 1 for p in pools])) - 1
            singles = sum(len(p) for p in pools)
            target = min(self.max_combined, max(0, space - singles - 0))
            seen, combos, tries = set(), [], 0
            while len(combos) < target and tries < 50 * max(target, 1):
                tries += 1
                pick = tuple(int(rng.integers(0, len(p) + 1)) for p in pools)  # 0 = no cut
                if sum(1 for i in pick if i) < 2 or pick in seen:
                    continue
                seen.add(pick)
                combos.append(("combined", tuple(p[i - 1] for p, i in zip(pools, pick) if i)))
            specs += combos
        return specs

    def run(self) -> Report:
        if not self.families:
            raise ValueError("add at least one cut family before run()")
        base_cat = self.data
        e0, s0, err = self._fit(self.estimator, base_cat)
        if err:
            raise RuntimeError(f"baseline estimator failed: {err}")

        rows = []
        specs = self._specs()
        for kind, cuts in specs:
            try:
                cat = self._apply(cuts)
                e, s, err = self._fit(self.estimator, cat)
            except Exception as exc:  # a cut that fails (e.g. nothing left) is a failed spec, not a crash
                cat, e, s, err = base_cat.select_events(np.zeros(base_cat.n_events, bool)), None, None, \
                    f"cut failed: {type(exc).__name__}: {exc}"
            rows.append({
                "kind": kind,
                "families": [c.family for c in cuts],
                "labels": [c.label for c in cuts],
                "label": " + ".join(c.label for c in cuts),
                "x": cuts[0].x if kind == "single" else None,
                "n_events": cat.n_events,
                "n_found_inj": cat.n_found,
                "estimate": e, "uncertainty": s, "error": err,
                "cuts": [c.describe() for c in cuts],
            })

        boot = None
        if self._boot_n > 0:
            rng = np.random.default_rng(self.seed + 1)
            vals = []
            for _ in range(self._boot_n):
                b, _, err = self._fit(self.estimator, base_cat.resample_events(rng))
                if err is None:
                    vals.append(b)
            vals = np.array(vals)
            boot = {"n_requested": self._boot_n, "n_ok": int(len(vals)),
                    "mean": float(vals.mean()) if len(vals) else None,
                    "std": float(vals.std(ddof=1)) if len(vals) > 1 else None}

        paired_info = None
        if self._boot_n > 0 and self.paired:
            # Paired bootstrap: resample events ONCE per draw, recompute baseline AND each cut on that
            # same resample. The spread of (cut - baseline) then captures all dependence between them,
            # including cuts that select on quantities correlated with the fit residual (e.g. SNR).
            # drop_one families are skipped (too many specs); they keep the nested-variance z.
            idx = [i for i, (_, cuts) in enumerate(specs) if all(c.family != "drop_one" for c in cuts)]
            idx = idx[: self.max_paired_specs]
            diffs = np.full((self._boot_n, len(idx)), np.nan)
            rng = np.random.default_rng(self.seed + 2)
            for b in range(self._boot_n):
                cat_b = base_cat.resample_events(rng)
                e0b, _, err0 = self._fit(self.estimator, cat_b)
                if err0:
                    continue
                for j, i in enumerate(idx):
                    try:
                        eb, _, err = self._fit(self.estimator, self._apply_to(cat_b, specs[i][1]))
                    except Exception:
                        continue
                    if not err:
                        diffs[b, j] = eb - e0b
            for j, i in enumerate(idx):
                col = diffs[:, j][np.isfinite(diffs[:, j])]
                if len(col) >= 30:
                    rows[i]["boot_diff_sd"] = float(col.std(ddof=1))
            paired_info = {"n_specs": len(idx), "n_boot": self._boot_n,
                           "skipped_families": ["drop_one"], "min_valid_draws": 30}

        models = {getattr(self.estimator, "__name__", "main"): (e0, s0)}
        for name, est in self.alt_estimators.items():
            e, s, err = self._fit(est, base_cat)
            models[name] = (e, s) if err is None else (None, None)

        return Report(
            baseline={"estimate": e0, "uncertainty": s0, "n_events": base_cat.n_events},
            rows=rows, bootstrap=boot, models=models, paired=paired_info,
            config={
                "seed": self.seed, "consistent": self.consistent,
                "selection_model_present": base_cat.injections is not None,
                "min_events": self.min_events, "max_combined": self.max_combined,
                "families": {n: self._cfg[n] for n, _ in self.families},
                "estimator": getattr(self.estimator, "__name__", repr(self.estimator)),
                "data_fingerprint": base_cat.fingerprint(),
                "data_summary": repr(base_cat),
            },
            data=base_cat, extremal_column=self.extremal_column,
        )
