"""Report: results table, variation budget, verdict, influence, plots, claim card."""
from __future__ import annotations

import csv
import hashlib
import json
import os
from datetime import datetime, timezone
from typing import Optional

import numpy as np

from . import __version__

# Heuristic, deliberately explicit thresholds (documented in README).
VERDICT_THRESHOLDS = dict(
    stable_z_rms=1.5,      # every family's RMS nested-z below this (and few outliers) -> stable
    fragile_z_rms=2.0,     # any family above this -> fragile (null expectation is ~1)
    min_specs_for_rms=3,   # families with fewer valid specs are not used for the RMS test
    z_outlier=3.0,         # |nested z| above this counts as an outlier spec
    stable_outlier_frac=0.02,
    fragile_outlier_frac=0.10,
)
Z_FLOOR = 0.05  # nested-z denominator floor, as a fraction of baseline variance


def _clean(o):
    if isinstance(o, dict):
        return {str(k): _clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_clean(v) for v in o]
    if isinstance(o, (np.floating, float)):
        return None if not np.isfinite(o) else float(o)
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.bool_,)):
        return bool(o)
    return o


class Report:
    def __init__(self, baseline, rows, bootstrap, models, config, data, extremal_column=None, paired=None):
        self.paired = paired
        self.baseline, self.rows, self.bootstrap = baseline, rows, bootstrap
        self.models, self.config, self.data = models, config, data
        self.extremal_column = extremal_column
        self._compute()

    # ------------------------------------------------------------------ stats
    def _compute(self):
        e0, s0 = self.baseline["estimate"], self.baseline["uncertainty"]
        for r in self.rows:
            if r["estimate"] is None:
                r.update(shift=None, shift_sigma=None, nested_z=None, paired_z=None, z=None)
                continue
            d, s = r["estimate"] - e0, r["uncertainty"]
            r["shift"] = d
            r["shift_sigma"] = d / s0
            r["nested_z"] = d / np.sqrt(max(s**2 - s0**2, Z_FLOOR * s0**2))
            sd = r.get("boot_diff_sd")
            r["paired_z"] = (d / sd) if sd else None
            r["z"] = r["paired_z"] if r["paired_z"] is not None else r["nested_z"]
        ok = [r for r in self.rows if r["estimate"] is not None]
        self.n_failed = len(self.rows) - len(ok)

        # Per-family "excess" shift: squared shift minus the part expected from the
        # smaller sample alone (nested-subset approximation: Var(diff) ~ s_c^2 - s_0^2).
        per_family = {}
        for r in ok:
            key = r["families"][0] if r["kind"] == "single" else "combined"
            per_family.setdefault(key, []).append(r)
        fam = {}
        for key, rs in per_family.items():
            d2 = np.mean([r["shift"] ** 2 for r in rs])
            exp = np.mean([max(r["uncertainty"] ** 2 - s0**2, 0.0) for r in rs])
            fam[key] = {
                "n_specs": len(rs),
                "rms_shift": float(np.sqrt(d2)),
                "expected_from_sampling": float(np.sqrt(exp)),
                "excess_selection": float(np.sqrt(max(d2 - exp, 0.0))),
                "z_rms": float(np.sqrt(np.mean([r["z"] ** 2 for r in rs]))),
                "z_method": "paired_bootstrap" if all(r["paired_z"] is not None for r in rs) else
                            ("mixed" if any(r["paired_z"] is not None for r in rs) else "nested_variance"),
                "min_estimate": float(min(r["estimate"] for r in rs)),
                "max_estimate": float(max(r["estimate"] for r in rs)),
            }
        sampling = self.bootstrap["std"] if self.bootstrap and self.bootstrap["std"] else s0
        vals = [v[0] for v in self.models.values() if v[0] is not None]
        model_spread = float(np.std(vals)) if len(vals) >= 2 else None
        top = max(fam.values(), key=lambda f: f["excess_selection"]) if fam else None
        top_name = max(fam, key=lambda k: fam[k]["excess_selection"]) if fam else None
        self.budget = {
            "sampling_sigma_reported": s0,
            "sampling_sigma_bootstrap": self.bootstrap["std"] if self.bootstrap else None,
            "sampling_sigma_used": sampling,
            "selection_excess_max": top["excess_selection"] if top else None,
            "selection_excess_family": top_name,
            "selection_by_family": fam,
            "model_spread": model_spread,
            "note": "Terms are NOT additive; they are three different sources of variation "
                    "reported side by side. selection_excess is an effect size that is noisy and "
                    "biased upward when a family has few specifications; the verdict uses z_rms.",
        }
        zs = [abs(r["z"]) for r in ok]
        T = VERDICT_THRESHOLDS
        frac = float(np.mean([z > T["z_outlier"] for z in zs])) if zs else float("nan")
        ratio = (top["excess_selection"] / s0) if top else float("nan")
        rms = {k: v["z_rms"] for k, v in fam.items() if v["n_specs"] >= T["min_specs_for_rms"]}
        max_rms = max(rms.values()) if rms else float("nan")
        if not zs:
            verdict = "inconclusive (no valid specifications)"
        elif (rms and max_rms > T["fragile_z_rms"]) or frac >= T["fragile_outlier_frac"]:
            verdict = "fragile"
        elif (not rms or max_rms < T["stable_z_rms"]) and frac <= T["stable_outlier_frac"]:
            verdict = "stable"
        else:
            verdict = "moderate sensitivity"
        self.summary = {
            "verdict": verdict, "verdict_is_heuristic": True,
            "max_family_z_rms": max_rms, "z_rms_by_family": rms,
            "excess_over_baseline_sigma": ratio,
            "z_method": ("paired_bootstrap" if self.paired else "nested_variance"),
            "frac_outlier_specs": frac, "n_specs": len(self.rows), "n_failed": self.n_failed,
            "max_abs_shift_sigma": float(max((abs(r["shift_sigma"]) for r in ok), default=float("nan"))),
            "thresholds": T,
        }

    def _mode(self) -> str:
        if not self.config.get("selection_model_present", True):
            return "DATA-ONLY: no selection model in catalogue, results uncorrected"
        return "selection-consistent" if self.config["consistent"] else "DATA-ONLY (not consistent)"

    # -------------------------------------------------------------- views
    def influence(self, top: int = 10, extremal_quantile: float = 0.05):
        """Rank single objects by how far dropping them moves the estimate.

        Flags objects that are extreme in ``extremal_column``: leave-one-out on an
        extreme object is biased because it was extreme by definition (Essick et al. 2022),
        so a large shift there is not automatically evidence of a problem.
        """
        rows = [r for r in self.rows if r["kind"] == "single" and r["families"][0] == "drop_one"
                and r["estimate"] is not None]
        rows.sort(key=lambda r: -abs(r["shift_sigma"]))
        flags = {}
        if self.extremal_column and self.extremal_column in self.data.events:
            v = self.data.events[self.extremal_column]
            lo, hi = np.quantile(v, [extremal_quantile, 1 - extremal_quantile])
            flags = {i: bool(x <= lo or x >= hi) for i, x in zip(self.data.events["id"], v)}
        out = []
        for r in rows[:top]:
            oid = r["cuts"][0]["id"]
            ext = None
            for k, f in flags.items():
                if str(k) == oid:
                    ext = f
            out.append({"object": oid, "shift_sigma": r["shift_sigma"],
                        "estimate": r["estimate"], "extremal": ext})
        return out

    def compare_to_published(self, value: float, sigma: float):
        """Gap between this baseline and a published value, in combined sigma.
        Assumes the two uncertainties are independent (conservative if they share data)."""
        e0, s0 = self.baseline["estimate"], self.baseline["uncertainty"]
        gap = e0 - value
        comb = float(np.hypot(s0, sigma))
        return {"reproduced": e0, "published": value, "gap": gap,
                "combined_sigma": comb, "gap_in_sigma": gap / comb}

    def table(self, max_rows: int = 30) -> str:
        e0, s0 = self.baseline["estimate"], self.baseline["uncertainty"]
        lines = [f"baseline: {e0:.3f} +/- {s0:.3f}  (n={self.baseline['n_events']})",
                 f"{'specification':<38}{'n':>5}{'estimate':>10}{'sigma':>8}{'shift/s0':>10}{'z':>10}"]
        rows = sorted([r for r in self.rows if r["estimate"] is not None],
                      key=lambda r: -abs(r["z"]))[:max_rows]
        for r in rows:
            lines.append(f"{r['label'][:37]:<38}{r['n_events']:>5}{r['estimate']:>10.3f}"
                         f"{r['uncertainty']:>8.3f}{r['shift_sigma']:>10.2f}{r['z']:>10.2f}")
        if self.n_failed:
            lines.append(f"({self.n_failed} specification(s) failed or had too few events; see claim card)")
        return "\n".join(lines)

    def __repr__(self):
        b, s = self.budget, self.summary
        mode = self._mode()
        sel = b["selection_excess_max"]
        return (f"Report[{mode}] baseline={self.baseline['estimate']:.3f}+/-{self.baseline['uncertainty']:.3f} "
                f"| sampling={b['sampling_sigma_used']:.3f} selection_excess={sel if sel is None else round(sel,3)} "
                f"model={b['model_spread'] if b['model_spread'] is None else round(b['model_spread'],3)} "
                f"| verdict={s['verdict']} (heuristic)")

    # -------------------------------------------------------------- plots
    def stability_plot(self, path: Optional[str] = None, ncols: int = 4):
        """One panel per cut family; threshold cuts get one panel per column and direction
        (e.g. 'snr >=' and 'Mc_det <='), so different units never share an axis."""
        import matplotlib.pyplot as plt
        e0, s0 = self.baseline["estimate"], self.baseline["uncertainty"]
        groups = {}
        for r in self.rows:
            if r["estimate"] is None:
                continue
            if r["kind"] != "single":
                key = "combined"
            elif r["families"][0] == "threshold":
                d = r["cuts"][0]
                key = f"threshold: {d.get('column')} {d.get('direction')}"
            else:
                key = r["families"][0]
            groups.setdefault(key, []).append(r)
        keys = list(groups)
        ncols = max(1, min(ncols, len(keys)))
        nrows = -(-len(keys) // ncols)
        fig, axes = plt.subplots(nrows, ncols, figsize=(4.2 * ncols, 3.7 * nrows), squeeze=False, sharey=True)
        flat = axes.ravel()
        for ax, key in zip(flat, keys):
            rs = groups[key]
            if key in ("drop_one", "combined", "subset") or any(r["x"] is None for r in rs):
                rs = sorted(rs, key=lambda r: r["estimate"])
                xs = np.arange(len(rs))
                ax.set_xlabel("sorted specifications")
            else:
                rs = sorted(rs, key=lambda r: r["x"])
                xs = np.array([r["x"] for r in rs], float)
                if key.startswith("threshold") and len(set(xs)) == len(xs):
                    ax.set_xticks(xs)
                    ax.set_xticklabels([f"{x:g}" for x in xs], fontsize=8)
                    ax.set_xlabel(key.split(": ", 1)[1].replace(" ", " threshold "))
                else:
                    ax.set_xticks(xs)
                    ax.set_xticklabels([r["label"] for r in rs], rotation=45, ha="right", fontsize=7)
            ax.axhspan(e0 - s0, e0 + s0, color="0.85", label="baseline ±1σ")
            ax.axhline(e0, color="0.4", lw=1)
            ax.errorbar(xs, [r["estimate"] for r in rs], [r["uncertainty"] for r in rs],
                        fmt="o", ms=3, lw=1, capsize=2)
            ax.set_title(key, fontsize=10)
        for ax in flat[len(keys):]:
            ax.set_visible(False)
        for row in axes:
            row[0].set_ylabel("estimate")
        fig.suptitle(f"Stability curve [{self._mode()}] — verdict: {self.summary['verdict']} (heuristic)", fontsize=9)
        fig.tight_layout()
        if path:
            fig.savefig(path, dpi=140)
        return fig

    def budget_plot(self, path: Optional[str] = None):
        import matplotlib.pyplot as plt
        b = self.budget
        items = [("sampling σ", b["sampling_sigma_used"]),
                 (f"selection excess\n({b['selection_excess_family']})", b["selection_excess_max"] or 0.0),
                 ("model spread", b["model_spread"] or 0.0)]
        fig, ax = plt.subplots(figsize=(5.2, 3))
        ax.barh([i[0] for i in items], [i[1] for i in items], color=["#4C72B0", "#DD8452", "#55A868"])
        ax.set_xlabel("size of variation (same units as the estimate)")
        ax.set_title("Variation budget (terms not additive)", fontsize=10)
        fig.tight_layout()
        if path:
            fig.savefig(path, dpi=140)
        return fig

    # -------------------------------------------------------------- export
    def claim_card(self) -> dict:
        body = _clean({
            "selcheck_version": __version__,
            "baseline": self.baseline,
            "summary": self.summary,
            "variation_budget": self.budget,
            "bootstrap": self.bootstrap,
            "paired_bootstrap": self.paired,
            "models": {k: {"estimate": v[0], "uncertainty": v[1]} for k, v in self.models.items()},
            "config": self.config,
            "influence_top10": self.influence(10),
            "specifications": self.rows,
            "limits": [
                "Sensitivity only: stability under these cuts does not show the result is correct.",
                "Verdict thresholds are heuristic; see README.",
                "Selection-excess uses a nested-subset approximation (Var(diff) ~ s_c^2 - s_0^2).",
            ],
        })
        digest = hashlib.sha256(json.dumps(body, sort_keys=True).encode()).hexdigest()
        return {**body, "result_hash": digest,
                "created_utc": datetime.now(timezone.utc).isoformat(timespec="seconds")}

    def save(self, outdir: str) -> dict:
        os.makedirs(outdir, exist_ok=True)
        paths = {"claim_card": os.path.join(outdir, "claim_card.json"),
                 "results": os.path.join(outdir, "results.csv"),
                 "stability": os.path.join(outdir, "stability.png"),
                 "budget": os.path.join(outdir, "budget.png")}
        with open(paths["claim_card"], "w") as f:
            json.dump(self.claim_card(), f, indent=2)
        with open(paths["results"], "w", newline="") as f:
            w = csv.writer(f)
            w.writerow(["kind", "spec", "n_events", "estimate", "uncertainty", "shift_sigma", "z", "paired_z", "nested_z", "error"])
            for r in self.rows:
                w.writerow([r["kind"], r["label"], r["n_events"], r["estimate"], r["uncertainty"],
                            r["shift_sigma"], r["z"], r["paired_z"], r["nested_z"], r["error"] or ""])
        import matplotlib.pyplot as plt
        plt.close(self.stability_plot(paths["stability"]))
        plt.close(self.budget_plot(paths["budget"]))
        return paths
