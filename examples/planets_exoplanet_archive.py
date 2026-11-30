"""Run selcheck on the NASA Exoplanet Archive composite table (PSCompPars).

Quantity: OLS slope of log10(R/Rearth) vs log10(P/day) for small transiting planets.
IMPORTANT: this table has no completeness/injection data, so these are UNCORRECTED
(data-only) cuts. Results show sensitivity to survey/selection, not a corrected value.

Usage: python examples/planets_exoplanet_archive.py path/to/PSCompPars.csv [outdir]
"""
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from selcheck import Catalogue, Custom, Study  # noqa: E402

path = sys.argv[1]
outdir = sys.argv[2] if len(sys.argv) > 2 else os.path.join(os.path.dirname(__file__), "output", "planets")

df = pd.read_csv(path, comment="#", low_memory=False)
m = ((df.discoverymethod == "Transit") & (df.pl_rade.notna()) & (df.pl_orbper.notna())
     & (df.pl_radelim == 0) & (df.pl_orbperlim == 0)
     & df.pl_rade.between(0.5, 4.0) & df.pl_orbper.between(1, 100))
d = df[m].reset_index(drop=True)
print(f"selected {len(d)} of {len(df)} planets (transit, 0.5<R<4 Re, 1<P<100 d, no limit flags)")

events = {
    "id": np.arange(len(d)),
    "hostid": pd.factorize(d.hostname)[0],
    "time": d.disc_year.to_numpy(float),
    "logP": np.log10(d.pl_orbper.to_numpy(float)),
    "logR": np.log10(d.pl_rade.to_numpy(float)),
    "sy_dist": d.sy_dist.to_numpy(float),
    "facility": d.disc_facility.fillna("unknown").astype(str).to_numpy(),
    "controversial": d.pl_controv_flag.to_numpy(float),
}
cat = Catalogue(events=events, meta={"source": os.path.basename(path), "note": "no selection function"})


def ols_slope(c):
    x, y = c.events["logP"], c.events["logR"]
    ok = np.isfinite(x) & np.isfinite(y)
    x, y = x[ok], y[ok]
    n = len(x)
    sxx = np.sum((x - x.mean()) ** 2)
    b = np.sum((x - x.mean()) * (y - y.mean())) / sxx
    resid = y - (y.mean() + b * (x - x.mean()))
    return b, float(np.sqrt(np.sum(resid ** 2) / (n - 2) / sxx))


# --- independent verification of the estimator against numpy's own fit ---
b, s = ols_slope(cat)
b_np = np.polyfit(events["logP"], events["logR"], 1)[0]
print(f"baseline slope {b:.4f} +/- {s:.4f}   (numpy polyfit: {b_np:.4f}; diff {abs(b-b_np):.2e})")
assert abs(b - b_np) < 1e-9


def excl(names):
    return lambda c, consistent=True: c.select_events(~np.isin(c.events["facility"], names))


def only(name):
    return lambda c, consistent=True: c.select_events(c.events["facility"] == name)


study = Study(cat, ols_slope, seed=7, max_combined=60)
study.add_cut("time", windows=[(1992, 2013), (2014, 2016), (2017, 2019), (2020, 2022), (2023, 2026), (2014, 2026)])
study.add_family("facility", [
    Custom(excl(["Kepler"]), "exclude Kepler", "facility", 0),
    Custom(excl(["Transiting Exoplanet Survey Satellite (TESS)"]), "exclude TESS", "facility", 1),
    Custom(excl(["K2"]), "exclude K2", "facility", 2),
    Custom(excl(["Kepler", "K2", "Transiting Exoplanet Survey Satellite (TESS)"]), "ground/other only", "facility", 3),
    Custom(only("Kepler"), "Kepler only", "facility", 4),
])
study.add_cut("threshold", column="sy_dist", values=[300, 600, 1000, 1500], direction="<=")
study.add_family("controversial", [Custom(lambda c, consistent=True: c.select_events(c.events["controversial"] == 0),
                                          "drop controversial", "controversial", 0)])
study.add_cut("subset", fraction=0.5, n=20, seed=100)
study.add_cut("drop_one", by="hostid")
study.bootstrap(n=300)
report = study.run()

print("\n", report, "\n")
print(report.table(12))
print("\nper-family z_rms:", {k: round(v, 2) for k, v in report.summary["z_rms_by_family"].items()})
print("variation budget:", {k: (round(v, 4) if isinstance(v, float) else v) for k, v in report.budget.items()
                            if k in ("sampling_sigma_reported", "sampling_sigma_bootstrap", "selection_excess_max",
                                     "selection_excess_family")})
print("\nsingle-family estimates:")
for r in report.rows:
    if r["kind"] == "single" and r["families"][0] in ("time", "facility", "threshold", "controversial"):
        z = r["nested_z"]
        print(f"  {r['families'][0]:<13}{r['label']:<22} n={r['n_events']:<5}"
              + (f" slope={r['estimate']:.3f}+/-{r['uncertainty']:.3f}  nested z={z:+.1f}" if r["estimate"] is not None
                 else f" FAILED: {r['error']}"))
print("\ntop host-star influence:", [(i["object"], round(i["shift_sigma"], 2)) for i in report.influence(3)])
paths = report.save(outdir)
print("saved:", paths["claim_card"])
