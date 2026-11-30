"""Robustness of the distance ~ chirp_mass^slope result (the 90-event GWTC analysis).

Original analysis: least-squares fit of log10(D) on log10(Mc_det), bootstrapped over events (slope 0.85,
95% 0.73-0.97; horizon-scaling theory 5/6 = 0.833). No injections or selection correction are used,
so this is a DATA-ONLY robustness check. It asks: does the exponent survive changing which events
are used? Theory predicts YES for any SNR threshold or observing-run sensitivity (they rescale the
horizon but not the exponent), unless the population has an edge or the inspiral assumption breaks.

Usage:
  python examples/ligo_distance_chirpmass.py                 # synthetic demo (no edge, then edge)
  python examples/ligo_distance_chirpmass.py events.csv      # e.g. gwtc_confident_gwosc.csv
Column names are guessed; override with --dist --mc --snr --run --id (see CANDIDATES below).
Run assignment: a `run` column is used if present; else a GPS column (approximate boundaries, check them).
"""
import argparse
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from selcheck import Catalogue, Study, make_ols_slope_estimator, simulate_horizon_catalogue  # noqa: E402

CANDIDATES = {
    "dist": ["dist_mpc", "luminosity_distance", "luminosity_distance_mpc", "distance", "dl", "d_l", "D"],
    "mc": ["chirp_mass_det", "mc_det", "Mc_det", "chirp_mass_detector"],
    "mc_src": ["chirp_mass_source", "chirp_mass", "mc_src", "Mc"],
    "z": ["redshift", "z"],
    "snr": ["network_matched_filter_snr", "snr", "SNR", "network_snr"],
    "run": ["run", "obs_run", "catalog_run"],
    "gps": ["gps", "GPS", "time", "gps_time"],
    "id": ["id", "name", "commonName", "event", "event_name"],
}


def pick(cols, names, override=None):
    if override:
        if override not in cols:
            raise SystemExit(f"column {override!r} not in file; columns: {sorted(cols)}")
        return override
    return next((n for n in names if n in cols), None)


def load(path, a):
    ev = Catalogue._read_csv(path)
    cols = set(ev)
    d, mc, mcs, z = (pick(cols, CANDIDATES[k], getattr(a, k, None)) for k in ("dist", "mc", "mc_src", "z"))
    snr, run, gps, eid = (pick(cols, CANDIDATES[k], getattr(a, k, None)) for k in ("snr", "run", "gps", "id"))
    if d is None:
        raise SystemExit(f"no distance column found; columns: {sorted(cols)}")
    out = {"D": ev[d].astype(float)}
    if mc:
        out["Mc_det"] = ev[mc].astype(float)
    elif mcs and z:
        out["Mc_det"] = ev[mcs].astype(float) * (1 + ev[z].astype(float))
        print(f"NOTE: Mc_det = {mcs} x (1+{z}); that is the redshifted (detector-frame) mass, as in the original analysis.")
    else:
        raise SystemExit(f"need a detector-frame chirp mass, or source chirp mass + redshift; columns: {sorted(cols)}")
    if snr:
        out["snr"] = ev[snr].astype(float)
    if run:
        out["run"] = ev[run].astype(str)
    elif gps:
        g = ev[gps].astype(float)
        out["run"] = np.where(g < 1.2e9, "O1/O2", np.where(g < 1.2553e9, "O3a", "O3b"))  # approximate splits
        print("NOTE: runs assigned from GPS with approximate boundaries; verify against run labels you trust.")
    out["id"] = ev[eid] if eid else np.arange(len(out["D"]))
    return Catalogue(events=out, meta={"source": os.path.basename(path)})


def study(cat, seed=1, n_boot=1000):
    fit = make_ols_slope_estimator("Mc_det", "D")
    st = Study(cat, fit, seed=seed, max_combined=30, min_events=10, extremal_column="Mc_det")
    have = cat.events
    if "run" in have:
        runs = sorted(set(have["run"]))
        st.add_cut("category", column="run", keep=[[r] for r in runs], family="run")
    if "snr" in have:
        st.add_cut("threshold", column="snr", values=[9, 10, 11, 12, 13])
    st.add_cut("threshold", column="Mc_det", values=[20, 30, 50], direction="<=", name="mass_upper")
    st.add_cut("threshold", column="Mc_det", values=[5, 10], direction=">=", name="mass_lower")
    st.add_cut("subset", fraction=0.5, n=10, seed=seed)
    st.add_cut("drop_one", by="id")
    st.bootstrap(n_boot)
    return st.run()


def show(report, label, out=None):
    print(f"\n=== {label} ===\n{report}")
    print(report.table(8))
    print("\nsingle cuts (slope +/- classical sigma; z uses paired bootstrap where available):")
    for r in report.rows:
        if r["kind"] == "single" and r["families"][0] != "drop_one" and r["families"][0] != "subset":
            if r["estimate"] is None:
                print(f"  {r['label']:<22} n={r['n_events']:<4} (too few events: {r['error']})")
            else:
                print(f"  {r['label']:<22} n={r['n_events']:<4} slope={r['estimate']:.3f} +/- {r['uncertainty']:.3f}   z={r['z']:+.1f}")
    print("per-family z_rms:", {k: round(v, 2) for k, v in report.summary["z_rms_by_family"].items()})
    b = report.baseline
    print(f"baseline slope {b['estimate']:.3f} +/- {b['uncertainty']:.3f}  (n={b['n_events']})")
    inf = report.influence(3)
    print("most influential single events (drop-one):",
          [(i["object"], round(i["shift_sigma"], 2), "EXTREMAL in Mc_det" if i["extremal"] else "") for i in inf])
    cmp = report.compare_to_published(5 / 6, 0.0)
    print(f"vs horizon theory 5/6: gap {cmp['gap']:+.3f} = {cmp['gap_in_sigma']:+.1f} sigma")
    if out:
        report.save(out)
        print("saved to", out)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("csv", nargs="?")
    for k in ("dist", "mc", "mc_src", "z", "snr", "run", "gps", "id"):
        ap.add_argument("--" + k)
    ap.add_argument("--boot", type=int, default=1000)
    a = ap.parse_args()
    here = os.path.dirname(__file__)
    if a.csv:
        cat = load(a.csv, a)
        print(cat)
        show(study(cat, n_boot=a.boot), "your data", os.path.join(here, "output", "ligo_distance_mc"))
    else:
        for name, edge in (("synthetic, NO population edge (theory should hold)", None),
                           ("synthetic, population edge at 3000 Mpc (theory broken)", 3000.0)):
            show(study(simulate_horizon_catalogue(seed=4, d_edge=edge), n_boot=300), name,
                 os.path.join(here, "output", "ligo_demo_" + ("noedge" if edge is None else "edge")))
