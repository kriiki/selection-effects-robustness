#!/usr/bin/env python3
"""Shrink an LVK sensitivity-estimate HDF file (GWTC-4.0 cumulative, O1-O4a) to a small CSV.

Run this on YOUR machine (needs h5py). The raw files are 250-650 MB each.

    pip install h5py numpy
    python extract_gwtc4_injections.py path/to/injections.hdf out_prefix \
        [--far-max 10] [--snr-min 8] [--max-rows 300000] [--spins cartesian|polar]

Writes  out_prefix.csv  and  out_prefix.json  (the file attributes + what was done).

What it keeps and why (per gwtc-4_o1234a_sensitivity-estimates.md):
  * The file stores ONLY injections that might be detected; `total_generated` is the true
    denominator. We keep that number and never recompute it from row counts.
  * A row is "found" when  snr > snr_thr  OR  min-over-searches(far) < far_thr.
    We pre-filter at LOOSE thresholds (--far-max, --snr-min). You may later tighten thresholds
    exactly, but you cannot loosen them past what you kept here.
  * If --max-rows subsamples, kept rows get weights *= 1/fraction, so importance-sampling sums
    stay unbiased (they gain Monte-Carlo noise). Fraction is recorded in the JSON.
  * pdet = sum(weights[sel] * exp(lnp[sel] - lnpdraw[sel])) / total_generated   (from the .md)
"""
import argparse
import csv
import json

import numpy as np

CART = "lnpdraw_mass1_source_mass2_source_redshift_spin1x_spin1y_spin1z_spin2x_spin2y_spin2z"
POLAR = ("lnpdraw_mass1_source_mass2_source_redshift_spin1_magnitude_spin1_polar_angle_"
         "spin1_azimuthal_angle_spin2_magnitude_spin2_polar_angle_spin2_azimuthal_angle")
SNR = "semianalytic_observed_phase_maximized_snr_net"
KEEP = ["mass1_source", "mass2_source", "redshift", "luminosity_distance", "time_geocenter", "inclination"]


def _s(x):
    return x.decode() if isinstance(x, bytes) else str(x)


def build_table(fields, attrs, far_max=10.0, snr_min=8.0, max_rows=None, spins="cartesian", seed=0):
    """fields: dict name -> 1-D array (only the columns you loaded); attrs: file attributes.
    Returns (columns: dict of arrays, info: dict)."""
    searches = [_s(s) for s in attrs["searches"]]
    far_cols = [f"{s}_far" for s in searches if f"{s}_far" in fields]
    n = len(fields["weights"])
    far = np.min([fields[c] for c in far_cols], axis=0) if far_cols else np.full(n, np.inf)
    snr = fields[SNR] if SNR in fields else np.zeros(n)
    keep = (far <= far_max) | (snr >= snr_min)
    lncol = CART if spins == "cartesian" else POLAR
    cols = {k: fields[k][keep] for k in KEEP if k in fields}
    cols.update(far_min=far[keep], snr_semianalytic=snr[keep], weights=fields["weights"][keep].astype(float),
                lnpdraw=fields[lncol][keep])
    frac = 1.0
    if max_rows is not None and keep.sum() > max_rows:
        frac = max_rows / keep.sum()
        idx = np.random.default_rng(seed).random(keep.sum()) < frac
        cols = {k: v[idx] for k, v in cols.items()}
        cols["weights"] = cols["weights"] / frac
    info = {"total_generated": float(attrs["total_generated"]),
            "total_analysis_time_s": float(attrs["total_analysis_time"]),
            "searches": searches, "far_columns_used": far_cols, "prefilter_far_max_per_yr": far_max,
            "prefilter_snr_min": snr_min, "rows_in_file": int(n), "rows_kept_prefilter": int(keep.sum()),
            "rows_written": int(len(cols["weights"])), "subsample_fraction": frac,
            "spins": spins, "lnpdraw_column": lncol}
    return cols, info


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("hdf"); ap.add_argument("out_prefix")
    ap.add_argument("--far-max", type=float, default=10.0, help="keep injections with FAR <= this [1/yr]")
    ap.add_argument("--snr-min", type=float, default=8.0, help="keep injections with semianalytic SNR >= this")
    ap.add_argument("--max-rows", type=int, default=None)
    ap.add_argument("--spins", choices=["cartesian", "polar"], default="cartesian")
    a = ap.parse_args()
    import h5py  # imported late so the core logic can be tested without it
    with h5py.File(a.hdf, "r") as f:
        attrs = dict(f.attrs.items())
        have = set(f["events"].dtype.names)
        searches = [_s(s) for s in attrs["searches"]]
        want = set(KEEP) | {"weights", SNR, CART if a.spins == "cartesian" else POLAR}
        want |= {f"{s}_far" for s in searches}
        missing = {"weights"} - have
        if missing:
            raise SystemExit(f"required field(s) missing: {missing}. Fields present: {sorted(have)}")
        fields = {k: f["events"][k][:] for k in want if k in have}
    cols, info = build_table(fields, attrs, a.far_max, a.snr_min, a.max_rows, a.spins)
    with open(a.out_prefix + ".csv", "w", newline="") as fh:
        w = csv.writer(fh); w.writerow(list(cols))
        for row in zip(*cols.values()):
            w.writerow([repr(float(v)) for v in row])
    with open(a.out_prefix + ".json", "w") as fh:
        json.dump(info, fh, indent=2)
    print(json.dumps(info, indent=2))


if __name__ == "__main__":
    main()
