#!/usr/bin/env python3
"""Rebuild gwtc_confident.csv from GWOSC (run this on YOUR computer; needs internet, no extra packages).

    python tools/download_gwtc_confident.py                 # writes gwtc_confident_gwosc.csv
    python tools/download_gwtc_confident.py my_file.csv

Columns written (same names the original analyze.py reads): name, run, mc_src, z, dist_mpc, snr  (+ gps, version)
Runs follow GWOSC releases:  GWTC-1-confident -> O1/O2,  GWTC-2.1-confident -> O3a,  GWTC-3-confident -> O3b.
Values are GWOSC's posterior medians for the default parameter set, i.e. no hand typing.

It also prints per-run counts and medians next to the numbers in the original project summary so you can see
at once whether this table matches the one you used. Differences are expected to be small but are not
guaranteed to be zero (e.g. GWTC-2 vs GWTC-2.1 parameter estimates).
"""
import csv
import json
import statistics
import sys
import urllib.request

CATALOGS = [("GWTC-1-confident", "O1/O2"), ("GWTC-2.1-confident", "O3a"), ("GWTC-3-confident", "O3b")]
EXPECTED = {"O1/O2": (11, 990, 27.0, 13.1), "O3a": (44, 2080, 37.3, 11.4), "O3b": (35, 1620, 30.0, 10.4)}  # summary
BASE = "https://gwosc.org/eventapi"


def _get(url):
    req = urllib.request.Request(url, headers={"User-Agent": "selcheck-downloader/0.1"})
    with urllib.request.urlopen(req, timeout=60) as r:
        return r.read().decode("utf-8", "replace")


def _num(v):
    try:
        x = float(v)
        return x if x == x else None
    except (TypeError, ValueError):
        return None


def parse_json(text):
    """GWOSC json: {"events": {"GW150914-v3": {"commonName":..., "GPS":..., "version":..., ...}}}"""
    obj = json.loads(text)
    ev = obj.get("events", obj)
    return [dict(v, _key=k) for k, v in ev.items() if isinstance(v, dict)]


def parse_ascii(text):
    """GWOSC ascii: first non-comment line = header, then one whitespace-separated row per event ('None' = missing)."""
    lines = [l for l in text.splitlines() if l.strip() and not l.lstrip().startswith("#")]
    head = lines[0].split()
    out, bad = [], 0
    for l in lines[1:]:
        tok = l.split()
        if len(tok) != len(head):
            bad += 1
            continue
        out.append({h: (None if t == "None" else t) for h, t in zip(head, tok)})
    if bad:
        print(f"  warning: skipped {bad} malformed ascii row(s)")
    return out


def fetch_catalog(cat):
    errs = []
    for kind, parser in (("json", parse_json), ("ascii", parse_ascii)):
        try:
            rows = parser(_get(f"{BASE}/{kind}/{cat}/"))
            if rows:
                return rows
            errs.append(f"{kind}: empty")
        except Exception as e:  # network, format...
            errs.append(f"{kind}: {type(e).__name__}: {e}")
    raise SystemExit(f"could not fetch {cat}: {'; '.join(errs)}")


def to_record(r, run):
    """One GWOSC event dict -> output record, or (None, reason)."""
    name = r.get("commonName") or r.get("id") or r.get("_key")
    z, dl, snr = _num(r.get("redshift")), _num(r.get("luminosity_distance")), _num(r.get("network_matched_filter_snr"))
    mc_src, note = _num(r.get("chirp_mass_source")), ""
    if mc_src is None and _num(r.get("chirp_mass")) is not None and z is not None:
        mc_src, note = _num(r.get("chirp_mass")) / (1 + z), "mc_src derived from detector-frame chirp_mass"
    missing = [k for k, v in (("chirp_mass_source", mc_src), ("redshift", z), ("luminosity_distance", dl),
                              ("network_matched_filter_snr", snr)) if v is None]
    if missing:
        return None, f"{name}: missing {', '.join(missing)}"
    return {"name": name, "run": run, "mc_src": mc_src, "z": z, "dist_mpc": dl, "snr": snr,
            "far": _num(r.get("far")), "p_astro": _num(r.get("p_astro")),
            "gps": _num(r.get("GPS")), "version": _num(r.get("version")), "note": note}, None


def build(fetch=fetch_catalog):
    recs, dropped = [], []
    for cat, run in CATALOGS:
        best = {}
        for r in fetch(cat):
            rec, why = to_record(r, run)
            if rec is None:
                dropped.append(why)
                continue
            old = best.get(rec["name"])
            if old is None or (rec["version"] or 0) >= (old["version"] or 0):   # keep the latest version
                best[rec["name"]] = rec
        recs += sorted(best.values(), key=lambda x: x["gps"] or 0)
    return recs, dropped


def report(recs, dropped):
    print(f"\n{len(recs)} events written (expected: 90).  Dropped for missing values: {len(dropped)}")
    for d in dropped:
        print("   -", d)
    print(f"\n{'run':<7}{'n':>4} {'(summary)':>9}{'med dist':>10}{'(summary)':>10}{'med Mc_src*(1+z)':>18}{'(summary)':>10}{'med snr':>9}{'(summary)':>10}")
    for run, (n0, d0, m0, s0) in EXPECTED.items():
        rs = [r for r in recs if r["run"] == run]
        if not rs:
            print(f"{run:<7}   0")
            continue
        md = statistics.median(r["dist_mpc"] for r in rs)
        mm = statistics.median(r["mc_src"] * (1 + r["z"]) for r in rs)
        ms = statistics.median(r["snr"] for r in rs)
        print(f"{run:<7}{len(rs):>4} {n0:>9}{md:>10.0f}{d0:>10}{mm:>18.1f}{m0:>10}{ms:>9.1f}{s0:>10}")


COLS = ["name", "run", "mc_src", "z", "dist_mpc", "snr", "far", "p_astro", "gps", "version", "note"]


def apply_far_filter(recs, far_max=None):
    """far_max given: keep events with a listed false alarm rate below it (1/yr).
    far_max None: keep every event that HAS a listed rate (drops only those with none listed)."""
    return [r for r in recs if r["far"] is not None and (far_max is None or r["far"] < far_max)]


def far_summary(recs):
    print("\nevents per run by false alarm rate (1/yr), as given by GWOSC:")
    for run in EXPECTED:
        rs = [r for r in recs if r["run"] == run]
        known = [r for r in rs if r["far"] is not None]
        print(f"  {run:<6} total {len(rs):>3} | far<1: {sum(r['far'] < 1 for r in known):>3} | far<2: "
              f"{sum(r['far'] < 2 for r in known):>3} | far unknown: {len(rs) - len(known)}")


def main():
    import argparse
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("out", nargs="?", default="gwtc_confident_gwosc.csv")
    ap.add_argument("--far-max", type=float, default=None,
                    help="keep only events with a listed false alarm rate below this (per year). NOTE: --far-max 1 "
                         "did NOT reproduce the summary's counts (O3b fell to 24, not 35)")
    ap.add_argument("--drop-unknown-far", action="store_true",
                    help="drop only events whose false alarm rate GWOSC does not list (10 in O3a); "
                         "check whether the O3a medians then match the summary (2080 Mpc, 37.3, 11.4)")
    a = ap.parse_args()
    recs, dropped = build()
    far_summary(recs)
    if a.far_max is not None:
        recs = apply_far_filter(recs, a.far_max)
        print(f"\nkept events with far < {a.far_max}/yr")
    elif a.drop_unknown_far:
        recs = apply_far_filter(recs, None)
        print("\nkept events that have a listed false alarm rate (dropped those with none)")
    with open(a.out, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(COLS)
        for r in recs:
            w.writerow([r[k] for k in COLS])
    report(recs, dropped)
    print(f"\nwrote {a.out}")


if __name__ == "__main__":
    main()
