#!/usr/bin/env python3
"""Rebuild gwtc_confident.csv from GWOSC (run on YOUR computer; needs internet, no extra packages).

    python tools/download_gwtc_confident.py                    # writes gwtc_confident_gwosc.csv
    python tools/download_gwtc_confident.py my_file.csv
    python tools/download_gwtc_confident.py --prefer latest    # use the newest listing's values for re-listed events

Columns written (same names an analyze.py-style script reads): name, run, mc_src, z, dist_mpc, snr, far, p_astro, gps, version, note
Runs follow GWOSC releases:  GWTC-1-confident -> O1/O2,  GWTC-2.1-confident -> O3a,  GWTC-3-confident -> O3b.

IMPORTANT: GWOSC's GWTC-2.1-confident list re-lists ten O1/O2 events (GW150914 ... GW170823) with updated
parameters. This script keeps ONE row per event name across all three catalogues (the run label stays with the
earliest catalogue). --prefer earliest (default) keeps the first listing's values (GWTC-1 era for those ten);
--prefer latest takes the later listing's values instead. Comparing the two is a version-sensitivity check.
Expected result: 90 unique events = 11 (O1/O2) + 44 (O3a) + 35 (O3b).
"""
import csv
import json
import statistics
import sys
import urllib.request

CATALOGS = [("GWTC-1-confident", "O1/O2"), ("GWTC-2.1-confident", "O3a"), ("GWTC-3-confident", "O3b")]
EXPECTED = {"O1/O2": (11, 990, 27.0, 13.1), "O3a": (44, 2080, 37.3, 11.4), "O3b": (35, 1620, 30.0, 10.4)}  # from the original summary
BASE = "https://gwosc.org/eventapi"
COLS = ["name", "run", "mc_src", "z", "dist_mpc", "snr", "far", "p_astro", "gps", "version", "note"]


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


def build(fetch=fetch_catalog, prefer="earliest"):
    """Returns (records, dropped_for_missing_values, duplicates). One record per event name across ALL catalogues."""
    if prefer not in ("earliest", "latest"):
        raise ValueError("prefer must be 'earliest' or 'latest'")
    recs, dropped, dups, seen = [], [], [], {}
    for cat, run in CATALOGS:
        best = {}
        for r in fetch(cat):
            rec, why = to_record(r, run)
            if rec is None:
                dropped.append(why)
                continue
            old = best.get(rec["name"])
            if old is None or (rec["version"] or 0) >= (old["version"] or 0):   # latest version within a catalogue
                best[rec["name"]] = rec
        for rec in sorted(best.values(), key=lambda x: x["gps"] or 0):
            old = seen.get(rec["name"])
            if old is None:
                seen[rec["name"]] = rec
                recs.append(rec)
            else:
                dups.append(f"{rec['name']} (listed in {old['run']} and again in {cat})")
                if prefer == "latest":      # take the later listing's values, keep the earliest run label
                    run0 = old["run"]
                    old.update(rec)
                    old["run"] = run0
                    old["note"] = (old["note"] + f" values from {cat} listing").strip()
    return recs, dropped, dups


def report(recs, dropped, dups):
    print(f"\n{len(recs)} unique events written (original summary: 90).  Dropped for missing values: {len(dropped)}")
    for d in dropped:
        print("   -", d)
    print(f"Events listed in more than one catalogue, kept once: {len(dups)}")
    for d in dups:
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


def main():
    import argparse
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("out", nargs="?", default="gwtc_confident_gwosc.csv")
    ap.add_argument("--prefer", choices=["earliest", "latest"], default="earliest",
                    help="for events listed in several catalogues, whose parameter values to keep (default: earliest)")
    a = ap.parse_args()
    recs, dropped, dups = build(prefer=a.prefer)
    with open(a.out, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(COLS)
        for r in recs:
            w.writerow([r[k] for k in COLS])
    report(recs, dropped, dups)
    print(f"\nwrote {a.out}  (prefer={a.prefer})")


if __name__ == "__main__":
    main()
