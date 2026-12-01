"""Offline tests for tools/download_gwtc_confident.py using fixtures shaped like verified GWOSC output."""
import importlib.util
import json
import os
import unittest

spec = importlib.util.spec_from_file_location(
    "dl", os.path.join(os.path.dirname(__file__), "..", "tools", "download_gwtc_confident.py"))
dl = importlib.util.module_from_spec(spec)
spec.loader.exec_module(dl)

# values for GW190421_213856 are taken from the GWOSC event page (chirp_mass_source 31.4, DL 2590, z 0.45, snr 10.7)
EV = {"GW190421_213856-v2": {"commonName": "GW190421_213856", "version": 2, "GPS": 1240221354.3,
                             "chirp_mass_source": 31.4, "luminosity_distance": 2590.0, "redshift": 0.45,
                             "network_matched_filter_snr": 10.7, "chirp_mass": None, "far": 0.012, "p_astro": 1.0},
      "GW190421_213856-v1": {"commonName": "GW190421_213856", "version": 1, "GPS": 1240221354.3,
                             "chirp_mass_source": 99.0, "luminosity_distance": 1.0, "redshift": 0.1,
                             "network_matched_filter_snr": 5.0},
      "GWdet-v1": {"commonName": "GWdet", "version": 1, "GPS": 1.0, "chirp_mass_source": None, "chirp_mass": 30.0,
                   "luminosity_distance": 500.0, "redshift": 0.1, "network_matched_filter_snr": 9.0, "far": 1.7},
      "GWbad-v1": {"commonName": "GWbad", "version": 1, "GPS": 2.0, "chirp_mass_source": 10.0,
                   "luminosity_distance": None, "redshift": 0.1, "network_matched_filter_snr": 9.0}}


class TestDownloader(unittest.TestCase):
    def test_json_parse_latest_version_derived_mass_and_drops(self):
        fake = lambda cat: dl.parse_json(json.dumps({"events": EV}))
        recs, dropped, dups = dl.build(fetch=fake)
        by = {r["name"]: r for r in recs if r["run"] == "O1/O2"}
        self.assertEqual(by["GW190421_213856"]["mc_src"], 31.4)          # v2 kept, v1 discarded
        self.assertAlmostEqual(by["GWdet"]["mc_src"], 30.0 / 1.1)        # derived from detector-frame chirp mass
        self.assertIn("derived", by["GWdet"]["note"])
        self.assertNotIn("GWbad", by)
        self.assertTrue(any("GWbad" in d and "luminosity_distance" in d for d in dropped))
        # the same events are listed in all three catalogues here, so each is kept once, under the first run
        self.assertEqual({r["run"] for r in recs}, {"O1/O2"})
        self.assertEqual(len(recs), len({r["name"] for r in recs}))
        self.assertEqual(len(dups), 4)    # two valid events re-listed in each of two later catalogues

    def test_event_relisted_in_a_later_catalogue_is_counted_once(self):
        a = {"GWA-v1": {"commonName": "GWA", "version": 1, "GPS": 1.0, "chirp_mass_source": 30.0,
                        "luminosity_distance": 500.0, "redshift": 0.1, "network_matched_filter_snr": 9.0}}
        a_later = {"GWA-v3": {"commonName": "GWA", "version": 3, "GPS": 1.0, "chirp_mass_source": 31.0,
                              "luminosity_distance": 520.0, "redshift": 0.1, "network_matched_filter_snr": 9.5}}
        b = {"GWB-v1": {"commonName": "GWB", "version": 1, "GPS": 2.0, "chirp_mass_source": 20.0,
                        "luminosity_distance": 900.0, "redshift": 0.2, "network_matched_filter_snr": 8.5}}
        listings = {"GWTC-1-confident": a, "GWTC-2.1-confident": {**a_later, **b}, "GWTC-3-confident": {}}
        fetch = lambda cat: dl.parse_json(json.dumps({"events": listings[cat]}))

        recs, _, dups = dl.build(fetch=fetch)                       # default: earliest listing wins
        by = {r["name"]: r for r in recs}
        self.assertEqual(sorted(by), ["GWA", "GWB"])                  # GWA appears once, not twice
        self.assertEqual(by["GWA"]["mc_src"], 30.0)
        self.assertEqual(by["GWA"]["run"], "O1/O2")
        self.assertEqual(by["GWB"]["run"], "O3a")
        self.assertEqual(len(dups), 1)
        self.assertIn("GWA", dups[0])

        recs2, _, dups2 = dl.build(fetch=fetch, prefer="latest")    # later values, earliest run label
        by2 = {r["name"]: r for r in recs2}
        self.assertEqual(by2["GWA"]["mc_src"], 31.0)
        self.assertEqual(by2["GWA"]["run"], "O1/O2")
        self.assertEqual(len(recs2), 2)
        self.assertEqual(len(dups2), 1)

    def test_prefer_must_be_earliest_or_latest(self):
        with self.assertRaises(ValueError):
            dl.build(fetch=lambda cat: [], prefer="newest")

    def test_ascii_parse_handles_none_and_skips_malformed(self):
        text = ("id commonName version redshift luminosity_distance\n"
                "A-v1 A 1 0.45 2590\nB-v1 B 1 None 100\nbroken row\n")
        rows = dl.parse_ascii(text)
        self.assertEqual(len(rows), 2)
        self.assertIsNone(rows[1]["redshift"])

    def test_output_columns_match_users_analysis_and_selcheck_loader(self):
        import csv, tempfile
        recs, _, _ = dl.build(fetch=lambda cat: dl.parse_json(json.dumps({"events": EV})))
        with tempfile.TemporaryDirectory() as d:
            path = os.path.join(d, "g.csv")
            with open(path, "w", newline="") as f:
                w = csv.writer(f); w.writerow(dl.COLS)
                for r in recs:
                    w.writerow([r[k] for k in dl.COLS])
            spec2 = importlib.util.spec_from_file_location(
                "ex", os.path.join(os.path.dirname(__file__), "..", "examples", "ligo_distance_chirpmass.py"))
            ex = importlib.util.module_from_spec(spec2); spec2.loader.exec_module(ex)

            class A:
                dist = mc = mc_src = z = snr = run = gps = id = None
            cat = ex.load(path, A)
        self.assertEqual(cat.n_events, len(recs))
        self.assertAlmostEqual(float(cat.events["Mc_det"][0]), recs[0]["mc_src"] * (1 + recs[0]["z"]))


if __name__ == "__main__":
    unittest.main()
