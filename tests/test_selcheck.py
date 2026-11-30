import json
import os
import sys
import unittest

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from selcheck import (Catalogue, Category, DropOne, Study, Threshold, TimeWindow,  # noqa: E402
                     make_powerlaw_estimator, make_weighted_slope_estimator, simulate_catalogue,
                     simulate_survey_catalogue, simulate_horizon_catalogue, make_ols_slope_estimator)

AWARE = make_powerlaw_estimator("x", 1, 100, True)
NAIVE = make_powerlaw_estimator("x", 1, 100, False)
WINDOWS = [(2015, 2018), (2016, 2019), (2017, 2020), (2018, 2021), (2015, 2019), (2017, 2021)]


class TestCuts(unittest.TestCase):
    def setUp(self):
        self.cat = simulate_catalogue(n_events=90, seed=1, n_inj=5000)

    def test_time_cut_transforms_selection_model_too(self):
        c = TimeWindow(2016, 2018).apply(self.cat, consistent=True)
        self.assertTrue(np.all((c.injections["time"] >= 2016) & (c.injections["time"] <= 2018)))
        self.assertAlmostEqual(c.obs_time, 2.0)
        self.assertLess(c.n_events, self.cat.n_events)
        d = TimeWindow(2016, 2018).apply(self.cat, consistent=False)
        self.assertEqual(d.n_injections, self.cat.n_injections)   # data-only: untouched
        self.assertAlmostEqual(d.obs_time, 6.0)

    def test_threshold_cut_updates_found_and_keeps_denominator(self):
        c = Threshold("stat", 10).apply(self.cat, consistent=True)
        self.assertEqual(c.n_injections, self.cat.n_injections)
        self.assertTrue(np.all(c.injections["stat"][c.injections["found"]] >= 10))
        self.assertTrue(np.all(c.events["stat"] >= 10))
        self.assertLess(c.n_found, self.cat.n_found)

    def test_drop_one(self):
        c = DropOne(5).apply(self.cat)
        self.assertEqual(c.n_events, self.cat.n_events - 1)
        self.assertNotIn(5, c.events["id"])
        self.assertEqual(c.n_injections, self.cat.n_injections)

    def test_original_catalogue_not_mutated(self):
        before = self.cat.fingerprint()
        Threshold("stat", 12).apply(self.cat); TimeWindow(2016, 2017).apply(self.cat)
        self.assertEqual(before, self.cat.fingerprint())


class TestEstimator(unittest.TestCase):
    def test_selection_aware_recovers_truth_and_naive_does_not(self):
        z_aware, naive_err = [], []
        for seed in range(12):
            cat = simulate_catalogue(n_events=150, seed=300 + seed, n_inj=20000)
            e, s = AWARE(cat)
            z_aware.append((e - 2.3) / s)
            naive_err.append(NAIVE(cat)[0] - 2.3)
        self.assertLess(abs(np.mean(z_aware)), 0.9)
        self.assertLess(np.std(z_aware), 1.4)
        self.assertLess(np.mean(naive_err), -0.5)  # naive is strongly biased low


class TestStudy(unittest.TestCase):
    def test_planted_bias_is_flagged_only_without_consistent_cuts(self):
        consistent_fragile = naive_stable = 0
        for seed in range(8):
            cat = simulate_catalogue(n_events=90, seed=900 + seed, sens_trend=1.0, n_inj=20000)
            vc = Study(cat, AWARE, seed=seed, consistent=True, max_combined=0).add_cut(
                "time", windows=WINDOWS).run().summary["verdict"]
            vn = Study(cat, AWARE, seed=seed, consistent=False, max_combined=0).add_cut(
                "time", windows=WINDOWS).run().summary["verdict"]
            consistent_fragile += vc == "fragile"
            naive_stable += vn == "stable"
        self.assertLessEqual(consistent_fragile, 1)   # few false alarms
        self.assertLessEqual(naive_stable, 1)         # drift is almost always detected

    def test_no_drift_control_is_stable_in_both_modes(self):
        for consistent in (True, False):
            hits = 0
            for seed in range(6):
                cat = simulate_catalogue(n_events=90, seed=700 + seed, sens_trend=0.0, n_inj=20000)
                v = Study(cat, AWARE, seed=seed, consistent=consistent, max_combined=0).add_cut(
                    "time", windows=WINDOWS).run().summary["verdict"]
                hits += v != "fragile"
            self.assertGreaterEqual(hits, 5)

    def test_reproducible_with_same_seed(self):
        cat = simulate_catalogue(n_events=60, seed=4, n_inj=8000)

        def go():
            return (Study(cat, AWARE, seed=11).add_cut("time", windows=WINDOWS)
                    .add_cut("drop_one", by="id").bootstrap(30).run())
        a, b = go().claim_card(), go().claim_card()
        self.assertEqual(a["result_hash"], b["result_hash"])
        self.assertEqual(a["config"]["data_fingerprint"], cat.fingerprint())

    def test_combined_specs_are_capped(self):
        cat = simulate_catalogue(n_events=60, seed=5, n_inj=8000)
        r = (Study(cat, AWARE, seed=1, max_combined=10).add_cut("time", windows=WINDOWS)
             .add_cut("drop_one", by="id").run())
        self.assertEqual(sum(1 for x in r.rows if x["kind"] == "combined"), 10)
        self.assertTrue(all(len(x["labels"]) >= 2 for x in r.rows if x["kind"] == "combined"))

    def test_failures_are_recorded_not_raised(self):
        cat = simulate_catalogue(n_events=60, seed=6, n_inj=8000)
        r = Study(cat, AWARE, min_events=50).add_cut("time", windows=[(2015, 2016), (2015, 2021)]).run()
        self.assertTrue(any(x["error"] for x in r.rows))
        self.assertEqual(r.n_failed, sum(1 for x in r.rows if x["error"]))

    def test_claim_card_is_json_and_compare_to_published(self):
        cat = simulate_catalogue(n_events=60, seed=7, n_inj=8000)
        r = Study(cat, AWARE, extremal_column="x").add_cut("drop_one", by="id").bootstrap(20).run()
        card = json.loads(json.dumps(r.claim_card()))
        self.assertIn("limits", card)
        cmp = r.compare_to_published(r.baseline["estimate"] + 0.1, 0.1)
        self.assertAlmostEqual(cmp["gap"], -0.1)
        self.assertAlmostEqual(cmp["combined_sigma"], float(np.hypot(r.baseline["uncertainty"], 0.1)))
        inf = r.influence(3)
        self.assertEqual(len(inf), 3)
        self.assertIn(inf[0]["extremal"], (True, False))

    def test_catalogue_without_selection_model_is_labelled_uncorrected(self):
        cat = simulate_catalogue(n_events=60, seed=9, n_inj=8000)
        bare = Catalogue(events=cat.events)
        r = Study(bare, NAIVE).add_cut("drop_one", by="id").run()
        self.assertFalse(r.config["selection_model_present"])
        self.assertIn("no selection model", repr(r))

    def test_csv_roundtrip_loader(self):
        import tempfile
        cat = simulate_catalogue(n_events=30, seed=8, n_inj=500)
        with tempfile.TemporaryDirectory() as d:
            ev, inj = os.path.join(d, "e.csv"), os.path.join(d, "i.csv")
            for path, block in ((ev, cat.events), (inj, cat.injections)):
                with open(path, "w") as f:
                    f.write(",".join(block) + "\n")
                    for row in zip(*block.values()):
                        f.write(",".join(str(v) for v in row) + "\n")
            c2 = Catalogue.from_csv(ev, inj)
        self.assertEqual(c2.n_events, 30)
        self.assertEqual(c2.n_found, cat.n_found)


BOX = dict(logp=(0.0, 1.3), logr=(float(np.log10(0.9)), float(np.log10(4.0))))
WFIT = make_weighted_slope_estimator("logP", "logR", BOX["logp"], BOX["logr"], True)
WNAIVE = make_weighted_slope_estimator("logP", "logR", BOX["logp"], BOX["logr"], False)


class TestSurveys(unittest.TestCase):
    def test_category_cut_filters_injections_only_when_consistent(self):
        cat = simulate_survey_catalogue(seed=1)
        c = Category("survey", ["B"]).apply(cat, consistent=True)
        self.assertTrue(np.all(c.events["survey"] == "B") and np.all(c.injections["survey"] == "B"))
        d = Category("survey", ["B"]).apply(cat, consistent=False)
        self.assertEqual(d.n_injections, cat.n_injections)

    def test_weighted_estimator_recovers_truth_and_naive_is_biased(self):
        aware_err, naive_err = [], []
        for seed in range(20):
            cat = simulate_survey_catalogue(seed=50 + seed)
            t = cat.meta["truth_slope"]
            aware_err.append(WFIT(cat)[0] - t)
            naive_err.append(WNAIVE(cat)[0] - t)
        # measured over 40 seeds: aware +0.0005 (sd 0.0076), naive +0.0104 (sd 0.0059)
        self.assertLess(abs(np.mean(aware_err)), 0.004)
        self.assertGreater(np.mean(naive_err), 0.005)

    def test_survey_cuts_flag_inconsistent_mode_not_consistent_mode(self):
        fragile = {True: 0, False: 0}
        for seed in range(8):
            cat = simulate_survey_catalogue(seed=70 + seed)
            for cons in (True, False):
                st = Study(cat, WFIT, seed=seed, consistent=cons, max_combined=0)
                st.add_cut("category", column="survey", keep=[["A"], ["B"]])
                st.add_cut("threshold", column="stat", values=[8.5, 9.5, 11])
                st.add_cut("subset", fraction=0.5, n=6, seed=seed)
                fragile[cons] += st.run().summary["verdict"] == "fragile"
        self.assertLessEqual(fragile[True], 2)
        self.assertGreaterEqual(fragile[False], 7)


OLS = make_ols_slope_estimator("Mc_det", "D")


class TestHorizon(unittest.TestCase):
    def test_ols_matches_numpy(self):
        cat = simulate_horizon_catalogue(seed=1)
        b, se = OLS(cat)
        ref = np.polyfit(np.log10(cat.events["Mc_det"]), np.log10(cat.events["D"]), 1)[0]
        self.assertAlmostEqual(b, ref, places=9)
        self.assertGreater(se, 0)

    def test_horizon_scaling_recovers_five_sixths_without_edge_and_breaks_with_edge(self):
        no_edge = [OLS(simulate_horizon_catalogue(seed=s))[0] for s in range(30)]
        edge = [OLS(simulate_horizon_catalogue(seed=s, d_edge=3000.0))[0] for s in range(30)]
        self.assertLess(abs(np.mean(no_edge) - 5 / 6), 0.03)   # measured: 0.821-0.832 over 40 seeds
        self.assertLess(np.mean(edge), 0.6)                      # measured: ~0.43

    def test_paired_bootstrap_z_is_used_when_bootstrapping(self):
        cat = simulate_horizon_catalogue(seed=2)
        st = Study(cat, OLS, seed=1, max_combined=0, min_events=10)
        st.add_cut("threshold", column="snr", values=[9, 10, 11]).add_cut("drop_one", by="id").bootstrap(60)
        r = st.run()
        thr = [x for x in r.rows if x["families"][0] == "threshold" and x["estimate"] is not None]
        self.assertTrue(thr and all(x["paired_z"] is not None for x in thr))
        drops = [x for x in r.rows if x["families"][0] == "drop_one" and x["estimate"] is not None]
        self.assertTrue(all(x["paired_z"] is None for x in drops))   # drop-one keeps nested z
        self.assertEqual(r.summary["z_method"], "paired_bootstrap")

    def test_loader_reads_the_users_csv_format_and_matches_scipy(self):
        import csv, importlib.util, tempfile
        try:
            from scipy import stats
        except ImportError:
            self.skipTest("scipy not installed")
        spec = importlib.util.spec_from_file_location(
            "ex", os.path.join(os.path.dirname(__file__), "..", "examples", "ligo_distance_chirpmass.py"))
        ex = importlib.util.module_from_spec(spec); spec.loader.exec_module(ex)
        e = simulate_horizon_catalogue(seed=11).events
        z = e["D"] / 4500.0
        rows = list(zip([f"GWsim{i}" for i in e["id"]], e["run"], e["Mc_det"] / (1 + z), z, e["D"], e["snr"]))
        rows.append(("GW170817like", "O1/O2", 1.186, 0.0098, 40.0, 32.4))      # extreme-x leverage point
        with tempfile.TemporaryDirectory() as d:
            path = os.path.join(d, "gwtc_confident.csv")      # columns exactly as in analyze.py
            with open(path, "w", newline="") as f:
                w = csv.writer(f); w.writerow(["name", "run", "mc_src", "z", "dist_mpc", "snr"]); w.writerows(rows)

            class A:
                dist = mc = mc_src = z = snr = run = gps = id = None
            cat = ex.load(path, A)
        b, se = OLS(cat)
        ref = stats.linregress(np.log10(cat.events["Mc_det"]), np.log10(cat.events["D"]))
        self.assertAlmostEqual(b, ref.slope, places=9)
        self.assertAlmostEqual(se, ref.stderr, places=9)
        self.assertEqual(set(cat.events["run"]), {"O1/O2", "O3a", "O3b"})
        st = Study(cat, OLS, seed=1, max_combined=0, min_events=10, extremal_column="Mc_det")
        top = st.add_cut("drop_one", by="id").run().influence(1)[0]
        self.assertEqual(top["object"], "GW170817like")
        self.assertTrue(top["extremal"])

    def test_stability_plot_separates_threshold_columns(self):
        import matplotlib
        matplotlib.use("Agg")
        cat = simulate_horizon_catalogue(seed=5)
        st = Study(cat, OLS, seed=1, max_combined=0, min_events=10)
        st.add_cut("threshold", column="snr", values=[9, 10, 11])
        st.add_cut("threshold", column="Mc_det", values=[30, 50], direction="<=", name="mass_upper")
        fig = st.run().stability_plot()
        titles = [ax.get_title() for ax in fig.axes if ax.get_visible()]
        self.assertIn("threshold: snr >=", titles)
        self.assertIn("threshold: Mc_det <=", titles)
        import matplotlib.pyplot as plt
        plt.close(fig)

    def test_failed_cut_is_recorded_not_fatal(self):
        cat = simulate_horizon_catalogue(seed=3)
        st = Study(cat, OLS, seed=1, max_combined=10, min_events=10)
        st.add_cut("category", column="run", keep=[["nonexistent"]], family="run")
        st.add_cut("subset", fraction=0.5, n=3, seed=1)
        r = st.run()
        self.assertTrue(any(x["error"] for x in r.rows))


if __name__ == "__main__":
    unittest.main()
