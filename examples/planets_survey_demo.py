"""Planet-style demo: two surveys, known intrinsic radius-period slope, selection-consistent cuts.

Real data path (NOT done here; needs network + checking the DR25 injection sampling):
  events     = Kepler DR25 candidate catalogue (uniformly vetted; NOT the mixed confirmed-planet table)
  injections = DR25 pixel-level injection/recovery table, with a `found` flag and, if the injections
               are not uniform in the (log P, log R) box, a `weight` column
  then Catalogue(events=..., injections=...) and the same Study code below.
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from selcheck import Study, make_weighted_slope_estimator, simulate_survey_catalogue  # noqa: E402

cat = simulate_survey_catalogue(seed=3)
box = cat.meta["box"]
fit = make_weighted_slope_estimator("logP", "logR", box["logp"], box["logr"], selection_aware=True)
naive = make_weighted_slope_estimator("logP", "logR", box["logp"], box["logr"], selection_aware=False)
print(cat)
print(f"truth (intrinsic population in the box): {cat.meta['truth_slope']:.3f}")
print(f"selection-aware slope: {fit(cat)[0]:.3f} +/- {fit(cat)[1]:.3f}   |   naive: {naive(cat)[0]:.3f}")

here = os.path.dirname(__file__)
for consistent in (True, False):
    st = Study(cat, fit, seed=1, consistent=consistent, max_combined=0)
    st.add_cut("category", column="survey", keep=[["A"], ["B"]])
    st.add_cut("threshold", column="stat", values=[8.5, 9.5, 11])
    st.add_cut("subset", fraction=0.5, n=10, seed=5)
    st.bootstrap(100)
    r = st.run()
    name = "consistent" if consistent else "data_only"
    print(f"\n=== {name} ===\n{r}")
    for x in r.rows:
        if x["kind"] == "single" and x["families"][0] in ("survey", "threshold", "category"):
            print(f"  {x['label']:<26} n={x['n_events']:<5} slope={x['estimate']:.3f}+/-{x['uncertainty']:.3f}  z={x['nested_z']:+.1f}")
    r.save(os.path.join(here, "output", "planets_survey_" + name))
