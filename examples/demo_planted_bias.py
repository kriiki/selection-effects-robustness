"""Demo: same data, same estimator, same cuts. Only difference: are cuts selection-consistent?

Run:  python examples/demo_planted_bias.py
Writes claim cards + plots to examples/output/{consistent,data_only}/
"""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from selcheck import Study, make_powerlaw_estimator, simulate_catalogue  # noqa: E402

# 90 events (like GWTC-1..3), true slope 2.3, detector sensitivity drifts upward in time.
cat = simulate_catalogue(n_events=90, alpha=2.3, sens_trend=1.0, seed=1)
fit = make_powerlaw_estimator("x", xmin=1, xmax=100, selection_aware=True)
here = os.path.dirname(__file__)

for consistent in (True, False):
    study = Study(data=cat, estimator=fit, seed=42, consistent=consistent, extremal_column="x")
    study.add_cut("time", windows=[(2015, 2018), (2016, 2019), (2017, 2020), (2018, 2021), (2015, 2019), (2017, 2021)])
    study.add_cut("threshold", column="stat", values=[8.5, 9, 10, 12])
    study.add_cut("drop_one", by="id")
    study.bootstrap(n=300)
    report = study.run()
    name = "consistent" if consistent else "data_only"
    print(f"\n=== {name} ===\n{report}\n")
    print(report.table(5))
    print("top influence:", [(i["object"], round(i["shift_sigma"], 2), i["extremal"]) for i in report.influence(3)])
    print("saved:", list(report.save(os.path.join(here, "output", name)).values())[0])
print("\nTruth is alpha = 2.3. Selection-consistent cuts: stable. Data-only cuts: spurious fragility.")
