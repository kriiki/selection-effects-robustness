# Week 1: does RobustiPy already cover this? (pass/fail protocol)

Owner: ______  Deadline: ______  Time box: 1 day.  Not yet run — this is the plan, not a result.

Use the same synthetic catalogue as the demo (`simulate_catalogue`), then your real LIGO table.
Record PASS / FAIL / WORKAROUND (and the number of extra lines it took) for each:

| # | Capability | Pass if |
|---|---|---|
| 1 | Custom estimator | A non-OLS function returning (estimate, sigma) can be plugged in without editing library code |
| 2 | Time-window cuts | Declared in <=5 lines on a row-level table |
| 3 | Drop-one over objects | Declared in <=5 lines; one result per object |
| 4 | Bootstrap over objects | Resamples rows (events), not just regression residuals |
| 5 | **Cut that also changes an auxiliary table** | A time or threshold cut transforms the injection set in the same call (the selcheck core idea) |
| 6 | Combined-cut cap | Specification count can be capped/sampled when cuts combine |
| 7 | Recovery | Reproduces the known LIGO slope (~0.85, bootstrap) within its uncertainty |

Decision rule:
* 5 FAIL and 1–4, 6 mostly PASS → keep selcheck's core; use RobustiPy only as an optional backend for model/covariate specification.
* 5 PASS with no hacks → stop; build only the thin astro adapter on top of RobustiPy.
* 1 FAIL → RobustiPy cannot host the estimator; selcheck stays standalone.
Write the result and date into the brief's section 3.
