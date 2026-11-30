# Week 1: does RobustiPy already cover this? (pass/fail protocol)

Run by Krisha on 30 November 2026. RobustiPy 1.0.4 (GPLv3), Python 3.13, Windows PowerShell.
Script: `docs/robustipy_test.py`. Data: synthetic catalogue (90 events), then the real 90-event GWTC table.
Limits of this test: RobustiPy's interface and source were read for rows 1, 4, 5 and 6, but not all of its
documentation. Row 2 used observing-run cuts, not event-time windows.

| # | Capability | Pass if | Result | Evidence |
|---|---|---|---|---|
| 1 | Custom estimator | A non-OLS function returning (estimate, sigma) can be plugged in without editing library code | **FAIL** | Only `OLSRobust` and `LRobust`. No estimator argument in `__init__` or `fit`. Subclassing `BaseRobust` was not attempted. |
| 2 | Time-window cuts | Declared in <=5 lines on a row-level table | **WORKAROUND** | No native form. Filter the DataFrame and refit in a loop (a few lines on top of a 5-line `fit()` helper). Real table, runs 0 to 1 (n=55): 0.899. |
| 3 | Drop-one over objects | Declared in <=5 lines; one result per object | **WORKAROUND** | Manual `df.drop(index=i)` loop, one fit per event. First 10 events: 0.810 to 0.861. |
| 4 | Bootstrap over objects | Resamples rows (events), not just regression residuals | **PASS** | Source resamples row positions with replacement. |
| 5 | **Cut that also changes an auxiliary table** | A time or threshold cut transforms the injection set in the same call (the selcheck core idea) | **FAIL** | `OLSRobust` takes one DataFrame; no second table. |
| 6 | Combined-cut cap | Specification count can be capped/sampled when cuts combine | **PARTIAL** | `z_specs_sample_size` randomly samples control-variable specifications. It does not cap combinations of data cuts. |
| 7 | Recovery | Reproduces the known LIGO slope (~0.85, bootstrap) within its uncertainty | **PASS** | Real table: least squares 0.855, RobustiPy median bootstrap beta 0.846 (no controls). Synthetic: 0.870 vs 0.864. With controls (snr, run) the specifications range from 0.672 to 1.043, a different estimand. |

## Decision

Rows 1 and 5 fail, so the third rule applies: selcheck stays standalone. RobustiPy is a possible optional
backend for choosing control variables only. It is not a host for selection-consistent cuts.

## Notes
* RobustiPy 1.0.4 requires `y` and `x` as lists (`y=["log_d"]`), although its getting-started page shows strings.
* `fit()` asks for the out-of-sample metric interactively unless `oos_metric` is passed.
* `results.summary()` raised a `ValueError` in one run with no controls (Linux, synthetic data). Not investigated.
* RobustiPy is GPLv3 and selcheck is MIT. Check licensing before shipping any backend that imports it.
