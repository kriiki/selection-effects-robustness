"""RobustiPy test for docs/WEEK1_ROBUSTIPY_PROTOCOL.md.

Usage:
    pip install robustipy scipy pandas numpy
    python robustipy_test.py                       # synthetic data
    python robustipy_test.py gwtc_confident_gwosc.csv   # your real table

Real table columns expected: mc_src, z, dist_mpc, snr, run (override names below).
Prints one line per protocol row. Rows 1, 5 and 6 are checked by reading the library's
interface, rows 2, 3, 4 and 7 by running it. Read the output yourself before writing
PASS / FAIL / WORKAROUND in the protocol: the script only gathers evidence.
"""
import inspect
import sys
import time
import warnings

import numpy as np
import pandas as pd
from scipy import stats

warnings.filterwarnings("ignore")

import robustipy
from robustipy import models
from robustipy.models import OLSRobust

DRAWS = 100   # bootstrap draws per fit; raise for a final run
KFOLD = 2


def load(path):
    if path is None:
        rng = np.random.default_rng(1)
        n = 90
        lm = rng.uniform(0.5, 2.0, n)
        run = rng.integers(0, 3, n)
        ld = 2.0 + (5 / 6) * lm + rng.normal(0, 0.25, n)
        return pd.DataFrame(dict(log_d=ld, log_mc=lm, snr=rng.uniform(8, 20, n),
                                 run=run, t=2015 + run * 2 + rng.uniform(0, 2, n)))
    d = pd.read_csv(path)
    mc_det = d["mc_src"] * (1 + d["z"])
    out = pd.DataFrame(dict(log_d=np.log10(d["dist_mpc"]), log_mc=np.log10(mc_det),
                            snr=d["snr"]))
    out["run"] = d["run"].astype("category").cat.codes
    out["t"] = out["run"]   # replace with real event times if you have them
    return out


def fit(data, controls, draws=DRAWS):
    m = OLSRobust(y=["log_d"], x=["log_mc"], data=data)   # lists, not strings (v1.0.4)
    m.fit(controls=controls, draws=draws, kfold=KFOLD, oos_metric="pseudo-r2", seed=1, n_cpu=1, compute_shap=False)
    return m.get_results()


def point(res):
    """Median bootstrap beta over specifications."""
    return float(np.median(res.estimates.values))


def main():
    path = sys.argv[1] if len(sys.argv) > 1 else None
    df = load(path)
    print(f"robustipy {getattr(robustipy, '__version__', 'unknown')}, {len(df)} events, "
          f"{'real table' if path else 'synthetic data'}\n")

    # Row 1: can a custom estimator be plugged in?
    fit_sig = inspect.signature(OLSRobust.fit)
    init_sig = inspect.signature(OLSRobust.__init__)
    has_hook = any("estimator" in p or "model_fn" in p for p in
                   list(fit_sig.parameters) + list(init_sig.parameters))
    print("Row 1 custom estimator:", "hook found" if has_hook else
          "no estimator argument in OLSRobust.__init__ or fit; classes are "
          f"{[n for n in dir(models) if n.endswith('Robust')]}. Likely FAIL or subclass workaround.")

    # Row 7: recovery of the known slope with no controls
    base = stats.linregress(df.log_mc, df.log_d).slope
    res = fit(df, [])
    print(f"Row 7 recovery: linregress slope {base:.3f}; robustipy (no controls) "
          f"median bootstrap beta {point(res):.3f}")
    res_c = fit(df, ["snr", "run"])
    print(f"      with controls snr+run: {res_c.estimates.shape[0]} specs, "
          f"beta range {res_c.estimates.values.min():.3f} to {res_c.estimates.values.max():.3f} "
          "(different estimand: adding controls changes what is measured)")

    # Row 4: does the bootstrap resample rows (events)?
    src = inspect.getsource(models._strap_non_group_OLS_arrays)
    print("Row 4 bootstrap over objects:",
          "rows resampled with replacement (choice(..., replace=True) on row positions)"
          if "replace=True" in src and "row_positions" in src else "check source manually")

    # Rows 2 and 3: time cuts and drop-one have no native form; count the workaround
    t0 = time.time()
    windows = [(0, 1), (0, 2)]
    for lo, hi in windows:
        sub = df[(df.run >= lo) & (df.run <= hi)]
        print(f"Row 2 time/run cut workaround {lo}-{hi}: n={len(sub)}, "
              f"beta {point(fit(sub, [], draws=40)):.3f}")
    est = [point(fit(df.drop(index=i), [], draws=40)) for i in range(min(10, len(df)))]
    print(f"Row 3 drop-one workaround (first 10 events, manual loop): beta {min(est):.3f} to "
          f"{max(est):.3f}; the loop is the workaround, {time.time() - t0:.0f}s so far")

    # Row 5: does a cut also change an auxiliary table?
    print("Row 5 cut that also changes an injection table: OLSRobust takes one DataFrame "
          f"(parameters: {list(init_sig.parameters)}); no second table. Expected FAIL.")

    # Row 6: can the specification count be capped?
    caps = [p for p in fit_sig.parameters if "sample" in p]
    print("Row 6 cap on specification count: fit() parameters that look like samplers:", caps)


if __name__ == "__main__":
    main()
