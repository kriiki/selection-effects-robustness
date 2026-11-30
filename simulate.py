"""Synthetic catalogues with a known truth and a *planted* selection bias.

Detection statistic:  stat = thr * (x / x50)^0.5 * s(t) * u,   u ~ LogNormal(0, 0.3)
where s(t) rises with time (detectors improve). An object is found if stat > thr.
Because sensitivity drifts, the detectable population changes between time windows.
A tool that cuts events but not the selection model will see spurious instability.
"""
from __future__ import annotations

import numpy as np

from .catalogue import Catalogue


def _stat(x, t, rng, thr, x50, t0, t1, sens_trend):
    s = 1.0 + sens_trend * (t - t0) / (t1 - t0)
    return thr * np.sqrt(x / x50) * s * rng.lognormal(0.0, 0.3, size=np.shape(x))


def simulate_catalogue(
    n_events: int = 90, alpha: float = 2.3, xmin: float = 1.0, xmax: float = 100.0,
    t_range=(2015.0, 2021.0), n_inj: int = 40000, sens_trend: float = 1.0,
    thr: float = 8.0, x50: float = 10.0, seed: int = 0,
) -> Catalogue:
    rng = np.random.default_rng(seed)
    t0, t1 = t_range

    def draw_pop(n):
        u = rng.random(n)
        a = 1.0 - alpha
        return (xmin**a + u * (xmax**a - xmin**a)) ** (1.0 / a)

    xs, ts, ss = [], [], []
    while sum(len(a) for a in xs) < n_events:
        x = draw_pop(4000)
        t = rng.uniform(t0, t1, x.size)
        st = _stat(x, t, rng, thr, x50, t0, t1, sens_trend)
        k = st > thr
        xs.append(x[k]); ts.append(t[k]); ss.append(st[k])
    x = np.concatenate(xs)[:n_events]
    t = np.concatenate(ts)[:n_events]
    st = np.concatenate(ss)[:n_events]
    order = np.argsort(t)
    events = {"id": np.arange(n_events), "time": t[order], "x": x[order], "stat": st[order]}

    xi = np.exp(rng.uniform(np.log(xmin), np.log(xmax), n_inj))  # log-uniform proposal
    ti = rng.uniform(t0, t1, n_inj)
    si = _stat(xi, ti, rng, thr, x50, t0, t1, sens_trend)
    inj = {"time": ti, "x": xi, "stat": si, "found": si > thr}
    cat = Catalogue(events=events, injections=inj, obs_segments=[[t0, t1]],
                    meta={"truth_alpha": alpha, "seed": seed, "sens_trend": sens_trend})
    return cat


DEFAULT_BOX = dict(logp=(0.0, 1.3), logr=(float(np.log10(0.9)), float(np.log10(4.0))))


def _intrinsic(rng, n, slope, logp, mean_at_p10=0.25, scatter=0.18):
    lp = rng.uniform(*logp, n)
    lr = mean_at_p10 + slope * (lp - 1.0) + rng.normal(0, scatter, n)
    return lp, lr


def _truth_slope(slope, box):
    """OLS slope of the intrinsic population inside the analysis box (truncation included)."""
    rng = np.random.default_rng(12345)
    lp, lr = _intrinsic(rng, 800_000, slope, box["logp"])
    k = (lr >= box["logr"][0]) & (lr <= box["logr"][1])
    return float(np.polyfit(lp[k], lr[k], 1)[0])


def _survey_found(lp, lr, rng, r50, pmax, thr=8.0):
    """Transit geometry x signal strength. Strong dependence on radius and period."""
    geom = rng.random(lp.size) < np.minimum(1.0, (10.0**lp / 5.0) ** (-2.0 / 3.0))
    stat = thr * (10.0**lr / r50) ** 2 * (10.0**lp / 10.0) ** (-0.5) * rng.lognormal(0, 0.25, lp.size)
    return geom & (stat > thr) & (10.0**lp < pmax), stat


def simulate_survey_catalogue(seed=0, slope=0.15, n_targets=(3000, 2000), n_inj=(40000, 30000),
                              r50=(0.7, 1.1), pmax=(1e9, 1e9), box=None):
    """Two surveys (A: more sensitive; B: less sensitive) observe the same
    intrinsic radius-period relation. The detected samples have very different selection.
    Injections are numbered in proportion to targets, so pooling them is correct
    (each injection also carries weight = targets / injections for its survey)."""
    box = box or DEFAULT_BOX
    rng = np.random.default_rng(seed)
    cfg = {"A": dict(r50=r50[0], pmax=pmax[0]), "B": dict(r50=r50[1], pmax=pmax[1])}
    ev = {k: [] for k in ("logP", "logR", "stat", "survey")}
    inj = {k: [] for k in ("logP", "logR", "stat", "survey", "found", "weight")}
    for (name, c), nt, ni in zip(cfg.items(), n_targets, n_inj):
        lp, lr = _intrinsic(rng, nt, slope, box["logp"])
        k = (lr >= box["logr"][0]) & (lr <= box["logr"][1])
        lp, lr = lp[k], lr[k]
        f, st = _survey_found(lp, lr, rng, **c)
        for key, v in (("logP", lp[f]), ("logR", lr[f]), ("stat", st[f]), ("survey", np.full(f.sum(), name))):
            ev[key].append(v)
        ip, ir = rng.uniform(*box["logp"], ni), rng.uniform(*box["logr"], ni)
        f2, st2 = _survey_found(ip, ir, rng, **c)
        for key, v in (("logP", ip), ("logR", ir), ("stat", st2), ("survey", np.full(ni, name)), ("found", f2),
                       ("weight", np.full(ni, nt / ni))):
            inj[key].append(v)
    events = {k: np.concatenate(v) for k, v in ev.items()}
    events["id"] = np.arange(len(events["logP"]))
    return Catalogue(events=events, injections={k: np.concatenate(v) for k, v in inj.items()},
                     meta={"truth_slope": _truth_slope(slope, box), "intrinsic_slope": slope, "seed": seed,
                           "box": {k: list(v) for k, v in box.items()}})


def simulate_horizon_catalogue(n_events=None, runs=(("O1/O2", 11, 1.0), ("O3a", 44, 1.7), ("O3b", 35, 1.5)),
                               seed=0, d_edge=None, logmc_mean=1.45, logmc_sd=0.3, d0=400.0, thr=8.0):
    """Flux-limited sample: detection range D_max = d0 * (Mc/10)^(5/6) * run_sensitivity.

    Objects are uniform in volume out to ``d_edge`` (default: effectively unlimited), detected if
    snr = thr * D_max / D * noise > thr. With no population edge the exponent of the distance-chirp-mass
    relation is exactly 5/6 for ANY threshold or run sensitivity (scale invariance). A finite ``d_edge``
    (e.g. 3000 Mpc: the population stops) breaks that and makes the slope depend on the selection.
    Columns: id, run, time, Mc_det, D, snr.
    """
    rng = np.random.default_rng(seed)
    dcut = 2.0e4 if d_edge is None else float(d_edge)
    cols = {k: [] for k in ("run", "time", "Mc_det", "D", "snr")}
    for k, (name, n, sens) in enumerate(runs):
        got = 0
        while got < n:
            mc = 10 ** rng.normal(logmc_mean, logmc_sd, 400_000)
            d = dcut * rng.random(400_000) ** (1 / 3)
            dmax = d0 * (mc / 10.0) ** (5 / 6) * sens
            snr = thr * dmax / d * rng.lognormal(0, 0.2, d.size)
            f = np.flatnonzero(snr > thr)[: n - got]
            for key, v in (("Mc_det", mc[f]), ("D", d[f]), ("snr", snr[f])):
                cols[key].append(v)
            cols["run"].append(np.full(len(f), name))
            cols["time"].append(np.full(len(f), 2015.0 + k))
            got += len(f)
    events = {k: np.concatenate(v) for k, v in cols.items()}
    events["id"] = np.arange(len(events["D"]))
    return Catalogue(events=events, meta={"truth_slope": 5 / 6 if d_edge is None else None, "seed": seed,
                                          "d_edge": d_edge, "note": "no selection model; plain OLS"})
