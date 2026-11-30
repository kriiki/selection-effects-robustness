"""Reference estimator: selection-aware power-law slope.

Population dN/dx ~ x^(-alpha) on [xmin, xmax]; observed density is multiplied by
p_det(x), learned from injections. Estimates alpha by maximum likelihood on a grid
and takes the uncertainty from the curvature of the log-likelihood.

Assumptions (documented, not hidden):
  * injections are drawn uniformly in log(x) (or carry a ``weight`` column);
  * p_det depends on x only (after the cut being applied);
  * rate normalisation is not modelled (shape only).
Bring your own estimator for anything else: any ``f(catalogue) -> (estimate, uncertainty)``.
"""
from __future__ import annotations

from typing import Callable, Tuple

import numpy as np

from .catalogue import Catalogue

_trapz = getattr(np, "trapezoid", None) or np.trapz  # numpy 1.x / 2.x


def _pdet_function(inj, column, xmin, xmax, nbins, floor=1e-3):
    x = inj[column]
    found = inj["found"].astype(float)
    w = inj["weight"] if "weight" in inj else np.ones_like(x, dtype=float)
    ok = (x >= xmin) & (x <= xmax)
    if ok.sum() < 50 or found[ok].sum() < 10:
        raise ValueError("too few injections/found injections in range to estimate p_det")
    edges = np.geomspace(xmin, xmax, nbins + 1)
    centers = np.sqrt(edges[:-1] * edges[1:])
    idx = np.clip(np.digitize(x[ok], edges) - 1, 0, nbins - 1)
    num = np.bincount(idx, weights=(w[ok] * found[ok]), minlength=nbins)
    den = np.bincount(idx, weights=w[ok], minlength=nbins)
    good = den > 0
    frac = np.where(good, num / np.where(good, den, 1), np.nan)
    lc, lf = np.log(centers[good]), frac[good]

    def pdet(xq):
        return np.maximum(np.interp(np.log(xq), lc, lf), floor)

    return pdet


def make_powerlaw_estimator(
    column: str, xmin: float, xmax: float, selection_aware: bool = True,
    nbins: int = 14, min_events: int = 8,
) -> Callable[[Catalogue], Tuple[float, float]]:
    """Return an estimator ``f(cat) -> (alpha_hat, sigma)``."""
    alphas = np.linspace(-1.0, 7.0, 1601)
    h = alphas[1] - alphas[0]
    xg = np.geomspace(xmin, xmax, 600)

    def estimator(cat: Catalogue):
        x = cat.events[column]
        x = x[(x >= xmin) & (x <= xmax)]
        if len(x) < min_events:
            raise ValueError(f"only {len(x)} events in range (need >= {min_events})")
        if selection_aware:
            if cat.injections is None:
                raise ValueError("selection-aware estimator needs injections")
            pd = _pdet_function(cat.injections, column, xmin, xmax, nbins)
            pdg, pdx = pd(xg), pd(x)
        else:
            pdg, pdx = np.ones_like(xg), np.ones_like(x)
        lx = np.log(x)
        # log Z(alpha) = log trapz(x^-alpha * pdet) over the grid
        logw = -np.outer(alphas, np.log(xg)) + np.log(pdg)[None, :]
        m = logw.max(axis=1, keepdims=True)
        Z = _trapz(np.exp(logw - m), xg, axis=1)
        logZ = np.log(Z) + m[:, 0]
        ll = -alphas * lx.sum() + np.log(pdx).sum() - len(x) * logZ
        i = int(np.clip(np.argmax(ll), 1, len(alphas) - 2))
        curv = (ll[i + 1] - 2 * ll[i] + ll[i - 1]) / h**2
        if curv >= 0:
            raise ValueError("likelihood has no interior maximum")
        # parabolic refinement of the peak
        shift = 0.5 * (ll[i - 1] - ll[i + 1]) / (ll[i - 1] - 2 * ll[i] + ll[i + 1])
        return float(alphas[i] + shift * h), float(1.0 / np.sqrt(-curv))

    estimator.__name__ = f"powerlaw_slope({'aware' if selection_aware else 'naive'},{column})"
    return estimator


def _pdet_2d(inj, xcol, ycol, xb, yb, nb, min_per_cell=5, floor=0.01):
    """Detection efficiency on a regular (x, y) grid from injections, bilinear-interpolated.
    Cells with too few injections are filled from neighbours. Honours a ``weight`` column."""
    x, y, found = inj[xcol], inj[ycol], inj["found"].astype(float)
    w = inj["weight"] if "weight" in inj else np.ones_like(x, dtype=float)
    ok = (x >= xb[0]) & (x <= xb[1]) & (y >= yb[0]) & (y <= yb[1])
    if ok.sum() < 200 or found[ok].sum() < 20:
        raise ValueError("too few injections/found injections in range to estimate p_det")
    xe, ye = np.linspace(*xb, nb[0] + 1), np.linspace(*yb, nb[1] + 1)
    ix = np.clip(np.digitize(x[ok], xe) - 1, 0, nb[0] - 1)
    iy = np.clip(np.digitize(y[ok], ye) - 1, 0, nb[1] - 1)
    num, den, cnt = (np.zeros(nb) for _ in range(3))
    np.add.at(num, (ix, iy), w[ok] * found[ok])
    np.add.at(den, (ix, iy), w[ok])
    np.add.at(cnt, (ix, iy), 1.0)
    frac = np.where(cnt >= min_per_cell, num / np.where(den > 0, den, 1), np.nan)
    for _ in range(30):  # fill sparse cells from neighbours
        if not np.isnan(frac).any():
            break
        pad = np.pad(frac, 1, constant_values=np.nan)
        nbrs = np.stack([pad[:-2, 1:-1], pad[2:, 1:-1], pad[1:-1, :-2], pad[1:-1, 2:]])
        with np.errstate(all="ignore"):
            fill = np.nanmean(nbrs, axis=0)
        frac = np.where(np.isnan(frac), fill, frac)
    frac = np.where(np.isnan(frac), np.nanmean(num / np.where(den > 0, den, 1)), frac)
    xc, yc = 0.5 * (xe[:-1] + xe[1:]), 0.5 * (ye[:-1] + ye[1:])

    def pdet(xq, yq):
        fx = np.clip((xq - xc[0]) / (xc[1] - xc[0]), 0, nb[0] - 1)
        fy = np.clip((yq - yc[0]) / (yc[1] - yc[0]), 0, nb[1] - 1)
        i0, j0 = np.floor(fx).astype(int), np.floor(fy).astype(int)
        i1, j1 = np.minimum(i0 + 1, nb[0] - 1), np.minimum(j0 + 1, nb[1] - 1)
        tx, ty = fx - i0, fy - j0
        v = (frac[i0, j0] * (1 - tx) * (1 - ty) + frac[i1, j0] * tx * (1 - ty)
             + frac[i0, j1] * (1 - tx) * ty + frac[i1, j1] * tx * ty)
        return np.maximum(v, floor)

    return pdet


def make_weighted_slope_estimator(xcol: str, ycol: str, xbounds, ybounds, selection_aware: bool = True,
                                  nbins=(12, 12), min_events: int = 30, max_weight: float = 200.0):
    """Slope of y on x, weighting each object by 1 / p_det(x, y) (inverse-efficiency weighting).

    Plain OLS is biased when detection depends on y (e.g. bigger planets are easier to find).
    Uncertainty is a heteroscedasticity-robust (sandwich) error that does NOT include noise in
    the estimated p_det. Weights are capped at ``max_weight``. Injections must cover the same
    (x, y) box, and their relative numbers per survey must reflect how many targets each
    survey observed (or carry a ``weight`` column).
    """

    def estimator(cat: Catalogue):
        x, y = cat.events[xcol].astype(float), cat.events[ycol].astype(float)
        ok = (x >= xbounds[0]) & (x <= xbounds[1]) & (y >= ybounds[0]) & (y <= ybounds[1])
        x, y = x[ok], y[ok]
        if len(x) < min_events:
            raise ValueError(f"only {len(x)} events in range (need >= {min_events})")
        if selection_aware:
            if cat.injections is None:
                raise ValueError("selection-aware estimator needs injections")
            w = np.minimum(1.0 / _pdet_2d(cat.injections, xcol, ycol, xbounds, ybounds, nbins)(x, y), max_weight)
        else:
            w = np.ones_like(x)
        xm, ym = np.average(x, weights=w), np.average(y, weights=w)
        sxx = np.sum(w * (x - xm) ** 2)
        b = np.sum(w * (x - xm) * (y - ym)) / sxx
        e = y - ym - b * (x - xm)
        se = np.sqrt(np.sum((w * (x - xm) * e) ** 2)) / sxx
        return float(b), float(se)

    estimator.__name__ = f"weighted_slope({'aware' if selection_aware else 'naive'},{ycol}~{xcol})"
    return estimator


def make_ols_slope_estimator(xcol: str, ycol: str, logx: bool = True, logy: bool = True, base: float = 10.0,
                             min_events: int = 8):
    """Ordinary least-squares slope of (log) y on (log) x with the classical standard error.
    No selection model: use it for analyses like 'distance vs chirp mass among detected events',
    where the point of the check is whether the slope survives different data selections."""
    lg = (lambda v: np.log(v) / np.log(base))

    def estimator(cat: Catalogue):
        x = cat.events[xcol].astype(float)
        y = cat.events[ycol].astype(float)
        ok = np.isfinite(x) & np.isfinite(y)
        if logx:
            ok &= x > 0
        if logy:
            ok &= y > 0
        x, y = x[ok], y[ok]
        if len(x) < min_events:
            raise ValueError(f"only {len(x)} usable events (need >= {min_events})")
        if logx:
            x = lg(x)
        if logy:
            y = lg(y)
        sxx = np.sum((x - x.mean()) ** 2)
        b = np.sum((x - x.mean()) * (y - y.mean())) / sxx
        resid = y - y.mean() - b * (x - x.mean())
        return float(b), float(np.sqrt(np.sum(resid ** 2) / (len(x) - 2) / sxx))

    estimator.__name__ = f"ols_slope({ycol}~{xcol})"
    return estimator
