# Real-data check: distance vs chirp mass (GWTC-1, GWTC-2.1, GWTC-3)

Run on 29 Nov 2026 with `tools/download_gwtc_confident.py` (GWOSC event portal) and
`examples/ligo_distance_chirpmass.py`. **Data-only robustness check: no selection correction, no injections.**
It asks whether the log D ~ log Mc_det slope survives different data selections; it does not remove selection bias.

## Data
* O1/O2 = GWTC-1-confident (11), O3a = GWTC-2.1-confident (54 listed), O3b = GWTC-3-confident (35).
* **90-event table** = GWOSC list minus the 10 O3a events for which GWOSC lists no false alarm rate
  (`--drop-unknown-far`). It reproduces the 11/44/35 counts and the per-run median distance, chirp mass and SNR
  of the original hand-typed table (only O1/O2 median SNR differs, 13.0 vs 13.1). Why those 10 events lack a rate,
  and why the original table excluded them, was not investigated.
* **100-event table** = all GWOSC confident events, no filter.
* Mc_det = mc_src x (1+z); fit is OLS of log10(D) on log10(Mc_det).

## Reproduction of the original analysis statistics
The original `analyze.py` method (scipy `linregress` of log10 D on log10 Mc_det, 5,000-draw event bootstrap with
`default_rng(42)`, Spearman rank correlation) was rerun on the two downloaded tables (checked 30 Nov 2026):

| | 90 events | 100 events | original summary |
|---|---|---|---|
| Slope | 0.855 | 0.858 | 0.85 |
| 95% bootstrap range | 0.73 to 0.97 | 0.74 to 0.97 | 0.73 to 0.97 |
| Spearman rho (p) | 0.84 (1.3e-25) | 0.84 (1.4e-27) | 0.84 (~1e-25) |
| R-squared | 0.74 | 0.71 | 0.74 |
| Slope, Mc_det < 30 (n) | 0.84 (41) | 0.80 (46) | 0.84 (41) |

The 90-event table reproduces every reported statistic. The selcheck results below come from `examples/ligo_distance_chirpmass.py`
and agree with these baselines.

## Results (slope +/- classical sigma)
| | 90 events | 100 events |
|---|---|---|
| Baseline | 0.855 +/- 0.054 (bootstrap sd 0.059) | 0.858 +/- 0.055 (bootstrap sd 0.061) |
| Gap to horizon theory 5/6 | +0.4 sigma | +0.4 sigma |
| O1/O2 (n=11) | 0.995 +/- 0.129 | 0.995 +/- 0.129 |
| O3a | 0.809 +/- 0.064 (n=44) | 0.834 +/- 0.071 (n=54) |
| O3b (n=35) | 0.784 +/- 0.085 | 0.784 +/- 0.085 |
| SNR >= 9 / 10 / 11 / 12 / 13 | 0.833 / 0.848 / 0.812 / 0.829 / 0.866 | 0.832 / 0.849 / 0.809 / 0.823 / 0.854 |
| Mc_det <= 20 / 30 / 50 | 0.965 / 0.836 / 0.858 | 0.946 / 0.799 / 0.841 |
| Mc_det >= 5 / 10 | 0.847 / 0.791 | 0.866 / 0.822 |
| Drop GW170817 | 0.805 +/- 0.056 | 0.813 +/- 0.057 |

The original analysis (`analyze.py` in the author's earlier session) reported 0.85 (95% bootstrap 0.73 to 0.97)
and 0.84 for Mc_det < 30 with 41 events; this run gives 0.855 and 0.836 (n=41).

## Reading it
* No single-cut slope is more than about 1 sigma from the baseline (z from a paired bootstrap).
* GW170817 sits at the extreme low end of Mc_det and is the one high-leverage event (about 0.05 in slope). Leave-one-out
  on an extreme event is biased, so report it as a sensitivity, not a flaw.
* The overall verdict word flipped between "moderate sensitivity" (90) and "stable" (100). It is driven by combined cuts
  on 11 to 26 events and is heuristic; quote the single-cut table and z-scores instead.
* At 90 events, simulations catch a broken horizon law (population edge) about 78% of the time at "moderate" or
  worse, so stability here is "no evidence of a violation", not proof.
