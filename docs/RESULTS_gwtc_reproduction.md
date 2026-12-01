# Real-data check: distance vs chirp mass (GWTC-1, GWTC-2.1, GWTC-3)

Run on 29–30 Nov 2026 with `tools/download_gwtc_confident.py` (GWOSC event portal) and `examples/ligo_distance_chirpmass.py`.
**Data-only robustness check: no selection correction, no injections.** It asks whether the log D ~ log Mc_det slope survives
different data selections; it does not remove selection bias.

## Data
* GWOSC catalogues `GWTC-1-confident` (O1/O2, 11 events), `GWTC-2.1-confident` (O3a) and `GWTC-3-confident` (O3b, 35 events).
* **`GWTC-2.1-confident` lists 54 rows, but 10 of them are O1/O2 events** (GW150914, GW151012, GW151226, GW170104, GW170608,
  GW170729, GW170809, GW170814, GW170818, GW170823) re-listed there with updated parameters (later versions) and no false alarm
  rate. Counting each event once gives **90 unique events: 11 (O1/O2) + 44 (O3a) + 35 (O3b)**.
* Mc_det = mc_src x (1+z); the fit is OLS of log10(D) on log10(Mc_det).
* Two versions of the 90-event table:
  * **A (earlier-version values)**: the ten re-listed events take their GWTC-1-era values. This reproduces the original table.
  * **B (later-version values)**: the same ten events take their GWTC-2.1 values. This is a version-sensitivity check.
* Posterior medians only; uncertainties are not propagated into the fit.

## Correction note
An earlier draft of this document, and of the README, treated a 100-row table as "all GWOSC confident events" and reported a
baseline of 0.858 ± 0.055 for it as a robustness check. That table counted the ten re-listed O1/O2 events twice (it had only 90
unique names); the downloader removed duplicates within a catalogue but not across catalogues. That 100-row result is not a valid
test and has been removed. The downloader now keeps one row per event name.

## Reproduction of the original analysis statistics
The original `analyze.py` method (scipy `linregress` of log10 D on log10 Mc_det, 5,000-draw event bootstrap with
`default_rng(42)`, Spearman rank correlation):

| | A: 90 unique, earlier values | B: 90 unique, later values | original summary |
|---|---|---|---|
| Slope | 0.855 | 0.854 | 0.85 |
| 95% bootstrap range | 0.73 to 0.97 | 0.73 to 0.97 | 0.73 to 0.97 |
| Spearman rho | 0.84 | 0.85 | 0.84 |
| R-squared | 0.74 | 0.75 | 0.74 |
| Slope, Mc_det < 30 (n) | 0.84 (41) | 0.86 (40) | 0.84 (41) |

Table A reproduces every reported statistic and the per-run counts and median distance and chirp mass (O1/O2 median SNR is 13.0
here against 13.1 in the original summary; not investigated).

## selcheck results (slope +/- classical sigma)
| | A: earlier values | B: later values |
|---|---|---|
| Baseline | 0.855 +/- 0.054 (bootstrap sd 0.059) | 0.854 +/- 0.053 |
| Gap to horizon theory 5/6 | +0.4 sigma | +0.4 sigma |
| O1/O2 (n=11) | 0.995 +/- 0.129 | 0.994 +/- 0.121 |
| O3a (n=44) | 0.809 +/- 0.064 | 0.809 +/- 0.064 |
| O3b (n=35) | 0.784 +/- 0.085 | 0.784 +/- 0.085 |
| SNR >= 9 / 10 / 11 / 12 / 13 | 0.833 / 0.848 / 0.812 / 0.829 / 0.866 | 0.832 / 0.847 / 0.813 / 0.830 / 0.865 |
| Mc_det <= 20 / 30 / 50 | 0.965 / 0.836 / 0.858 | 0.958 / 0.862 / 0.857 |
| Mc_det >= 5 / 10 | 0.847 / 0.791 | 0.845 / 0.790 |
| Drop GW170817 | 0.805 +/- 0.056 | 0.804 +/- 0.055 |

## Reading it
* No single-cut slope is more than about 1 sigma from the baseline (z from a paired bootstrap).
* **Version sensitivity is small**: swapping ten events to their later-release parameters changes the baseline by 0.001 and the
  single-cut slopes by at most 0.03 (the largest is Mc_det <= 30, where one event crosses the cut: 41 to 40 events).
* GW170817 sits at the extreme low end of Mc_det and is the one high-leverage event (about 0.05 in slope). Leave-one-out on an
  extreme event is biased (Essick et al. 2022), so report it as a sensitivity, not a flaw.
* The overall verdict word ("moderate sensitivity") is driven by combined cuts on 11 to 26 events and is heuristic; quote the
  single-cut table and z-scores instead.
* At 90 events, simulations catch a broken horizon law (population edge) about 78% of the time at "moderate" or worse, so
  stability here is "no evidence of a violation", not proof.
