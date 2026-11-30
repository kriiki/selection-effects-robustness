# LIGO adapter: what the sensitivity-estimate file tells us (and what it breaks)

Source: `gwtc-4_o1234a_sensitivity-estimates.md` (GWTC-4.0 cumulative search sensitivity, O1-O4a,
zenodo.org/records/16740128). Not yet run on real files (no network / no h5py in the build sandbox).

## 1. Injections are stored differently from selcheck's current model
* Only injections that **might be detected** are in the file. `total_generated` is the real denominator.
  selcheck's planet estimator counts found/total per bin; that cannot work here.
* Detection probability is an importance-sampling sum:
  `pdet(population) = sum(weights[sel] * exp(lnp[sel] - lnpdraw[sel])) / total_generated`.
* So GW support needs a "weighted found injections + N_generated" selection model, not a found-flag grid.
  Not built yet. It is needed before any GW result can be corrected.

## 2. Threshold cuts map cleanly (this part is easy and exact)
`sel = (snr > snr_thr) | (far < far_thr)`, where `far` = min over searches. A consistent threshold cut changes
the threshold in `sel` and applies the same FAR/SNR limit to the observed events. `tools/extract_gwtc4_injections.py`
pre-filters loosely (default FAR <= 10/yr, SNR >= 8): you can tighten later, never loosen past that.

## 3. Time / run-window cuts are NOT safe to guess
The cumulative set is a mixture across runs (`weights` encode the different effective rates), and
`total_generated` / `total_analysis_time` describe the whole set. This file gives no per-run counts, so
rescaling them for a time window would be a guess. Options: use per-run releases (O3-only
zenodo:5546676, O4a-only zenodo:16740117, O1+O2+O3 zenodo:5636816; formats not inspected) or derive counts from
Essick (2021) / Essick (2025). O1/O2 entries are semianalytic and carry no sky position or duty cycle.

## 4. Matching the original analysis
The 90 events in the original analysis are GWTC-1 to GWTC-3, so the matching injection set is probably the **GWTC-3 O1+O2+O3** release
(zenodo:5636816), not this O4a one. Confirm which one the 0.85 analysis used.

## 5. Small oddity in the doc
The Cartesian spin list names `spin2y` twice and omits `spin1y`/`spin1z`; the usage example uses
`spin1x..spin2z`. The extraction script avoids spin columns except the draw density.

## 6. Update: what the 0.85 analysis actually is
`gw_project_summary.pdf` shows the 0.85 comes from a plain log D ~ log Mc_det least-squares fit with an event bootstrap
(90 events, posterior medians, hand-typed table, no injections). So the injection machinery above is NOT needed
to check it; see `examples/ligo_distance_chirpmass.py`. Injections matter only for a selection-corrected version.
