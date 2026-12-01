# selection-effects-robustness

![tests](https://github.com/kriiki/selection-effects-robustness/actions/workflows/tests.yml/badge.svg)

Python package and import name: `selcheck`.

How much does a result change when you change **which data you use, together with the selection model that goes with it**?
A small, tested Python toolkit for robustness checks on astronomical catalogues (gravitational-wave events, exoplanets).

**Status: v0.1 research prototype.** Validated on synthetic catalogues with known answers, and run on real public data: it
reproduces a 90-event gravitational-wave distance ~ chirp-mass slope of 0.855 ± 0.054 and shows it is stable under
observing-run, SNR and chirp-mass cuts (`docs/RESULTS_gwtc_reproduction.md`). **Not yet done:** selection correction with real
LVK or Kepler injection sets, and a full literature review (see *Related work*).

## Quickstart (Windows PowerShell)
1. Download the repository (**Code → Download ZIP**), extract it, and open PowerShell **inside the folder that contains
   `README.md`, `src`, `tools` and `examples`**. Zips can unpack into a folder inside a folder: `dir` must list `tools`,
   `examples` and `src`; if not, `cd` one level deeper.
2. `pip install numpy matplotlib`
3. Run the tests: `python -m unittest discover -s tests`
4. Rebuild the 90-event table from GWOSC (needs internet): `python tools\download_gwtc_confident.py`
5. Run the check: `python examples\ligo_distance_chirpmass.py gwtc_confident_gwosc.csv`
   Results go to `examples\output\ligo_distance_mc\` (claim card, plots). Add `--boot 200` for a quicker run.

macOS/Linux: same commands with `/` instead of `\`. To install as a package: `pip install -e .`

## Real-data result (GWTC, 90 events)
Slope of log distance on log detector-frame chirp mass under different data cuts. **Data-only: no selection correction.**
Baseline 0.855 ± 0.054 (grey band) against 5/6 = 0.833 from horizon theory (+0.4σ). The run, SNR, chirp-mass, random-half and
drop-one panels stay near the baseline. The right-most `combined` panel stacks cuts down to 11–26 events, so its wide error bars
and outlier (about 1.46) are noise, and the verdict word in the title is a heuristic: read the individual panels, not the headline.

![real GWTC data, 90 events](docs/figures/gwtc90_stability.png)

* The original analysis method (least-squares fit of log10 D on log10 Mc_det, 5,000-draw event bootstrap) matches every reported statistic, to the
  reported precision, on this table: slope 0.855, 95% range 0.73–0.97, Spearman ρ = 0.84, R² = 0.74, and 0.84 for Mc_det < 30 (41 events).
* GW170817 sits at the extreme low end of Mc_det and is the one high-leverage event: dropping it gives 0.805 ± 0.056. Leave-one-out
  on an extreme event is biased (Essick et al. 2022), so this is a sensitivity, not a flaw.
* The table is GWOSC's GWTC-1/2.1/3 "confident" lists with each event counted once: 90 unique events (11 + 44 + 35). GWOSC's
  `GWTC-2.1-confident` list also re-lists ten O1/O2 events with updated parameters (GW150914 … GW170823); swapping those ten to
  their later values (`--prefer latest`) moves the baseline from 0.855 to 0.854 and no single-cut slope by more than 0.03.
  See `docs/RESULTS_gwtc_reproduction.md`, including its correction note.
* Stability here means "no evidence of a violation", not proof (see *What is validated*).

## The idea
Generic robustness tools (specification curves, multiverse analysis) cut the *data*. In astronomy the result also depends on a
**selection function**: what could have been detected. If you cut events to a time window or a higher threshold but leave the
selection model untouched, you see instability that is purely an artefact of the mismatch.

selcheck makes the unit of analysis a **catalogue + its selection model** (events + injections + observing segments). Every cut
transforms both together:

| cut | events | selection model (`consistent=True`) |
|---|---|---|
| time window | events in window | injections in window; observing segments clipped |
| threshold (SNR / FAR …) | events failing it removed | injections failing it marked not-found (stay in denominator) |
| category (survey, facility) | events kept or excluded | injections with the same label filtered the same way |
| drop-one | event removed | unchanged (selection doesn't depend on which event was seen) |
| random subset | subset kept | unchanged |

`consistent=False` mimics a data-only tool, so you can measure how much fake fragility that creates. Catalogues with no injections
(like the GWTC table above) are labelled **DATA-ONLY, results uncorrected** in every report.

## Python quickstart
```python
from selcheck import Study, make_powerlaw_estimator, simulate_catalogue

cat = simulate_catalogue(n_events=90, alpha=2.3, sens_trend=1.0, seed=1)   # or Catalogue.from_csv(...)
fit = make_powerlaw_estimator("x", xmin=1, xmax=100)         # any f(catalogue) -> (estimate, sigma)

study = Study(data=cat, estimator=fit, seed=42, extremal_column="x")
study.add_cut("time", windows=[(2015, 2018), (2016, 2019), (2017, 2020), (2018, 2021)])
study.add_cut("threshold", column="stat", values=[8.5, 9, 10, 12])
study.add_cut("drop_one", by="id")
study.bootstrap(n=300)
report = study.run()

print(report)             # baseline, variation budget, verdict
print(report.table())     # worst specifications first
report.influence()        # drop-one ranking, flags extremal objects
report.compare_to_published(value=2.3, sigma=0.15)
report.save("out/")       # claim_card.json, results.csv, stability.png, budget.png
```
Demos: `examples/demo_planted_bias.py` (with vs without selection-consistent cuts), `examples/planets_survey_demo.py`,
`examples/planets_exoplanet_archive.py` (data-only check on the NASA Exoplanet Archive composite table),
`examples/ligo_distance_chirpmass.py`.

## What you get
* **Stability curve** per cut family, with the baseline ±1σ band.
* **Variation budget**: sampling (bootstrap over objects), selection (shift under cuts, minus the part expected from the smaller
  sample) and model (spread across alternative estimators). Three different sources reported side by side; they are *not* additive.
* **z-score per specification**: shift divided by its sampling spread. With `bootstrap()` it is a *paired bootstrap* (baseline and
  cut recomputed on the same resample), which handles cuts that select on quantities correlated with the fit residual, such as
  SNR. Without it, a nested-variance approximation √(σ_cut² − σ_base²) is used, floored at 5% of baseline variance. Drop-one
  families keep the nested z (too many specifications to bootstrap).
* **Heuristic verdict**: `stable` / `moderate sensitivity` / `fragile` from the RMS z per family (< 1.5 stable, > 2.0 fragile; null
  expectation ≈ 1) and the fraction of |z| > 3 specifications. Thresholds are in `selcheck.VERDICT_THRESHOLDS` and are written into
  every claim card. It can flip between runs when a family is dominated by tiny subsets; quote the individual results instead.
* **Influence ranking** that flags extreme objects (see GW170817 above).
* **Capped combined cuts**: all single-family variants always run; combined specifications are randomly sampled up to `max_combined`.
* **Claim card**: config, seeds, SHA-256 of the data, every specification, limits and a result hash. Same seed → same hash.

## What is validated
All on synthetic data with known truth unless stated; "fragile" means the heuristic verdict. The verdict rule and its thresholds were
designed and adjusted while looking at these same simulations (a first version over-flagged and was replaced), so the false-alarm and
detection rates below are in-sample, not an independent test.
* **Selection drift in a gravitational-wave-style catalogue** (power-law slope 2.3; detector sensitivity improves with time), 60
  catalogues of 90 events: selection-consistent cuts → 51 stable, 6 moderate, 3 fragile (5% false alarm); data-only cuts → 60/60
  fragile. With time cuts alone and a planted drift of 1.0, data-only cuts are flagged fragile in 29/40 and moderate in 9/40;
  a weak drift (0.3) is hard to see at 90 events (4/40 fragile, 10/40 moderate).
* **Two exoplanet-style surveys** with injections (~2,200 + ~1,400 detected planets), 40 catalogues: the inverse-efficiency
  weighted slope has bias +0.0005 (sd 0.0076) against +0.0104 (sd 0.0059) for naive regression. Survey + threshold + subset cuts,
  30 catalogues: consistent → 21 stable, 7 moderate, 2 fragile; data-only → 30/30 fragile.
* **Horizon scaling D_max ∝ Mc^(5/6)**, 90 events in 11/44/35 per run, 40 catalogues each: no population edge → baseline slope
  0.832, verdicts 35 stable / 5 moderate / 0 fragile; population edge at 3000 Mpc → slope 0.434, 14 fragile / 17 moderate / 9 stable.
  So at n = 90 a broken horizon law is flagged at moderate-or-worse about 78% of the time, fully fragile about 35%.
* **Real data:** the GWTC reproduction above. Offline tests of the GWOSC downloader and the LVK injection extraction tool use
  synthetic fixtures; the downloader ran against the live GWOSC server on 29 Nov 2026 (and, after a first version double-counted ten events listed in two catalogues, now removes such duplicates). The extraction tool has not
  been run on a real HDF file.

`python -m unittest discover -s tests` runs 30 tests (~35 s).

## Known limits
* **Sensitivity only.** Stability under these cuts does not show a result is correct, and it cannot fix a biased dataset.
* **The 5/6 expectation has assumptions.** Distance ∝ Mc^(5/6) for the observed sample needs an inspiral-dominated signal, sources roughly
  uniform in volume out to the horizon, and no cosmological or mass-dependent evolution; at the distances here (up to several Gpc)
  redshift effects are not negligible. Agreement with 5/6 is consistent with the horizon law, not a precision test of it.
* **Inherited from the original analysis:** posterior medians only (uncertainties not propagated); Mc_det = mc_src × (1+z) and z comes
  from the distance, so regressor and response share a built-in correlation.
* **Dead zones.** Inverse-efficiency weighting cannot recover regions where detection is about zero, and the weight cap biases the
  result there. Restrict the analysis box to well-covered regions, and treat a "fragile" verdict on a low-coverage subset as a
  possible estimator limit. The synthetic surveys were tuned until selection mattered but stayed recoverable, so the rates above
  describe those set-ups, not astronomy in general.
* **Real planets.** The confirmed-planets table (e.g. PSCompPars) mixes discovery methods and has no measurable completeness
  (arXiv:2511.05658), so selection-consistent cuts are not valid on it. A data-only run on it (3,317 transiting planets,
  0.5–4 R⊕, 1–100 d) gives a radius–period slope of 0.149 ± 0.006 that moves with the discovery survey (0.172 without TESS, 0.176
  Kepler-only): sensitivity to selection, not a corrected value. Kepler DR25 injection products exist for the *DR25 candidate
  catalogue* (arXiv:2010.04796) and are not yet loaded.
* **LIGO injections.** LVK sensitivity files store only potentially detectable injections with importance weights, so a GW adapter
  needs a weighted-injection selection model; threshold cuts map exactly, time/run cuts need per-run counts the cumulative file does
  not give (`docs/LIGO_ADAPTER_NOTES.md`, `tools/extract_gwtc4_injections.py`). Not built.
* Bootstrap resamples objects with the selection model fixed; it does not capture injection-set noise. Combined specifications can
  be redundant. Won't rerun heavy Bayesian samplers; for EPTA, published chains are posteriors, not residuals.
* Catalogue loader is CSV only. The built-in estimators are references, not GW population models.

## Your own estimator
Anything with signature `f(cat: Catalogue) -> (estimate, uncertainty)`. Cuts hand it a transformed `Catalogue`; read `cat.events`,
`cat.injections`, `cat.obs_time`. Failures on a specification are recorded (`row["error"]`), not raised. Custom cut families:
`study.add_family("name", [Custom(fn, "label"), ...])`. Built-ins: `make_powerlaw_estimator` (selection-aware power-law slope),
`make_weighted_slope_estimator` (inverse-efficiency weighted slope), `make_ols_slope_estimator` (plain least squares).

## Related work (read before claiming novelty)
selcheck was built after checking only a few neighbours; this is not a full literature review.
* **RobustiPy** (Oxford; specification search, bootstrap, model averaging; tabular regression with covariate choices), **Boba**, the R
  **multiverse** package and specification-curve analysis: general robustness and multiverse tools. selcheck's difference is that a cut
  also transforms the selection model. RobustiPy 1.0.4 was tested on 30 November 2026 (`docs/WEEK1_ROBUSTIPY_PROTOCOL.md`). In the
  interface tested, it has no hook for a custom estimator and takes a single DataFrame, so a cut cannot also change an injection
  table. Time cuts and drop-one need manual loops. It does bootstrap over rows and reproduces the GWTC slope (0.846 against 0.855).
  It remains the better tool for choosing control variables. Boba and the R package were not tested.
* **GaiaUnlimited** (`github.com/gaia-unlimited/gaiaunlimited`; Castro Ginard et al. 2023, A&A 677, A37) builds the selection function of
  *subsets* of the Gaia catalogue defined by cuts on catalogue fields. Same underlying idea (a subset needs its own selection function)
  for Gaia; selcheck targets gravitational-wave and exoplanet catalogues with injections.
* Gravitational-wave population work: Corelli et al. 2026 (arXiv:2603.00239) bootstrap observing-time segments that contain both detected
  events and sensitivity injections to measure catalogue variance in hierarchical population fits (read from the paper's abstract and
  method summary, not a full reading). That already resamples the selection model together with the events, so the overlap with selcheck's core idea
  is substantial. selcheck's cuts are analyst-chosen
  deterministic subsets (run, threshold, drop-one), not resampled segments, and are applied to scaling-relation checks. Essick et al. 2022
  (arXiv:2109.00418) show leave-one-out tests are biased for extreme events.
* Not the same thing: **stability selection** (Meinshausen & Bühlmann), a method for choosing predictors in a statistical model.

## Roadmap
Done: RobustiPy test (see Related work). Next: weighted-injection selection model and GWTC-3 O1+O2+O3 injection adapter; Kepler DR25
completeness adapter; light EPTA quantity; a formally defined sensitivity score; propagating GWOSC posterior uncertainties into the
distance–chirp-mass fit; optional RobustiPy backend for choosing control variables (check the GPLv3 licence first).

## Example output (synthetic data, known answer)
Same estimator and cuts, two simulated catalogues. First: the horizon law holds, so the slope stays near 5/6 under every cut.
Second: the population has an edge, so the slope drifts with the cuts and the tool flags it.

![horizon law holds](docs/figures/synthetic_horizon_holds.png)
![horizon law broken](docs/figures/synthetic_horizon_broken.png)

## License
MIT. See `LICENSE`.

## References
Essick et al. 2022 (leave-one-out bias for extremal events); Corelli et al. 2026, arXiv:2603.00239; RobustiPy, Valdenegro Ibarra et al.,
arXiv:2506.19958; Castro Ginard et al. 2023, A&A 677, A37; Kepler DR25 completeness, arXiv:2010.04796.
