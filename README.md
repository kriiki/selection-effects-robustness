# selection-effects-robustness

How much does a result change when you change which data you use, together with the selection model that goes with it?
 
selcheck is a small Python toolkit for robustness checks on astronomical catalogues (gravitational-wave events, exoplanets). Its one idea: every cut you make to the data (a time window, a higher threshold, a survey) is applied to the events and to the selection model at the same time. Cut only the data and you get instability that comes from the mismatch, not from the science.
 
**Status: v0.1 research prototype.** Tested on synthetic catalogues with known answers, and run on real public data. Not yet done: selection correction with real LVK or Kepler injection sets, and a full literature review (see [Related work](#related-work)).
 
## A real-data result
 
Slope of log distance on log detector-frame chirp mass for 90 gravitational-wave events from GWTC-1, 2.1 and 3, under different data cuts. This is a **data-only check**: there are no injections, so it tests stability and does not correct for selection.
 
![Slope under different cuts, 90 GWTC events](docs/figures/gwtc90_stability.png)
 
* Baseline slope **0.855 ± 0.054**, against 5/6 = 0.833 from horizon theory (+0.4σ). The 95% bootstrap range is 0.73 to 0.97.
* No single cut (observing run, SNR threshold, chirp-mass range, random halves) moves the slope by more than about 1σ, using a paired bootstrap.
* GW170817 sits at the extreme low end of chirp mass and is the one high-leverage event. Dropping it gives 0.805 ± 0.056. Leave-one-out on an extreme event is biased (Essick et al. 2022), so read this as a sensitivity, not a flaw.
* The `combined` panel stacks several cuts down to 11 to 26 events. Its wide error bars are noise. Read the individual panels, not the verdict word in the title, which is a heuristic.
* Stability here means no evidence of a violation. It does not prove the result is right.
Data provenance, the full results table and a reproduction of the original analysis statistics are in [docs/RESULTS_gwtc_reproduction.md](docs/RESULTS_gwtc_reproduction.md).
 
## Quickstart
 
Requires Python 3.9 or later. Commands use forward slashes, which also work in Windows PowerShell. Run them from the folder that contains `README.md`, `src`, `tools` and `examples`.
 
```bash
pip install numpy matplotlib          # add scipy to run every test
pip install -e .                      # optional: install as a package
python -m unittest discover -s tests  # 29 tests, about 30 seconds
```
 
Rebuild the real-data check (needs internet):
 
```bash
python tools/download_gwtc_confident.py --drop-unknown-far
python examples/ligo_distance_chirpmass.py gwtc_confident_gwosc.csv   # add --boot 200 for a faster run
```
 
Results (claim card and plots) go to `examples/output/ligo_distance_mc/`.
 
## Use it on your own catalogue
 
```python
from selcheck import Study, make_powerlaw_estimator, simulate_catalogue
 
cat = simulate_catalogue(n_events=90, alpha=2.3, sens_trend=1.0, seed=1)   # or Catalogue.from_csv(...)
fit = make_powerlaw_estimator("x", xmin=1, xmax=100)   # any f(catalogue) -> (estimate, sigma)
 
study = Study(data=cat, estimator=fit, seed=42, extremal_column="x")
study.add_cut("time", windows=[(2015, 2018), (2016, 2019), (2017, 2020), (2018, 2021)])
study.add_cut("threshold", column="stat", values=[8.5, 9, 10, 12])
study.add_cut("drop_one", by="id")
study.bootstrap(n=300)
report = study.run()
 
print(report)             # baseline, variation budget, verdict
print(report.table())     # worst specifications first
report.influence()        # drop-one ranking, flags extreme objects
report.save("out/")       # claim_card.json, results.csv, stability.png, budget.png
```
 
Your own estimator is any function `f(cat: Catalogue) -> (estimate, uncertainty)`. Cuts hand it a transformed `Catalogue`; read `cat.events`, `cat.injections` and `cat.obs_time`. A failure on one specification is recorded in the output, not raised. Custom cut families: `study.add_family("name", [Custom(fn, "label"), ...])`.
 
Built-in estimators: `make_powerlaw_estimator` (selection-aware power-law slope), `make_weighted_slope_estimator` (inverse-efficiency weighted slope) and `make_ols_slope_estimator` (plain least squares). They are references, not gravitational-wave population models.
 
## How cuts work
 
| cut | events | selection model (`consistent=True`) |
|---|---|---|
| time window | events in window | injections in window; observing segments clipped |
| threshold (SNR, FAR, ...) | events failing it removed | injections failing it marked not-found, still counted in the denominator |
| category (survey, facility) | events kept or excluded | injections with the same label filtered the same way |
| drop-one | event removed | unchanged |
| random subset | subset kept | unchanged |
 
`consistent=False` mimics a data-only tool, so you can measure how much false fragility that creates. Catalogues with no injections are labelled **DATA-ONLY, results uncorrected** in every report.
 
## What a report contains
 
* **Stability curve** per cut family, with the baseline ±1σ band.
* **Variation budget:** sampling (bootstrap over objects), selection (shift under cuts, minus the part expected from the smaller sample) and model (spread across alternative estimators). These are three different sources reported side by side. They are not additive.
* **z-score per specification.** With `bootstrap()` it is a paired bootstrap: baseline and cut are recomputed on the same resample, which handles cuts that select on something correlated with the fit residual, such as SNR. Without it, a nested-variance approximation is used. Drop-one families always use the approximation because there are too many specifications to bootstrap.
* **Heuristic verdict:** `stable`, `moderate sensitivity` or `fragile`, from the RMS z per family (below 1.5 stable, above 2.0 fragile) and the fraction of |z| > 3 specifications. The thresholds are in `selcheck.VERDICT_THRESHOLDS` and are written into every claim card. The verdict can flip between runs when a family is dominated by tiny subsets, so quote the individual results.
* **Influence ranking** that flags extreme objects.
* **Capped combined cuts:** all single-family variants always run, and combined specifications are randomly sampled up to `max_combined`.
* **Claim card:** configuration, seeds, SHA-256 of the data, every specification, limits and a result hash. The same seed gives the same hash.
## What is validated
 
All on synthetic data with known truth, unless stated. "Fragile" means the heuristic verdict.
 
* **Selection drift in a gravitational-wave-style catalogue** (power-law slope 2.3, detector sensitivity improving with time), 60 catalogues of 90 events. Selection-consistent cuts: 51 stable, 6 moderate, 3 fragile. Data-only cuts: 60 of 60 fragile. With time cuts alone and a planted drift of 1.0, data-only cuts are flagged fragile in 29 of 40 catalogues and moderate in 9 of 40. A weak drift (0.3) is hard to see at 90 events (4 of 40 fragile, 10 of 40 moderate).
* **Two exoplanet-style surveys** with injections (about 2,200 and 1,400 detected planets), 40 catalogues. The inverse-efficiency weighted slope has bias +0.0005 (sd 0.0076), against +0.0104 (sd 0.0059) for naive regression. With survey, threshold and subset cuts over 30 catalogues, consistent cuts give 21 stable, 7 moderate, 2 fragile, and data-only cuts give 30 of 30 fragile.
* **Horizon scaling D_max ∝ Mc^(5/6)**, 90 events split 11/44/35 across runs, 40 catalogues each. With no population edge the baseline slope is 0.832 (35 stable, 5 moderate, 0 fragile). With an edge at 3000 Mpc the slope is 0.434 (14 fragile, 17 moderate, 9 stable). A broken horizon law is flagged at moderate or worse about 78% of the time, and fully fragile about 35% of the time.
* **Real data:** the GWTC reproduction above. The GWOSC downloader ran against the live server on 29 November 2026. The tool for extracting LVK injection sets has only been tested on synthetic fixtures, not a real HDF file.
The synthetic setups were tuned until selection mattered but stayed recoverable, so these rates describe those setups, not astronomy in general.
 
## Known limits
 
* **Sensitivity only.** Stability under these cuts does not show a result is correct, and it cannot fix a biased dataset.
* **Dead zones.** Inverse-efficiency weighting cannot recover regions where detection is about zero, and the weight cap biases the result there. Restrict the analysis to well-covered regions, and treat a fragile verdict on a low-coverage subset as a possible estimator limit.
* **Real planets.** The confirmed-planets table mixes discovery methods and has no measurable completeness (arXiv:2511.05658), so selection-consistent cuts are not valid on it. A data-only run (3,317 transiting planets) gives a radius-period slope of 0.149 ± 0.006 that moves with the discovery survey (0.172 without TESS, 0.176 Kepler-only). That is sensitivity to selection, not a corrected value. Kepler DR25 injection products exist (arXiv:2010.04796) and are not yet loaded.
* **LVK injections.** The sensitivity files store only potentially detectable injections with importance weights, so a gravitational-wave adapter needs a weighted-injection selection model. Threshold cuts map exactly. Time and run cuts need per-run counts that the cumulative file does not give. See [docs/LIGO_ADAPTER_NOTES.md](docs/LIGO_ADAPTER_NOTES.md). Not built.
* The bootstrap resamples objects with the selection model held fixed, so it does not capture noise in the injection set.
* Combined specifications can be redundant.
* It does not rerun heavy Bayesian samplers. For pulsar timing data, published chains are posteriors, not residuals.
* The catalogue loader reads CSV only.
## Related work
 
This list comes from a quick check of a few neighbours. It is not a full literature review.
 
* **RobustiPy** (specification search, bootstrap, model averaging for tabular regression), **Boba**, the R **multiverse** package and specification curve analysis are general robustness tools. RobustiPy 1.0.4 was tested on 30 November 2026 ([docs/WEEK1_ROBUSTIPY_PROTOCOL.md](docs/WEEK1_ROBUSTIPY_PROTOCOL.md)). In the interface tested, it has no hook for a custom estimator and takes a single DataFrame, so a cut cannot also change an injection table. Time cuts and drop-one need manual loops. It does bootstrap over rows and it reproduces the GWTC slope (0.846 against 0.855). It remains the better tool for choosing control variables. Boba and the R package were not tested.
* **GaiaUnlimited** (Castro Ginard et al. 2023, A&A 677, A37) builds the selection function for subsets of the Gaia catalogue defined by cuts on catalogue fields. It rests on the same idea, applied to Gaia. selcheck targets catalogues with injections.
* Gravitational-wave population work: Corelli et al. 2026 (catalogue variance by bootstrapping the data stream, arXiv:2603.00239) and Essick et al. 2022 (leave-one-out bias for extreme events).
* **Stability selection** (Meinshausen and Bühlmann) is a different thing: a method for choosing predictors in a statistical model.
## Roadmap
 
1. Done: RobustiPy test against the written pass/fail criteria (see Related work).
2. Weighted-injection selection model and a GWTC-3 O1+O2+O3 injection adapter.
3. Kepler DR25 completeness adapter.
4. A light pulsar timing quantity.
5. A formally defined sensitivity score.
6. Propagate GWOSC posterior uncertainties into the distance and chirp-mass fit.
7. Optional RobustiPy backend for choosing control variables (check the GPLv3 licence first).
## License
 
MIT. See `LICENSE`.
 
## References
 
Essick et al. 2022, leave-one-out bias for extremal events. Corelli et al. 2026, arXiv:2603.00239. Valdenegro Ibarra et al., RobustiPy, arXiv:2506.19958. Castro Ginard et al. 2023, A&A 677, A37. Kepler DR25 completeness, arXiv:2010.04796.
 
