# Report 3: The Physics Constraint Engine project

This report explains what the project is, how its two methods work, how the injection test checks it, what the two earlier reports show, where it could be used, the terms it uses, the repository layout, its known limits, and how the work could be divided among four people.

---

## 1. What the project is

The Physics Constraint Engine (PCE) is a program that takes a star's mass and radius and works out which planet transit signals could physically exist around that star. It does not search light curves itself. It produces a set of limits (zones) for three measurements of a transit: how long the orbit is (period), how long each dip lasts (duration), and how deep each dip is (depth).

The project then tests PCE against an existing search tool, Transit Least Squares (TLS). For a given star, both are run on the same data. TLS searches the light curve for the strongest repeating dip. PCE's zones are then checked against what TLS found. The project records whether PCE agreed with TLS, and whether PCE can be trusted to reject signals that cannot be planets.

PCE is intended as a filter on search results. It does not find planets, and it does not make TLS faster in its current form. In the runs so far, PCE's zones cover almost the whole range of periods TLS already searches.

---

## 2. The problem it addresses

### 2.1 The transit method

When a planet passes in front of its star, the star's light drops slightly. A planet on a repeating orbit produces a repeating dip. The TESS space telescope records the brightness of about 200,000 stars every few minutes, in sectors of roughly 27 days each. The main output of TESS is a light curve for each star: a time series of brightness values.

A search tool looks through a light curve for a dip that repeats at a regular interval. A candidate is any signal that passes its significance tests. Many candidates are not planets: eclipsing binaries, stellar activity, instrument effects, or noise.

### 2.2 Why physical limits help

Each real planet obeys physics. A planet cannot orbit inside its star. The dip it makes cannot last longer than the orbit allows. A planet cannot be larger than a fixed size. If a signal breaks these limits for its star, it is probably not a planet, or the star's catalog values are wrong.

PCE applies these limits in advance, using only the star's mass and radius, so a search result can be checked against them.

---

## 3. How PCE works

### 3.1 Inputs

- **TIC ID:** the star's identifier in the TESS Input Catalog.
- **Mass and radius, with uncertainties:** taken from TIC-8 (the TESS Input Catalog, version 8). If TIC-8 has no value, Gaia DR3 is used as a fallback. Values are cached on disk in `data/cache/`.
- **Observation baseline:** the length of the observed data in days. This sets the longest period PCE allows.
- **Settings (defaults):** 10,000 Monte Carlo samples, random seed 42, minimum 2 transits, minimum depth 200 ppm.

### 3.2 Monte Carlo sampling

The star's mass and radius are uncertain. PCE draws 10,000 pairs of mass and radius from split-normal distributions. A split-normal distribution has a different spread above and below its central value, matching the asymmetric uncertainties that catalogs give. The random seed is fixed at 42, so the result repeats.

Only the star's values are randomised. The planet assumptions are fixed on purpose, so the boundaries come from stated assumptions and not from random draws.

### 3.3 The physical laws

For each draw, PCE applies these laws (source in `src/pce/physics.py`):

1. **Minimum period (Roche limit).** A planet cannot orbit closer than the Roche limit, where tides would break it apart. PCE uses the fluid-body form from Rappaport et al. (2013): P_Roche = 12.6 hours × (ρ / 1 g cm⁻³)^(−1/2). The planet density ρ is bounded between 0.03 g/cm³ (Saturn-like, conservative) and 14.1 g/cm³ (denser than any confirmed planet). PCE also requires the orbit to stay outside the star, which sets a separate contact limit.

2. **Orbit size (Kepler's third law).** The semi-major axis a follows from the period and the star's mass: a³ ∝ M × P². PCE uses this to get the orbit size in units of the star's radius.

3. **Maximum duration (central transit, T14).** Following Winn (2010), a planet crossing the centre of the star produces the longest transit: T14 = (P / π) × arcsin[(R★ + Rp) / a]. This is the upper limit on duration for a given period.

4. **Minimum duration (grazing onset).** The shortest plausible transit is the grazing boundary, where the planet only just touches the star's edge. PCE uses T14 at impact parameter b = 1 − Rp/R★.

5. **Depth.** The depth of a transit is approximately (Rp / R★)². The planet radius is bounded between a detection floor and a maximum size. The depth floor is 200 parts per million, from Sullivan et al. (2015) on TESS photometric precision.

6. **Maximum period.** A planet must produce at least a set number of transits (default 2) within the observed baseline. So P_max = baseline / number of transits. PCE follows the convention used by TLS (Hippke & Heller 2019).

Each law is applied to every draw, so the output is a spread of possible limits.

### 3.4 Zones

PCE combines the 10,000 results into percentile envelopes at each period on a grid:

- **Zone 1 (core):** the central 90% of draws (5th to 95th percentile). Limits that almost every draw agrees on.
- **Zone 2 (buffer):** the central 50% of draws (25th to 75th percentile). Wider limits, with uncertain edges.
- **Outside Zone 2 (excluded):** not plausible for this star under PCE's assumptions.

The output is a ZoneMap: period limits, dip length limits, depth limits, and a period-dependent duration envelope for each zone. A dip whose period, duration and depth all fall inside the zones is consistent with physics for that star.

### 3.5 What PCE does not do

- It does not read light curves.
- It does not decide whether a signal is a planet. It only states whether the signal is physically consistent with the star.
- It does not change TLS's search.
- It assumes circular orbits.

---

## 4. How TLS works (as used by this project)

TLS is an existing, widely used planet-search tool (Hippke & Heller 2019). The project uses the version pinned in `requirements-tls.txt` (1.32). The description below comes from reading that version's code.

### 4.1 The steps

1. **Period grid.** TLS does not try every period. It builds a grid of trial periods following Ofir (2014), which spaces them so that neighbouring periods shift the transit by a fraction of its duration. The grid starts at the period of an orbit 3 stellar radii across, and goes up to half the data length. For TIC_4328 sector 38 this is 0.746 to 13.18 days, with 1,850 periods.

2. **Duration grid.** For each period, TLS tries dip lengths on a logarithmic grid with steps of about 10%. Dip lengths are limited to a ceiling and a floor:
   - **Ceiling:** the T14 rule for a planet 2 Jupiter radii across, crossing the centre, using the star's highest mass and radius, capped at 12% of the period. TLS then adds a factor (1 + period / data length) for transits that are only partly observed.
   - **Floor:** the T14 rule for a small planet crossing the centre, using the star's lowest mass and radius.

3. **Folding and matching.** For each trial period, TLS folds the light curve on that period and compares every dip shape with the data. It keeps the best match at each period.

4. **Scoring.** TLS reports:
   - the best period and its uncertainty,
   - the dip length and dip depth of the best match,
   - the number of dips found and the signal-to-noise ratio (SNR),
   - the **SDE** (signal detection efficiency), how far the best peak stands above the background,
   - the **FAP** (false alarm probability), the estimated chance that a signal this strong would appear in noise,
   - the **odd/even mismatch**, the difference in depth between alternate dips, in sigma.

5. **Corrections.** TLS scales each reported dip length by the fraction of expected cadences that are present in the data (the fill factor). For TIC_1275 sector 11 this fraction was about 0.795, so a dip TLS reports looks about 20% shorter than the dip that was put in.

### 4.2 What TLS can and cannot measure

A dip longer than TLS's ceiling at its period cannot be measured at its true length. A dip shorter than TLS's floor is fitted with a wider shape, which lowers the signal. Both limits are set by the star's mass and radius, so they differ from star to star.

### 4.3 Runtime

One TLS run on one sector took about 1 to 2 minutes on the test machine. The project's own TLS setup was not checked for thread use.

---

## 5. How PCE and TLS are compared

### 5.1 The comparison

`experiments/compare_pce_tls.py` takes PCE's zones and TLS's best result for the same star and applies these steps:

1. If TLS's SDE or FAP is not a number, the verdict is **inconclusive**.
2. If SDE is below 9.0, or FAP is above 0.01, the verdict is **inconclusive**.
3. Otherwise, TLS's period, dip length and dip depth are checked against PCE's zones.
   - If any of the three is outside both zones, the verdict is **fail**.
   - If all three are inside Zone 1, the verdict is **core**.
   - Otherwise (all inside Zone 2, with at least one outside Zone 1), the verdict is **pass**.

The odd/even mismatch is reported as a warning, not as part of the verdict. A mismatch above 3 sigma is listed as a possible eclipsing binary, or a period at half the true value.

### 5.2 Thresholds

- SDE at least 9.0
- FAP at most 0.01
- Odd/even at most 3.0 sigma

These are defaults, not published cut-offs. They are labelled as such in every report.

### 5.3 The margin

Each measure has a margin: how far its value sits from the nearest zone edge, on a log scale. A positive margin is inside, and a value near zero is close to an edge. Reports flag margins within 0.05 decades of an edge.

---

## 6. The pipelines

### 6.1 `run_star.py`: the whole comparison on one star

1. Downloads the star's TESS light curve (2-minute SPOC data) from MAST, for one sector.
2. Flattens it: removes slow brightness drift with a biweight filter (window 1.0 day) and removes flares.
3. Runs TLS (in `.venv-tls`) on the flattened light curve.
4. Runs PCE (in `.venv`) for the same star, with the same observed baseline.
5. Compares the two, and writes one Markdown report per star and sector.
6. Adds one row to `data/runs_log.csv`, including failed runs.
7. Deletes its temporary folder. This step uses `ignore_errors=True`, so a deletion that fails is silent.

### 6.2 Single-step tools

- `fetch_lightcurve.py`: downloads and flattens a light curve and saves it to `data/real_lightcurves/`.
- `run_tls_standalone.py`: runs TLS alone and writes `data/tls_runs/<star>.json`.
- `run_pce_standalone.py`: runs PCE alone and writes `data/pce_runs/<star>.json`.
- `compare_pce_tls.py`: compares two JSON results and writes `data/compare_runs/`.
- `make_report.py`: writes the Markdown report from the comparison.

### 6.3 Validation against known planets

`validation/validate_confirmed_planets.py` runs PCE on stars with known planets and checks whether each planet's published period, duration and depth fall inside PCE's zones. Its list of planets is in `tests/fixtures/mock_data.py`. One entry names TIC_36734222 as WASP-17 b, but that star is WASP-43. This is recorded as a known issue, and the success rate should not be relied on until it is fixed.

### 6.4 The injection test

The injection test asks whether PCE can fail. It works like this:

1. Choose a quiet star, meaning a star whose `run_star.py` verdict is inconclusive. A star with a real planet would mix real dips with the injected ones.
2. Run PCE on the star for its zones.
3. Build 100 fake planets from the star's own mass and radius:
   - **50 physical planets.** Their orbit, duration and depth follow the physics. PCE should keep them. Radius ratio 0.02 to 0.15, periods from 0.5 days (and never below TLS's shortest period), up to half the data length.
   - **50 unphysical planets.**
     - *Deep:* radius ratio 0.35 to 0.60. Dips 14% to 39% deep, far deeper than any planet makes. PCE should reject them.
     - *Long:* dips that are longer than PCE allows at their period, but still inside TLS's ceiling so that TLS can measure them. Dips are 1.10 to about 1.4 times PCE's widest allowed length, and at most 0.95 times TLS's ceiling. PCE should reject them.
4. Add each fake planet to the real light curve, keeping the real noise, and save one FITS file per planet.
5. Run TLS on each of the 100 light curves, and check each result against PCE's zones.
6. Write one report per star, covering all 100 planets. Delete the injected light curves and intermediate files once the report is written. Only `summary.md` is kept.

**Pass rules** (assumptions, no published source):
- Of the physical planets TLS found, at least 95% must be inside PCE's zones.
- Of the unphysical planets TLS found, 100% must be outside PCE's zones.

Each rule is checked two ways:
- on the injected (true) values, which is the answer key, and
- on the values TLS measured, which is what the real pipeline gives PCE.

The second check is the honest one. The first only shows that PCE applies its own rules correctly to the true answer.

**Planets TLS did not find** count for or against nothing. A period at about half or double the injected one is recorded separately.

---

## 7. The two earlier reports

### 7.1 Report 1: 28 star runs

Report 1 (`report_1_28_star_runs.md`) covers 28 stars run through `run_star.py`, one sector each.

- **CORE: 15.** TLS's signal sits inside PCE's narrow zone on all three measures.
- **PASS: 1.** TIC_220402290. The signal sits in the wide zone on depth.
- **FAIL: 1.** TIC_10930507. The signal's dip length lies outside both zones. The period is at the top of TLS's search range, and the reported dip is about 11.8 hours, against PCE's widest allowed dip of about 3.3 to 3.4 hours. This is more likely a single odd event than a periodic planet.
- **INCONCLUSIVE: 11.** TLS did not find a significant signal, so PCE cannot be tested on these stars.

Of the 17 stars with a significant TLS signal, PCE's zones contained the signal on 16.

Points to keep in mind:
- The period check never decided a verdict. PCE's period zone contained every TLS period.
- TIC_94986319 is labelled CORE, but its odd/even mismatch is 12.4 sigma. The verdict does not use odd/even, so this label should be read with caution.
- TIC_279741379 and TIC_10930507 have SDE values of 9.66 and 9.68, just above the threshold of 9.0.
- Five stars have a FAP of `nan`, meaning TLS gave no usable significance. All five are inconclusive.

### 7.2 Report 2: two injection tests

Report 2 (`report_2_injection_tests.md`) covers two injection tests.

**Test A: TIC_1275, sector 11**
- On the injected values: physical 39 of 39 kept, unphysical 46 of 46 rejected. Both PASS.
- On the TLS-measured values: physical 38 of 39 kept (97.4%), unphysical 29 of 46 rejected (63%). The unphysical rule fails.
- The 17 unphysical planets kept by PCE are all long planets, placed where TLS measured their dips inside PCE's zones.

**Test B: TIC_4328, sector 38**
- On the injected values: physical 48 of 48 kept, unphysical 50 of 50 rejected. Both PASS.
- On the TLS-measured values: physical 43 of 48 kept (89.6%), unphysical 40 of 50 rejected (80%). Both FAIL.
- Of the 25 long planets, 10 were kept by PCE on TLS's values.
- Five physical planets were rejected because TLS measured their dips longer than injected, close to PCE's edge.
- Two physical planets were not found by TLS. Another 24 of the 50 physical planets lie outside TLS's measurable dip range for their period, which is a further source of error.

### 7.3 What the two reports show, and what they do not

- The injected-values headline is PASS in both tests, but it only shows that PCE applies its rules correctly to the true answer. It does not show that PCE works in a real run.
- The TLS-measured results are the honest test. They show that PCE's rejection of impossible dips is limited by how accurately TLS measures dips. TLS reports dips about 20% shorter than injected, and rounds dip lengths to steps about 10% apart. Impossible dips that are only 10 to 40% too long can therefore be measured inside PCE's zones.
- Neither test shows that PCE is wrong. Both show that the long-dip design sits too close to TLS's measurement error to test PCE cleanly.
- Each test covers one star, and the thresholds are unsourced.

---

## 8. Where it could be used

The README lists three intended uses. They depend on the tests passing, and the tests have not been shown to hold yet.

- **Vetting candidate signals.** Checking whether a dip from a search is consistent with the physics of its star.
- **Observation planning.** Seeing which orbit times a given star can show in its data, given the observing time.
- **Checking catalog values.** A star whose real signals fall outside its zones may have wrong mass or radius values in the catalog.

The following are speculation by the author of this report, not claims made by the project:

- **Triage of TESS candidates.** Ranking a long list of threshold-crossing events from a survey by how physically consistent they are with their stars, before a person looks at them.
- **Other transit surveys.** The method uses only stellar mass, radius and observing time, so it could in principle be applied to light curves from other missions, for example Kepler or PLATO, as long as the star values and sector length are supplied.
- **Teaching.** The zones make the physics of transits concrete: a short orbit cannot produce a long dip, and this can be shown directly.
- **Search tuning.** If PCE's zones were verified, they could narrow the search range of a tool like TLS, which would make the search faster. This is not currently true: in the runs so far the zones cover almost the whole searched range.

---

## 9. Terminology

**Project terms, in alphabetical order.**

- **Depth:** the fraction of the star's light that is blocked during a transit. A depth of 0.01 is a 1% drop.
- **a/R★ (orbit size in stellar radii):** the orbit's semi-major axis divided by the star's radius.
- **Biweight filter:** the method used to remove slow brightness drift from a light curve before searching. The project uses a window of 1.0 day.
- **Cadence:** the time between two brightness measurements. 2-minute SPOC data has a cadence of 2 minutes.
- **Candidate:** a signal that passes an initial test and is worth checking.
- **Contact limit:** the closest orbit that just touches the star's surface.
- **CTOI:** a community TESS object of interest, a candidate submitted by a research group rather than found by the official pipeline.
- **Depth floor:** the smallest depth PCE allows, set to 200 parts per million.
- **Duration / dip length:** how long a transit lasts from first to last contact, in hours. Also called T14.
- **Eclipsing binary:** two stars orbiting each other that dim each other. It can mimic a planet, which is why odd/even depth is checked.
- **ExoFOP:** the NASA Exoplanet Follow-up Observing Program website, which hosts TESS target lists and star pages.
- **FAP (false alarm probability):** the estimated chance that a signal this strong would appear in pure noise. Smaller is more significant. 0.01 means a 1% chance.
- **FITS:** the file format used for astronomical data.
- **Flattening:** removing slow drift and flares from a light curve so that short dips stand out.
- **Flare:** a brief, sudden brightening of a star. Removed during flattening.
- **Fill factor:** the fraction of expected cadences that are present in the data. For TIC_1275 sector 11 it was about 0.795. TLS uses it to correct reported dip lengths.
- **Folding:** stacking the light curve on a trial period so that repeating dips add together.
- **Gaia DR3:** a catalogue of stellar parameters from the Gaia mission, used by PCE as a fallback when TIC-8 has no value.
- **Grazing transit:** a transit where the planet only partly crosses the star's edge. Its dip is shorter than a central transit.
- **Half / double period alias:** a TLS period at about half or double the true period. The reports check this case separately.
- **Impact parameter (b):** how far the planet's path is from the star's centre, in units of the star's radius. b = 0 is a central transit.
- **Inclination:** the tilt of the orbit relative to the line of sight. A transit needs an inclination close to 90°.
- **Inconclusive:** the verdict when TLS finds no significant signal.
- **Injection / injected planet:** a fake planet, with known properties, added to real light curve data to test the search and the physics checks.
- **Kepler's third law:** the relation between orbit period and orbit size, a³ ∝ M × P².
- **Light curve:** a time series of a star's brightness.
- **Limb darkening:** the star's edge appears dimmer than its centre, which changes the shape of a transit. The project uses fixed coefficients u = (0.4, 0.25).
- **Long (unphysical planet):** an injected planet with a dip longer than PCE allows at its period, but inside TLS's ceiling.
- **Manifest:** the file listing every injected planet and the numbers used to build it.
- **Monte Carlo:** repeated random draws from the uncertainty of the star's values. PCE uses 10,000 draws.
- **MAST:** the Mikulski Archive for Space Telescopes, where TESS data is downloaded from.
- **Mass and radius (of the star):** the star's properties used by PCE, taken from TIC-8.
- **Minimum transits:** the number of dips a planet must produce in the data. The default is 2.
- **Odd/even mismatch:** the difference in depth between alternate dips, in sigma. A large mismatch suggests an eclipsing binary, or a period at half the true value.
- **Orbit period (P):** the time between one dip and the next, in days.
- **Physical planet:** an injected planet whose orbit, duration and depth follow the physics for its star.
- **PCE (Physics Constraint Engine):** the program in this project, which produces zones of physically allowed transit values.
- **Period grid:** the set of trial periods that TLS tries.
- **Percentile envelope:** the range of values that a given fraction of Monte Carlo draws agree on. Zone 1 is the 5th to 95th percentile, and Zone 2 is the 25th to 75th.
- **Period zone / duration zone / depth zone:** how each of the three measures is compared with PCE's zones.
- **Quiet star:** a star with no known planet and no significant signal in its light curve. Used for the injection test.
- **Radius ratio (k or Rp/R★):** the planet's radius divided by the star's radius.
- **Roche limit:** the closest orbit a planet of a given density can keep before tidal forces break it apart.
- **Sector:** one observing period of TESS, about 27 days long.
- **SDE (signal detection efficiency):** how far the best TLS peak stands above the background. The project treats 9.0 or more as a clear detection.
- **SNR (signal-to-noise ratio):** the strength of the signal relative to noise, as reported by TLS.
- **SPOC:** the Science Processing Operations Center, the pipeline that produces TESS light curves. 120 s is the 2-minute cadence product.
- **Split-normal distribution:** a normal distribution with different spreads above and below its centre, used to match asymmetric catalog uncertainties.
- **Stellar catalog values:** the mass and radius from TIC-8, with their uncertainties.
- **T14:** the full duration of a transit, from first to last contact.
- **TESS (Transiting Exoplanet Survey Satellite):** the NASA space telescope that records brightness of stars across the sky in sectors.
- **TIC (TESS Input Catalog):** a catalogue of stars with their properties. Each star has a TIC ID.
- **TIC-8:** the eighth version of the TESS Input Catalog, used for mass and radius.
- **TLS (Transit Least Squares):** the existing, widely used tool that searches a light curve for periodic dips (Hippke & Heller 2019).
- **TOI:** a TESS Object of Interest, a candidate flagged by the TESS pipeline.
- **Transit:** the dip in brightness produced when a planet passes in front of its star.
- **Unphysical planet:** an injected planet whose dip breaks the physics for its star. Two kinds: deep and long.
- **Verdict:** the label for one comparison: core, pass, fail or inconclusive.
- **Zone 1 (core), Zone 2 (buffer), outside both zones (excluded):** the three regions PCE defines for each measure.

**Terms used in the code and reports**

- **batman:** a library that models transit light curves. Used to build the fake planets.
- **BTJD:** Barycentric TESS Julian Date, the time system used in TESS light curves.
- **lightkurve:** a Python library used to download and flatten TESS light curves.
- **MC samples, seed:** the number of Monte Carlo draws, and the random seed that makes them repeatable.
- **Quantity (astropy):** a number with physical units, used in PCE's physics code to avoid unit mistakes.
- **venv:** a Python virtual environment. The project uses two: `.venv` for PCE and `.venv-tls` for TLS and injection.
- **uv:** a tool that installs Python versions and packages for the environments.

---

## 10. Repository layout

- `src/pce/`: the PCE code. `fetcher.py` gets stellar values, `sampler.py` runs the Monte Carlo draws, `physics.py` holds the physical laws, `classifier.py` builds the zones, `schemas.py` defines the data structures.
- `src/utils/`: constants (with their sources), caching, and input validation.
- `experiments/`: the runners and the comparison, the injection test, and the reports.
- `validation/`: the check against known confirmed planets.
- `tests/`: unit and integration tests.
- `docs/`: `USAGE.md`, `INJECTION_TEST.md`.
- `data/`: created when the project runs. Not stored in git.

---

## 11. Known limits and issues

- **Validation fixture.** One entry in the list of confirmed planets names the wrong planet (TIC_36734222 is WASP-43, not WASP-17 b). Until it is corrected, the validation success rate should not be relied on.
- **Thresholds.** SDE, FAP, odd/even, the injection pass rules, and the injection factors are all unsourced defaults.
- **Odd/even is not in the verdict.** A large mismatch is only a warning.
- **TLS reach.** Dips longer than TLS's ceiling, or shorter than its floor, cannot be measured at their true lengths.
- **Cadence correction.** On the stars tested, TLS's reported dip lengths were about 20% shorter than injected, because of the fill factor.
- **Period zone.** PCE's period zone covers almost the whole range TLS searches, so it does not speed up TLS.
- **Cleanup.** `run_star.py` deletes its temporary folder with errors ignored. On the user's machine, 49 temporary folders were left behind after runs, five of them holding downloaded FITS files.
- **Circular orbits.** The injected planets and PCE's limits assume circular orbits.
- **One sector, one star.** Each result covers one star and one sector.
- **Documentation.** Test counts in `README.md` and `USAGE.md` are out of date (see the review in the chat). `USAGE.md` says the TLS step prints the observation length, which it does not.

---

## 12. The work, divided as if four people made it

The project was built by one person with AI-assisted development. The split below shows how the work could be divided between four people, using the parts of the code that already exist.

**Person 1: Physics and PCE core**
- Owns `src/pce/physics.py`, `src/pce/sampler.py`, `src/pce/classifier.py`, `src/utils/constants.py`.
- Responsibilities: the physical laws and their sources, the Monte Carlo model, the zone construction, the percentile choices.
- Deliverables: the five laws with citations, the ZoneMap, the unit tests for the physics.
- Open items: sourcing the density bounds and the depth floor, and checking the Roche and grazing formulas against a second source.

**Person 2: Data and stellar inputs**
- Owns `src/pce/fetcher.py`, `experiments/fetch_lightcurve.py`, `src/utils/cache.py`.
- Responsibilities: downloading stellar values from TIC-8 and Gaia, downloading and flattening light curves, the cache, and the handling of missing or failed downloads.
- Deliverables: a reliable download step with clear error messages, a cache that does not hide failures.
- Open items: the leftover temporary folders, and the silent deletion failures in `run_star.py`.

**Person 3: TLS search and comparison**
- Owns `experiments/run_tls_standalone.py`, `experiments/compare_pce_tls.py`, `experiments/run_star.py`, `experiments/make_report.py`.
- Responsibilities: running TLS, the verdict rules, the reports that a reader sees for each star.
- Deliverables: the 28-star comparison, Report 1, and the verdict logic with its thresholds.
- Open items: adding odd/even to the verdict or documenting why it is excluded, and checking the borderline SDE stars.

**Person 4: Testing, validation and injection**
- Owns `experiments/inject_transits.py`, `experiments/score_injections.py`, `validation/`, `tests/`, `docs/`.
- Responsibilities: the injection test, the pass rules, the validation against known planets, the test suite, and the documentation.
- Deliverables: Report 2, the two injection tests, the corrected validation list, the updated docs.
- Open items: the TLS-measured pass rates, the long-planet design (the dip factor relative to TLS's cadence shrink), the documentation's test counts and the observation-length claim.

**Shared responsibilities**
- Keeping the three documents (`README.md`, `docs/USAGE.md`, `docs/INJECTION_TEST.md`) in step with the code.
- Reviewing each change before it goes to the main branch.
