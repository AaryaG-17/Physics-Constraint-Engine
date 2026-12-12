# Physics Constraint Engine (PCE)

**Where can a planet's transit signal appear in a star's light curve?**

PCE answers that question from physics alone. Give it a star (a TESS Input Catalog ID) and the length of time the star was observed. It uses the star's mass and radius, a handful of physical laws, and Monte Carlo sampling to work out which orbit times, transit lengths and transit depths a planet around that star could produce, if any planet exists there.

PCE never looks at the star's light curve, and it cannot tell you that a planet exists. It says what is *physically possible* for this star. Whether a real signal falls inside those limits is a separate check, and this repository includes the tools to do that check on real TESS data.

---

## Contents

1. [What PCE does](#what-pce-does)
2. [How it works](#how-it-works)
3. [What it can be used for](#what-it-can-be-used-for)
4. [What is in this repository](#what-is-in-this-repository)
5. [Setup](#setup)
6. [Documentation](#documentation)
7. [Current status and limits](#current-status-and-limits)

---

## What PCE does

A planet that passes in front of its star makes a small, repeating dip in the star's brightness. Each dip is described by three numbers:

| Measure | Plain meaning |
|---|---|
| **Period** | how many days between one dip and the next (the planet's orbit time) |
| **Duration** | how many hours each dip lasts |
| **Depth** | how much the star dims during a dip (a fraction, so 0.01 means 1%) |

For a given star, physics limits all three. A planet cannot orbit inside the star. A planet cannot be bigger than a certain size. A dip cannot last longer than the orbit allows. PCE turns these limits into **zones**:

| Zone | Meaning |
|---|---|
| **Zone 1 (core)** | the limits that hold across about 90% of the Monte Carlo draws of the star's values |
| **Zone 2 (buffer)** | the wider limits that hold across about 50% of the draws |
| **Outside Zone 2 (excluded)** | not physically plausible for this star under PCE's assumptions |

A dip whose period, duration and depth all sit inside the zones is *consistent* with physics for that star. A dip that falls outside is suspicious: either it is not a planet, or the star's catalog values are wrong.

---

## How it works

```text
TIC ID
  │
  ├─ Fetch the star's mass and radius (TIC-8; Gaia DR3 as a fallback; cached on disk)
  │
  ├─ Monte Carlo: draw 10,000 mass and radius pairs inside their uncertainties (seed 42)
  │
  ├─ For each draw, apply the physical laws below
  │
  ├─ Combine the draws into Zone 1 and Zone 2
  │
  └─ Output: a ZoneMap (period, duration and depth limits, plus a period-dependent duration envelope)
```

The physical laws used (the sources for each are recorded in `src/pce/physics.py` and `src/utils/constants.py`):

- **Minimum period:** the larger of two limits. The *contact limit* is an orbit that just touches the star's surface. The *Roche limit* is how close a planet of a given density can orbit before tides tear it apart.
- **Kepler's third law:** links an orbit time to the orbit's size, using the star's mass.
- **Transit duration:** a dip is longest when the planet crosses the middle of the star and shortest when it only grazes the edge. This gives a duration range that depends on the period.
- **Transit depth:** the depth is about the square of the planet-to-star radius ratio. The planet's radius is bounded between a detection floor and a maximum size.
- **Maximum period:** a planet must dip at least a minimum number of times (default 2) inside the observed time, so the longest period is the observing time divided by that number.

Only the star's values are randomized. The planet assumptions (density limits, maximum radius, depth floor of 200 ppm) are fixed on purpose, so the boundaries come from stated assumptions and not from random draws.

### Checking PCE against real data

The `experiments/` tools run PCE and the Transit Least Squares search (**TLS**, an existing, widely used planet-search tool) independently on the same star, then check whether the strongest signal TLS finds sits inside PCE's zones. Each run ends with one of four verdicts:

| Verdict | Meaning |
|---|---|
| **core** | TLS found a significant signal and all three measures are inside Zone 1 |
| **pass** | all three are inside Zone 1 or Zone 2, at least one only in Zone 2 |
| **fail** | at least one measure is outside Zone 2 |
| **inconclusive** | TLS found no significant signal, so PCE cannot be checked on this star |

A signal counts as significant when its SDE (a score for how far it stands above noise) is at least 9.0 and its false-alarm probability is at most 0.01. A large mismatch between odd and even dips (more than 3 sigma) is listed in the report's diagnostics as a possible eclipsing binary, but it does not change the verdict. These three cut-offs are defaults. None of them has a published source checked yet.

---

## What it can be used for

These are the intended uses. They depend on the tests described below passing, and they have not been shown to hold yet.

- **Vetting candidate signals:** checking whether a dip is consistent with the physics of the star it was found around.
- **Observation planning:** seeing which orbit times can be detected at all, given the star and the observing time.
- **Catching bad stellar data:** a star whose real signals fall outside its zones may have wrong catalog values.

---

## What is in this repository

```text
src/pce/            the PCE code: fetcher, Monte Carlo sampler, physics, zone classifier, schemas
src/utils/          constants, caching, input validation
experiments/        run_star.py (whole test on one star), plus the single-step runners:
                    fetch_lightcurve, run_pce_standalone, run_tls_standalone,
                    compare_pce_tls, make_report, inject_transits, score_injections
validation/         check PCE against known confirmed planets
tests/              unit and integration tests
docs/               USAGE.md and INJECTION_TEST.md
data/               created when you run things; not in git
```

---

## Setup

The project uses two Python environments, because the planet-search side and the PCE side need different packages.

| Environment | Python | Used for | Requirements file |
|---|---|---|---|
| `.venv` | 3.14 | PCE, comparison, reports, scoring, tests | `requirements-pce.txt` |
| `.venv-tls` | 3.11 | downloading light curves, TLS, transit injection | `requirements-tls.txt` |

Python 3.11 is required for `.venv-tls` because the transit model (`batman-package`) needs `distutils`, which Python 3.12 and later removed.

Build each environment with one command, from the repository root.

`.venv` (needs Python 3.14 installed on your system):

```bash
python3.14 -m venv .venv && .venv/bin/python -m pip install -r requirements-pce.txt
```

`.venv-tls` uses [uv](https://docs.astral.sh/uv/), which installs Python 3.11 for you, so it does not depend on which Python your system has:

```bash
uv python install 3.11 && uv venv --python 3.11 .venv-tls && uv pip install --python .venv-tls/bin/python -r requirements-tls.txt
```

If your system has no Python 3.14, build `.venv` with uv in the same way:

```bash
uv python install 3.14 && uv venv --python 3.14 .venv && uv pip install --python .venv/bin/python -r requirements-pce.txt
```

Each requirements file lists only what that environment needs, with exact versions. An environment made by uv has no `pip` inside it. To add a package to one, use `uv pip install --python <that environment's python> <package>`. On Windows, use `.venv\Scripts\python` in place of `.venv/bin/python`.

Check the install:

```bash
.venv/bin/python -m pytest -q        # all tests pass; the last line gives the passed and skipped counts
.venv-tls/bin/python -m pytest -q    # all tests pass
```

The tests skipped in `.venv` need packages that only `.venv-tls` has. The counts depend on which packages are installed, so compare with your own run rather than a fixed number. With every package from both requirements files installed, the suite gave 513 passed and 11 skipped.

Anything that downloads data (stellar values from TIC-8, TESS light curves from MAST) needs internet access.

## What the tests cover ##

Physics (test_physics.py, 64 tests): the formulas for orbit size, transit duration, depth, the Roche limit, and the maximum period.

Monte Carlo and zones (test_sampler.py, test_classifier.py): the split-normal draws, the 90% and 50% percentile zones, and their edge cases.

Stellar values and downloads (test_fetcher.py, test_fetch_lightcurve.py): TIC-8 and Gaia lookups, the cache, and flattening. The network calls are simulated, so no test downloads anything.

TLS comparison (test_compare_pce_tls.py, test_run_star.py, test_make_report.py): the verdict rules, the thresholds, the per-star run and log, and the report text.

Injection test (test_inject_transits.py, test_score_injections.py): the fake-planet geometry, TLS's limits, the long-planet design, the pass rules, the report sections, and the cleanup.

Integration (tests/integration/test_pipeline.py, 22 tests): the PCE pipeline run end to end.

---

## Documentation

- **[docs/USAGE.md](docs/USAGE.md):** copy-and-paste commands for every task: run PCE and TLS on a star and compare, run many stars, run each step alone, read the run log, and run the tests.
- **[docs/INJECTION_TEST.md](docs/INJECTION_TEST.md):** the test that shows whether PCE can fail. Fake planets are added to a quiet star's light curve, and PCE's zones are checked against them.

---

## Current status and limits

- PCE and TLS run independently and are compared afterwards. PCE does not change TLS's search. In the runs so far, PCE's period zone covers nearly all of the periods TLS already searches, so PCE does not make TLS faster.
- The injection test is built and has been run on two quiet stars: TIC_1275 (sector 11) and TIC_4328 (sector 38). On the values TLS measured, neither run met both pass rules, so the results do not yet show how well PCE keeps real planets and rejects impossible signals. The design of the impossible ("long") planets is still under review.
- The check against confirmed planets (`validation/`) uses a small list in `tests/fixtures/mock_data.py`. One entry in that list has the wrong planet name and is due to be corrected, so its success rate should not be relied on yet.
- Planet orbits are assumed circular. Results use one TESS sector at a time.
- Every cut-off without a published source is a default and is labelled as such in the reports.
- A TLS result with no usable false-alarm value is treated as "no significant signal".
