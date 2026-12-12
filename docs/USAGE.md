# Usage guide

Copy-and-paste commands for each task. Every command runs from the repository root.

Contents

1. [Before you start](#1-before-you-start)
2. [Run PCE and TLS on one star and compare](#2-run-pce-and-tls-on-one-star-and-compare)
3. [Run many stars](#3-run-many-stars)
4. [Read the run log](#4-read-the-run-log)
5. [Run one step on its own](#5-run-one-step-on-its-own)
6. [Check PCE against known confirmed planets](#6-check-pce-against-known-confirmed-planets)
7. [Run the injection test](#7-run-the-injection-test)
8. [Run the tests](#8-run-the-tests)
9. [Where files are written, and cleaning up](#9-where-files-are-written-and-cleaning-up)
10. [Troubleshooting](#10-troubleshooting)

---

## 1. Before you start

Build the two environments first (see the [README](../README.md#setup)). `.venv-tls` uses [uv](https://docs.astral.sh/uv/), which installs Python 3.11 for you:

```bash
python3.14 -m venv .venv && .venv/bin/python -m pip install -r requirements-pce.txt
uv python install 3.11 && uv venv --python 3.11 .venv-tls && uv pip install --python .venv-tls/bin/python -r requirements-tls.txt
```

Which environment runs what:

| Environment | Runs |
|---|---|
| `.venv` | PCE, comparison, scoring, tests |
| `.venv-tls` | downloading light curves, TLS, transit injection, tests |

`run_star.py` uses only the standard library. It calls each step in the environment that needs it, so you can start it from either one. Every command below names the environment to use.

Star IDs are TESS Input Catalog numbers. Write them as `TIC_4328` or `4328`.

Downloading data needs internet access: stellar values come from the TESS Input Catalog, and light curves come from MAST (the TESS data archive).

---

## 2. Run PCE and TLS on one star and compare

This is the main command. It downloads one sector of 2-minute TESS data, flattens it (removes slow brightness drift so only short dips remain), runs TLS and PCE on it, compares them, and writes a report.

```bash
.venv/bin/python experiments/run_star.py TIC_4328
```

Choose a particular sector (the default is the lowest sector available):

```bash
.venv/bin/python experiments/run_star.py TIC_4328 --sector 38
```

Change the flattening window (default 1.0 day):

```bash
.venv/bin/python experiments/run_star.py TIC_4328 --flatten-window-days 1.5
```

**What you get**

- `data/star_runs/TIC_4328/report_sector38.md`: a Markdown report with a plain-English summary, the star's values, what PCE predicted, what TLS found, and the comparison.
- One new row in `data/runs_log.csv`. Failed runs are logged too.
- The downloaded light curve and the intermediate files are kept in a temporary `data/star_runs/.work_*` folder, which is deleted when the run ends. The deletion ignores errors, so a folder that cannot be deleted (for example, a file still open in another program) stays behind. Such folders hold no results and can be deleted by hand.

Running the same star and sector again replaces its report. The log keeps every run.

**The verdict** (first lines of the report)

| Verdict | Meaning |
|---|---|
| `core` | TLS found a significant signal and its period, duration and depth are all inside PCE's Zone 1 |
| `pass` | all three are inside Zone 1 or Zone 2, at least one only in Zone 2 |
| `fail` | at least one is outside both zones |
| `inconclusive` | TLS found no significant signal, so PCE cannot be tested on this star |

A run takes roughly two minutes on a four-thread laptop, most of it TLS.

If a step fails, the run stops and logs the failing step. See [Troubleshooting](#10-troubleshooting).

If your environments are not in `.venv` and `.venv-tls` in the repository root, give their Python paths (for example on Windows):

```bash
.venv/bin/python experiments/run_star.py TIC_4328 --python-pce <path to PCE python> --python-tls <path to TLS python>
```

---

## 3. Run many stars

Put one TIC ID per line in a text file, for example `stars.txt`:

```text
TIC_4328
TIC_10238
TIC_8258
```

Then run them one after another:

```bash
while read -r id; do .venv/bin/python experiments/run_star.py "$id"; done < stars.txt
```

A star that fails does not stop the loop. It is recorded in `data/runs_log.csv` with the step that failed. Each star gets its own report in `data/star_runs/<star>/`.

Build one table of the results by reading the log (next section).

---

## 4. Read the run log

`data/runs_log.csv` has one row per run, including failed runs. Main columns:

| Column | Meaning |
|---|---|
| `star_id`, `sector` | which star and sector |
| `status` | `complete`, or `failed at: <step>` |
| `verdict`, `verdict_reason` | the result, and why when it is `inconclusive` |
| `tls_period_days`, `tls_duration_hours`, `tls_depth` | the best signal TLS found |
| `tls_sde`, `tls_fap`, `tls_snr`, `odd_even_sigma` | how strong and clean that signal is |
| `period_zone`, `duration_zone`, `depth_zone` | where each measure fell: `zone1`, `zone2` or `miss` |
| `zone1_period_fraction` | share of TLS's trial periods that fall inside PCE's Zone 1 |
| `tls_seconds`, `pce_seconds`, `total_seconds` | how long each part took |
| `report` | path to the report |

View it as a table in the terminal (Linux and macOS):

```bash
column -s, -t < data/runs_log.csv | less -S
```

Or open `data/runs_log.csv` in any spreadsheet program.

If the log's header does not match what the code expects (for example after the columns change), the run stops with an error instead of writing misaligned rows. Move the old log aside and run again:

```bash
mv data/runs_log.csv data/runs_log_old.csv
```

---

## 5. Run one step on its own

Each step can be run alone. Use these to inspect a step, or to run PCE and TLS separately before comparing.

### 5.1 Download and flatten a light curve (`.venv-tls`)

```bash
.venv-tls/bin/python experiments/fetch_lightcurve.py TIC_4328
```

Options: `--sector N`, `--flatten-window-days D`, `--break-tolerance-days D`, `--out-dir PATH`, `--download-dir PATH`, `--result-json PATH`.

Writes, in `data/real_lightcurves/`:

- `TIC_4328_sector38_spoc120s_flat.fits`: the flattened light curve
- `TIC_4328_sector38_spoc120s_flat.json`: a record of what was downloaded and how it was flattened

If the star has no 2-minute data, it stops with "No SPOC 2-minute TESS light curves found".

### 5.2 Run TLS alone on a light curve (`.venv-tls`)

```bash
.venv-tls/bin/python experiments/run_tls_standalone.py TIC_4328 \
    --lightcurve data/real_lightcurves/TIC_4328_sector38_spoc120s_flat.fits
```

Options: `--min-transits 2` (use the same value as the PCE run) and `--output-dir PATH`.

Writes `data/tls_runs/TIC_4328.json`. TLS takes the star's mass and radius from the same catalog fetch PCE uses, so it needs internet access the first time (values are then cached in `data/cache/`). It uses all available CPU threads.

### 5.3 Run PCE alone (`.venv`)

```bash
.venv/bin/python experiments/run_pce_standalone.py TIC_4328 --baseline 26.36
```

`--baseline` is how many days of data there are. Use the number from the light curve's record. `run_tls_standalone.py` saves it as `observation_baseline_days` in `data/tls_runs/<star>.json`, so PCE and TLS use the same data length.

Options: `--min-transits {2,3}`, `--min-depth 0.0002`, `--n-samples 10000`, `--seed 42`, `--force-refetch` (ignore the cached star values), `--output-dir PATH`.

Writes `data/pce_runs/TIC_4328.json` with the zones.

### 5.4 Compare a PCE result with a TLS result (`.venv`)

```bash
.venv/bin/python experiments/compare_pce_tls.py data/pce_runs/TIC_4328.json data/tls_runs/TIC_4328.json
```

Options: `--sde-min 9.0`, `--fap-max 0.01`, `--odd-even-max 3.0`, `--output-dir PATH`. These three cut-offs are defaults without a published source checked yet.

Writes `data/compare_runs/TIC_4328.json` and `.md`.

---

## 6. Check PCE against known confirmed planets

`validation/validate_confirmed_planets.py` runs PCE on a list of stars with known planets and checks whether each planet's real period, duration and depth fall inside Zone 1 or Zone 2.

```bash
.venv/bin/python validation/validate_confirmed_planets.py
```

It prints a summary and writes `data/validation_results.csv`. It needs internet access to fetch each star's values.

**Known issue.** The planet list is in `tests/fixtures/mock_data.py`. One entry names `TIC_36734222` as "WASP-17 b", but that star is WASP-43. Its published values need to be looked up and the entry corrected, so do not rely on the success rate until that is done.

For real runs on stars with confirmed planets, use `run_star.py` (sections 2 and 3). It tests PCE against what TLS actually finds in the data.

---

## 7. Run the injection test

The injection test adds fake planets to a quiet star's light curve and checks whether PCE keeps the possible ones and rejects the impossible ones. The full procedure, from choosing a star to scoring, is in **[INJECTION_TEST.md](INJECTION_TEST.md)**. In short:

```bash
.venv-tls/bin/python experiments/fetch_lightcurve.py TIC_<ID>
.venv/bin/python experiments/run_star.py TIC_<ID>                 # verdict must be "inconclusive"
.venv-tls/bin/python experiments/inject_transits.py data/real_lightcurves/TIC_<ID>_sector<NN>_spoc120s_flat.fits
.venv/bin/python experiments/score_injections.py data/injections/TIC_<ID>_sector<NN>
```

Scoring runs TLS on every fake planet, about a minute or two each, so a full set of 100 takes a couple of hours. Results are saved as it goes, and the same command carries on after an interruption. Try a few planets first:

```bash
.venv/bin/python experiments/score_injections.py data/injections/TIC_<ID>_sector<NN> --only 10,40,60,70,85,95
```

---

## 8. Run the tests

```bash
.venv/bin/python -m pytest -q
.venv-tls/bin/python -m pytest -q
```

Expected: every test passes in each environment. The passed and skipped counts depend on which packages are installed; the tests skipped in `.venv` need packages that only `.venv-tls` has. With every package from both requirements files installed, the suite gave 513 passed and 11 skipped. No test downloads data.

Run one test file:

```bash
.venv/bin/python -m pytest -q tests/unit/test_run_star.py
```

---

## 9. Where files are written, and cleaning up

| Folder or file | Contents | Written by |
|---|---|---|
| `data/star_runs/<star>/` | one report per star and sector | `run_star.py` |
| `data/runs_log.csv` | one row per run | `run_star.py` |
| `data/real_lightcurves/` | flattened light curves | `fetch_lightcurve.py` |
| `data/pce_runs/` | PCE zones as JSON | `run_pce_standalone.py` |
| `data/tls_runs/` | TLS results as JSON | `run_tls_standalone.py` |
| `data/compare_runs/` | comparison results | `compare_pce_tls.py` |
| `data/injections/<star>_sector<NN>/` | fake-planet files, manifest, scores | `inject_transits.py`, `score_injections.py` |
| `data/cache/` | downloaded stellar values | PCE and TLS runners |
| `data/validation_results.csv` | validation results | `validate_confirmed_planets.py` |

None of `data/` is stored in git, and it should not be added.

Everything under `data/` can be deleted and will be rebuilt when you run again. `data/cache/` only holds stellar values, which are downloaded again when needed.

---

## 10. Troubleshooting

**"No SPOC 2-minute TESS light curves found".** The star has no 2-minute data. Choose another star. If the star was observed in several sectors, try `--sector N` with a different sector.

**The run stopped with `failed at: <step>`.** The step name is in the `status` column of `data/runs_log.csv`. The console output of that run shows the error. Fix the cause and run the same command again.

**The verdict is `inconclusive`.** TLS found no significant signal on that star. This says nothing about PCE. The reason is in the report and in the `verdict_reason` column. A TLS result with no usable false-alarm value is also treated as no significant signal.

**An error about the log file's header.** See [Read the run log](#4-read-the-run-log): move the old log aside and run again.

**A warning about `oktopus` and `autograd` when TLS starts.** It is harmless. It only affects a lightkurve feature this project does not use.

**TLS uses every CPU core.** This is TLS's default. Nothing in this project sets a thread count.

**`ModuleNotFoundError` for `batman` in `.venv`.** `batman` belongs to `.venv-tls` only. Run injection commands with `.venv-tls/bin/python`.

**`distutils` error installing `batman-package`.** Build `.venv-tls` with Python 3.11. Python 3.12 and later no longer include `distutils`.

**Commands do not find the environments.** The scripts look for `.venv/bin/python` and `.venv-tls/bin/python` in the repository root. If you put the environments elsewhere, pass `--python-pce` and `--python-tls` to `run_star.py`, and `--python-tls` to `score_injections.py`.
