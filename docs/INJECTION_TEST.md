# Injection test: procedure

**Purpose.** Show that PCE can fail. We take a real star with no planet, add fake planets
whose orbit, dip depth and dip length we know, and later check what PCE does with them.

Plain-word glossary
- **Light curve**: the star's brightness recorded over time.
- **Transit / dip**: the small drop in brightness when a planet crosses the star.
- **Flattening**: removing slow brightness drift so only short dips remain.
- **Injection**: adding a made-up dip to a real light curve.
- **TLS**: the existing planet-search tool. **PCE**: this project's physics limits.
- **SDE**: TLS's score for how strongly its best signal stands out. Values near 9 or more are treated as a clear detection (an assumption until a source is cited, see task 6).
- **Quiet star**: a star where TLS finds no significant signal, so any dip we find later is one we put there.

Environments: `.venv` runs PCE and the tests. `.venv-tls` runs TLS, lightkurve and batman (the transit model).
Run every command from the repo root. Nothing under `data/` is ever committed.

## 1. Find candidate stars (ExoFOP-TESS search)

Open https://exofop.ipac.caltech.edu/tess/search.php and set these filters.
Every range below is an assumption, not a published cut-off.

| Tab | Field | Min | Max |
|---|---|---|---|
| Magnitudes | TESS | 8 | 11 |
| Stellar Params | Teff (K) | 5300 | 6100 |
| Stellar Params | Radius (R_Sun) | 0.8 | 1.2 |
| Stellar Params | Mass (M_Sun) | 0.8 | 1.2 |

Why: very bright stars saturate the detector; very faint ones are noisy; Sun-like stars match
what PCE's physics was built around.

## 2. Screen each candidate on its ExoFOP page

1. **No known planet.** TOI and CTOI must both be 0 and "Confirmed Planet(s)" must be N/A.
2. **Contamination ratio** (light from neighbouring stars in the same pixels) below about 0.1.
   Reject anything near or above 1. The 0.1 cut is an assumption.
3. Note Teff, radius, mass and Tmag.

## 3. Download and flatten one sector

    .venv-tls/bin/python experiments/fetch_lightcurve.py TIC_<ID>

If it says "No SPOC 2-minute TESS light curves", the star fails. Otherwise it saves
`data/real_lightcurves/TIC_<ID>_sector<NN>_spoc120s_flat.fits`.

## 4. Check the star is quiet

    .venv-tls/bin/python experiments/run_star.py TIC_<ID>

Read the verdict in the report. **INCONCLUSIVE** (TLS found nothing significant) means the star
is quiet. Any other verdict means a signal was found: reject the star.
This run is also recorded in `data/runs_log.csv`, which step 5 checks.

## 5. Inject fake planets

    .venv-tls/bin/python experiments/inject_transits.py \
        data/real_lightcurves/TIC_<ID>_sector<NN>_spoc120s_flat.fits

It reads the star and sector from the file name, refuses to run unless step 4 gave
"inconclusive", runs PCE itself (in `.venv`) for the star's mass and radius, then writes
`data/injections/TIC_<ID>_sector<NN>/`:
- `inj_0001.fits` ...: one light curve per fake planet (real noise kept)
- `manifest.csv`: one row per fake planet with every number used
- `pce_zones.json`: PCE's zones for this star (used by the scoring step)
- `settings.json`: seed, counts, assumptions, software versions, SHA-256 of the source file

Options: `--n-physical`, `--n-unphysical` (default 50 each), `--seed` (default 42),
`--overwrite` to replace an earlier set.

### The two groups

- **physical**: built from physics alone. The orbit size comes from Kepler's third law with the
  star's mass and radius. These are NOT chosen to fit PCE's zones; whether the zones contain
  them is what the scoring step tests. Radius ratio 0.02 to 0.15, orbit time from 0.5 days
  (and never closer than 1.5 stellar radii from the star's centre) up to half the data length,
  so at least two dips are in the data.
- **unphysical**: physics does not allow them.
  - *deep*: radius ratio 0.35 to 0.60 (dips of roughly 14% to 39%), far deeper than a planet makes.
  - *long*: dip 2.5 times longer than any circular orbit at that period could give this star.

Assumptions in this step (none has a published source checked yet): limb darkening
u = (0.4, 0.25); the radius-ratio ranges above; the 2.5 factor; the 0.5-day and 1.5-radius
limits; 50 + 50 planets per star. Constants GM_sun and R_sun are the IAU 2015 nominal values.

## 6. Score the injected planets

    .venv/bin/python experiments/score_injections.py data/injections/TIC_<ID>_sector<NN>

For each fake planet this runs TLS on that planet's light curve (using `run_tls_standalone.py`,
so TLS gets the same settings as in `run_star.py`), then compares the result with PCE's zones.
Each TLS run takes about a minute or two, so all 100 planets take a couple of hours. Results are
saved as it goes. If it stops or you stop it, run the same command again and it carries on.
It needs `.venv-tls/bin/python` to exist; it calls it for TLS.

Try a few planets first (one physical, deep and long group each), which gives a PARTIAL result:

    .venv/bin/python experiments/score_injections.py data/injections/TIC_<ID>_sector<NN> --only 10,40,60,70,85,95

Writes `scores.csv` (one row per planet), `summary.json` and `summary.md` into the same folder.

### What is counted

- **TLS found it**: TLS's best period is within 1% of the injected period. A period at about
  half or double the injected one is counted separately and does not count as found.
- **Inside PCE's zones**: the injected period, dip length and dip depth are all inside Zone 1
  (narrow) or Zone 2 (wide). **Miss**: at least one is outside both.
- The main check uses the injected (true) values. The same check on the values TLS measured
  (what the real pipeline sees) is reported beside it.
- Planets TLS did not find are reported separately. They count for or against nothing.

### Pass rules (written down before any real run; each number is an assumption, no published source)

- Of the physical planets TLS found, at least 95% must be inside PCE's zones.
- Of the unphysical planets TLS found, 100% must be a miss in PCE's zones.
- If the group has no planets TLS found, the rule is reported as NOT TESTABLE, never as a pass.
- A partial run (`--only`) reports PARTIAL and declares no pass or fail.

## Repeat for more stars

Do steps 1 to 5 for each quiet star (3 to 5 stars). Results are reported per star and pooled.
