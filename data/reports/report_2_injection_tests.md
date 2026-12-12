# Report 2: Injection tests on two quiet stars

This report covers two injection tests. Each takes a quiet TESS star, adds 100 fake planets to its light curve, runs TLS on each one, and checks whether PCE's zones keep or reject each fake planet. The tests are described by star and sector. Each one has the same structure: the same settings, the same scoring, and the same two pass rules.

Test A is TIC_1275, sector 11. Test B is TIC_4328, sector 38.

## Pass rules (both tests)

Both rules are assumptions. None has a published source yet.

- **Physical rule:** of the physical fake planets that TLS found, at least 95% must be inside PCE's zones.
- **Unphysical rule:** of the unphysical fake planets that TLS found, 100% must be outside PCE's zones.
- A planet is "found by TLS" if TLS's best period is within 1% of the injected period. A period at about half or double the injected one is counted separately and is not counted as found.
- Each rule is checked two ways:
  - on the injected (true) values, which is the answer key, and
  - on the values TLS measured, which is what PCE sees in a real run.

Planets TLS did not find count for or against nothing.

---

# Test A: TIC_1275, sector 11

## At a glance

- Planets scored: 100 of 100
- Physical rule, on injected values: **PASS** (39 of 39 kept)
- Unphysical rule, on injected values: **PASS** (46 of 46 rejected)

## Results on the injected (true) values

| Group | Scored | TLS found | TLS missed | Half / double period | PCE inside | PCE miss |
|---|---|---|---|---|---|---|
| Physical | 50 | 39 | 11 | 0 / 2 | 39 | 0 |
| Unphysical | 50 | 46 | 4 | 0 / 1 | 0 | 46 |

- Physical planets kept by PCE: 100.0% of those TLS found.
- Unphysical planets rejected by PCE: 100.0% of those TLS found.
- Unphysical planets by kind (found by TLS / rejected by PCE):
  - deep: 24 / 24
  - long: 22 / 22
- Physical planets TLS found but PCE rejected: none.
- Unphysical planets TLS found but PCE kept: none.

## Results on the values TLS measured (what the real pipeline sees)

- Physical: 38 inside PCE's zones, 1 miss. The one miss is planet 49 (dip length outside both zones).
- Unphysical: 17 inside PCE's zones, 29 miss.
  - All 24 deep planets TLS found were rejected, on depth.
  - Of the 22 long planets TLS found, 17 were kept by PCE and 5 were rejected.
- Rates: physical kept 97.4%, unphysical rejected 63.0%.

## Planets that did not behave as expected

**Physical planets TLS missed or found at the wrong period (11 planets):**

| Planet | Injected period (d) | Injected dip (h) | TLS period (d) | Result |
|---|---|---|---|---|
| 1 | 0.52518 | 1.5429 | 1.0493 | double |
| 2 | 0.54782 | 1.3275 | 1.0955 | double |
| 7 | 0.76803 | 1.5687 | 7.0499 | other |
| 17 | 1.4302 | 0.86181 | 1.5516 | other |
| 25 | 2.4106 | 2.2918 | 1.5516 | other |
| 27 | 2.6833 | 2.1472 | 1.5516 | other |
| 34 | 4.1592 | 1.8199 | 8.5386 | other |
| 35 | 4.4598 | 2.6098 | 1.5516 | other |
| 41 | 6.5139 | 3.0795 | 8.5386 | other |
| 43 | 7.5203 | 1.6138 | 1.5516 | other |
| 48 | 10.063 | 4.0131 | 1.5516 | other |

Several of these TLS periods (1.5516, 8.5386) are the same across different planets, which means TLS settled on the same false signal in each case.

**Physical planet found by TLS but measured outside PCE's zones on dip length (TLS values only):** planet 49, injected period 10.994 d, TLS period 11.053 d, TLS dip 5.65 h, outside both zones on dip length.

**Unphysical planets TLS missed (4):** planet 51 (deep, period doubled, 0.55 to 1.10 d), planet 80 (long, period 1.35 to 7.04 d), planet 92 (long, period 4.94 to 10.85 d), planet 98 (long, period 9.20 to 9.32 d).

**Long planets kept by PCE on TLS values (17 of 22 found):** planets 76, 77, 78, 79, 81, 82, 83, 84, 85, 86, 87, 88, 89, 90, 91, 94, 96. Their injected dips were 5.0 to 9.5 hours. TLS measured them at 1.7 to 3.8 hours, inside PCE's zones.

**Long planets rejected on TLS values (5 of 22 found):** planets 93, 95, 97, 99, 100.

## Run details

- Source light curve file: TIC_1275_sector11_spoc120s_flat.fits
- Source file SHA-256: 02e34343d0405a597b49ecc4afecab34f71051648a59db471a65d6d2969607ff
- Data points: 13679
- Observation length: 23.907 days
- Random seed: 42
- Physical planets injected: 50
- Unphysical planets injected: 50
- Shortest injected period: 0.5 days
- Longest injected period: 11.953 days
- Star mass: 1.047 solar masses
- Star radius: 1.0133 solar radii
- Transit-model software (batman) version: 2.5.1

## Assumptions used to build the fake planets (none has a published source)

- Limb darkening u: [0.4, 0.25]
- Radius ratio, physical: 0.02 to 0.15
- Radius ratio, deep: 0.35 to 0.60
- Long-dip factor: 2.5 times the physical limit
- Long-dip maximum impact parameter: 0.2
- Minimum a/R★: 1.5
- Minimum transits: 2
- Minimum coverage: 0.5

## PCE zones used

PCE was run with an observation length of 23.907 days and at least 2 transits.

| Zone | Period min (d) | Period max (d) | Dip length min (h) | Dip length max (h) | Depth min | Depth max |
|---|---|---|---|---|---|---|
| Zone 1 (narrow) | 0.13981 | 11.953 | 0.25004 | 4.5587 | 0.0002 | 0.042961 |
| Zone 2 (wide) | 0.13981 | 11.953 | 0.2348 | 4.8513 | 0.0002 | 0.046807 |

## TLS time

- Total over 100 planets: 101.2 minutes
- Average per planet: 60.7 seconds (longest 64.7 seconds)

## How the fake planets were built

- Physical planets are built from the star's mass and radius, using Kepler's third law for the orbit size.
- Unphysical deep planets have radius ratios of 0.35 to 0.60.
- Unphysical long planets have dips 2.5 times longer than the physical limit at their period.
- Every planet's full manifest row (t0, radius ratio, a/R★, impact parameter, inclination, transits in data, maximum physical duration, duration ratio) is in the run's `summary.md`.

---

# Test B: TIC_4328, sector 38

## At a glance

- Planets scored: 100 of 100
- Physical rule, on injected values: **PASS** (48 of 48 kept)
- Unphysical rule, on injected values: **PASS** (50 of 50 rejected)
- Physical rule, on TLS-measured values: **FAIL** (43 of 48 kept, 89.6%)
- Unphysical rule, on TLS-measured values: **FAIL** (40 of 50 rejected, 80.0%)

## Results on the injected (true) values

| Group | Scored | TLS found | TLS missed | Half / double period | PCE inside | PCE miss |
|---|---|---|---|---|---|---|
| Physical | 50 | 48 | 2 | 0 / 0 | 48 | 0 |
| Unphysical | 50 | 50 | 0 | 0 / 0 | 0 | 50 |

- Physical planets kept by PCE: 100.0% of those TLS found.
- Unphysical planets rejected by PCE: 100.0% of those TLS found.
- Unphysical planets by kind (found by TLS / rejected by PCE):
  - deep: 25 / 25
  - long: 25 / 25
- Physical planets TLS found but PCE rejected: none.
- Unphysical planets TLS found but PCE kept: none.

## Results on the values TLS measured (what the real pipeline sees)

- Physical: 43 inside PCE's zones, 5 miss. Physical kept: 89.6% of those TLS found.
- Unphysical: 10 inside PCE's zones, 40 miss. Unphysical rejected: 80.0% of those TLS found.
  - All 25 deep planets were rejected, on depth.
  - Of the 25 long planets, 10 were kept by PCE and 15 were rejected.

## Planets that did not behave as expected

**Physical planets TLS missed (2):**

| Planet | Injected period (d) | Injected dip (h) | TLS period (d) | Result |
|---|---|---|---|---|
| 17 | 1.9556 | 1.1035 | 1.2448 | other |
| 34 | 5.1038 | 2.2523 | 1.7679 | other |

**Physical planets TLS found but measured outside PCE's zones on dip length (TLS values only, 5 planets):**

| Planet | Injected period (d) | Injected dip (h) | TLS dip (h) | Zone on TLS values |
|---|---|---|---|---|
| 29 | 3.7902 | 3.4872 | 3.7821 | miss (duration) |
| 36 | 5.6619 | 3.9092 | 4.2624 | miss (duration) |
| 40 | 7.3109 | 4.3312 | 4.6968 | miss (duration) |
| 45 | 9.8146 | 4.5495 | 5.8225 | miss (duration) |
| 47 | 10.725 | 4.9146 | 5.8225 | miss (duration) |

In all five, TLS measured the dip longer than it was injected. Each one is a long dip, close to PCE's widest allowed length at its period. The TLS dip lengths repeat across planets (4.2624 and 5.8225), which reflects the grid steps TLS uses for dip length.

**Unphysical planets TLS measured inside PCE's zones (10 of 25 long planets):** planets 76, 78, 79, 80, 82, 88, 91, 92, 95, 98. Planets 91 and 92 are inside the wide zone only.

**Unphysical planets rejected on TLS values (15 of 25 long planets):** planets 77, 81, 83, 84, 85, 86, 87, 89, 90, 93, 94, 96, 97, 99, 100.

**Deep planets:** all 25 were rejected on TLS values, on depth.

## TLS's own limits on this star

TLS, as run by `run_tls_standalone.py`, searched periods from 0.74563 to 13.18 days.

For each period, TLS only tries dip lengths between a floor and a ceiling. Planets outside that range cannot be measured at their true length. The ceiling is the longest dip TLS will try at that period, and the floor is the shortest.

| Period (d) | TLS floor (h) | TLS ceiling (h) | PCE widest zone (h) |
|---|---|---|---|
| 0.76054 | 1.8834 | 2.2535 | 2.2335 |
| 1.1431 | 2.1574 | 2.6751 | 2.5311 |
| 1.7181 | 2.4712 | 3.1283 | 2.882 |
| 2.5824 | 2.8308 | 3.6937 | 3.2901 |
| 3.8815 | 3.2426 | 4.4211 | 3.7614 |
| 5.834 | 3.7143 | 5.3912 | 4.3037 |
| 8.7687 | 4.2547 | 6.7385 | 4.9267 |
| 13.18 | 4.8737 | 8.6881 | 5.6414 |

- "Long" unphysical planets (dip at least 10% longer than PCE's widest zone, but inside TLS's ceiling): 25 planets, with periods from 3.4541 to 13.18 days.
- Planets whose injected dip is inside TLS's range for their period:

| Group | Inside TLS range (planets / found by TLS) | Outside TLS range (planets / found by TLS) |
|---|---|---|
| Physical | 26 / 26 | 24 / 22 |
| Unphysical | 33 / 33 | 17 / 17 |

## Run details

- Source light curve file: TIC_4328_sector38_spoc120s_flat.fits
- Source file SHA-256: 45706f07be9f58f76f433acd47de75c076f6d839d0951e74a2b730d4f91b2a5c
- Data points: 18211
- Observation length: 26.359 days
- Random seed: 42
- Physical planets injected: 50
- Unphysical planets injected: 50
- Shortest injected period: 0.5 days
- Longest injected period: 13.18 days
- Star mass: 1.102 solar masses
- Star radius: 1.1914 solar radii
- Transit-model software (batman) version: 2.5.1

## Assumptions used to build the fake planets (none has a published source)

- Limb darkening u: [0.4, 0.25]
- Radius ratio, physical: 0.02 to 0.15
- Radius ratio, deep: 0.35 to 0.60
- Radius ratio, long: 0.05 to 0.15
- Long-dip minimum: 1.10 times PCE's widest zone
- Long-dip maximum: 0.95 times TLS's ceiling
- Long-dip maximum impact parameter: 0.2
- Minimum a/R★: 1.5
- TLS shortest-period margin: 1.02
- Minimum transits: 2
- Minimum coverage: 0.5

## PCE zones used

PCE was run with an observation length of 26.359 days and at least 2 transits.

| Zone | Period min (d) | Period max (d) | Dip length min (h) | Dip length max (h) | Depth min | Depth max |
|---|---|---|---|---|---|---|
| Zone 1 (narrow) | 0.17471 | 13.18 | 0.29432 | 5.2876 | 0.0002 | 0.030436 |
| Zone 2 (wide) | 0.15749 | 13.18 | 0.27419 | 5.6414 | 0.0002 | 0.033556 |

## TLS time

- Total over 100 planets: 114.5 minutes
- Average per planet: 68.7 seconds (longest 72.5 seconds)

## How the fake planets were built

- Physical planets are built from the star's mass and radius, using Kepler's third law for the orbit size. The shortest period is 0.5 days or TLS's shortest period, whichever is longer, with a 2% margin.
- Unphysical deep planets have radius ratios of 0.35 to 0.60.
- Unphysical long planets have dips 1.10 to about 1.4 times PCE's widest zone at their period, and at most 0.95 times TLS's ceiling. Their radius ratio is 0.05 to 0.15. They only use periods where such a dip exists (3.45 to 13.18 days on this star).
- Every planet's full manifest row, including TLS's floor and ceiling at its period, PCE's widest dip, and whether the injected dip is inside TLS's range, is in the run's `summary.md`.

---

## Notes for both tests

- Each test covers one star. A result says how PCE behaved on that star, not in general.
- Every threshold above is an assumption without a published source.
- The fake planets use circular orbits and one fixed limb-darkening value, so real planets with other shapes are not covered.
- TLS reports each dip length multiplied by the share of cadences present. On these stars that share is about 0.8, so a dip TLS finds looks about 20% shorter than it was injected.
- Per-planet rows for all 100 planets in each test (scoring columns and manifest columns) are in each run's `summary.md`. This report lists every planet that did not behave cleanly, and the complete count for each group.
