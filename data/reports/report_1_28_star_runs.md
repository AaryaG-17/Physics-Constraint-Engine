# Report 1: TLS and PCE on 28 TESS stars

Each star was run through `run_star.py`. TLS searched the light curve for a planet, then PCE's zones were checked against the signal TLS found. This report covers all 28 stars, the verdict each one received, and the data behind it.

## Summary

- Stars: 28
- CORE: 15. TLS signal inside PCE's narrow zone on all three measures.
- PASS: 1. TLS signal inside PCE's wide zone on all three measures, but outside the narrow zone on at least one.
- FAIL: 1. TLS signal outside both zones on at least one measure.
- INCONCLUSIVE: 11. TLS did not find a significant signal, so PCE cannot be tested.
- Stars with a significant TLS signal: 17. PCE's zones contained the signal on 16 and missed it on 1 (TIC_10930507).

## How verdicts are assigned

The rules are in `experiments/compare_pce_tls.py` (function `verdict`). They are applied in this order:

1. If TLS's SDE or FAP is not a number, the verdict is INCONCLUSIVE.
2. If SDE is below 9.0, or FAP is above 0.01, the verdict is INCONCLUSIVE.
3. Otherwise, the three measures (period, dip length, dip depth) are checked against PCE's zones. If any measure is outside both zones, the verdict is FAIL.
4. If all three measures are inside the narrow zone (Zone 1), the verdict is CORE.
5. Otherwise (all inside the wide zone, but at least one outside the narrow zone), the verdict is PASS.

Odd/even mismatch is reported as a warning. It is not part of the verdict, so a CORE or PASS star can still carry an odd/even warning.

Defaults: SDE at least 9.0, FAP at most 0.01, odd/even at most 3.0 sigma. These are unsourced defaults.

## All stars at a glance

| Star | Sector | Verdict | TLS period (d) | SDE | FAP | Odd/even (sigma) | Period zone | Duration zone | Depth zone |
|---|---|---|---|---|---|---|---|---|---|
| TIC_307210830 | 02 | **CORE** | 3.6911 days | 25.14 | 8.003e-05 | 0.05 sigma | zone1 | zone1 | zone1 |
| TIC_413248763 | 08 | **CORE** | 3.9299 days | 19.61 | 8.003e-05 | 0.14 sigma | zone1 | zone1 | zone1 |
| TIC_234994474 | 01 | **CORE** | 1.4018 days | 19.01 | 8.003e-05 | 1.40 sigma | zone1 | zone1 | zone1 |
| TIC_25155310 | 01 | **CORE** | 3.2883 days | 17.43 | 8.003e-05 | 1.09 sigma | zone1 | zone1 | zone1 |
| TIC_120610833 | 02 | **CORE** | 3.1273 days | 16.19 | 8.003e-05 | 0.13 sigma | zone1 | zone1 | zone1 |
| TIC_369327947 | 12 | **CORE** | 2.0292 days | 15.08 | 8.003e-05 | 1.14 sigma | zone1 | zone1 | zone1 |
| TIC_102840239 | 36 | **CORE** | 11.1952 days | 14.52 | 8.003e-05 | 1.02 sigma | zone1 | zone1 | zone1 |
| TIC_13021029 | 05 | **CORE** | 3.8573 days | 14.18 | 8.003e-05 | 1.16 sigma | zone1 | zone1 | zone1 |
| TIC_94986319 | 05 | **CORE** | 8.0346 days | 13.98 | 8.003e-05 | 12.40 sigma | zone1 | zone1 | zone1 |
| TIC_440887364 | 11 | **CORE** | 8.5936 days | 13.65 | 8.003e-05 | 2.99 sigma | zone1 | zone1 | zone1 |
| TIC_120247528 | 13 | **CORE** | 3.5549 days | 13.43 | 8.003e-05 | 0.36 sigma | zone1 | zone1 | zone1 |
| TIC_125843782 | 43 | **CORE** | 1.8403 days | 13.38 | 8.003e-05 | 1.02 sigma | zone1 | zone1 | zone1 |
| TIC_34068865 | 09 | **CORE** | 12.2522 days | 12.15 | 8.003e-05 | nan sigma | zone1 | zone1 | zone1 |
| TIC_72985822 | 10 | **CORE** | 3.8587 days | 11.96 | 8.003e-05 | 0.22 sigma | zone1 | zone1 | zone1 |
| TIC_279741379 | 01 | **CORE** | 11.7726 days | 9.66 | 8.003e-05 | 0.26 sigma | zone1 | zone1 | zone1 |
| TIC_220402290 | 02 | **PASS** | 0.7855 days | 21.33 | 8.003e-05 | 1.26 sigma | zone1 | zone1 | zone2 |
| TIC_10930507 | 109 | **FAIL** | 13.2310 days | 9.68 | 8.003e-05 | 1.65 sigma | zone1 | miss | zone1 |
| TIC_367858035 | 18 | **INCONCLUSIVE** | 7.6471 days | 8.85 | 2.401e-04 | 4.32 sigma | zone1 | zone1 | zone1 |
| TIC_120896927 | 03 | **INCONCLUSIVE** | 4.7677 days | 7.78 | 0.00 | 1.51 sigma | zone1 | zone1 | zone1 |
| TIC_119292328 | 06 | **INCONCLUSIVE** | 7.1760 days | 7.71 | 0.00 | 1.34 sigma | zone1 | zone1 | zone1 |
| TIC_293607057 | 62 | **INCONCLUSIVE** | 4.2734 days | 7.28 | 0.01 | 0.51 sigma | zone1 | zone1 | zone1 |
| TIC_77111651 | 03 | **INCONCLUSIVE** | 4.4351 days | 6.66 | 0.02 | 1.23 sigma | zone1 | miss | zone1 |
| TIC_260647166 | 10 | **INCONCLUSIVE** | 7.9470 days | 6.42 | 0.03 | 8.14 sigma | zone1 | zone1 | zone1 |
| TIC_14183352 | 42 | **INCONCLUSIVE** | 1.8790 days | 5.34 | nan | 1.65 sigma | zone1 | zone2 | zone1 |
| TIC_56815340 | 46 | **INCONCLUSIVE** | 5.5412 days | 4.54 | nan | 3.34 sigma | zone1 | zone1 | zone1 |
| TIC_4328 | 38 | **INCONCLUSIVE** | 5.6021 days | 4.14 | nan | 0.57 sigma | zone1 | zone2 | zone1 |
| TIC_48964101 | 91 | **INCONCLUSIVE** | 6.6165 days | 3.89 | nan | 7.56 sigma | zone1 | miss | zone1 |
| TIC_11614485 | 03 | **INCONCLUSIVE** | 0.2645 days | 3.50 | nan | 0.58 sigma | zone1 | zone1 | zone1 |

FAP of `8.003e-05` is the smallest value TLS reports. FAP `nan` means TLS gave no usable value.

## Why each verdict was given

### CORE (15)

- **TIC_307210830** (sector 02): Period, dip length and dip depth are all inside PCE's narrow zone.
- **TIC_413248763** (sector 08): Period, dip length and dip depth are all inside PCE's narrow zone.
- **TIC_234994474** (sector 01): Period, dip length and dip depth are all inside PCE's narrow zone.
- **TIC_25155310** (sector 01): Period, dip length and dip depth are all inside PCE's narrow zone.
- **TIC_120610833** (sector 02): Period, dip length and dip depth are all inside PCE's narrow zone.
- **TIC_369327947** (sector 12): Period, dip length and dip depth are all inside PCE's narrow zone.
- **TIC_102840239** (sector 36): Period, dip length and dip depth are all inside PCE's narrow zone.
- **TIC_13021029** (sector 05): Period, dip length and dip depth are all inside PCE's narrow zone.
- **TIC_94986319** (sector 05): Period, dip length and dip depth are all inside PCE's narrow zone.
- **TIC_440887364** (sector 11): Period, dip length and dip depth are all inside PCE's narrow zone.
- **TIC_120247528** (sector 13): Period, dip length and dip depth are all inside PCE's narrow zone.
- **TIC_125843782** (sector 43): Period, dip length and dip depth are all inside PCE's narrow zone.
- **TIC_34068865** (sector 09): Period, dip length and dip depth are all inside PCE's narrow zone.
- **TIC_72985822** (sector 10): Period, dip length and dip depth are all inside PCE's narrow zone.
- **TIC_279741379** (sector 01): Period, dip length and dip depth are all inside PCE's narrow zone.

### PASS (1)

- **TIC_220402290** (sector 02): Period, dip length and dip depth are inside PCE's wide zone. Outside the narrow zone only: depth.

### FAIL (1)

- **TIC_10930507** (sector 109): Outside both zones on: duration.

### INCONCLUSIVE (11)

- **TIC_367858035** (sector 18): TLS did not find a significant signal. TLS signal not significant (SDE 8.85 vs min 9.0, FAP 2.40e-04 vs max 0.01).
- **TIC_120896927** (sector 03): TLS did not find a significant signal. TLS signal not significant (SDE 7.78 vs min 9.0, FAP 2.32e-03 vs max 0.01).
- **TIC_119292328** (sector 06): TLS did not find a significant signal. TLS signal not significant (SDE 7.71 vs min 9.0, FAP 2.64e-03 vs max 0.01).
- **TIC_293607057** (sector 62): TLS did not find a significant signal. TLS signal not significant (SDE 7.28 vs min 9.0, FAP 6.00e-03 vs max 0.01).
- **TIC_77111651** (sector 03): TLS did not find a significant signal. TLS signal not significant (SDE 6.66 vs min 9.0, FAP 1.64e-02 vs max 0.01).
- **TIC_260647166** (sector 10): TLS did not find a significant signal. TLS signal not significant (SDE 6.42 vs min 9.0, FAP 2.52e-02 vs max 0.01).
- **TIC_14183352** (sector 42): TLS did not find a significant signal. TLS gave no usable score (SDE 5.342221722737861, FAP nan); a non-number is treated as no significant signal.
- **TIC_56815340** (sector 46): TLS did not find a significant signal. TLS gave no usable score (SDE 4.543874842330777, FAP nan); a non-number is treated as no significant signal.
- **TIC_4328** (sector 38): TLS did not find a significant signal. TLS gave no usable score (SDE 4.1394802083937465, FAP nan); a non-number is treated as no significant signal.
- **TIC_48964101** (sector 91): TLS did not find a significant signal. TLS gave no usable score (SDE 3.888215407685687, FAP nan); a non-number is treated as no significant signal.
- **TIC_11614485** (sector 03): TLS did not find a significant signal. TLS gave no usable score (SDE 3.5026184341042983, FAP nan); a non-number is treated as no significant signal.


## Per-star details

### TIC_307210830, sector 02: CORE

**Star and data**

- Mass: 0.293 solar masses (uncertainty −0.020 / +0.020)
- Radius: 0.314 solar radii (uncertainty −0.009 / +0.009)
- Stellar values from: TIC-8, fetched 2026-12-11 22:00:42.748867+00:00
- Data used: sector 2, 26.36 days
- Data points after cleaning: 17542
- Flattening window: 1.00 days (the filter looks at this much data at a time); flare points removed: 36 (sudden brief brightenings, not dips)

**PCE's zones for this star**

- Zone 1 (narrow): orbit 0.14 to 13.18 days; dip length 0.11 to 3.33 hours; dip depth 2.000e-04 to 0.4693
- Zone 2 (wide): orbit 0.14 to 13.18 days; dip length 0.11 to 3.43 hours; dip depth 2.000e-04 to 0.4971

**What TLS found**

- Best orbit time: 3.6911 days (±0.0116)
- Dip length: 1.32 hours
- Dip depth: 0.00146 (flux drop at the bottom of the dip)
- Dips found: 7; SNR: 29.0
- SDE: 25.14; FAP: 8.003e-05; odd/even mismatch: 0.05 sigma
- Orbit times tried: 8617 (from 0.196 to 13.18 days)
- TLS time: 28.9 seconds

**Comparison with PCE's zones**

| Measure | TLS value | Result | Narrow zone | Wide zone | Margin (decades) |
|---|---|---|---|---|---|
| period | 3.6911 days | zone1 | 0.1398 to 13.1818 | 0.1398 to 13.1818 | 0.553 |
| duration | 1.3242 hours | zone1 | 0.3364 to 2.1829 | 0.3242 to 2.2429 | 0.217 |
| depth | 0.0015 | zone1 | 2.000e-04 to 0.4693 | 2.000e-04 to 0.4971 | 0.864 |

**Verdict reason**

- period: zone1, duration: zone1, depth: zone1

**Warnings from the report**

- None.

### TIC_413248763, sector 08: CORE

**Star and data**

- Mass: 0.346 solar masses (uncertainty −0.020 / +0.020)
- Radius: 0.360 solar radii (uncertainty −0.011 / +0.011)
- Stellar values from: TIC-8, fetched 2026-12-11 21:59:34.051567+00:00
- Data used: sector 8, 24.17 days
- Data points after cleaning: 12999
- Flattening window: 1.00 days (the filter looks at this much data at a time); flare points removed: 45 (sudden brief brightenings, not dips)

**PCE's zones for this star**

- Zone 1 (narrow): orbit 0.14 to 12.09 days; dip length 0.12 to 3.33 hours; dip depth 2.000e-04 to 0.3573
- Zone 2 (wide): orbit 0.14 to 12.09 days; dip length 0.12 to 3.42 hours; dip depth 2.000e-04 to 0.3784

**What TLS found**

- Best orbit time: 3.9299 days (±0.0100)
- Dip length: 1.04 hours
- Dip depth: 9.308e-04 (flux drop at the bottom of the dip)
- Dips found: 7; SNR: 20.9
- SDE: 19.61; FAP: 8.003e-05; odd/even mismatch: 0.14 sigma
- Orbit times tried: 6832 (from 0.221 to 12.09 days)
- TLS time: 16.9 seconds

**Comparison with PCE's zones**

| Measure | TLS value | Result | Narrow zone | Wide zone | Margin (decades) |
|---|---|---|---|---|---|
| period | 3.9299 days | zone1 | 0.1398 to 12.0863 | 0.1398 to 12.0863 | 0.488 |
| duration | 1.0397 hours | zone1 | 0.3712 to 2.2946 | 0.3585 to 2.3541 | 0.344 |
| depth | 9.308e-04 | zone1 | 2.000e-04 to 0.3573 | 2.000e-04 to 0.3784 | 0.668 |

**Verdict reason**

- period: zone1, duration: zone1, depth: zone1

**Warnings from the report**

- None.

### TIC_234994474, sector 01: CORE

**Star and data**

- Mass: 0.586 solar masses (uncertainty −0.021 / +0.021)
- Radius: 0.597 solar radii (uncertainty −0.018 / +0.018)
- Stellar values from: TIC-8, fetched 2026-12-11 22:04:49.223369+00:00
- Data used: sector 1, 27.88 days
- Data points after cleaning: 18240
- Flattening window: 1.00 days (the filter looks at this much data at a time); flare points removed: 36 (sudden brief brightenings, not dips)

**PCE's zones for this star**

- Zone 1 (narrow): orbit 0.14 to 13.94 days; dip length 0.17 to 4.12 hours; dip depth 2.000e-04 to 0.1297
- Zone 2 (wide): orbit 0.14 to 13.94 days; dip length 0.16 to 4.23 hours; dip depth 2.000e-04 to 0.1375

**What TLS found**

- Best orbit time: 1.4018 days (±0.0040)
- Dip length: 1.32 hours
- Dip depth: 4.726e-04 (flux drop at the bottom of the dip)
- Dips found: 20; SNR: 16.3
- SDE: 19.01; FAP: 8.003e-05; odd/even mismatch: 1.40 sigma
- Orbit times tried: 4591 (from 0.362 to 13.94 days)
- TLS time: 17.8 seconds

**Comparison with PCE's zones**

| Measure | TLS value | Result | Narrow zone | Wide zone | Margin (decades) |
|---|---|---|---|---|---|
| period | 1.4018 days | zone1 | 0.1398 to 13.9403 | 0.1398 to 13.9403 | 0.998 |
| duration | 1.3247 hours | zone1 | 0.3641 to 1.9281 | 0.3528 to 1.9777 | 0.163 |
| depth | 4.726e-04 | zone1 | 2.000e-04 to 0.1297 | 2.000e-04 to 0.1375 | 0.373 |

**Verdict reason**

- period: zone1, duration: zone1, depth: zone1

**Warnings from the report**

- None.

### TIC_25155310, sector 01: CORE

**Star and data**

- Mass: 1.010 solar masses (uncertainty −0.126 / +0.121)
- Radius: 1.242 solar radii (uncertainty −0.058 / +0.064)
- Stellar values from: TIC-8, fetched 2026-12-11 16:04:27.402023+00:00
- Data used: sector 1, 27.88 days
- Data points after cleaning: 18261
- Flattening window: 1.00 days (the filter looks at this much data at a time); flare points removed: 17 (sudden brief brightenings, not dips)

**PCE's zones for this star**

- Zone 1 (narrow): orbit 0.19 to 13.94 days; dip length 0.32 to 5.85 hours; dip depth 2.000e-04 to 0.0280
- Zone 2 (wide): orbit 0.18 to 13.94 days; dip length 0.29 to 6.17 hours; dip depth 2.000e-04 to 0.0309

**What TLS found**

- Best orbit time: 3.2883 days (±0.0164)
- Dip length: 3.32 hours
- Dip depth: 0.00716 (flux drop at the bottom of the dip)
- Dips found: 8; SNR: 118.3
- SDE: 17.43; FAP: 8.003e-05; odd/even mismatch: 1.09 sigma
- Orbit times tried: 1742 (from 0.828 to 13.94 days)
- TLS time: 6.8 seconds

**Comparison with PCE's zones**

| Measure | TLS value | Result | Narrow zone | Wide zone | Margin (decades) |
|---|---|---|---|---|---|
| period | 3.2883 days | zone1 | 0.1934 to 13.9403 | 0.1751 to 13.9403 | 0.627 |
| duration | 3.3154 hours | zone1 | 0.8912 to 3.6244 | 0.8341 to 3.8273 | 0.039 |
| depth | 0.0072 | zone1 | 2.000e-04 to 0.0280 | 2.000e-04 to 0.0309 | 0.592 |

**Verdict reason**

- period: zone1, duration: zone1, depth: zone1

**Warnings from the report**

- borderline_margin:  duration is within 0.05 decades of a zone edge (margin +0.039)

### TIC_120610833, sector 02: CORE

**Star and data**

- Mass: 0.910 solar masses (uncertainty −0.092 / +0.129)
- Radius: 0.875 solar radii (uncertainty −0.054 / +0.060)
- Stellar values from: TIC-8, fetched 2026-12-11 22:32:09.846989+00:00
- Data used: sector 2, 27.41 days
- Data points after cleaning: 18264
- Flattening window: 1.00 days (the filter looks at this much data at a time); flare points removed: 34 (sudden brief brightenings, not dips)

**PCE's zones for this star**

- Zone 1 (narrow): orbit 0.14 to 13.70 days; dip length 0.23 to 4.42 hours; dip depth 2.000e-04 to 0.0536
- Zone 2 (wide): orbit 0.14 to 13.70 days; dip length 0.21 to 4.72 hours; dip depth 2.000e-04 to 0.0609

**What TLS found**

- Best orbit time: 3.1273 days (±0.0152)
- Dip length: 2.24 hours
- Dip depth: 0.00553 (flux drop at the bottom of the dip)
- Dips found: 9; SNR: 56.9
- SDE: 16.19; FAP: 8.003e-05; odd/even mismatch: 0.13 sigma
- Orbit times tried: 2997 (from 0.516 to 13.70 days)
- TLS time: 11.1 seconds

**Comparison with PCE's zones**

| Measure | TLS value | Result | Narrow zone | Wide zone | Margin (decades) |
|---|---|---|---|---|---|
| period | 3.1273 days | zone1 | 0.1398 to 13.7028 | 0.1398 to 13.7028 | 0.642 |
| duration | 2.2401 hours | zone1 | 0.6460 to 2.7091 | 0.6001 to 2.8900 | 0.083 |
| depth | 0.0055 | zone1 | 2.000e-04 to 0.0536 | 2.000e-04 to 0.0609 | 0.987 |

**Verdict reason**

- period: zone1, duration: zone1, depth: zone1

**Warnings from the report**

- None.

### TIC_369327947, sector 12: CORE

**Star and data**

- Mass: 0.262 solar masses (uncertainty −0.021 / +0.021)
- Radius: 0.287 solar radii (uncertainty −0.010 / +0.010)
- Stellar values from: TIC-8, fetched 2026-12-11 20:04:10.916610+00:00
- Data used: sector 12, 25.62 days
- Data points after cleaning: 16315
- Flattening window: 1.00 days (the filter looks at this much data at a time); flare points removed: 49 (sudden brief brightenings, not dips)

**PCE's zones for this star**

- Zone 1 (narrow): orbit 0.14 to 12.81 days; dip length 0.11 to 3.24 hours; dip depth 2.000e-04 to 0.5543
- Zone 2 (wide): orbit 0.14 to 12.81 days; dip length 0.10 to 3.34 hours; dip depth 2.000e-04 to 0.5909

**What TLS found**

- Best orbit time: 2.0292 days (±0.0034)
- Dip length: 0.90 hours
- Dip depth: 5.848e-04 (flux drop at the bottom of the dip)
- Dips found: 13; SNR: 8.4
- SDE: 15.08; FAP: 8.003e-05; odd/even mismatch: 1.14 sigma
- Orbit times tried: 9101 (from 0.181 to 12.81 days)
- TLS time: 26.8 seconds

**Comparison with PCE's zones**

| Measure | TLS value | Result | Narrow zone | Wide zone | Margin (decades) |
|---|---|---|---|---|---|
| period | 2.0292 days | zone1 | 0.1398 to 12.8079 | 0.1398 to 12.8079 | 0.800 |
| duration | 0.8998 hours | zone1 | 0.2638 to 1.7560 | 0.2529 to 1.8098 | 0.290 |
| depth | 5.848e-04 | zone1 | 2.000e-04 to 0.5543 | 2.000e-04 to 0.5909 | 0.466 |

**Verdict reason**

- period: zone1, duration: zone1, depth: zone1

**Warnings from the report**

- None.

### TIC_102840239, sector 36: CORE

**Star and data**

- Mass: 0.820 solar masses (uncertainty −0.086 / +0.102)
- Radius: 0.759 solar radii (uncertainty −0.049 / +0.036)
- Stellar values from: TIC-8, fetched 2026-12-11 22:16:52.581547+00:00
- Data used: sector 36, 23.78 days
- Data points after cleaning: 15238
- Flattening window: 1.00 days (the filter looks at this much data at a time); flare points removed: 77 (sudden brief brightenings, not dips)

**PCE's zones for this star**

- Zone 1 (narrow): orbit 0.14 to 11.89 days; dip length 0.20 to 3.92 hours; dip depth 2.000e-04 to 0.0759
- Zone 2 (wide): orbit 0.14 to 11.89 days; dip length 0.19 to 4.18 hours; dip depth 2.000e-04 to 0.0830

**What TLS found**

- Best orbit time: 11.1952 days (±0.0861)
- Dip length: 3.24 hours
- Dip depth: 0.00129 (flux drop at the bottom of the dip)
- Dips found: 2; SNR: 18.4
- SDE: 14.52; FAP: 8.003e-05; odd/even mismatch: 1.02 sigma
- Orbit times tried: 3061 (from 0.440 to 11.89 days)
- TLS time: 14.0 seconds

**Comparison with PCE's zones**

| Measure | TLS value | Result | Narrow zone | Wide zone | Margin (decades) |
|---|---|---|---|---|---|
| period | 11.1952 days | zone1 | 0.1398 to 11.8903 | 0.1398 to 11.8903 | 0.026 |
| duration | 3.2401 hours | zone1 | 0.8663 to 3.8467 | 0.8158 to 4.0936 | 0.075 |
| depth | 0.0013 | zone1 | 2.000e-04 to 0.0759 | 2.000e-04 to 0.0830 | 0.811 |

**Verdict reason**

- period: zone1, duration: zone1, depth: zone1

**Warnings from the report**

- borderline_margin:  period is within 0.05 decades of a zone edge (margin +0.026)

### TIC_13021029, sector 05: CORE

**Star and data**

- Mass: 1.210 solar masses (uncertainty −0.186 / +0.156)
- Radius: 1.433 solar radii (uncertainty −0.057 / +0.057)
- Stellar values from: TIC-8, fetched 2026-12-11 22:13:53.677883+00:00
- Data used: sector 5, 25.46 days
- Data points after cleaning: 17028
- Flattening window: 1.00 days (the filter looks at this much data at a time); flare points removed: 15 (sudden brief brightenings, not dips)

**PCE's zones for this star**

- Zone 1 (narrow): orbit 0.22 to 12.73 days; dip length 0.35 to 6.06 hours; dip depth 2.000e-04 to 0.0219
- Zone 2 (wide): orbit 0.20 to 12.73 days; dip length 0.32 to 6.38 hours; dip depth 2.000e-04 to 0.0236

**What TLS found**

- Best orbit time: 3.8573 days (±0.0242)
- Dip length: 3.41 hours
- Dip depth: 0.00927 (flux drop at the bottom of the dip)
- Dips found: 7; SNR: 79.1
- SDE: 14.18; FAP: 8.003e-05; odd/even mismatch: 1.16 sigma
- Orbit times tried: 1339 (from 0.937 to 12.73 days)
- TLS time: 10.1 seconds

**Comparison with PCE's zones**

| Measure | TLS value | Result | Narrow zone | Wide zone | Margin (decades) |
|---|---|---|---|---|---|
| period | 3.8573 days | zone1 | 0.2202 to 12.7313 | 0.1981 to 12.7313 | 0.519 |
| duration | 3.4123 hours | zone1 | 1.0247 to 4.0803 | 0.9549 to 4.2977 | 0.078 |
| depth | 0.0093 | zone1 | 2.000e-04 to 0.0219 | 2.000e-04 to 0.0236 | 0.373 |

**Verdict reason**

- period: zone1, duration: zone1, depth: zone1

**Warnings from the report**

- None.

### TIC_94986319, sector 05: CORE

**Star and data**

- Mass: 0.920 solar masses (uncertainty −0.114 / +0.118)
- Radius: 0.860 solar radii (uncertainty −0.046 / +0.053)
- Stellar values from: TIC-8, fetched 2026-12-11 22:07:56.578013+00:00
- Data used: sector 5, 25.73 days
- Data points after cleaning: 17278
- Flattening window: 1.00 days (the filter looks at this much data at a time); flare points removed: 44 (sudden brief brightenings, not dips)

**PCE's zones for this star**

- Zone 1 (narrow): orbit 0.14 to 12.86 days; dip length 0.23 to 4.32 hours; dip depth 2.000e-04 to 0.0565
- Zone 2 (wide): orbit 0.14 to 12.86 days; dip length 0.21 to 4.58 hours; dip depth 2.000e-04 to 0.0635

**What TLS found**

- Best orbit time: 8.0346 days (±0.0487)
- Dip length: 3.40 hours
- Dip depth: 0.00146 (flux drop at the bottom of the dip)
- Dips found: 3; SNR: 29.1
- SDE: 13.98; FAP: 8.003e-05; odd/even mismatch: 12.40 sigma
- Orbit times tried: 2885 (from 0.500 to 12.86 days)
- TLS time: 14.5 seconds

**Comparison with PCE's zones**

| Measure | TLS value | Result | Narrow zone | Wide zone | Margin (decades) |
|---|---|---|---|---|---|
| period | 8.0346 days | zone1 | 0.1398 to 12.8634 | 0.1398 to 12.8634 | 0.204 |
| duration | 3.4028 hours | zone1 | 0.8677 to 3.6938 | 0.8072 to 3.9130 | 0.036 |
| depth | 0.0015 | zone1 | 2.000e-04 to 0.0565 | 2.000e-04 to 0.0635 | 0.863 |

**Verdict reason**

- period: zone1, duration: zone1, depth: zone1

**Warnings from the report**

- odd_even_mismatch:  odd/even depth differ by 12.40 sigma (> 3.0); possible eclipsing binary or period at half the true value
- borderline_margin:  duration is within 0.05 decades of a zone edge (margin +0.036)

### TIC_440887364, sector 11: CORE

**Star and data**

- Mass: 0.660 solar masses (uncertainty −0.081 / +0.073)
- Radius: 0.691 solar radii (uncertainty −0.054 / +0.067)
- Stellar values from: TIC-8, fetched 2026-12-11 22:09:19.027710+00:00
- Data used: sector 11, 24.33 days
- Data points after cleaning: 14093
- Flattening window: 1.00 days (the filter looks at this much data at a time); flare points removed: 92 (sudden brief brightenings, not dips)

**PCE's zones for this star**

- Zone 1 (narrow): orbit 0.14 to 12.17 days; dip length 0.21 to 3.91 hours; dip depth 2.000e-04 to 0.0789
- Zone 2 (wide): orbit 0.14 to 12.17 days; dip length 0.19 to 4.21 hours; dip depth 2.000e-04 to 0.0939

**What TLS found**

- Best orbit time: 8.5936 days (±0.0649)
- Dip length: 2.62 hours
- Dip depth: 0.00146 (flux drop at the bottom of the dip)
- Dips found: 3; SNR: 31.9
- SDE: 13.65; FAP: 8.003e-05; odd/even mismatch: 2.99 sigma
- Orbit times tried: 3267 (from 0.425 to 12.17 days)
- TLS time: 10.7 seconds

**Comparison with PCE's zones**

| Measure | TLS value | Result | Narrow zone | Wide zone | Margin (decades) |
|---|---|---|---|---|---|
| period | 8.5936 days | zone1 | 0.1398 to 12.1674 | 0.1398 to 12.1674 | 0.151 |
| duration | 2.6185 hours | zone1 | 0.8335 to 3.4868 | 0.7568 to 3.7510 | 0.124 |
| depth | 0.0015 | zone1 | 2.000e-04 to 0.0789 | 2.000e-04 to 0.0939 | 0.863 |

**Verdict reason**

- period: zone1, duration: zone1, depth: zone1

**Warnings from the report**

- None.

### TIC_120247528, sector 13: CORE

**Star and data**

- Mass: 0.980 solar masses (uncertainty −0.127 / +0.123)
- Radius: 1.115 solar radii (uncertainty −0.061 / +0.057)
- Stellar values from: TIC-8, fetched 2026-12-11 22:26:54.647914+00:00
- Data used: sector 13, 28.44 days
- Data points after cleaning: 19405
- Flattening window: 1.00 days (the filter looks at this much data at a time); flare points removed: 33 (sudden brief brightenings, not dips)

**PCE's zones for this star**

- Zone 1 (narrow): orbit 0.17 to 14.22 days; dip length 0.29 to 5.38 hours; dip depth 2.000e-04 to 0.0348
- Zone 2 (wide): orbit 0.15 to 14.22 days; dip length 0.27 to 5.71 hours; dip depth 2.000e-04 to 0.0383

**What TLS found**

- Best orbit time: 3.5549 days (±0.0216)
- Dip length: 3.16 hours
- Dip depth: 0.00459 (flux drop at the bottom of the dip)
- Dips found: 8; SNR: 43.3
- SDE: 13.43; FAP: 8.003e-05; odd/even mismatch: 0.36 sigma
- Orbit times tried: 2128 (from 0.715 to 14.22 days)
- TLS time: 14.3 seconds

**Comparison with PCE's zones**

| Measure | TLS value | Result | Narrow zone | Wide zone | Margin (decades) |
|---|---|---|---|---|---|
| period | 3.5549 days | zone1 | 0.1676 to 14.2180 | 0.1512 to 14.2180 | 0.602 |
| duration | 3.1610 hours | zone1 | 0.8312 to 3.3941 | 0.7763 to 3.6064 | 0.031 |
| depth | 0.0046 | zone1 | 2.000e-04 to 0.0348 | 2.000e-04 to 0.0383 | 0.879 |

**Verdict reason**

- period: zone1, duration: zone1, depth: zone1

**Warnings from the report**

- borderline_margin:  duration is within 0.05 decades of a zone edge (margin +0.031)

### TIC_125843782, sector 43: CORE

**Star and data**

- Mass: 0.620 solar masses (uncertainty −0.020 / +0.020)
- Radius: 0.641 solar radii (uncertainty −0.019 / +0.019)
- Stellar values from: TIC-8, fetched 2026-12-11 18:59:00.728647+00:00
- Data used: sector 43, 23.89 days
- Data points after cleaning: 15237
- Flattening window: 1.00 days (the filter looks at this much data at a time); flare points removed: 26 (sudden brief brightenings, not dips)

**PCE's zones for this star**

- Zone 1 (narrow): orbit 0.14 to 11.94 days; dip length 0.18 to 4.05 hours; dip depth 2.000e-04 to 0.1126
- Zone 2 (wide): orbit 0.14 to 11.94 days; dip length 0.17 to 4.15 hours; dip depth 2.000e-04 to 0.1194

**What TLS found**

- Best orbit time: 1.8403 days (±0.0107)
- Dip length: 2.08 hours
- Dip depth: 0.01571 (flux drop at the bottom of the dip)
- Dips found: 13; SNR: 46.0
- SDE: 13.38; FAP: 8.003e-05; odd/even mismatch: 1.02 sigma
- Orbit times tried: 3515 (from 0.392 to 11.94 days)
- TLS time: 15.3 seconds

**Comparison with PCE's zones**

| Measure | TLS value | Result | Narrow zone | Wide zone | Margin (decades) |
|---|---|---|---|---|---|
| period | 1.8403 days | zone1 | 0.1398 to 11.9441 | 0.1398 to 11.9441 | 0.812 |
| duration | 2.0760 hours | zone1 | 0.4195 to 2.1794 | 0.4067 to 2.2350 | 0.021 |
| depth | 0.0157 | zone1 | 2.000e-04 to 0.1126 | 2.000e-04 to 0.1194 | 0.855 |

**Verdict reason**

- period: zone1, duration: zone1, depth: zone1

**Warnings from the report**

- borderline_margin:  duration is within 0.05 decades of a zone edge (margin +0.021)

### TIC_34068865, sector 09: CORE

**Star and data**

- Mass: 0.455 solar masses (uncertainty −0.020 / +0.020)
- Radius: 0.458 solar radii (uncertainty −0.014 / +0.014)
- Stellar values from: TIC-8, fetched 2026-12-11 22:05:54.341782+00:00
- Data used: sector 9, 24.54 days
- Data points after cleaning: 16404
- Flattening window: 1.00 days (the filter looks at this much data at a time); flare points removed: 120 (sudden brief brightenings, not dips)

**PCE's zones for this star**

- Zone 1 (narrow): orbit 0.14 to 12.27 days; dip length 0.14 to 3.58 hours; dip depth 2.000e-04 to 0.2211
- Zone 2 (wide): orbit 0.14 to 12.27 days; dip length 0.14 to 3.66 hours; dip depth 2.000e-04 to 0.2342

**What TLS found**

- Best orbit time: 12.2522 days (±inf)
- Dip length: 2.33 hours
- Dip depth: 0.00123 (flux drop at the bottom of the dip)
- Dips found: 2; SNR: 23.9
- SDE: 12.15; FAP: 8.003e-05; odd/even mismatch: nan sigma
- Orbit times tried: 5408 (from 0.276 to 12.27 days)
- TLS time: 22.0 seconds

**Comparison with PCE's zones**

| Measure | TLS value | Result | Narrow zone | Wide zone | Margin (decades) |
|---|---|---|---|---|---|
| period | 12.2522 days | zone1 | 0.1398 to 12.2695 | 0.1398 to 12.2695 | 6.123e-04 |
| duration | 2.3330 hours | zone1 | 0.6262 to 3.5734 | 0.6065 to 3.6626 | 0.185 |
| depth | 0.0012 | zone1 | 2.000e-04 to 0.2211 | 2.000e-04 to 0.2342 | 0.789 |

**Verdict reason**

- period: zone1, duration: zone1, depth: zone1

**Warnings from the report**

- odd_even_not_available:  TLS gave no odd/even mismatch value
- borderline_margin:  period is within 0.05 decades of a zone edge (margin +0.001)

### TIC_72985822, sector 10: CORE

**Star and data**

- Mass: 1.140 solar masses (uncertainty −0.121 / +0.174)
- Radius: 1.226 solar radii (uncertainty −0.063 / +0.063)
- Stellar values from: TIC-8, fetched 2026-12-11 22:15:55.768252+00:00
- Data used: sector 10, 24.30 days
- Data points after cleaning: 14872
- Flattening window: 1.00 days (the filter looks at this much data at a time); flare points removed: 13 (sudden brief brightenings, not dips)

**PCE's zones for this star**

- Zone 1 (narrow): orbit 0.18 to 12.15 days; dip length 0.30 to 5.23 hours; dip depth 2.000e-04 to 0.0287
- Zone 2 (wide): orbit 0.16 to 12.15 days; dip length 0.28 to 5.56 hours; dip depth 2.000e-04 to 0.0317

**What TLS found**

- Best orbit time: 3.8587 days (±0.0222)
- Dip length: 2.54 hours
- Dip depth: 0.00390 (flux drop at the bottom of the dip)
- Dips found: 7; SNR: 22.9
- SDE: 11.96; FAP: 8.003e-05; odd/even mismatch: 0.22 sigma
- Orbit times tried: 1623 (from 0.765 to 12.15 days)
- TLS time: 11.4 seconds

**Comparison with PCE's zones**

| Measure | TLS value | Result | Narrow zone | Wide zone | Margin (decades) |
|---|---|---|---|---|---|
| period | 3.8587 days | zone1 | 0.1763 to 12.1481 | 0.1603 to 12.1481 | 0.498 |
| duration | 2.5412 hours | zone1 | 0.8838 to 3.5727 | 0.8295 to 3.7990 | 0.148 |
| depth | 0.0039 | zone1 | 2.000e-04 to 0.0287 | 2.000e-04 to 0.0317 | 0.868 |

**Verdict reason**

- period: zone1, duration: zone1, depth: zone1

**Warnings from the report**

- None.

### TIC_279741379, sector 01: CORE

**Star and data**

- Mass: 0.730 solar masses (uncertainty −0.088 / +0.088)
- Radius: 0.705 solar radii (uncertainty −0.045 / +0.082)
- Stellar values from: TIC-8, fetched 2026-12-11 22:02:16.370273+00:00
- Data used: sector 1, 27.88 days
- Data points after cleaning: 18198
- Flattening window: 1.00 days (the filter looks at this much data at a time); flare points removed: 79 (sudden brief brightenings, not dips)

**PCE's zones for this star**

- Zone 1 (narrow): orbit 0.14 to 13.94 days; dip length 0.21 to 4.08 hours; dip depth 2.000e-04 to 0.0716
- Zone 2 (wide): orbit 0.14 to 13.94 days; dip length 0.19 to 4.35 hours; dip depth 2.000e-04 to 0.0879

**What TLS found**

- Best orbit time: 11.7726 days (±0.0855)
- Dip length: 2.55 hours
- Dip depth: 9.331e-04 (flux drop at the bottom of the dip)
- Dips found: 3; SNR: 29.7
- SDE: 9.66; FAP: 8.003e-05; odd/even mismatch: 0.26 sigma
- Orbit times tried: 3910 (from 0.417 to 13.94 days)
- TLS time: 14.4 seconds

**Comparison with PCE's zones**

| Measure | TLS value | Result | Narrow zone | Wide zone | Margin (decades) |
|---|---|---|---|---|---|
| period | 11.7726 days | zone1 | 0.1398 to 13.9405 | 0.1398 to 13.9405 | 0.073 |
| duration | 2.5521 hours | zone1 | 0.9357 to 3.8573 | 0.8381 to 4.1111 | 0.179 |
| depth | 9.331e-04 | zone1 | 2.000e-04 to 0.0716 | 2.000e-04 to 0.0879 | 0.669 |

**Verdict reason**

- period: zone1, duration: zone1, depth: zone1

**Warnings from the report**

- None.

### TIC_220402290, sector 02: PASS

**Star and data**

- Mass: 1.050 solar masses (uncertainty −0.116 / +0.142)
- Radius: 1.114 solar radii (uncertainty −0.060 / +0.047)
- Stellar values from: TIC-8, fetched 2026-12-11 22:17:58.888727+00:00
- Data used: sector 2, 26.70 days
- Data points after cleaning: 17813
- Flattening window: 1.00 days (the filter looks at this much data at a time); flare points removed: 0 (sudden brief brightenings, not dips)

**PCE's zones for this star**

- Zone 1 (narrow): orbit 0.16 to 13.35 days; dip length 0.27 to 5.13 hours; dip depth 2.000e-04 to 0.0359
- Zone 2 (wide): orbit 0.14 to 13.35 days; dip length 0.26 to 5.45 hours; dip depth 2.000e-04 to 0.0389

**What TLS found**

- Best orbit time: 0.7855 days (±0.0022)
- Dip length: 2.03 hours
- Dip depth: 0.03736 (flux drop at the bottom of the dip)
- Dips found: 34; SNR: 259.3
- SDE: 21.33; FAP: 8.003e-05; odd/even mismatch: 1.26 sigma
- Orbit times tried: 2059 (from 0.690 to 13.35 days)
- TLS time: 9.1 seconds

**Comparison with PCE's zones**

| Measure | TLS value | Result | Narrow zone | Wide zone | Margin (decades) |
|---|---|---|---|---|---|
| period | 0.7855 days | zone1 | 0.1570 to 13.3516 | 0.1438 to 13.3516 | 0.699 |
| duration | 2.0314 hours | zone1 | 0.4815 to 2.0338 | 0.4541 to 2.1637 | 5.276e-04 |
| depth | 0.0374 | zone2 | 2.000e-04 to 0.0359 | 2.000e-04 to 0.0389 | 0.017 |

**Verdict reason**

- period: zone1, duration: zone1, depth: zone2

**Warnings from the report**

- borderline_margin:  duration is within 0.05 decades of a zone edge (margin +0.001)
- borderline_margin:  depth is within 0.05 decades of a zone edge (margin +0.017)

### TIC_10930507, sector 109: FAIL

**Star and data**

- Mass: 0.295 solar masses (uncertainty −0.020 / +0.020)
- Radius: 0.316 solar radii (uncertainty −0.010 / +0.010)
- Stellar values from: TIC-8, fetched 2026-12-11 19:52:23.597056+00:00
- Data used: sector 109, 26.72 days
- Data points after cleaning: 13080
- Flattening window: 1.00 days (the filter looks at this much data at a time); flare points removed: 22 (sudden brief brightenings, not dips)

**PCE's zones for this star**

- Zone 1 (narrow): orbit 0.14 to 13.36 days; dip length 0.11 to 3.35 hours; dip depth 2.000e-04 to 0.4628
- Zone 2 (wide): orbit 0.14 to 13.36 days; dip length 0.11 to 3.44 hours; dip depth 2.000e-04 to 0.4910

**What TLS found**

- Best orbit time: 13.2310 days (±inf)
- Dip length: 11.83 hours
- Dip depth: 0.02098 (flux drop at the bottom of the dip)
- Dips found: 2; SNR: 12.1
- SDE: 9.68; FAP: 8.003e-05; odd/even mismatch: 1.65 sigma
- Orbit times tried: 8696 (from 0.197 to 13.36 days)
- TLS time: 59.8 seconds

**Comparison with PCE's zones**

| Measure | TLS value | Result | Narrow zone | Wide zone | Margin (decades) |
|---|---|---|---|---|---|
| period | 13.2310 days | zone1 | 0.1398 to 13.3579 | 0.1398 to 13.3579 | 0.004 |
| duration | 11.8256 hours | miss | 0.5172 to 3.3395 | 0.4980 to 3.4324 | -0.537 |
| depth | 0.0210 | zone1 | 2.000e-04 to 0.4628 | 2.000e-04 to 0.4910 | 1.344 |

**Verdict reason**

- period: zone1, duration: miss, depth: zone1

**Warnings from the report**

- borderline_margin:  period is within 0.05 decades of a zone edge (margin +0.004)
- alias_candidate:  half the detected period = 6.6155 d, lies in zone1
- alias_candidate:  double the detected period = 26.4619 d, lies in miss
- alias_candidate:  third the detected period = 4.4103 d, lies in zone1
- alias_candidate:  triple the detected period = 39.6929 d, lies in miss

### TIC_367858035, sector 18: INCONCLUSIVE

**Star and data**

- Mass: 0.880 solar masses (uncertainty −0.089 / +0.122)
- Radius: 0.806 solar radii (uncertainty −0.036 / +0.057)
- Stellar values from: TIC-8, fetched 2026-12-11 16:17:45.550491+00:00
- Data used: sector 18, 23.63 days
- Data points after cleaning: 14982
- Flattening window: 1.00 days (the filter looks at this much data at a time); flare points removed: 88 (sudden brief brightenings, not dips)

**PCE's zones for this star**

- Zone 1 (narrow): orbit 0.14 to 11.81 days; dip length 0.22 to 4.07 hours; dip depth 2.000e-04 to 0.0627
- Zone 2 (wide): orbit 0.14 to 11.81 days; dip length 0.20 to 4.30 hours; dip depth 2.000e-04 to 0.0715

**What TLS found**

- Best orbit time: 7.6471 days (±0.0543)
- Dip length: 2.84 hours
- Dip depth: 9.051e-04 (flux drop at the bottom of the dip)
- Dips found: 3; SNR: 11.4
- SDE: 8.85; FAP: 2.401e-04; odd/even mismatch: 4.32 sigma
- Orbit times tried: 2852 (from 0.464 to 11.81 days)
- TLS time: 23.4 seconds

**Comparison with PCE's zones**

| Measure | TLS value | Result | Narrow zone | Wide zone | Margin (decades) |
|---|---|---|---|---|---|
| period | 7.6471 days | zone1 | 0.1398 to 11.8125 | 0.1398 to 11.8125 | 0.189 |
| duration | 2.8391 hours | zone1 | 0.8135 to 3.5245 | 0.7549 to 3.7201 | 0.094 |
| depth | 9.051e-04 | zone1 | 2.000e-04 to 0.0627 | 2.000e-04 to 0.0715 | 0.656 |

**Verdict reason**

- TLS signal not significant (SDE 8.85 vs min 9.0, FAP 2.40e-04 vs max 0.01).

**Warnings from the report**

- low_sde:  SDE 8.85 < 9.0
- odd_even_mismatch:  odd/even depth differ by 4.32 sigma (> 3.0); possible eclipsing binary or period at half the true value

### TIC_120896927, sector 03: INCONCLUSIVE

**Star and data**

- Mass: 0.880 solar masses (uncertainty −0.087 / +0.134)
- Radius: 0.842 solar radii (uncertainty −0.041 / +0.043)
- Stellar values from: TIC-8, fetched 2026-12-11 22:03:44.416546+00:00
- Data used: sector 3, 20.28 days
- Data points after cleaning: 13012
- Flattening window: 1.00 days (the filter looks at this much data at a time); flare points removed: 20 (sudden brief brightenings, not dips)

**PCE's zones for this star**

- Zone 1 (narrow): orbit 0.14 to 10.14 days; dip length 0.22 to 3.97 hours; dip depth 2.000e-04 to 0.0612
- Zone 2 (wide): orbit 0.14 to 10.14 days; dip length 0.21 to 4.20 hours; dip depth 2.000e-04 to 0.0673

**What TLS found**

- Best orbit time: 4.7677 days (±0.0350)
- Dip length: 2.73 hours
- Dip depth: 3.046e-04 (flux drop at the bottom of the dip)
- Dips found: 4; SNR: 11.1
- SDE: 7.78; FAP: 0.00; odd/even mismatch: 1.51 sigma
- Orbit times tried: 2204 (from 0.495 to 10.14 days)
- TLS time: 7.9 seconds

**Comparison with PCE's zones**

| Measure | TLS value | Result | Narrow zone | Wide zone | Margin (decades) |
|---|---|---|---|---|---|
| period | 4.7677 days | zone1 | 0.1398 to 10.1390 | 0.1398 to 10.1390 | 0.328 |
| duration | 2.7254 hours | zone1 | 0.7067 to 3.0884 | 0.6646 to 3.2705 | 0.054 |
| depth | 3.046e-04 | zone1 | 2.000e-04 to 0.0612 | 2.000e-04 to 0.0673 | 0.183 |

**Verdict reason**

- TLS signal not significant (SDE 7.78 vs min 9.0, FAP 2.32e-03 vs max 0.01).

**Warnings from the report**

- low_sde:  SDE 7.78 < 9.0

### TIC_119292328, sector 06: INCONCLUSIVE

**Star and data**

- Mass: 0.920 solar masses (uncertainty −0.074 / +0.163)
- Radius: 0.883 solar radii (uncertainty −0.044 / +0.054)
- Stellar values from: TIC-8, fetched 2026-12-11 22:24:19.289201+00:00
- Data used: sector 6, 21.77 days
- Data points after cleaning: 14607
- Flattening window: 1.00 days (the filter looks at this much data at a time); flare points removed: 74 (sudden brief brightenings, not dips)

**PCE's zones for this star**

- Zone 1 (narrow): orbit 0.14 to 10.89 days; dip length 0.23 to 4.12 hours; dip depth 2.000e-04 to 0.0539
- Zone 2 (wide): orbit 0.14 to 10.89 days; dip length 0.21 to 4.38 hours; dip depth 2.000e-04 to 0.0604

**What TLS found**

- Best orbit time: 7.1760 days (±0.0582)
- Dip length: 3.22 hours
- Dip depth: 2.246e-04 (flux drop at the bottom of the dip)
- Dips found: 3; SNR: 5.8
- SDE: 7.71; FAP: 0.00; odd/even mismatch: 1.34 sigma
- Orbit times tried: 2264 (from 0.520 to 10.89 days)
- TLS time: 8.6 seconds

**Comparison with PCE's zones**

| Measure | TLS value | Result | Narrow zone | Wide zone | Margin (decades) |
|---|---|---|---|---|---|
| period | 7.1760 days | zone1 | 0.1398 to 10.8862 | 0.1398 to 10.8862 | 0.181 |
| duration | 3.2152 hours | zone1 | 0.8420 to 3.5852 | 0.7879 to 3.8151 | 0.047 |
| depth | 2.246e-04 | zone1 | 2.000e-04 to 0.0539 | 2.000e-04 to 0.0604 | 0.050 |

**Verdict reason**

- TLS signal not significant (SDE 7.71 vs min 9.0, FAP 2.64e-03 vs max 0.01).

**Warnings from the report**

- low_sde:  SDE 7.71 < 9.0
- borderline_margin:  duration is within 0.05 decades of a zone edge (margin +0.047)

### TIC_293607057, sector 62: INCONCLUSIVE

**Star and data**

- Mass: 1.440 solar masses (uncertainty −0.188 / +0.310)
- Radius: 2.609 solar radii (uncertainty −0.144 / +0.101)
- Stellar values from: TIC-8, fetched 2026-12-11 21:51:49.832659+00:00
- Data used: sector 62, 24.42 days
- Data points after cleaning: 15843
- Flattening window: 1.00 days (the filter looks at this much data at a time); flare points removed: 16 (sudden brief brightenings, not dips)

**PCE's zones for this star**

- Zone 1 (narrow): orbit 0.49 to 12.21 days; dip length 0.61 to 9.20 hours; dip depth 2.000e-04 to 0.0066
- Zone 2 (wide): orbit 0.44 to 12.21 days; dip length 0.56 to 9.91 hours; dip depth 2.000e-04 to 0.0071

**What TLS found**

- Best orbit time: 4.2734 days (±0.0580)
- Dip length: 6.13 hours
- Dip depth: 0.00221 (flux drop at the bottom of the dip)
- Dips found: 6; SNR: 46.5
- SDE: 7.28; FAP: 0.01; odd/even mismatch: 0.51 sigma
- Orbit times tried: 436 (from 2.108 to 12.21 days)
- TLS time: 5.3 seconds

**Comparison with PCE's zones**

| Measure | TLS value | Result | Narrow zone | Wide zone | Margin (decades) |
|---|---|---|---|---|---|
| period | 4.2734 days | zone1 | 0.4851 to 12.2119 | 0.4400 to 12.2119 | 0.456 |
| duration | 6.1332 hours | zone1 | 1.7960 to 6.5126 | 1.6827 to 7.0211 | 0.026 |
| depth | 0.0022 | zone1 | 2.000e-04 to 0.0066 | 2.000e-04 to 0.0071 | 0.475 |

**Verdict reason**

- TLS signal not significant (SDE 7.28 vs min 9.0, FAP 6.00e-03 vs max 0.01).

**Warnings from the report**

- low_sde:  SDE 7.28 < 9.0
- borderline_margin:  duration is within 0.05 decades of a zone edge (margin +0.026)

### TIC_77111651, sector 03: INCONCLUSIVE

**Star and data**

- Mass: 0.240 solar masses (uncertainty −0.020 / +0.020)
- Radius: 0.268 solar radii (uncertainty −0.008 / +0.008)
- Stellar values from: TIC-8, fetched 2026-12-11 18:50:28.662046+00:00
- Data used: sector 3, 20.28 days
- Data points after cleaning: 12268
- Flattening window: 1.00 days (the filter looks at this much data at a time); flare points removed: 72 (sudden brief brightenings, not dips)

**PCE's zones for this star**

- Zone 1 (narrow): orbit 0.14 to 10.14 days; dip length 0.10 to 2.97 hours; dip depth 2.000e-04 to 0.6448
- Zone 2 (wide): orbit 0.14 to 10.14 days; dip length 0.10 to 3.06 hours; dip depth 2.000e-04 to 0.6843

**What TLS found**

- Best orbit time: 4.4351 days (±0.0331)
- Dip length: 6.06 hours
- Dip depth: 0.00607 (flux drop at the bottom of the dip)
- Dips found: 4; SNR: 9.8
- SDE: 6.66; FAP: 0.02; odd/even mismatch: 1.23 sigma
- Orbit times tried: 7533 (from 0.170 to 10.14 days)
- TLS time: 76.8 seconds

**Comparison with PCE's zones**

| Measure | TLS value | Result | Narrow zone | Wide zone | Margin (decades) |
|---|---|---|---|---|---|
| period | 4.4351 days | zone1 | 0.1398 to 10.1389 | 0.1398 to 10.1389 | 0.359 |
| duration | 6.0588 hours | miss | 0.3281 to 2.2530 | 0.3145 to 2.3212 | -0.417 |
| depth | 0.0061 | zone1 | 2.000e-04 to 0.6448 | 2.000e-04 to 0.6843 | 1.482 |

**Verdict reason**

- TLS signal not significant (SDE 6.66 vs min 9.0, FAP 1.64e-02 vs max 0.01).

**Warnings from the report**

- low_sde:  SDE 6.66 < 9.0
- alias_candidate:  half the detected period = 2.2175 d, lies in zone1
- alias_candidate:  double the detected period = 8.8701 d, lies in zone1
- alias_candidate:  third the detected period = 1.4784 d, lies in zone1
- alias_candidate:  triple the detected period = 13.3052 d, lies in miss

### TIC_260647166, sector 10: INCONCLUSIVE

**Star and data**

- Mass: 1.020 solar masses (uncertainty −0.088 / +0.163)
- Radius: 0.864 solar radii (uncertainty −0.033 / +0.044)
- Stellar values from: TIC-8, fetched 2026-12-11 22:07:03.242790+00:00
- Data used: sector 10, 24.61 days
- Data points after cleaning: 15408
- Flattening window: 1.00 days (the filter looks at this much data at a time); flare points removed: 83 (sudden brief brightenings, not dips)

**PCE's zones for this star**

- Zone 1 (narrow): orbit 0.14 to 12.31 days; dip length 0.21 to 4.14 hours; dip depth 2.000e-04 to 0.0580
- Zone 2 (wide): orbit 0.14 to 12.31 days; dip length 0.20 to 4.37 hours; dip depth 2.000e-04 to 0.0639

**What TLS found**

- Best orbit time: 7.9470 days (±0.0697)
- Dip length: 2.58 hours
- Dip depth: 5.473e-04 (flux drop at the bottom of the dip)
- Dips found: 3; SNR: 15.1
- SDE: 6.42; FAP: 0.03; odd/even mismatch: 8.14 sigma
- Orbit times tried: 2886 (from 0.478 to 12.31 days)
- TLS time: 10.2 seconds

**Comparison with PCE's zones**

| Measure | TLS value | Result | Narrow zone | Wide zone | Margin (decades) |
|---|---|---|---|---|---|
| period | 7.9470 days | zone1 | 0.1398 to 12.3071 | 0.1398 to 12.3071 | 0.190 |
| duration | 2.5828 hours | zone1 | 0.8149 to 3.5799 | 0.7683 to 3.7793 | 0.142 |
| depth | 5.473e-04 | zone1 | 2.000e-04 to 0.0580 | 2.000e-04 to 0.0639 | 0.437 |

**Verdict reason**

- TLS signal not significant (SDE 6.42 vs min 9.0, FAP 2.52e-02 vs max 0.01).

**Warnings from the report**

- low_sde:  SDE 6.42 < 9.0
- odd_even_mismatch:  odd/even depth differ by 8.14 sigma (> 3.0); possible eclipsing binary or period at half the true value

### TIC_14183352, sector 42: INCONCLUSIVE

**Star and data**

- Mass: 0.265 solar masses (uncertainty −0.021 / +0.021)
- Radius: 0.290 solar radii (uncertainty −0.010 / +0.010)
- Stellar values from: TIC-8, fetched 2026-12-11 18:57:03.707907+00:00
- Data used: sector 42, 23.81 days
- Data points after cleaning: 13985
- Flattening window: 1.00 days (the filter looks at this much data at a time); flare points removed: 56 (sudden brief brightenings, not dips)

**PCE's zones for this star**

- Zone 1 (narrow): orbit 0.14 to 11.90 days; dip length 0.11 to 3.16 hours; dip depth 2.000e-04 to 0.5427
- Zone 2 (wide): orbit 0.14 to 11.90 days; dip length 0.10 to 3.26 hours; dip depth 2.000e-04 to 0.5803

**What TLS found**

- Best orbit time: 1.8790 days (±0.0039)
- Dip length: 0.26 hours
- Dip depth: 0.03076 (flux drop at the bottom of the dip)
- Dips found: 13; SNR: 4.7
- SDE: 5.34; FAP: nan; odd/even mismatch: 1.65 sigma
- Orbit times tried: 8327 (from 0.182 to 11.90 days)
- TLS time: 105.1 seconds

**Comparison with PCE's zones**

| Measure | TLS value | Result | Narrow zone | Wide zone | Margin (decades) |
|---|---|---|---|---|---|
| period | 1.8790 days | zone1 | 0.1398 to 11.9032 | 0.1398 to 11.9032 | 0.802 |
| duration | 0.2581 hours | zone2 | 0.2589 to 1.7121 | 0.2479 to 1.7661 | 0.017 |
| depth | 0.0308 | zone1 | 2.000e-04 to 0.5427 | 2.000e-04 to 0.5803 | 1.247 |

**Verdict reason**

- TLS gave no usable score (SDE 5.342221722737861, FAP nan); a non-number is treated as no significant signal.

**Warnings from the report**

- non_finite_score:  TLS SDE=5.342221722737861, FAP=nan are not numbers
- borderline_margin:  duration is within 0.05 decades of a zone edge (margin +0.017)

### TIC_56815340, sector 46: INCONCLUSIVE

**Star and data**

- Mass: 1.330 solar masses (uncertainty −0.165 / +0.262)
- Radius: 1.243 solar radii (uncertainty −0.054 / +0.057)
- Stellar values from: TIC-8, fetched 2026-12-11 22:10:12.429293+00:00
- Data used: sector 46, 25.33 days
- Data points after cleaning: 16316
- Flattening window: 1.00 days (the filter looks at this much data at a time); flare points removed: 70 (sudden brief brightenings, not dips)

**PCE's zones for this star**

- Zone 1 (narrow): orbit 0.17 to 12.66 days; dip length 0.29 to 5.06 hours; dip depth 2.000e-04 to 0.0285
- Zone 2 (wide): orbit 0.15 to 12.66 days; dip length 0.27 to 5.39 hours; dip depth 2.000e-04 to 0.0311

**What TLS found**

- Best orbit time: 5.5412 days (±0.0822)
- Dip length: 2.21 hours
- Dip depth: 3.268e-04 (flux drop at the bottom of the dip)
- Dips found: 4; SNR: 10.3
- SDE: 4.54; FAP: nan; odd/even mismatch: 3.34 sigma
- Orbit times tried: 1830 (from 0.722 to 12.66 days)
- TLS time: 8.5 seconds

**Comparison with PCE's zones**

| Measure | TLS value | Result | Narrow zone | Wide zone | Margin (decades) |
|---|---|---|---|---|---|
| period | 5.5412 days | zone1 | 0.1670 to 12.6631 | 0.1514 to 12.6631 | 0.359 |
| duration | 2.2141 hours | zone1 | 0.9616 to 3.8423 | 0.9007 to 4.0988 | 0.239 |
| depth | 3.268e-04 | zone1 | 2.000e-04 to 0.0285 | 2.000e-04 to 0.0311 | 0.213 |

**Verdict reason**

- TLS gave no usable score (SDE 4.543874842330777, FAP nan); a non-number is treated as no significant signal.

**Warnings from the report**

- non_finite_score:  TLS SDE=4.543874842330777, FAP=nan are not numbers
- odd_even_mismatch:  odd/even depth differ by 3.34 sigma (> 3.0); possible eclipsing binary or period at half the true value

### TIC_4328, sector 38: INCONCLUSIVE

**Star and data**

- Mass: 1.102 solar masses (uncertainty −0.144 / +0.144)
- Radius: 1.191 solar radii (uncertainty −0.071 / +0.061)
- Stellar values from: TIC-8, fetched 2026-12-11 15:50:30.236409+00:00
- Data used: sector 38, 26.36 days
- Data points after cleaning: 18211
- Flattening window: 1.00 days (the filter looks at this much data at a time); flare points removed: 40 (sudden brief brightenings, not dips)

**PCE's zones for this star**

- Zone 1 (narrow): orbit 0.17 to 13.18 days; dip length 0.29 to 5.29 hours; dip depth 2.000e-04 to 0.0304
- Zone 2 (wide): orbit 0.16 to 13.18 days; dip length 0.27 to 5.64 hours; dip depth 2.000e-04 to 0.0336

**What TLS found**

- Best orbit time: 5.6021 days (±0.0164)
- Dip length: 4.13 hours
- Dip depth: 3.185e-04 (flux drop at the bottom of the dip)
- Dips found: 5; SNR: 4.3
- SDE: 4.14; FAP: nan; odd/even mismatch: 0.57 sigma
- Orbit times tried: 1850 (from 0.745 to 13.18 days)
- TLS time: 6.6 seconds

**Comparison with PCE's zones**

| Measure | TLS value | Result | Narrow zone | Wide zone | Margin (decades) |
|---|---|---|---|---|---|
| period | 5.6021 days | zone1 | 0.1747 to 13.1797 | 0.1575 to 13.1797 | 0.372 |
| duration | 4.1260 hours | zone2 | 0.9945 to 3.9794 | 0.9280 to 4.2463 | 0.012 |
| depth | 3.185e-04 | zone1 | 2.000e-04 to 0.0304 | 2.000e-04 to 0.0336 | 0.202 |

**Verdict reason**

- TLS gave no usable score (SDE 4.1394802083937465, FAP nan); a non-number is treated as no significant signal.

**Warnings from the report**

- non_finite_score:  TLS SDE=4.1394802083937465, FAP=nan are not numbers
- borderline_margin:  duration is within 0.05 decades of a zone edge (margin +0.012)

### TIC_48964101, sector 91: INCONCLUSIVE

**Star and data**

- Mass: 0.623 solar masses (uncertainty −0.110 / +0.058)
- Radius: 1.313 solar radii (uncertainty −0.102 / +0.177)
- Stellar values from: TIC-8, fetched 2026-12-11 18:46:32.351410+00:00
- Data used: sector 91, 24.10 days
- Data points after cleaning: 12342
- Flattening window: 1.00 days (the filter looks at this much data at a time); flare points removed: 157 (sudden brief brightenings, not dips)

**PCE's zones for this star**

- Zone 1 (narrow): orbit 0.32 to 12.05 days; dip length 0.45 to 6.64 hours; dip depth 2.000e-04 to 0.0196
- Zone 2 (wide): orbit 0.27 to 12.05 days; dip length 0.39 to 7.20 hours; dip depth 2.000e-04 to 0.0248

**What TLS found**

- Best orbit time: 6.6165 days (±0.2588)
- Dip length: 7.23 hours
- Dip depth: 0.00280 (flux drop at the bottom of the dip)
- Dips found: 4; SNR: 22.7
- SDE: 3.89; FAP: nan; odd/even mismatch: 7.56 sigma
- Orbit times tried: 970 (from 1.146 to 12.05 days)
- TLS time: 5.2 seconds

**Comparison with PCE's zones**

| Measure | TLS value | Result | Narrow zone | Wide zone | Margin (decades) |
|---|---|---|---|---|---|
| period | 6.6165 days | zone1 | 0.3229 to 12.0500 | 0.2668 to 12.0500 | 0.260 |
| duration | 7.2311 hours | miss | 1.5833 to 5.4410 | 1.3940 to 5.9049 | -0.088 |
| depth | 0.0028 | zone1 | 2.000e-04 to 0.0196 | 2.000e-04 to 0.0248 | 0.846 |

**Verdict reason**

- TLS gave no usable score (SDE 3.888215407685687, FAP nan); a non-number is treated as no significant signal.

**Warnings from the report**

- non_finite_score:  TLS SDE=3.888215407685687, FAP=nan are not numbers
- odd_even_mismatch:  odd/even depth differ by 7.56 sigma (> 3.0); possible eclipsing binary or period at half the true value
- alias_candidate:  half the detected period = 3.3083 d, lies in zone1
- alias_candidate:  double the detected period = 13.2331 d, lies in miss
- alias_candidate:  third the detected period = 2.2055 d, lies in zone1
- alias_candidate:  triple the detected period = 19.8496 d, lies in miss

### TIC_11614485, sector 03: INCONCLUSIVE

**Star and data**

- Mass: 0.353 solar masses (uncertainty −0.020 / +0.020)
- Radius: 0.366 solar radii (uncertainty −0.011 / +0.011)
- Stellar values from: TIC-8, fetched 2026-12-11 18:49:05.951436+00:00
- Data used: sector 3, 20.28 days
- Data points after cleaning: 12812
- Flattening window: 1.00 days (the filter looks at this much data at a time); flare points removed: 88 (sudden brief brightenings, not dips)

**PCE's zones for this star**

- Zone 1 (narrow): orbit 0.14 to 10.14 days; dip length 0.12 to 3.15 hours; dip depth 2.000e-04 to 0.3441
- Zone 2 (wide): orbit 0.14 to 10.14 days; dip length 0.12 to 3.24 hours; dip depth 2.000e-04 to 0.3650

**What TLS found**

- Best orbit time: 0.2645 days (±8.200e-04)
- Dip length: 0.27 hours
- Dip depth: 2.250e-04 (flux drop at the bottom of the dip)
- Dips found: 77; SNR: 1.8
- SDE: 3.50; FAP: nan; odd/even mismatch: 0.58 sigma
- Orbit times tried: 5509 (from 0.225 to 10.14 days)
- TLS time: 48.1 seconds

**Comparison with PCE's zones**

| Measure | TLS value | Result | Narrow zone | Wide zone | Margin (decades) |
|---|---|---|---|---|---|
| period | 0.2645 days | zone1 | 0.1398 to 10.1381 | 0.1398 to 10.1381 | 0.277 |
| duration | 0.2717 hours | zone1 | 0.1528 to 0.9725 | 0.1476 to 1.0004 | 0.250 |
| depth | 2.250e-04 | zone1 | 2.000e-04 to 0.3441 | 2.000e-04 to 0.3650 | 0.051 |

**Verdict reason**

- TLS gave no usable score (SDE 3.5026184341042983, FAP nan); a non-number is treated as no significant signal.

**Warnings from the report**

- non_finite_score:  TLS SDE=3.5026184341042983, FAP=nan are not numbers

## Observations

- PCE's period zone contained the TLS period on every star. The period check did not decide any verdict.
- The one FAIL (TIC_10930507) has a period at the top of TLS's search range and a dip of about 11.8 hours, against PCE's widest allowed dip of about 3.3 to 3.4 hours at that period. The report lists alias candidates, but the signal is not clearly a periodic planet.
- TIC_94986319 is labelled CORE with an odd/even mismatch of 12.4 sigma. The report notes that this suggests an eclipsing binary or a period at half the true value. Odd/even does not affect the verdict.
- TIC_440887364 has an odd/even mismatch of 2.99 sigma, just under the 3.0 default.
- TIC_279741379 (SDE 9.66) and TIC_10930507 (SDE 9.68) are close to the SDE threshold of 9.0.
- TIC_220402290 is PASS on depth only. Its dip length margin is +0.0005 decades, so it is effectively on the edge of Zone 1.
- Five stars (TIC_11614485, TIC_14183352, TIC_4328, TIC_48964101, TIC_56815340) have FAP `nan`. TLS gave no usable significance for them, and all five are INCONCLUSIVE.
- TIC_48964101 and TIC_77111651 show a PCE miss on dip length, and TIC_14183352 lies in the wide zone only on dip length, but all three are INCONCLUSIVE. Those results are not evidence about PCE.

## Scope and limits

- These are 28 stars from one run each, one sector per star.
- Every threshold (SDE, FAP, odd/even) is an unsourced default.
- PCE's zones depend on the TIC-8 mass and radius and their uncertainties. The reports record these values.
