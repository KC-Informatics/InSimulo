# InSimulo v1.0 · Cross-organ coupling and reproducibility

F / M denotes the female and male synthetic references. All comparisons below are deterministic simulations. No patient records enter the suite.

Only the baroreflex switch directly interrupts a feedback pathway. The renal comparison changes chronic exposures. The factorial experiment varies three inputs. These contrasts describe the model and cannot establish treatment effects.

## 1. Verification

Both full runs returned the same deterministic result bytes. Each used 1,292 API calls and returned 1,272 shared-bus audits. Each repeated-request pair also matched in independent processes. See the [receipt](REPRODUCE.md) for hashes and measurement definitions.

| Measure | Result |
| --- | --- |
| Registered coordinates / observed at least once | 43 / 43 |
| Maximum accepted-transfer residual, including N and C6 where returned | 3.706181e-14 |
| Maximum independent water balance error (L) | 8.54872e-15 |
| Separate iron inventory residual, maximum absolute mg | 1.36424e-12 |
| Exact zero reads and fractional replay endpoints | 10 / 10 |
| Max split error, urine / oral water (L) / portal C6 (mmol) | 0.000e+0 / 0.000e+0 / 0.000e+0 |

All 43 coordinates appeared in the snapshots. Some are gas pressures, fractions or vascular controls. The grouped transfer test uses a threshold of 10⁻¹² in each quantity’s own units. Replay compares current Stage 1 state, the full shared snapshot, cardiovascular, autonomic and physical exchange fields. It checks sums of interval receipts separately.

| Run | Wall s | Warm median ms F/M | Warm p95 ms F/M | 10 y CKD s F/M | CKD WASM MiB F/M |
| --- | --- | --- | --- | --- | --- |
| 1 | 129.7362114 | 9.324 / 10.809 | 10.543 / 11.423 | 119.379 / 121.318 | 36.0625 / 36.0625 |
| 2 | 130.0123165 | 9.688 / 9.854 | 10.275 / 10.863 | 117.852 / 120.149 | 36.0625 / 36.0625 |

Pooling both repeated-request workers from both runs gives a warm median of **9.4969 / 9.8866 ms** across 40 timed calls per reference. The table uses the first repeated-request worker in each run for comparability with the previous run.

Node v26.14.0 on win32 x64, 24 concurrent jobs. Ten timed calls after two warmups per 10-minute combined request. Ten-year memory is the exported linear buffer after the first call in a fresh process, excluding JS and process overhead.

The separate iron inventory reached 1.364242e-12 mg absolute error in male_ref (healthy). This exceeds 10⁻¹² mg. The grouped bus criterion applies only to accepted transfers.

## 2. Acute blood loss and baroreflex interruption

A 450 mL withdrawal and its zero-loss control use 90° tilt. Shock removes 45% of the nominal 4.3 / 5.2 L over 10 min at 0°. The replacement arm adds the modeled 1 L packed-cell input over 30 min starting at minute 30. The baroreflex switch is verified in the returned state. Each point is a fresh horizon. The explicit autonomic assay clock advances to 10 min and is held there to preserve the original donation benchmark. It does not provide a four-hour autonomous posture trajectory.

| Contrast (F / M) | MAP mmHg | HR bpm | SV mL | SI | CO L/min | DO₂ mL/min | Lac mM | pH | GFR mL/min | Urine mL |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| upright 30 min | 98.34 / 97.91 | 84.22 / 78.56 | 53.50 / 59.89 | 0.696 / 0.656 | 4.51 / 4.71 | 828.33 / 949.90 | 1.00 / 1.00 | 7.401 / 7.401 | 106.88 / 98.55 | 27.88 / 25.39 |
| donation 30 min | 94.68 / 95.58 | 92.39 / 83.86 | 45.64 / 53.89 | 0.797 / 0.720 | 4.22 / 4.52 | 764.67 / 904.74 | 1.01 / 1.01 | 7.401 / 7.401 | 102.55 / 96.49 | 21.85 / 21.49 |
| donationFrozen 30 min | 66.56 / 68.97 | 72.00 / 66.00 | 47.73 / 56.92 | 0.838 / 0.748 | 3.44 / 3.76 | 623.21 / 752.09 | 1.01 / 1.01 | 7.401 / 7.401 | 48.40 / 56.22 | 15.06 / 15.65 |
| supine 30 min | 90.67 / 93.38 | 72.00 / 66.00 | 64.00 / 76.00 | 0.622 / 0.559 | 4.61 / 5.02 | 847.34 / 1013.18 | 1.00 / 1.00 | 7.401 / 7.401 | 105.00 / 105.00 | 28.95 / 29.03 |
| shock 10 min | 39.14 / 45.55 | 150.09 / 146.03 | 9.21 / 11.77 | 3.524 / 2.963 | 1.38 / 1.72 | 247.77 / 341.14 | 1.11 / 1.10 | 7.401 / 7.401 | 0.00 / 0.00 | 6.56 / 6.76 |
| shock 30 min | 45.46 / 50.99 | 147.48 / 143.14 | 11.60 / 14.22 | 2.923 / 2.548 | 1.71 / 2.04 | 290.43 / 387.07 | 4.93 / 4.68 | 7.344 / 7.348 | 0.00 / 0.00 | 6.56 / 6.76 |
| shockFrozen 30 min | 27.86 / 29.79 | 72.00 / 66.00 | 19.89 / 24.67 | 2.128 / 1.838 | 1.43 / 1.63 | 242.98 / 309.52 | 5.59 / 5.36 | 7.336 / 7.339 | 0.00 / 0.00 | 4.83 / 4.84 |
| shock 60 min | 51.42 / 56.25 | 143.83 / 139.22 | 14.28 / 17.06 | 2.448 / 2.194 | 2.05 / 2.37 | 332.16 / 433.73 | 8.25 / 7.51 | 7.321 / 7.333 | 8.54 / 16.01 | 7.14 / 8.42 |
| replacement 60 min | 82.67 / 82.13 | 91.86 / 95.05 | 41.85 / 40.86 | 0.903 / 0.963 | 3.84 / 3.88 | 762.58 / 806.44 | 4.65 / 4.31 | 7.381 / 7.385 | 154.49 / 131.97 | 16.06 / 14.65 |
| shock 240 min | 62.48 / 66.47 | 132.46 / 127.22 | 21.31 / 24.96 | 1.789 / 1.644 | 2.82 / 3.18 | 417.97 / 535.56 | 8.96 / 7.12 | 7.342 / 7.361 | 57.36 / 71.88 | 40.51 / 47.20 |
| replacement 240 min | 79.23 / 80.40 | 100.30 / 99.35 | 35.29 / 37.53 | 1.042 / 1.032 | 3.54 / 3.73 | 727.75 / 787.94 | 1.01 / 1.01 | 7.397 / 7.398 | 109.06 / 106.00 | 115.95 / 99.54 |

ΔSI at 30 minutes versus the matched upright sham is 0.10176 / 0.06442 with feedback and 0.16815 / 0.12247 with the reflex frozen. Withdrawal × feedback below is a difference of differences, subtracting the matching zero-loss response in each reflex state. Disabling baroreflex does not clamp all sympathetic or renal regulation.

| At 30 min | ΔHR bpm F/M | ΔMAP mmHg F/M | ΔDO₂ mL/min F/M | ΔGFR mL/min F/M | Δurine mL F/M |
| --- | --- | --- | --- | --- | --- |
| donation × feedback | 8.1789 / 5.2983 | 13.2579 / 11.4121 | 100.7534 / 107.4007 | 44.7133 / 32.5458 | 3.7949 / 3.4088 |
| shock × feedback | 75.4800 / 77.1395 | 17.6017 / 21.1976 | 47.4557 / 77.5560 | 0.0000 / 0.0000 | 1.7330 / 1.9256 |

After sham subtraction, the active reflex preserved 13.26 / 11.41 mmHg MAP and 44.71 / 32.55 mL/min GFR during upright donation. Severe loss reached the zero GFR floor in both reflex states at 30 min. The zero difference at this floor cannot establish renal independence.

The two shock arms agree through minute 30. The rescue replay crosses the delayed input after a 913.125 s cut. DO₂ is a projection of shared flow and blood oxygen content at the observation time. The debt source samples the opening of each integration cell. Parallel movement of lactate and GFR does not establish that lactate caused the GFR change.

## 3. Renal disease, mineral regulation, iron and drug exposure

The primary comparison uses 3,650 days in both arms with ordinary daily activity and nutrition. The exposed references receive chronic hypertension and hyperglycaemia inputs of 185 mmHg and 16 mmol/L. These are fixed synthetic scenarios. The 1,825-day point uses 180/14, so it is a separate intermediate severity scenario. No longitudinal participant series or single-link kidney knockout is implied.

| Scenario F / M | Host GFR | EPO | Hb | Liver Fe | PTH | Serum Ca | Ionized Ca | PO₄ |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Reference 1 y | 105.734 / 108.058 | 10.000 / 10.000 | 13.484 / 14.930 | 319.927 / 849.895 | 33.935 / 34.938 | 2.365 / 2.364 | 1.227 / 1.229 | 1.110 / 1.123 |
| Reference 10 y | 105.734 / 108.058 | 10.000 / 10.000 | 13.484 / 14.930 | 319.985 / 850.013 | 33.935 / 34.938 | 2.365 / 2.364 | 1.227 / 1.229 | 1.110 / 1.123 |
| Intermediate 5 y | 60.732 / 61.760 | 10.000 / 10.000 | 13.156 / 14.583 | 319.929 / 868.975 | 34.311 / 34.774 | 2.392 / 2.401 | 1.251 / 1.254 | 1.158 / 1.187 |
| Severe 10 y | 34.708 / 35.133 | 8.399 / 8.465 | 9.952 / 11.262 | 175.914 / 894.980 | 129.894 / 129.229 | 2.184 / 2.204 | 1.201 / 1.209 | 1.078 / 1.152 |
| Reference 10 y, daily off | 105.000 / 105.000 | 10.000 / 10.000 | 13.500 / 15.000 | 320.000 / 850.000 | 36.000 / 36.000 | 2.350 / 2.350 | — / — | 1.100 / 1.100 |
| Severe 10 y, daily off | 26.919 / 26.919 | 7.187 / 7.187 | 9.228 / 10.786 | 63.752 / 795.422 | 268.008 / 268.008 | 2.130 / 2.130 | — / — | 1.792 / 1.792 |

Units are mL/min, mU/mL, g/dL, mg, pg/mL and mmol/L for the final three columns. The matched subjects age for the same duration. Daily-off removes an entire background protocol, including the shared-bus output in these runs. Dashes indicate unavailable ionized calcium. Serum calcium is still reported.

| Severe 10 y minus comparator | ΔHb g/dL | Δln PTH | ΔEPO mU/mL |
| --- | --- | --- | --- |
| Reference 10 y | -3.604624 | 1.323977 | -1.565756 |
| Reference 1 y | -3.604624 | 1.323977 | -1.565756 |

The historical weighting is 46.6% F and 53.4% M. The 1-year and 10-year reference Hb and PTH coincide at the returned precision. Hepatic iron decreases in the female reference but increases in the male reference. Male intermediate PTH is slightly below its reference value. The model does not demonstrate a uniformly monotonic bone or iron response.

### Drug exposures

These 3,650-day PK experiments reproduce a separate historical 195 mmHg / 16 mmol/L challenge. Metformin and atorvastatin appear together in both requests. Digoxin ± clarithromycin is a separate factorial comparison. Absolute 0–24 h plasma AUC is in mg·h/L. The model’s internal fold reference differs from the matched ten-year simulation. Each column names its denominator.

| Drug F / M | AUC healthy | AUC CKD | CKD / healthy run | Unbound CKD / healthy run | Total / internal | Unbound / internal | Renal CL healthy → CKD mL/min |
| --- | --- | --- | --- | --- | --- | --- | --- |
| metformin | 16.4740 / 16.3591 | 46.8917 / 46.7729 | 2.8464 / 2.8591 | 2.8494 / 2.8623 | 2.7090 / 2.7020 | 2.7120 / 2.7050 | 520.45 / 524.29 → 165.95 / 166.43 |
| atorvastatin | 0.1110 / 0.1392 | 0.0994 / 0.1241 | 0.8955 / 0.8915 | 1.0000 / 1.0000 | 0.8890 / 0.8830 | 1.0000 / 1.0000 | 0.00 / 0.00 → 0.00 / 0.00 |
| digoxin | 0.0176 / 0.0175 | 0.0387 / 0.0385 | 2.1989 / 2.2000 | 2.2652 / 2.2748 | 2.1100 / 2.1000 | 2.1710 / 2.1650 | 134.85 / 135.85 → 42.88 / 43.16 |

| Digoxin F / M | Without inhibitor | With inhibitor | Within-arm ratio | P-gp intestinal / tubular multipliers per body |
| --- | --- | --- | --- | --- |
| healthy | 0.0176 / 0.0175 | 0.0235 / 0.0233 | 1.3352 / 1.3314 | 0.6537 / 0.4505 and 0.6537 / 0.4505 |
| ckd | 0.0387 / 0.0385 | 0.0487 / 0.0485 | 1.2584 / 1.2597 | 0.6537 / 0.4505 and 0.6537 / 0.4505 |

The digoxin interaction ratio in CKD divided by that in the healthy simulation is 0.942460 / 0.946157. Clarithromycin changes the modeled P-gp interaction. Co-administration cannot isolate a transporter mechanism.

The matched ratios use the returned 0–24 h AUC values, rounded by the API to four decimal places. The internal ratios use a separate engine reference and are reported to three decimals. For comparison, the following table uses the full-precision single-administration total AUC extrapolated to infinity. The JSON preserves both definitions.

| Drug | Disposition | Matched total 0–24 h F / M | Matched unbound 0–24 h F / M | Matched single-dose total 0–∞ F / M |
| --- | --- | --- | --- | --- |
| metformin | oral_1comp_steady_state | 2.84640646 / 2.85913651 | 2.84941602 / 2.86227164 | 2.84640201 / 2.85913118 |
| atorvastatin | oral_1comp_steady_state | 0.89549550 / 0.89152299 | 1.00000000 / 1.00000000 | 0.89530917 / 0.89165500 |
| digoxin | oral_2comp_steady_state | 2.19886364 / 2.20000000 | 2.26515152 / 2.27480916 | 2.20076485 / 2.20438230 |

## 4. Food, water and posture

The X57 benchmark uses a 12-hour fast, an explicit 20:00 clock setting and a 404 kcal, 57 g carbohydrate, 70% solid input. Its glucose excursion is relative to an identically prepared no-meal arm with the fasting flag released. The five-minute grid extends to 120 minutes with later samples through 240 minutes. Both peaks occurred at 30 / 30 min, with excursions of 1.7153 / 1.3701 mmol/L.

The separate seated water reconstruction gives 500 mL at −90 min, then four one-minute 250 mL servings at minutes 0, 15, 30 and 45. Urine from 0–60 min excludes preload urine. Later values are cumulative after the minute-60 reset. Minima are sampled each minute over 0–240. Plasma changes use the original pre-preload volume.

| Body | 0–60 mL | 60–120 | 60–180 | 60–240 | 0–240 | Min ΔPV mL | Min GFR mL/min | Min ≥101? |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| F | 277.46 | 762.93 | 915.31 | 969.31 | 1246.77 | -16.0870 | 102.1842 | yes |
| M | 285.63 | 791.28 | 1034.60 | 1115.53 | 1401.16 | -5.0662 | 100.9808 | no |

The male minimum rounds to 101 mL/min but misses an unrounded ≥101 criterion. Female post-reset urine is lower and minimum plasma displacement is larger. The male headline is not a two-body result.

### Eight matched combinations

Each arm starts at the same 12-hour fasting checkpoint. Food is X57. Water is the 1 L rapid schedule without the separate seated preload. Tilt is the explicit manual 70° assay starting at minute 1 with a 10-minute autonomic clock. The zero-tilt arms have the same clock. Values at minute zero are the common pre-intervention state. The continuing fast is an additional control. The eight factorial arms share the released fasting flag, including the no-input control. This keeps the flag itself out of the interaction estimate.

| 60 min F / M | Glucose mM | Insulin pmol/L | HR bpm | MAP mmHg | SV mL | GFR mL/min | Urine mL | PV mL |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| fasting | 4.781 / 4.706 | 17.918 / 16.853 | 72.000 / 66.000 | 90.678 / 93.388 | 64.008 / 76.006 | 105.071 / 105.025 | 60.308 / 60.370 | 2600.552 / 3100.415 |
| none | 5.062 / 5.052 | 25.204 / 25.055 | 72.000 / 66.000 | 90.691 / 93.403 | 64.017 / 76.018 | 105.162 / 105.149 | 59.847 / 59.830 | 2601.162 / 3101.308 |
| meal | 6.377 / 6.258 | 94.806 / 83.133 | 72.000 / 66.000 | 90.781 / 93.477 | 64.081 / 76.078 | 105.765 / 105.664 | 57.090 / 57.535 | 2605.460 / 3105.661 |
| water | 5.022 / 5.012 | 24.467 / 24.435 | 72.000 / 66.000 | 91.850 / 94.488 | 64.836 / 76.901 | 112.824 / 112.640 | 219.858 / 176.815 | 2656.573 / 3165.622 |
| tilt | 5.061 / 5.050 | 25.196 / 25.036 | 83.407 / 77.736 | 97.986 / 97.863 | 54.213 / 60.966 | 107.551 / 99.963 | 57.734 / 53.100 | 2602.593 / 3106.177 |
| mealWater | 6.319 / 6.212 | 90.389 / 80.236 | 72.000 / 66.000 | 92.157 / 94.705 | 65.052 / 77.078 | 114.810 / 114.111 | 170.152 / 145.455 | 2671.226 / 3178.489 |
| mealTilt | 6.376 / 6.256 | 94.762 / 83.046 | 83.407 / 77.736 | 98.081 / 97.936 | 54.265 / 61.011 | 108.294 / 100.538 | 55.115 / 51.085 | 2606.790 / 3110.338 |
| waterTilt | 5.023 / 5.009 | 24.469 / 24.415 | 83.407 / 77.736 | 99.203 / 98.969 | 54.886 / 61.655 | 116.486 / 108.591 | 222.055 / 166.464 | 2656.451 / 3168.812 |
| all | 6.319 / 6.210 | 90.398 / 80.150 | 83.407 / 77.736 | 99.533 / 99.185 | 55.069 / 61.789 | 118.751 / 110.281 | 172.071 / 136.804 | 2671.048 / 3181.076 |

| All inputs F / M | Glucose mM | Insulin pmol/L | HR bpm | MAP mmHg | GFR mL/min | Urine mL | Na mmol/L | Absorbed mL |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 5 min | 5.228 / 5.121 | 51.462 / 45.743 | 83.407 / 77.736 | 98.160 / 97.934 | 108.910 / 100.502 | 4.841 / 4.456 | 139.356 / 139.499 | 42.855 / 42.888 |
| 15 min | 6.099 / 5.830 | 147.643 / 116.160 | 83.407 / 77.736 | 98.503 / 98.212 | 111.604 / 102.674 | 18.082 / 16.430 | 138.506 / 138.808 | 131.697 / 131.864 |
| 30 min | 6.641 / 6.285 | 176.939 / 136.314 | 83.407 / 77.736 | 99.026 / 98.640 | 115.261 / 106.020 | 49.154 / 44.494 | 137.193 / 137.740 | 312.923 / 313.403 |
| 60 min | 6.319 / 6.210 | 90.398 / 80.150 | 83.407 / 77.736 | 99.533 / 99.185 | 118.751 / 110.281 | 172.071 / 136.804 | 135.744 / 136.369 | 728.874 / 728.043 |
| 120 min | 6.022 / 5.967 | 75.538 / 71.889 | 83.407 / 77.736 | 97.717 / 97.849 | 105.450 / 99.866 | 872.208 / 786.553 | 140.235 / 139.890 | 991.986 / 991.921 |
| 240 min | 5.445 / 5.347 | 40.827 / 35.798 | 83.407 / 77.736 | 97.991 / 97.897 | 107.591 / 100.241 | 1186.064 / 1135.955 | 140.067 / 140.000 | 999.995 / 999.995 |

| 60 min F / M | Glucose mM | Insulin pmol/L | HR bpm | GFR mL/min | Urine mL |
| --- | --- | --- | --- | --- | --- |
| beyondSingles | -0.017512 / -0.006247 | -3.663858 / -2.343808 | 0.000000 / 0.000000 | 2.936182 / 2.310153 | -42.918055 / -30.986486 |
| threeWay | 0.000100 / 0.000267 | 0.042902 / 0.001633 | 0.000000 / 0.000000 | 0.139098 / 0.159592 | -0.416345 / 1.419879 |

With water and tilt held present, the maximum sampled meal increment is 1.6919 / 1.3539 mmol/L at 30 / 30 min. The grid here is coarser than in the standalone X57 benchmark. Manual tilt holds the HR projection constant after its assay horizon, limiting interpretation of the zero HR interactions.

Beyond singles is all − meal − water − tilt + 2 × none. Three-way is all − the three paired arms + the three single arms − none. The urine departure from simple addition is substantial at 60 minutes. The three-way term is much smaller. Much of the departure is therefore attributable to pairwise effects. This algebra describes model predictions only. The shared-state replay includes 137.125, 3301.25 and 7201.5 s cuts and zero reads. The seated reconstruction uses an additional cut at challenge minute 55 plus 1.25 s.

## Computation time by arm

Each cell sums the timed API calls for one body in one run. These include repeated evaluations from the initial state. Parallel job totals must not be interpreted as sequential wall time.

| Arm | Number of calls per reference | Run 1 F / M s | Run 2 F / M s |
| --- | --- | --- | --- |
| severe | 1 | 119.379 / 121.318 | 117.852 / 120.149 |
| healthy | 1 | 87.738 / 90.703 | 87.372 / 86.550 |
| pk-metformin-ckd | 1 | 127.537 / 127.972 | 124.159 / 129.227 |
| pk-atorvastatin-ckd | 1 | 127.417 / 129.030 | 125.924 / 127.866 |
| pk-digoxin-ckd-on | 1 | 117.705 / 123.450 | 119.110 / 119.067 |
| pk-digoxin-ckd-off | 1 | 120.787 / 122.920 | 118.505 / 121.719 |
| pk-digoxin-healthy-on | 1 | 98.854 / 101.097 | 96.519 / 97.825 |
| pk-digoxin-healthy-off | 1 | 100.200 / 100.907 | 96.288 / 98.349 |
| pk-metformin-healthy | 1 | 106.866 / 108.755 | 103.621 / 106.206 |
| pk-atorvastatin-healthy | 1 | 105.791 / 107.156 | 106.834 / 107.315 |
| mid | 1 | 56.717 / 57.844 | 54.862 / 54.724 |
| reference | 1 | 9.207 / 10.178 | 10.089 / 9.842 |
| off | 1 | 0.268 / 0.284 | 0.286 / 0.311 |
| offHealthy | 1 | 0.210 / 0.241 | 0.177 / 0.251 |
| loss | 114 | 0.963 / 1.053 | 1.000 / 1.007 |
| water | 335 | 3.906 / 3.849 | 3.958 / 3.942 |
| meal | 159 | 1.999 / 2.057 | 1.926 / 1.988 |
| repeat | 12 | 0.339 / 0.377 | 0.320 / 0.290 |
| repeat2 | 12 | 0.374 / 0.323 | 0.354 / 0.290 |

## Boundaries for interpretation

The manual tilt model approximates pulsatile unloading and partitions venous displacement by compliance. These submechanisms have no separate switches here. The two reference bodies cannot establish population effects, and joint perturbations cannot isolate individual transporters.

All results use synthetic inputs. No human outcome benchmark was run. The performance measurements include parallel workload contention and exclude browser rendering.

See [reproduction instructions](REPRODUCE.md), [offline runner](run_v1_reproduce_and_ablations.mjs) and [machine-readable trajectories](v1_ablations.json).
