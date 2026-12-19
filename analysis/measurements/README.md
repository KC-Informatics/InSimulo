# InSimulo v1.0 measurements

This directory reproduces the arithmetic in Table 2B and Figure 3 from group summaries and archived simulation outputs. It requires only Python 3.9 or later. No model execution, internet access or participant data are needed.

From the release root run

~~~sh
python analysis/measurements/verify.py --out computed
~~~

The default command checks the supplied extracts against their SHA-256 digests and compares the 19 outcomes with Supplement/Table-S5-outcomes.csv by study and endpoint. It checks target, prediction, error, unit, citation and label. A relocated table can be selected with --s5 PATH. To use this directory alone run python verify.py --standalone from here. That mode explicitly skips the separate supplement check. Omitting --out leaves the file system unchanged.

The results directory contains the four expected CSVs. Numeric comparisons use relative tolerance 1e-12 and absolute tolerance 1e-10. Printed labels are compared as signed text, with a standard minus sign in the CSV. A mismatch in the archive arithmetic, extract integrity or printed values fails the check. The additional human PK reconstruction below is diagnostic and prints a warning for differences at six decimal places. A successful exit means the archived presentation is reproducible within this scope.

## Table 2B

[Taboni et al., Table 1, reference 2](https://doi.org/10.1007/s00421-022-05011-4) provides the observational basis. The group means and SDs in inputs/cycling_levels.csv are transcribed from the study summary in the archived cycling report. The reference-body values are archived active window summaries. The prediction key gives the study, the body position marked by an asterisk and the zero-based window index. The four windows in order are A0 at rest, A1 at 50 W, B1 at 50 W and B2 at 100 W. Window boundaries and step are in seconds on the simulation clock.

The calculation uses (female + 9 × male) / 10 for each measure at each window. Compare those 12 estimates with archived predictions and compute error as estimate minus observed mean. For session A subtract A0 from A1. For session B subtract B1 from B2. Subtract the observed change from the predicted change to obtain the contrast error. The reference simulation gives identical A1 and B1 levels. The human summaries at 50 W differ across sessions. A sham subtraction or a continuous three-stage sequence would change the comparison.

inputs/cycling_contrasts.csv contains six archived contrasts and both printed columns copied from Table 2B. Results are in results/cycling_levels.csv and results/table2b.csv. Calculations retain binary floating-point precision until display. The first session gives a cardiac output change of 3.79539 versus 3.8 L/min, with level errors of −0.92480 and −0.92941 L/min. Use the reported cardiac output means directly. Multiplying mean heart rate by mean stroke volume would lose within-group dependence. Individual responses, within-person covariance and uncertainty for paired changes cannot be reconstructed from the marginal SDs.

## Figure 3

inputs/figure3.csv indexes every observation by citation, study and Table S5 endpoint. It includes the reported target, reported prediction, S5 error, printed percentage read from the figure, method and archive field. All targets are aggregate transcriptions. For the tablet study both targets and predictions were also compared with the archived figure summary during extraction. The CSV keeps raw signs even when the chart compares magnitudes.

For prediction P and nonzero target T, calculate 100 × (|P| − |T|) / |T|. A positive value means a larger predicted magnitude. For instance, a more negative filtration change has a positive magnitude error. results/figure3.csv records all 19 comparisons and the formula-based alternatives for the two derived tablet quantities.

| Study and method | Provenance and calculation |
|---|---|
| [Metformin, 16](https://doi.org/10.3390/jpm13030489) · weighted_metformin | inputs/metformin.csv extracts single-dose reference summaries. The auc and peak fields are already normalised by dose per kg, with units in the endpoint table. Times are in hours. The 850 and 1,000 mg summaries agree at the stated tolerance for each body and all four fields. Use the 850 mg row once for each body and compute (85 × female + 91 × male) / 176. This checks weighting, without recovering a concentration curve or independently normalising doses. The observed values pool combination products. |
| [Hypoxia, 17](https://doi.org/10.1007/s00421-025-06105-5) · male_matched | Four estimates come directly from the matched male summary. The script checks the transcription and recalculates the errors. Saturation pools conditions. Ventilation and end-tidal CO₂ use the habitual-sleep condition. Predicted arterial CO₂ and observed end-tidal CO₂ are distinct measures. |
| [Furosemide, 18](https://doi.org/10.14814/phy2.14653) · paired_furosemide | inputs/furosemide.csv contains five archived samples per arm per body. Archive minute 180 is relative minute zero. For each endpoint subtract placebo from active at each time. Check the zero baseline. Use the change to minute 120 for extracellular water (L) and cumulative urine (mL), the maximum post-baseline difference for fractional sodium excretion (percentage points), and the arithmetic mean of the four post-baseline GFR differences (mL/min). These are discrete summaries. Check both body contrasts against the archived delta fields and take their unweighted mean. |
| [Dexamethasone tablets, 19](https://doi.org/10.1080/20018525.2017.1353395) · reported_pk and derived_pk | The four principal estimates and the 48-hour AUC are transcribed from the figure summary. The reported observation for the latter uses the last sample. Peak concentration is a geometric mean and peak time is a median. The 8 mg dose and formula definitions come from Supplementary Methods. Compute apparent clearance in L/h as 8,000 / AUC to infinity in ng h/mL. Compute apparent volume in L as clearance × half-life in hours / ln(2). Seven correlated quantities describe one cohort of 30 men. |

### Apparent volume caveat

results/derived_pk.csv checks both sides of the tablet comparison. The two model-derived values agree with the archived ones. For the human summary the formula gives clearance 19.27215495 L/h, within 0.00000005 L/h of the recorded value. With half-life 4.175 h, the same calculation gives **116.08104 L** versus **115.95761 L** in the source aggregate. The error is +31.1% using the recorded target and +31.0% using the formula. The published calculation is preserved. The available aggregates do not establish why the two volumes differ.

## Limits and provenance

The release simulation identifier for the cycling and first three Figure 3 source extracts is the WebAssembly SHA-256 digest b8c5d6c449eb2c869bf0193ef2cc5e850ffe06c2ead32eac7a198150946ba527. The tablet comparison uses its reported figure aggregate. No inference about prediction chronology follows from these files. The human values have not been independently re-extracted from the original publications. Rounding, aggregation and shared sources limit independence. These checks concern traceability of reported results and do not establish predictive validity.