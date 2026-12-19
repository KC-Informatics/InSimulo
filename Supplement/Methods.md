# InSimulo v1.0 | Supplementary Methods

## 1. Repeating the meal and water experiment

Does a meal change the amount of water excreted in the next hour? The simplest way to examine this question is to open S4-interactions.csv. In the female reference, adding water increased urine by 160.01 mL without a meal and by 113.06 mL with a meal. The difference is −46.95 mL. Four runs from a common checkpoint give this estimate.

### Running the example offline

Run `node example.mjs` from the archive root with Node.js 22 or later to repeat the four conditions. The archived measurements used Node.js 26.14.0 on Windows x64. The demonstration runs without a network connection or graphics hardware.

Run `node reproduce.mjs` for 1,288 standalone calls. Four kidney impairment simulations with metformin and atorvastatin require two additional source tables. Their archived results are supplied. With the original tables, `node reproduce.mjs --sources PATH_TO_DIRECTORY` repeats all 1,292 calls and regenerates the report. [Reproduction instructions](../Offline/REPRODUCE.md) explain which network data are required. Allow several minutes and several GB of memory. The publication graphics and CSV tables are supplied separately.

### Following the requests

In run_v1_reproduce_and_ablations.mjs, find the meal job. It calls living_body_step with a JSON request. For female_ref the initial request specifies circadian_hour 20, adaptive maintenance, fasting true, elapsed_seconds 43200 and emit_checkpoint true. The runner saves life_checkpoint and supplies the same object as checkpoint on each branch. Repeat with male_ref.

For the four no-tilt branches, keep the reference body and clock, end fasting, set tilt_angle_deg to zero and request 3,600 seconds. The none branch has no added food or water. The meal branch sets gi_transit.active and provides 404 kcal, 57 g digestible carbohydrate and a solid fraction of 0.70. The water branch enables heat_loss and uses a history of four 250 mL servings, each lasting one minute. The mealWater branch combines these settings.

Read conservation_bus.urine_ml for each branch. In v1_ablations.json, follow results → female_ref → meal → arms. Select the row with t = 60 in each branch and read urine. The values in order are 59.85, 57.09, 219.86 and 170.15 mL. They count urine since resumption. The t = 0 row reports the preceding fast, so subtracting its 709.26 mL would give an erroneous result.

The following is the mealWater branch expressed with the helper functions already defined inside the runner. The runner supplies the subject and attaches pre.life_checkpoint to the resumed request.

> const pre = sim({...clock, ...diet(true)}, 43200)
> const q = {...clock, ...diet(false), ...food, ...serve(water()), ...tilt(0, 10)}
> const branch = sim(q, 3600, pre)
> const urine = branch.conservation_bus.urine_ml

Save the input settings and output JSON together. The distribution stores the checkpoint hash with each resumed request. The runner reconstructs the checkpoint from its preceding call. The supplied scripts enforce the archived reference values. For an altered experiment use a separate analysis with the same engine and keep the original comparison files unchanged. The digest covers numerical results and request records. Timing records are stored separately.

## 2. Control conditions and interactions

### Eight branches from one state

The other four branches add tilt to the same conditions. The tilt input switches from 0° to 70° at minute 1 of a ten-minute autonomic calculation. At each positive observation, including minute 5, the autonomic elapsed-time input is ten minutes. The whole-body elapsed time varies independently. Each observation resumes the same fasting checkpoint. The 60-minute result describes the combined settings. It cannot establish how the response to standing evolves over an hour.

Water begins at minutes 0, 15, 30 and 45. Only water arms enable the heat-loss history. An independent effect of enabling that configuration has not been isolated. For water alone and for water with a meal, cumulative water absorption at minute 60 was identical (728.87 mL for the female reference and 728.04 mL for the male reference). Glucose differed between these arms. The contrast does not establish which of the accompanying physiological changes accounts for the urine difference.

The meal composition and timing adapt published protocols [13–15]. We omitted the 500 mL preload in [14]. These choices define a simulated contrast and limit direct comparison with the source studies.

### What would the three interventions predict separately?

Let B be the no-input control and F, W and T the outcomes for food, water and tilt alone. FW, FT, WT and FWT denote the corresponding combinations. For each body and time point the following contrasts use the original measurement units.

> Additive estimate = F + W + T − 2B
> Food–water interaction = FW − F − W + B
> Three-way interaction = FWT − FW − FT − WT + F + W + T − B

Replacing F and W with the other two pairs gives the food–tilt and water–tilt interactions. The three pairs and the three-way interaction sum to FWT minus the additive estimate. We divided this difference by the additive estimate for percentage changes.

At 60 minutes the food–water, food–tilt, water–tilt and three-way terms were −46.95, +0.14, +4.31 and −0.42 mL for the female reference. For the male reference they were −29.06, +0.28, −3.62 and +1.42 mL. Calculations use unrounded outputs. The signs of two smaller terms differ between reference bodies.

### What the proposed human experiment would measure

The primary contrast would be the difference between the effect of water with and without food. The four no-tilt conditions preserve this contrast. Its simulated size provides a quantity to test. The two reference bodies provide no estimate of between-person variability, mechanism or sample size.

## 3. From circulation to kidney function

### Starting state and compensation

In the shared circulation, initial blood volume equals plasma volume divided by one minus haematocrit. For female and male references, respectively, initial extracellular water is 11.2 and 14.0 L, intracellular water 20.8 and 28.0 L, and reference mass 60 and 73 kg for the shared calculation. Module-specific reference quantities can differ.

The larger withdrawal uses 45% of nominal trauma volumes of 4.3 and 5.2 L. Dividing the requested amounts by initial shared blood volume gives the percentages in Section 2.5. Adaptive intake covers reference losses and can respond to deficits. The trajectories do not quantify its cumulative contribution. Figure 2A excludes the separate replacement arms.

The input freeze_baroreflex changes autonomic control, pump gain, venous filling and vascular recruitment together. The switch acts before blood is withdrawn. Accordingly, each donation arm has its own upright zero-loss control. At 30 minutes, calculate heart rate divided by brachial systolic pressure separately in each arm, then subtract the control ratio. The published age groups [1] are descriptive comparisons. They do not correspond to the two reference bodies.

### Timing and filtration

Each blood-loss endpoint starts from the original state with autonomic elapsed time set to the smaller of the requested time and ten minutes. Beyond ten minutes, inputs such as pressure can still change. Capping this time variable does not establish a physiological plateau.

Perfusion affects glomerular pressure and renal plasma flow. Filtration is bounded below by zero. The filtration coefficient multiplies the positive part of glomerular pressure less tubular and oncotic pressures, with filtration constrained by available plasma flow. Identical zeros cannot distinguish how far the two conditions lie below the filtration threshold. The samples do not locate the first threshold crossing. We did not vary the time cap, integration step or background intake in this comparison.

### Ten-year protocols and exposure ratios

Two imposed exposures drive the chronic experiment. The model combines excess pressure and glucose with hypoperfusion and updates hyperfiltration, mesangial expansion, fibrosis and nephron loss using fourth-order Runge–Kutta integration. Filtration enters the iron and mineral calculations. The reference age is 35 years and optional senescence modifiers are disabled. The experiment imposes exposure parameters rather than ten years of recorded pressure and glucose.

Each comparison spans 3,650 days. Controls omit overrides, using defaults of 120 mmHg and 5 mmol/L. Physiology uses 185 mmHg and 16 mmol/L. The separate drug protocol uses 195 mmHg and 16 mmol/L. Ratios refer to controls within each protocol. Individual effects of pressure, glucose and renal impairment cannot be inferred separately.

## 4. Drug profiles and human measurements

### Reading Figure 2B

The drug requests include metformin 1,000 mg and atorvastatin 40 mg together. Digoxin 0.25 mg uses separate requests without clarithromycin. The dosing interval is one day. The profile calculation uses filtration and binding inputs from the final day. The area under the total plasma concentration curve (AUC) covers 0–24 h at steady state.

For each body divide auc_0_24_mg_h_l in the chronic request by the corresponding value from a separate control request. The API field auc_ratio_vs_healthy has a different denominator. For example, metformin in the female reference gives 46.8917 / 16.474 = 2.846. For atorvastatin, total exposure fell while unbound AUC was unchanged at the reported precision (0.0022 and 0.0028 mg h/L in the two bodies). The simulated direct renal clearance of atorvastatin was zero. These comparisons have no human control group.

### Cycling and donation in Table 2

Table S3 supplies upright controls and withdrawal results. Table 2B uses differences between the published steady-state means from separate cycling sessions [2]. Weighting the two simulated bodies 9 to 1 in favour of the male reference matches the study composition. Published mean cardiac output need not equal the product of mean heart rate and mean stroke volume. We retained the published output and its original precision. Paired uncertainty cannot be recovered from marginal standard deviations alone.

### How to read the 19 outcomes in Figure 3

Table S5 reports the target, prediction, units, citation and derivation. The measurements folder documents the numerical extracts. The original study files and intermediate simulation logs are outside this archive. Signed error in magnitude is 100 times the difference between absolute prediction and absolute target, divided by absolute target. Twelve outcomes from three studies were assessed after development had used those studies. Reassessment of a revised model does not restore independence.

For metformin [16], the reference weighting is 85 women and 91 men. The source pools combination products. For hypoxia [17], the model uses the male reference. The measured oxygen saturation was pooled across conditions, while ventilation and end-tidal carbon dioxide came from the habitual-sleep condition. Arterial and end-tidal carbon dioxide are different measurements. For furosemide [18], we compare placebo-adjusted changes. The 1,281 mL difference covers two hours.

The Fortecortin tablet arm [19] provides an 8 mg dose, 30 men, geometric mean peak concentration and median time to peak. Using the mean time instead gives about 108 minutes, close to the predicted 107. Peak, peak time, half-life and total AUC are the four principal quantities. The 48-hour AUC overlaps total AUC. Apparent clearance is dose divided by total AUC and apparent volume is clearance times half-life divided by ln 2. The target derived from the displayed clearance and half-life is 116.081 L, compared with the archived 115.958 L. The two give +31.0% and +31.1% error respectively. The figure retains the archived target. The seven quantities are correlated. The archive does not independently establish the chronology of the prediction record.

## 5. Interpreting development results

### Which studies were counted?

Table S1 lists 43 entries in the internal development catalogue, including the source link and outcome. B_W02 and B_W03 required categorical outcomes that were unavailable. W2_E_04 lacked comparable units. We retain all three rows outside the denominator. Each of the other 40 entries contributes once. The catalogue describes development work and is not a registry of independent validation studies.

The 40 cover combined challenges (6), sleep and daily rhythms, blood and immunity, posture and cerebral flow, fluids and heat, energy balance, gut transit and meals, and exercise (4 each), fat and fibre (3), minerals (2) and drug interactions (1). Nine domains have at least one protocol classified as matched. Matching is the project’s assessment of protocol correspondence. The approximations include proxies and chosen severity settings.

### What the dots in Figure S2 mean

The overall classification uses the archived study decision, including additional endpoint or ordering checks where applicable. For nonzero targets, the primary estimate must have the correct sign and smaller absolute error than zero on the coded scale. Zero can represent a zero level or a transformed ratio reference. The estimate must also lie in the target’s 95% interval or meet the study margin. Ten studies had an ordering check with a Spearman correlation threshold of 0.99.

The equivalence column concerns the primary endpoint alone. Two one-sided tests at 0.05 require a 90% interval for prediction minus target within the project’s symmetric margin. Table S1 gives margins in endpoint units. They were assigned for the individual studies and have no common clinical interpretation. Simulated predictions are treated as fixed.

The scorer constructed 24 study intervals from standard deviations divided by the square root of sample size and 15 from standard errors, using t intervals. One 95% interval was reported directly. These are reconstructed uncertainties. In particular, the dispersion type and within-person covariance for D_W01 have not been independently established.

### Sensitivity to the rule

Fourteen outcomes met both criteria. A further 16 met the overall rule through the 95% interval alone. Four matched successes had intervals spanning zero. B_W01 met the equivalence margin but failed the ordering check (0.80). The remaining nine met neither criterion. Wide intervals can admit large errors, so meeting the rule does not imply a small prediction error.

A sensitivity analysis omitted B_W04, a static calcium level, and W2_E_03, a colonic proxy compared with serum butyrate. This left 29 of 38 meeting the overall rule, 14 meeting equivalence and 13 meeting both. The median absolute relative error across matched protocols was 32.8%, compared with 19.8% for approximations. The outcomes and denominators differ between groups, so these figures cannot rank the two designs. The two flagged entries remain visible in Table S1. We did not pool percentages across these different outcome types.

## 6. Comparing changes from baseline

### Estimands and uncertainty

These analyses reuse data seen before revision. For each observation we subtracted the measured change from the simulated change. Bias averages the signed errors and MAE averages their magnitudes. The no-change calculation predicts a change of zero. Paired differences in absolute error use the same observations for both methods. A negative difference favours InSimulo.

For cycling and posture, we averaged repeated observations within each participant and gave each participant equal weight. The 95% intervals use the 2.5th and 97.5th percentiles from 2,000 paired participant resamples. With only ten tilt participants the intervals are imprecise. Table S2 reports all 42 comparisons, including additional and excluded estimates. Its bias columns describe InSimulo and repeat within each outcome and cohort. The interval beside each paired difference refers to that comparison alone. Limits are internal reporting thresholds. They do not establish clinical acceptability. Intervals describe sampling variation conditional on these analyses and omit uncertainty from model revision.

### Posture and glucose

The posture series [20, 28] includes rapid tilt, slow tilt and standing. Figure 4D focuses on pressure in both rapid-tilt windows to compare the initial and later responses. Early pressure MAE was 5.10 mmHg for InSimulo, 4.69 for no change and 4.63 for the hydrostatic estimate. Early heart rate had 19 of 20 usable records. The remaining endpoints and both other protocols are in Table S2. The archived approximation associated with [21] uses an unverified early pressure constant. It is excluded from inference throughout.

For NHANES 2015–2016 [22] we used the recorded interval to the follow-up draw (GTDDR2MN) after 75 g glucose. The data combine the OGTT_I, GLU_I, DEMO_I, FASTQX_I, BMX_I and DIQ_I files. The primary analysis used the scorer’s subset A (322) of group B (1,691 adults without diabetes). The scorer consumes supplied eligibility flags. The aggregate files do not reconstruct the original exclusions. Survey means use WTSOG2YR and Taylor linearisation with SDMVSTRA and SDMVPSU, 15 degrees of freedom. The bias limit was 0.75 mmol/L.

The local Dalla Man calculation [23] uses normal-subject parameters from Table I, a fasting steady state, the oral load and a fourth-order Runge–Kutta step of 0.25 min. It represents the published model as implemented for this analysis. Only one post-load measurement per person is compared. The data cannot resolve individual peak timing.

### Cycling

The cycling analysis [24] was exploratory. The original participant and stage selection could not be independently reconstructed. The scoring record covers 1,334 stages. Of 1,169 completed work stages, five had no prediction in the full-range analysis. The analysis used a 400 W ceiling. The aggregate file cannot establish the reason for each omission. Six additional stages lacked a paired oxygen uptake result. At 240 W the corresponding counts were 758 for heart rate and 753 for oxygen uptake. The project used limits of 10 beats/min for absolute bias and 15 beats/min for MAE. The full-range heart rate result exceeded the former.

## 7. Reference calculations and file map

### Two ways to estimate oxygen demand

For mass m in kg and active work P in watts, the steady-state calculation targets 7m + 10.8P mL/min. The time-varying calculation targets 150 + 6m + 10.3P mL/min and advances oxygen uptake and heart rate exponentially over each stage with 35 s time constants. It averages over the requested window. These are project implementations. Reference [25] motivates the reserve conversion and [26] describes oxygen uptake kinetics. Neither paper supplies both complete predictors.

Both estimates convert the oxygen uptake increment above 3.5m to a fraction of oxygen uptake reserve, bounded between zero and one, and multiply by heart rate reserve. Default peak oxygen uptake is the greater of 12m and m(50.72 − 0.372a) for men and of 10m and (m + 42.8)(22.78 − 0.17a) for women, where a is age in years. Default maximum heart rate is 208 − 0.7a. Minimum reserves are 100 mL/min and 10 beats/min. These two heart rate estimates share assumptions. Their errors do not rank software platforms.

### What the archive contains

Figure 1 uses S6-anatomy.csv. Scale-bar width equals displayed frame width times bar distance divided by field width. Original camera fields are preserved. Figure S1 records development history. Neither image is generated by the offline runner.

Figure 2 and Table 2A use the four S4 files and Table-S3-controls.csv. In Offline/v1_ablations.json, the results for each reference body include loss, meal, healthy, severe and drug profiles. The S3-cycling files give Table 2B means and changes. Tables S5, S2 and S1 supply Figures 3, 4 and S2 respectively. Reconstructing the underlying study comparisons requires additional data and analysis scripts. The tables alone cannot reproduce participant selection.

Section 3.5 uses receipt, results and timingHistory in the same JSON. Verification covers ten fractional restarts and 1,272 transfer checks per 1,292 calls. The iron diagnostic measures inventory separately. The timing request uses ten minutes without the fasting pre-run. Hardware-dependent timings are excluded from the numerical digest.

### Identifying the version

Source revision 707426b39fbb4738ec5ee4822070975b95ed8d5e. Offline/SHA256SUMS.txt lists the hashes of the supplied replay files. REPRODUCE.md gives the compiled binary and result digests. The release preserves the same compiled engine and deterministic result digest. The public runner package uses the InSimulo label and omits historical comparison logs.

## Study sources

1. Witting MD. [Standing shock index: An alternative to orthostatic vital signs](https://doi.org/10.1016/j.ajem.2016.12.052). American Journal of Emergency Medicine (2017) 35(4), 637–639. doi:10.1016/j.ajem.2016.12.052
2. Taboni A et al. [Dynamics of cardiovascular and baroreflex readjustments during a light-to-moderate exercise transient in humans](https://doi.org/10.1007/s00421-022-05011-4). European Journal of Applied Physiology (2022) 122(11), 2343–2354. doi:10.1007/s00421-022-05011-4
3. Hester RL et al. [HumMod: A modeling environment for the simulation of integrative human physiology](https://doi.org/10.3389/fphys.2011.00012). Frontiers in Physiology (2011) 2, 12. doi:10.3389/fphys.2011.00012
4. Kitware. [Pulse Physiology Engine: System methodology](https://pulse.kitware.com/_system_methodology.html). Software documentation. Accessed 19 December 2026.
5. Delp SL et al. [OpenSim: Open-source software to create and analyze dynamic simulations of movement](https://doi.org/10.1109/TBME.2007.901024). IEEE Transactions on Biomedical Engineering (2007) 54(11), 1940–1950. doi:10.1109/TBME.2007.901024
6. Ghaffarizadeh A et al. [PhysiCell: An open source physics-based cell simulator for 3-D multicellular systems](https://doi.org/10.1371/journal.pcbi.1005991). PLOS Computational Biology (2018) 14(2), e1005991. doi:10.1371/journal.pcbi.1005991
7. Robinson JL et al. [An atlas of human metabolism](https://doi.org/10.1126/scisignal.aaz1482). Science Signaling (2020) 13(624), eaaz1482. doi:10.1126/scisignal.aaz1482
8. Mitsuhashi N et al. [BodyParts3D: 3D structure database for anatomical concepts](https://doi.org/10.1093/nar/gkn613). Nucleic Acids Research (2009) 37(Database), D782–D785. doi:10.1093/nar/gkn613
9. Börner K et al. [Human BioMolecular Atlas Program (HuBMAP): 3D Human Reference Atlas construction and usage](https://doi.org/10.1038/s41592-024-02563-5). Nature Methods (2025) 22(4), 845–860. doi:10.1038/s41592-024-02563-5
10. US National Library of Medicine. [The Visible Human Project](https://www.nlm.nih.gov/research/visible/visible_human.html). Reference imaging data.
11. Berman HM et al. [The Protein Data Bank](https://doi.org/10.1093/nar/28.1.235). Nucleic Acids Research (2000) 28(1), 235–242. doi:10.1093/nar/28.1.235
12. Varadi M et al. [AlphaFold Protein Structure Database: massively expanding the structural coverage of protein-sequence space with high-accuracy models](https://doi.org/10.1093/nar/gkab1061). Nucleic Acids Research (2022) 50(D1), D439–D444. doi:10.1093/nar/gkab1061
13. Zhu Y, Hsu WH, Hollis JH. [The impact of food viscosity on eating rate, subjective appetite, glycemic response and gastric emptying rate](https://doi.org/10.1371/journal.pone.0067482). PLOS ONE (2013) 8(6), e67482. doi:10.1371/journal.pone.0067482
14. Rodriguez-Sanchez N, Galloway SDR. [A randomised trial to assess fluid and electrolyte balance responses following ingestion of different beverages in young and older men](https://doi.org/10.1007/s00421-023-05241-0). European Journal of Applied Physiology (2023) 123(10), 2331–2340. doi:10.1007/s00421-023-05241-0
15. Park C, Hong JM. [Age-related differences in cardiovascular and cerebrovascular responses during the head-up tilt test: An exploratory study using continuous biosignal data](https://doi.org/10.3390/s24237565). Sensors (2024) 24(23), 7565. doi:10.3390/s24237565
16. Saiz-Rodríguez M et al. [Identification of transporter polymorphisms influencing metformin pharmacokinetics in healthy volunteers](https://doi.org/10.3390/jpm13030489). Journal of Personalized Medicine (2023) 13(3), 489. doi:10.3390/jpm13030489
17. David L et al. [Impact of acute sleep restriction on resting ventilation and cytokine levels in normobaric hypoxia, and their association](https://doi.org/10.1007/s00421-025-06105-5). European Journal of Applied Physiology (2026) 126(6), 3157–3168. doi:10.1007/s00421-025-06105-5
18. Mose FH et al. [Effect of furosemide on body composition and urinary proteins that mediate tubular sodium and sodium transport—A randomized controlled trial](https://doi.org/10.14814/phy2.14653). Physiological Reports (2021) 8(24), e14653. doi:10.14814/phy2.14653
19. Diamant Z et al. [Phase I study evaluating the safety, tolerability and pharmacokinetics of a novel oral dissolvable film containing dexamethasone versus Fortecortin dexamethasone tablets](https://doi.org/10.1080/20018525.2017.1353395). European Clinical Respiratory Journal (2017) 4(1), 1353395. doi:10.1080/20018525.2017.1353395
20. Heldt T, Mark R. [Physiologic Response to Changes in Posture](https://doi.org/10.13026/C2PC7R). PhysioNet, version 1.0.0 (2016). doi:10.13026/C2PC7R
21. Heldt T et al. [Computational modeling of cardiovascular response to orthostatic stress](https://doi.org/10.1152/japplphysiol.00241.2001). Journal of Applied Physiology (2002) 92(3), 1239–1254. doi:10.1152/japplphysiol.00241.2001
22. National Center for Health Statistics. [NHANES 2015–2016 oral glucose tolerance test](https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2015/DataFiles/OGTT_I.htm). Data and documentation (OGTT_I). Accessed 19 December 2026.
23. Dalla Man C, Rizza RA, Cobelli C. [Meal simulation model of the glucose-insulin system](https://doi.org/10.1109/TBME.2007.893506). IEEE Transactions on Biomedical Engineering (2007) 54(10), 1740–1749. doi:10.1109/TBME.2007.893506
24. Donne B et al. [Graded incremental test data (cycling, running, kayaking, rowing): An open access dataset](https://doi.org/10.5281/zenodo.10841412). Zenodo (2024). doi:10.5281/zenodo.10841412
25. Swain DP, Leutholtz BC. [Heart rate reserve is equivalent to %VO₂ reserve, not to %VO₂max](https://doi.org/10.1097/00005768-199703000-00018). Medicine & Science in Sports & Exercise (1997) 29(3), 410–414. doi:10.1097/00005768-199703000-00018
26. Whipp BJ, Wasserman K. [Oxygen uptake kinetics for various intensities of constant-load work](https://doi.org/10.1152/jappl.1972.33.3.351). Journal of Applied Physiology (1972) 33(3), 351–356. doi:10.1152/jappl.1972.33.3.351
27. LeGrice IJ et al. [Laminar structure of the heart: ventricular myocyte arrangement and connective tissue architecture in the dog](https://doi.org/10.1152/ajpheart.1995.269.2.H571). American Journal of Physiology–Heart and Circulatory Physiology (1995) 269(2), H571–H582. doi:10.1152/ajpheart.1995.269.2.H571
28. Heldt T et al. [Circulatory response to passive and active changes in posture](https://www.cinc.org/Proceedings/2003/pdf/263.pdf). Computers in Cardiology (2003) 30, 263–266.
