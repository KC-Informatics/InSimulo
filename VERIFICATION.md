# Verification and scope

## What was checked

The compiled engine and binding rebuilt from the release source subset produced exactly the hashes in BUILD.md. Before the interaction records were removed, the reference replay ran twice on Windows x64 with Node.js 26.14.0. Each replay matched the archived deterministic results from the two original runs. The digest for JSON.stringify(results) is

~~~text
3ea5b5f86619d2c2b7e950765de939291be2c878fe0956a9afccf558f8306f1a
~~~

Each invocation comprises 38 jobs, 1,292 API calls and 1,272 transfer audits. All ten checkpoint comparisons matched. The largest transfer residual was 3.71 × 10⁻¹⁴ in the corresponding units. These checks address repeated execution and bookkeeping. They do not establish convergence or physiological accuracy. The applied verification used AI-assisted reviewers with prior project exposure.

## Release inputs

The release retains the original engine, binding, response hashes and numerical target. The offline comparison covers 1,288 calls. Four kidney impairment drug profiles require the locally reconstructed network described in [the replay instructions](Offline/REPRODUCE.md). Source tests for gene propagation may fail with the distributed inputs. The historical native test counts below predate this change.

## Boundaries

- Cohort tables start from summary statistics. Some selection rules for glucose testing and cycling could not be recovered. Read the cohort README before reusing any estimates.
- For the tablet study, apparent volume computed from the summary clearance and half-life is 116.081 L, compared with the archived 115.958 L. Both values are retained in the measurements analysis. The displayed relative error is +31.1% from the archived target and +31.0% from the reconstructed target.
- The archived haemoglobin contrast in C_W03 is −1.7 g/dL. The two reported marginal means give −1.9 g/dL. The origin of this difference remains unresolved. The scripts expose it and reproduce the archived classification.
- Exact pixel parity uses the reference plotting environment with Arial, Matplotlib 3.11.2 and NumPy 2.5.5. Fonts may vary on other systems.
- Some engine test fixtures and embedded identifiers retain original file names and optional local paths. The offline demonstration does not depend on those directories.

## Broader native tests

The original full native workspace run recorded 1,114 passing tests, 10 failures and 10 ignored tests. These are separate from the replay. Some native tests require developer or anatomical assets outside this distribution. The list below records the failures for this source revision. The replay does not resolve them.

- body-core/src/lib.rs — `basal_immune_axis::tests::phase4a_fixed_point_and_recovery`
- body-core/src/lib.rs — `basal_immune_axis::tests::phase4a_reference_wire`
- body-core/src/lib.rs — `bus_mineral_electrolytes::tests::phase3a_courses`
- body-core/src/lib.rs — `conservation_bus::tests::frozen_dual_sex_fixture`
- body-core/src/lib.rs — `living_body::daily::nutrition::tests::speed124c_glucose_wire`
- body-core/src/lib.rs — `living_body::daily::nutrition::tests::unified_t1_reference`
- body-core/src/lib.rs — `living_body::tests::cardiorenal_type4_ckd_drives_secondary_cardiac_dilation_without_mi`
- body-core/tests/skin_vectors.rs — `hair_l2_vectors`
- body-core/tests/skin_vectors.rs — `skin_l3_vectors`
- body-view/src/lib.rs — `tissue_remodel::tests::living_body_12_states_both_sexes_parse_directly_into_real_profile`
