# Reproducing the InSimulo v1.0 coupling experiments

This standalone package runs two synthetic reference bodies offline. Use a writable copy of the complete folder, including the supplied results. No installation, compiler, browser, GPU or network access is required. The reference environment was Windows x64 with Node.js 26.14.0.

## Two ways to run the experiments

Run commands from the repository root, one directory above this file. Verify both checksum manifests with `node scripts/verify.mjs`. The wrappers use a writable copy under output so the original receipt remains intact. Allow several minutes and several GB of memory for up to 24 simultaneous jobs.

### Standalone replay

Run `node reproduce.mjs` with Node.js 22 or later. The script verifies the original 1,292-call result digest and compares the fresh results with the corresponding 1,288 archived calls. It runs 34 jobs, including all checkpoint comparisons and transfer audits. The file standalone_results.json contains the new results and the four omitted job identifiers. The complete report supplied in this folder is an archival record.

The standalone inputs omit 3,162 signed interactions in research_graph.json and 35 in gene_bridge.json. Both edge lists are empty. Expression values, gene identifiers and direct model hooks remain. Genes whose only role was propagation are labelled expression-only. Gene-network perturbations require additional data.

Four ten-year kidney impairment profiles depend on the research network. These are the metformin and atorvastatin profiles in each reference body. Both drugs were present together in these simulations. Removing the network changes the outputs. For example, metformin exposure in the female reference changed from 46.8917 to 47.0022 mg·h/L in a sensitivity check. Those four runs are excluded from the standalone comparison. The archived profiles remain available for the arithmetic checks and Figure 2B.

### Complete numerical replay with separate inputs

Use `node reproduce.mjs --sources PATH_TO_DIRECTORY` with Node.js and Python 3.10 or later. Set PYTHON to your interpreter path if the executable is named differently. The directory must contain authorised copies of the original signed human interaction tables, named `omnipath_signed_human.tsv` and `collectri_human.tsv`. The source resources are [OmniPath](https://omnipathdb.org/info) and [CollecTRI](https://github.com/saezlab/CollecTRI#license). The source tables remain subject to upstream terms. They are not bundled or downloaded. The project has no verified permanent public link to the exact snapshots. A current export may differ.

The builder checks the original TSV checksums in literature-screen.json before parsing. The same file specifies the project’s excluded publication identifiers from the original PubMed metadata review. The builder retains referenced human gene pairs with an unambiguous consensus sign, filters the references, selects the row with the greatest curation effort for each pair and marks conflicting signs. The reconstructed edge list must match the archived list by SHA-256. The wrapper checks the complete runtime graph, loads it only in the four additional kidney impairment jobs, and removes the temporary graph on exit. Keep generated output private. The separate 35-edge bridge stays empty.

This mode runs all 38 jobs. The other 34 jobs use the standalone inputs in both modes. The timing tables describe the original runs. Input sizes and memory allocation can differ in a reconstruction. It checks the original 1,292-call digest and regenerates COUPLING_ABLATIONS_V1.md. The report shows the first two archived timing records. The latest invocation is recorded in timingHistory in the new v1_ablations.json. The original receipt records the original file hashes. The replay receipt records the packaged files and the separately loaded graph hash. The numerical comparison includes all original jobs and raw response hashes.

## Reproducibility receipt

| Item | Value |
|---|---|
| Release | InSimulo v1.0 |
| Source commit | `707426b39fbb4738ec5ee4822070975b95ed8d5e` |
| Source tree | `a8f96e6501085db86eb257565c9a6ad75b4c9ba7` |
| WASM | 17,072,647 bytes |
| WASM SHA-256 | `b8c5d6c449eb2c869bf0193ef2cc5e850ffe06c2ead32eac7a198150946ba527` |
| JS binding | 193,199 bytes |
| JS SHA-256 | `179d080f25d463e0306ca98a660524899c1f314c4878142cf22ea0299ac59f35` |
| Deterministic results SHA-256 | `3ea5b5f86619d2c2b7e950765de939291be2c878fe0956a9afccf558f8306f1a` |

The two fresh parent process IDs and UTC times are in [invocations.json](invocations.json). The digest covers UTF-8 bytes of Node’s `JSON.stringify(results)`, including ordered requests, raw API response hashes, selected trajectories and audit fields. The input checkpoints are represented by hashes. The script reconstructs them from the preceding calls. Timing and process metadata are separate. The public package normalises the product label in metadata and retains the original numerical results, engine and binding. The comparison with a prior development snapshot is omitted.

## What the checks cover

- **Shared state.** The schema in `inputs/stocks.json` matches the source definition in `conservation_bus.rs`. The runner accepts an absent coordinate only if the schema permits zero omission. It checks all present coordinates and groups transfer residuals in the order volume, mass, ions, nitrogen and C6. Pressures and other controls are among the 43 coordinates. Coverage does not imply 43 independent mass balances.
- **Water.** At every sampled minute, total water is plasma plus interstitial, intracellular and extravascular lung water. Closure in litres equals the change from the first sample minus absorbed and maintenance water plus urine, with mL converted to L. Iron has a separate inventory check in mg.
- **Replay.** Each fractional checkpoint is read at zero elapsed time, then resumed. Matched states cover Stage 1, the shared snapshot, cardiac, autonomic and physical exchange outputs. Incremental urine, absorbed water and portal carbohydrate are summed separately.
- **Circulation.** MAP, HR, stroke volume and forward cardiac output come from the cardiovascular report. Shock index is HR divided by brachial systolic pressure. Terminal oxygen delivery in mL/min is projected as 1,000 × shared cardiac output × (0.00003 × PaO₂ + 0.46744186 × haematocrit × saturation). Saturation uses a Hill exponent of 2.7 and P50 of 26.8 mmHg. This endpoint estimate differs from integration at cell starts.
- **Drug exposure.** The denominator of each matched ratio is the same reference body at the same ten-year horizon without the CKD exposure. Digoxin uses the no-inhibitor pair unless otherwise stated. The API’s internal healthy comparator and the single-dose integral to infinity are reported separately. Quotients of rounded AUC values can differ from ratios computed before rounding.
- **Factorial effects.** Let F, W and T indicate food, water and tilt. The three-way contrast is FWT − FW − FT − WT + F + W + T − baseline. The departure from adding only single effects is FWT − F − W − T + 2 × baseline. Plasma insulin is the plasma amount divided by plasma volume. Glucose in mmol/L is the reported mg/dL divided by 18.016.
- **Performance.** Each warm measurement uses a ten-minute combined API request, two warmups and ten timed calls per worker. Measurements include WASM execution and response string transfer. They exclude route loading, JSON parsing and hashing. The median of the middle pair and nearest-rank p95 are reported per worker. The pooled median includes both workers in both invocations. Long-arm times are individual simulations under concurrent load.

These experiments evaluate numerical reproducibility and model behaviour. They provide no new participant-level validation. The distribution includes source-specific attribution notes in the top-level NOTICE.md.
