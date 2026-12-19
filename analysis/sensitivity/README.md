# Sensitivity analyses for InSimulo v1.0

These exploratory simulations test how the paper?s meal and water and blood loss examples depend on the implementation. Both reference bodies are synthetic. [METHOD.md](METHOD.md) describes the initial checks. The four-hour extension uses the same drink schedule and samples the cumulative response over time.

## Interpret the four-hour comparison

[Meal-water-timing.csv](expected/Meal-water-timing.csv) lists urine volumes in mL since the fasting checkpoint. For each body, subtract the control from water alone and subtract the meal from the combined intervention. The interaction is the second difference minus the first. A negative value means that the additional urine attributed to water was smaller with food at that time.

| Elapsed time | Female reference, mL | Male reference, mL |
|---|---:|---:|
| 1 hour | ?46.95 | ?29.06 |
| 2 hours | ?106.54 | ?101.67 |
| 4 hours | +5.38 | +5.81 |

These values use the distributed WebAssembly engine, adaptive maintenance and no tilt. The native sensitivity builds use steps of 300, 150 and 75 seconds. Under the default renal signal the four-hour difference was below 10 mL in magnitude on all grids. Its late sign in the male reference varied with step size. Substituting sodium alone for the initial dilution signal reversed the one-hour effect at all three steps. This does not identify a mechanism in people or demonstrate numerical convergence.

## Check the archived tables

Run from this folder using Python 3.11 or later with its standard library.

~~~sh
python3 check.py
~~~

The script verifies eight input file checksums, checks 1,736 records, recalculates 140 timing contrasts and prints selected filtration and urine outcomes. The timing table contains ten follow-ups per reference body and variant, including the overlapping 60-minute observation. All values are model outputs.

## Rerun the simulations

Use a writable checkout. The engine source corresponds to the [v1.0.0 distribution](https://github.com/KC-Informatics/InSimulo/tree/v1.0.0), commit a679b7b0b88a505e063ec1f87e8a55cea186ce58. Its embedded engine revision is 707426b39fbb4738ec5ee4822070975b95ed8d5e. In a standalone copy of this folder, set REPO to the absolute path of the extracted distribution instead of the relative path below. Save generated results before rerunning, since the scripts replace matching files in work/.

For the compiled WebAssembly engine, install Node.js 22 or later and run

~~~sh
REPO="$(cd ../.. && pwd)"
python3 experiment.py "$REPO" wasm
python3 check.py --compare wasm
~~~

On Windows with PowerShell, the equivalent commands in a checkout are `python experiment.py ../.. wasm` and `python check.py --compare wasm`.

For all six native variants, use Linux, Python 3.11+ and the Rust toolchain described in [BUILD.md](../../BUILD.md). Cargo needs the locked dependencies. The fetch step needs network access on a fresh machine. The build runs three concurrent jobs, each in a disposable source copy. It does not modify the release engine.

~~~sh
REPO="$(cd ../.. && pwd)"
ulimit -s 65536
(cd "$REPO/engine" && cargo fetch --locked)
python3 build.py "$REPO"
python3 experiment.py "$REPO"
python3 check.py --compare native
~~~

After both runs, `python3 check.py --compare all` compares the full set of regenerated rows against the archive. The absolute tolerances are 1e-7 in the stored units and 1e-10 for the balance diagnostic. These are file comparison tolerances. The paper reports the actual conservation residuals separately.

## File guide

- `expected/wasm.csv` holds the released engine results. The six other per-engine CSVs name the time step and use `base` for the original signal or `sensor` for sodium alone. Only base and WebAssembly runs include blood loss.
- `drink500`, `drink750` and `drink1000` denote total water in mL. In the original comparisons only drinking arms supply water settings. In `matchedHeat` controls enable the same module with an empty history. In the timing extension controls receive four scheduled servings of zero volume. Each time point resumes the common fast separately.
- For blood loss, `cap` limits the autonomic time input to ten minutes, `uncapped` supplies the actual elapsed time and `dry` omits maintenance water and salts. `continued` uses chained restarts with a ten-minute autonomic input. The suffixes On and Off refer to the combined compensation switch. Zero denotes a matched control.
- Time is in minutes, urine and absorption in mL, glucose and sodium in mmol/L, tonicity in mOsm/kg, filtration and flow in mL/min, mean arterial pressure in mmHg and heart rate in beats/min. The residual column is the maximum absolute diagnostic across volume, mass and ion balances in their respective units.
