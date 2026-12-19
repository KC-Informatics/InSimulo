# InSimulo v1.0

**Reproducible experiments in integrative human physiology**  
Tremayne Singh · KC Informatics

Start from a saved physiological state, change one or more inputs and follow the consequences across organs. This research release includes the engine source, compiled WebAssembly, two synthetic reference bodies and the numerical evidence used in the accompanying software article. The [interactive anatomy viewer](https://kcinformatics.co.uk/body/) evolves separately. All commands below run without a browser or GPU.

**Replay coverage.** The offline package runs 1,288 of 1,292 calls. Four kidney impairment drug profiles require separately obtained interaction tables. Their original results are included for inspection. [Input requirements](Offline/REPRODUCE.md) and [third-party credits](NOTICE.md) explain the scope.

## Start with a five-minute experiment

Can eating a meal change the extra urine produced after drinking water? With Node.js 22 or later, open a terminal in this folder and run

```sh
node example.mjs
```

The example creates a 12-hour fasting checkpoint per reference body. It supplies the same checkpoint to four one-hour simulations, varying food and water. The table shows the extra urine attributable to 1 L of water, in mL.

| Simulated body | Without food | With food | Difference |
|---|---:|---:|---:|
| Female reference | 160.01 | 113.06 | −46.95 |
| Male reference | 116.98 | 87.92 | −29.06 |

Try `node example.mjs 500` to halve the drink. The argument sets the total volume in mL across four servings. This example accepts 100–1,000 mL. The one-litre case checks all eight outputs against the reference suite. Other volumes are exploratory.

## Reproduce the evidence

[Explore the sensitivity analyses](analysis/sensitivity/README.md) for the four-hour meal and water comparison, the renal signal and the withdrawal experiments. This supplement accompanies the unchanged [v1.0.0 engine distribution](https://github.com/KC-Informatics/InSimulo/tree/v1.0.0).

Run from a clean extraction of this version. The full simulation needs several GB of RAM and uses up to 24 simultaneous jobs. It takes a few minutes on the reference machine. No npm installation is necessary.

| Command | What it checks |
|---|---|
| `node scripts/verify.mjs` | File integrity against the two supplied manifests |
| `node reproduce.mjs` | Compares all 1,288 standalone calls against the archived results. |
| `node reproduce.mjs --sources PATH_TO_DIRECTORY` | Uses two authorised TSV inputs and Python to reproduce all 1,292 calls and the original report. |
| `python benchmarks.py` | Checks the paper tables, controls, interactions, scoring rules and comparison arithmetic using Python 3.10+ and its standard library |
| `python benchmarks.py --engine` | Additionally executes 517 fresh model calls for Table 2B and the metformin, hypoxia and furosemide studies in Figure 3. Requires Node.js. |
| `python analysis/figures/run_all.py --out output/figures` | Regenerates Figures 2, 3, 4 and S2 as PNG, SVG and PDF after installing the plotting dependencies |

For plots, install the dependencies in a virtual environment with `python -m pip install -r analysis/figures/requirements.txt`. The npm shortcuts are `npm run reproduce`, `npm run benchmarks` and `npm run figures`. The replay writes a fresh directory under output. The archived report includes the timings from the two original runs.

## Scope of the evidence

- [Numerical replay](Offline/REPRODUCE.md) covers the simulations underlying Figure 2, Table 2A and Section 3.5. [Methods](Supplement/Methods.md) explains each experiment.
- [Cycling and measurements](analysis/measurements/README.md), [cohort results](analysis/cohorts/README.md) and [development scoring](analysis/development/README.md) check calculations from archived group summaries. With `--engine`, the 37 drug and hypoxia responses are checked against archived hashes, and 480 cycling requests are checked as 32 weighted work and control means. The seven dexamethasone quantities use archived results. The original participant selection, extraction of every human measurement and individual resampling cannot be repeated from these files. The software article reports comparisons on previously examined cohorts.
- [Graphics](analysis/figures/README.md) redraw the four quantitative figures from tables. The anatomical montage and development timeline use separate source materials. The scale calculations are included.
- [Verification and limitations](VERIFICATION.md) records the source rebuild, outstanding native tests and two questions about published aggregates. [Build instructions](BUILD.md) identify the compiler, binding generator, exact inputs and expected hashes.

These are synthetic research examples. The reported ranges describe two simulated bodies. They cannot establish accuracy for individual patients or support clinical decisions.

## Citation and terms

Use [CITATION.cff](CITATION.cff) and cite version 1.0. Original software is distributed under the [Apache License 2.0](LICENSE). Third-party data, publications and assets retain their own terms. See [NOTICE.md](NOTICE.md) for attribution. The complete viewer asset library, private development history and participant-level records are outside this release. AI systems assisted development, analysis, testing and writing under the author’s direction.
