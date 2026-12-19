# WaveLedger

WaveLedger verifies that atom-resolved results from a set of Multiwfn calculations belong to the intended structures and atom pairs. A series plan specifies the input and evidence for each row, its target angle or distance, atom map, contact and fragment. Each native task runs in a separate directory. Local output numbers may change between geometries. WaveLedger follows the exported bond paths to the specified atoms and reports missing or ambiguous assignments.

**Tested native release** — [Multiwfn 2026.12.11](http://sobereva.com/multiwfn/download.html), Linux x86-64 noGUI. The upstream download page identified this release as current on 19 December 2026. The tested executable has SHA-256 `d2647db4cc1339f622dde11e2c72428f81a1a41101eb48b794cf15777db9ea28`. Obtain it from the distributor. WaveLedger 0.2.1.dev1 uses Python 3.10+ on Linux with a pseudo-terminal. The default CLI has no third-party Python runtime dependencies.

## Reproduce the public examples

Start in this source tree with the tested executable already installed. Choose a new output directory. Keep the environment active while running the examples.

```bash
sha256sum -c SHA256SUMS
python3 -m venv .venv
. .venv/bin/activate
python -m pip install .
export MULTIWFN_BINARY=/absolute/path/to/Multiwfn_noGUI
python validation/reproduce.py "$PWD/results"
```

The seven suites write native transcripts, reports and a combined `results/summary.json`. They include a four-centre example in which a fixed critical-point number reverses a density trend, a change in midpoint topology with internuclear separation, and nine self-consistent water-dimer calculations with a density-matrix reference. All wavefunctions and checkpoints required for the water cases are supplied. [Validation and optional independent controls](validation/README.md) explain how to recompute them.

| Operation | Result |
|---|---|
| `waveledger run FILE --analysis aim` | Critical points of the electron density, local properties and exported path endpoints |
| `--analysis adch`, `hirshfeld`, `cm5` | Final atom-resolved populations for the selected model |
| `--analysis esp` | Surface electrostatic potential extrema and their locations |
| `waveledger-audit replay` | A new calculation with field-wise comparisons for the same input |
| `waveledger-audit series` | Plan-ordered rows, coordinate checks, atom-pair identities and fragment charges |

See the [user guide](docs/cpc.md), [series schema](docs/series.md), [implementation](docs/design.md) and [distribution terms](docs/release-scope.md). The user supplies the intended atom correspondence, including permutations of equivalent atoms. Each audit refers to files at their recorded locations. To reproduce work on another computer, run the supplied drivers to generate new records there.

Install `.[dev]` and use `python -m pytest -q` for the unit and integration suite. A test requiring a separate research input skips when that input is unavailable. The wheel installs the commands. The full repository or CPC source archive also includes the validation inputs, expected outputs and documentation.

## Citation and distribution

Cite the exact source revision used and the two primary Multiwfn papers, [Lu and Chen (2012)](https://doi.org/10.1002/jcc.22885) and [Lu (2024)](https://doi.org/10.1063/5.0216272). `waveledger cite` lists method references. The [versioned Zenodo record for WaveLedger 0.2.0](https://doi.org/10.5281/zenodo.25414389) describes the earlier distribution. The 0.2.1.dev1 source and public validation data in this tree are distributed under the [MIT licence](LICENSE). Multiwfn and electronic-structure executables are obtained separately.
