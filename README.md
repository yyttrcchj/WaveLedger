# WaveLedger

Python interface for **Multiwfn 2026.12.3 and 2026.12.11** on Linux.

**WaveLedger 0.2.0.** Use [series verification](docs/series.md) to check an angular scan against planned row identities, input digests and atom labels. See [the worked example](docs/cpc.md) for numerical replay, atom-pair tracking, charge-model comparison and the validation scripts. The public 0.1.5 archive predates these features.

> [!NOTE]
> WaveLedger was published as **Multiwfn-Agent** through v0.1.3. The v0.1.5 release
> sets the distribution name and primary `waveledger` command (correcting the
> `waveldger` typo in v0.1.4). The Python import package `multiwfn_agent` is
> unchanged, and both `waveldger` and `multiwfn-agent` are kept as deprecated
> compatibility aliases in v0.2.0.

Five analyses use the shared execution and numerical comparison path.

| Analysis | Delivered result |
|---|---|
| `adch` | Per-atom ADCH charges with finite-value, charge-sum and normalization checks |
| `hirshfeld` | Normalized final Hirshfeld charges with atom and charge checks |
| `cm5` | Normalized final unscaled CM5 charges with atom and charge checks |
| `aim` | Electron-density critical points, including BCP `(3,-1)`, with atom-pair mapping |
| `esp` | Molecular-surface ESP minima/maxima in kcal/mol, coordinates and available areas |

The tool validates inputs, observes native prompts through a PTY state machine, isolates each run, records hashes and provenance, and supports replay/verification. The five analyses do not optimize geometries, run electronic-structure jobs, infer interaction energies, or judge whether an electronic-structure method is scientifically appropriate.

> [!IMPORTANT]
> This is a constrained engineering tool, not a validated research pipeline for arbitrary chemistry. Native analyses can fail or return nonfinite values; these are reported as failures. No LLM success rate or general chemical-accuracy claim is made.

## Installation

Use Linux with a PTY, Python 3.10 or newer and an independently installed Multiwfn noGUI executable. Start in the unpacked source directory.

```bash
python3 -m venv .venv
. .venv/bin/activate
python -m pip install .
```

The default CLI uses the Python standard library. Optional interfaces can be installed with `python -m pip install '.[cli,mcp]'`. The release wheel installs the Python package and commands. Use the full source archive for the manual, test inputs and reference outputs.

## Run the public test

```bash
export MULTIWFN_BINARY=/absolute/path/to/Multiwfn_noGUI
python validation/check.py demo
```

Use a fresh output directory. The script checks two prescribed analytic wavefunctions, reruns both AIM analyses, tracks the same atom pair across the two files, compares three charge models and verifies that a mixed-input charge panel fails. Inspect `demo/summary.json` and compare it with `validation/observed-11.json` or `validation/observed-3.json`. The raw local records in `demo` contain absolute paths. Keep them at their original locations for replay.

## Directory guide

- `multiwfn_agent/` contains the library, parsers, CLI, optional MCP interface and audit commands.
- [User guide](docs/cpc.md) covers replay, comparison, charge panels and pair tracking. [Series verification](docs/series.md) describes plans and row identities.
- [Validation data](validation/README.md) include the analytic inputs, generator, outputs and two versioned records of software decisions.
- `tests/` and `verification/fixtures/` contain unit tests, synthetic parser fragments and an xTB regression case. Run `python -m pip install '.[dev]'` and `python -m pytest -q`. One integration test needs a private C2 wavefunction and skips when absent.
- `scripts/` and `benchmark/` contain research drivers that require separate study inputs. Read [release scope](docs/release-scope.md) before using them.
- `docs/cpc-core.json` records the SHA-256 digests of Python modules. Use `sha256sum -c SHA256SUMS` from the unpacked release root to check the distribution.

## Licensing and citation

WaveLedger and the original validation materials are distributed under the [MIT license](LICENSE). Obtain Multiwfn separately and follow its license and citation requirements. Research inputs governed by external agreements are excluded from this release.

When using Multiwfn, cite the required main papers:

- Lu, T.; Chen, F. *J. Comput. Chem.* **2012**, *33*, 580–592. DOI: [10.1002/jcc.22885](https://doi.org/10.1002/jcc.22885).
- Lu, T. *J. Chem. Phys.* **2024**, *161*, 082503. DOI: [10.1063/5.0216272](https://doi.org/10.1063/5.0216272).

`waveledger cite` prints attribution information. The [concept DOI](https://doi.org/10.5281/zenodo.24889772) covers all versions. Cite the record for the specific release you ran.
