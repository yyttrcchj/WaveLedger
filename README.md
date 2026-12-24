# WaveLedger

[![Release](https://img.shields.io/badge/release-v0.4.1-17654e)](https://github.com/yyttrcchj/WaveLedger/releases/tag/v0.4.1)
[![Software DOI](https://img.shields.io/badge/DOI-10.5281%2Fzenodo.25585053-245383)](https://doi.org/10.5281/zenodo.25585053)
[![Python](https://img.shields.io/badge/Python-3.10%2B-245383)](pyproject.toml)
[![License](https://img.shields.io/badge/license-MIT-17654e)](LICENSE)

**Track bond critical points across molecular geometries.** WaveLedger matches atoms, traces bond paths and checks electron density directly from Gaussian orbitals. Use it to investigate a missing critical point, test an atom assignment or verify that a recorded analysis can be reused.

A critical-point number can change when a molecule rotates or a search finds a different set of points. WaveLedger compares the atoms at both ends of a path. For example, the included water-dimer test recovers atoms **2 and 4** even when the reference file deliberately names the wrong pair.

[Get the archived source](https://github.com/yyttrcchj/WaveLedger/releases/download/v0.4.1/WaveLedger-0.4.1-source.zip) · [User guide](docs/verification.md) · [Geometry series](docs/series.md) · [Validation](validation/README.md) · [Changes](CHANGELOG.md)

## Try the examples without Multiwfn

Use Python 3.10 or later. Start in the extracted source directory or clone the current branch. The core and both examples use only the Python standard library.

```sh
git clone https://github.com/yyttrcchj/WaveLedger.git
cd WaveLedger
python3 reviewer/run.py
python3 reviewer/trajectory.py
```

The first script checks a correct assignment and a deliberate mismatch. The second compares local and multistart diagnostics on two optimization histories.

```text
reference.json exit 0 endpoints [2, 4] ok True
wrong-pair.json exit 1 endpoints [2, 4] ok False
benzene frames 4 local flags 0 expanded flags 3 same selected maps
alanine frames 14 local flags 0 expanded flags 0 same selected maps
```

The negative control should return 1 inside the test. The wrapper succeeds only if both decisions are correct. The benzene flags identify alternative fits within 0.05 Å of the selected fit. A finite set of starting orientations can miss alternatives.

## Install and inspect a wavefunction

From the source root on Linux or macOS:

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install .
waveledger --help
waveledger inspect validation/water/cc-pvdz-27/water.molden
waveledger cross-verify reviewer/reference.json --require-endpoints --json
```

Use `--require-endpoints` when missing reference pairs should fail the check. Run the examples from the repository root so that relative paths in the included manifests resolve.

### Python example

```python
from waveledger import density_engine

wavefunction = density_engine.load_molden_wavefunction(
    "validation/water/cc-pvdz-27/water.molden"
)
result = density_engine.find_bcp_between(wavefunction, 2, 4)
print(result["ok"], result["endpoints"])  # True [2, 4]
```

Atom indices start at 1. This search starts at the midpoint and refines a local candidate. A failed search alone cannot establish that a saddle has disappeared.

## Run Multiwfn on Linux

Install [Multiwfn](http://sobereva.com/multiwfn/) separately. Set the executable path and use a fresh output directory. The seven native validation suites require a supported Linux x86-64 noGUI build.

```sh
export MULTIWFN_BINARY=/absolute/path/to/Multiwfn_noGUI
waveledger doctor
waveledger run validation/model16.molden --analysis aim --threads 1 --output-dir trial --json > aim.json
python validation/reproduce.py "$PWD/results"
```

| Tested release | SHA-256 of the Linux noGUI executable |
| --- | --- |
| 2026.12.11 | `d2647db4cc1339f622dde11e2c72428f81a1a41101eb48b794cf15777db9ea28` |
| 2026.12.3 | `8f12724dc702fa3fcd33f30514614dfef7933899303656af5ade3dab953eb628` |

## Choose a workflow

| Question | Entry points | Evidence |
| --- | --- | --- |
| Which atoms correspond after reordering? | `correspond`, `series` | [Series plans](docs/series.md) and [trajectory examples](reviewer/trajectory.py) |
| Is a saddle present in the supplied density? | `topology-audit`, `cross-verify` | [Water-dimer reference](validation/water/reference.json) |
| Which descriptors can I calculate? | `run`, `alie`, `bond-metrics`, `igmh`, `iri`, `bdd` | [Workflow guide](docs/verification.md). Some workflows require additional engines. |
| Can I reuse a result? | `batch`, `verify`, `replay`, `waveledger-audit` | [Artifact and replay checks](docs/design.md) |

Use `waveledger COMMAND --help` for arguments. Only replay manifests from trusted sources. For method citations run `waveledger cite`. Optional extras are `python -m pip install ".[cli]"` for Typer and `python -m pip install ".[mcp]"` for FastMCP.

## Versions and reproducibility

- **v0.4.1** corrects radial normalization of ORCA spherical g functions. Recompute affected fields, including carbon def2-QZVP results. See [numerical changes](CHANGELOG.md).
- **Archived source**. The named [release attachment](https://github.com/yyttrcchj/WaveLedger/releases/download/v0.4.1/WaveLedger-0.4.1-source.zip) and [Zenodo archive](https://doi.org/10.5281/zenodo.25585053) are identical. Their ZIP SHA-256 is `1eaa4143abf5880d487c9c57b6da87f2056000d4f547fe68c397446cebfacd20`. GitHub's automatic source downloads may use other ZIP metadata.
- **Integrity**. Run `sha256sum -c SHA256SUMS` at the extracted root, or `shasum -a 256 -c SHA256SUMS` on macOS. The archived supplementary JSON inventory retained eight outdated records. The top-level checksums cover all 163 listed files. The [corrected module inventory](docs/validation-core.json) and `python scripts/core_manifest.py` are available on main.
- **Historical measurements**. The [53-task decision record](validation/decisions-11.json) identifies its own software version. See [benchmark scope](benchmark/README.md) before comparing results.

For development, install `python -m pip install ".[dev]"` and run `python -m pytest -q`. Some integration tests require external inputs. See the [fixture guide](verification/README.md).

## Cite WaveLedger

Cite [WaveLedger v0.4.1](https://doi.org/10.5281/zenodo.25585053) and the software and methods used in your calculation. [CITATION.cff](CITATION.cff) lists the authors. WaveLedger is distributed under the [MIT License](LICENSE). Multiwfn and other external programs retain their own licences.
