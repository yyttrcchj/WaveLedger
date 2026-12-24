# WaveLedger

WaveLedger is a guardrailed, reproducible Python execution, verification, and post-processing framework for [Multiwfn](http://sobereva.com/multiwfn/) real-space wavefunction analysis across single-point workflows, coordinate series, and parallel batch campaigns.

The core package requires **Python 3.10+** and has **zero mandatory third-party dependencies** (`dependencies = []` in `pyproject.toml`). All execution drivers, parsers, symmetry/chirality-aware atom correspondence solvers, QTAIM topology & catastrophe audits, independent Gaussian AO real-space density cross-verifiers, and two-level `(W, T)` parallel batch schedulers are implemented in the Python standard library.

## Tested Multiwfn Releases

WaveLedger natively supports both verified Linux x86-64 noGUI Multiwfn releases via explicit `PromptProfile` definitions:

| Multiwfn Release | Pinned Linux x86-64 noGUI SHA-256 |
|---|---|
| `2026.12.11` | `d2647db4cc1339f622dde11e2c72428f81a1a41101eb48b794cf15777db9ea28` |
| `2026.12.3` | `8f12724dc702fa3fcd33f30514614dfef7933899303656af5ade3dab953eb628` |

Other releases or custom builds are rejected fail-closed unless explicitly permitted with `--allow-untested-version` / `--allow-custom-binary` (which is recorded transparently in the provenance manifest).

## Distribution Archive Layout

```text
WaveLedger/
├── waveledger/             # Core Python package (pure standard library)
│   ├── _pty.py             # Unified POSIX PTY driver, auto RLIMIT_STACK guard & multi-version PromptProfile registry
│   ├── runner.py           # Prompt-gated executor (ADCH, Hirshfeld, CM5, AIM [incl. exhaustive NNA mode], ESP)
│   ├── parsers.py          # Defensive parsers (ADCH/population, AIM/CPprop/bpcp, ESP)
│   ├── guardrails.py       # Wavefunction & upstream provenance validator (ORCA/Gaussian/PySCF v1 & v2)
│   ├── provenance.py       # Schema-1.0 manifest writer, verifier, and method citations
│   ├── correspondence.py   # Dual-mode SO(3)-Hungarian + WL symmetry/chirality atom correspondence
│   ├── topology.py         # QTAIM Layer 1 stationarity, Layer 2 Poincare-Hopf/NNA, Layer 3 catastrophe tracker
│   ├── density_engine.py   # Pure-stdlib Gaussian AO density/Hessian/NR-BCP/RK4-path cross-verifier
│   ├── batch.py            # Two-level (W, T) ProcessPoolExecutor scheduler + verified content-addressed resume
│   ├── series.py           # Distance, angle, dihedral, and scalar-coordinate series auditor
│   ├── audit.py            # Manifest replay, field-wise compare, pair tracking, charge panels
│   ├── alie.py             # Average local ionization energy (ALIE) surface driver
│   ├── bond_metrics.py     # Closed-shell & open-shell (4-block) Mayer, Wiberg, and Laplacian bond orders
│   ├── igmh.py             # Finite-molecule IGMH and IRI weak-interaction drivers
│   ├── reactivity.py       # ORCA + Multiwfn CDFT bond dual descriptor (BDD) workflow
│   ├── backends.py         # Read-only HPC backend discovery and workdir lock planning
│   ├── cli.py              # CLI entrypoint (argparse fallback + optional Typer)
│   └── mcp_server.py       # Optional FastMCP adapter (waveledger-mcp / waveledger mcp)
├── tests/                  # Automated unit and integration test suite (pytest)
├── validation/             # Public benchmark suites, water-dimer fixtures, and reproduce.py
├── benchmark/              # Reproducibility benchmark utilities
├── verification/           # Header fixtures and verification helpers
├── docs/                   # User guide, design notes, series schema, and release scope
├── scripts/                # Helper utilities
├── pyproject.toml          # Build metadata and console scripts (waveledger, waveledger-audit, waveledger-mcp)
├── CITATION.cff            # Citation metadata for WaveLedger 0.4.1
└── LICENSE                 # MIT License
```

## Installation

```bash
python3 -m venv .venv
. .venv/bin/activate
python -m pip install .
```

Optional extras:

- `python -m pip install ".[cli]"` — adds Typer formatting (argparse works without it).
- `python -m pip install ".[mcp]"` — enables the `waveledger-mcp` / `waveledger mcp` FastMCP server.
- `python -m pip install ".[dev]"` — installs `pytest` for running the full test suite.

## Quickstart CLI & Python API

Set `MULTIWFN_BINARY` to your Linux `Multiwfn_noGUI` executable:

```bash
export MULTIWFN_BINARY=/absolute/path/to/Multiwfn_noGUI
waveledger doctor
```

| Command | Purpose |
|---|---|
| `waveledger inspect FILE` | Inspect wavefunction metadata and upstream provenance without running Multiwfn |
| `waveledger run FILE --analysis aim\|esp\|adch\|hirshfeld\|cm5` | Prompt-gated execution with cryptographic manifest persistence |
| `waveledger alie FILE` | Average local ionization energy surface extrema |
| `waveledger bond-metrics FILE` | Closed-shell and open-shell (alpha/beta/total/mixed) Mayer, Wiberg, and LBO bond orders |
| `waveledger igmh FILE --fragments '[[1,2],[3,4]]'` / `waveledger iri FILE` | Finite-molecule weak-interaction cube & scatter analyses |
| `waveledger correspond FILE_A FILE_B` | Mode A global SO(3) symmetry/chirality atom correspondence (or `--path-json` for Mode B) |
| `waveledger topology-audit MANIFEST` | QTAIM stationarity, Poincare-Hopf completeness, NNA recognition, and Layer 3 catastrophe tracking |
| `waveledger cross-verify MANIFEST` | Independent pure-stdlib Gaussian AO dual-engine verification of Multiwfn AIM BCPs |
| `waveledger batch PLAN.json --workers W --threads T --resume --omp-stacksize 512M` | Two-level `(W, T)` parallel batch execution with verified content-addressed resume |
| `waveledger series PLAN.json RECORDS.json` | Distance, angle, dihedral, or 1D scalar-coordinate series verification |
| `waveledger verify MANIFEST` / `waveledger replay MANIFEST --output-dir DIR` | Manifest integrity verification and full task replay |
| `waveledger cite [--analysis all\|aim\|...]` | Print mandatory Multiwfn and method-specific bibliographic citations |
| `waveledger mcp` / `waveledger-mcp` | Launch the optional FastMCP server |
| `waveledger-audit compare\|replay\|track\|charges\|series` | Dedicated physical-field audit CLI |

### Minimal Python API Example

```python
from waveledger import correspondence, density_engine, runner, topology

# 1. Run prompt-gated QTAIM analysis with bond-path export
res = runner.execute("water.molden", "aim", {"export_bpcp": True}, threads=2)

# 2. Audit Layer 1 stationarity, Layer 2 Poincare-Hopf completeness & Cremer-Kraka regimes
audit = topology.audit_topology_completeness(res["summary"])

# 3. Independently evaluate rho, Hessian, and RK4 bond paths in pure Python stdlib
wfn = density_engine.load_molden_wavefunction("water.molden")
bcp = density_engine.find_bcp_between(wfn, 2, 4)
```

## Verification & Public Benchmark Reproduction

Run the automated test suite (no Multiwfn binary required for unit tests):

```bash
python -m pytest -q
```

Reproduce the seven public validation suites on Linux with a pinned Multiwfn executable:

```bash
export MULTIWFN_BINARY=/absolute/path/to/Multiwfn_noGUI
python validation/reproduce.py "$PWD/results"
```

See [docs/verification.md](docs/verification.md), [docs/series.md](docs/series.md), [docs/design.md](docs/design.md), and [validation/README.md](validation/README.md) for detailed schemas and protocols.

## Citation and License

WaveLedger 0.4.1 is distributed under the [MIT License](LICENSE). Multiwfn and external quantum-chemistry engines (ORCA, Gaussian, xTB, PySCF) are obtained separately.

If you use WaveLedger in published research, cite WaveLedger (see [CITATION.cff](CITATION.cff)) together with the primary Multiwfn papers ([Lu & Chen, 2012](https://doi.org/10.1002/jcc.22885); [Lu, 2024](https://doi.org/10.1063/5.0216272)) and the method-specific references reported by `waveledger cite`.

## Reproduce the v0.4.1 checks

Run from the extracted source root with Python 3.10 or later. No external executable is needed for these two examples.

```sh
python reviewer/run.py
python reviewer/trajectory.py
```

Compare stdout with reviewer/expected.txt and reviewer/trajectory-expected.txt. The first example reads the included water-dimer Molden file. It recovers endpoints 2 and 4 and checks exit codes 0 for the reference and 1 for a deliberately incorrect assignment. Use `cross-verify --require-endpoints` to require a reference pair. The second reads benzene and alanine XYZ histories. With `track_path_correspondence(..., tau_margin=0.05, audit_multistart=True)`, three benzene steps and no alanine steps are flagged. The chosen maps are unchanged. A finite set of initial orientations can miss alternative fits.

**Numerical change.** Re-evaluate fields obtained from ORCA orca_2mkl exports with spherical g functions. Version 0.4.1 normalizes each radial contraction by its analytic self-overlap. The earlier fixed angular scaling underestimated carbon def2-QZVP g amplitudes by a factor of approximately √3. The regression in tests/test_density_engine.py checks radial normalization at two export scales. Historical benchmark records retain their original software versions.

## Checking source integrity

For the original v0.4.1 archive use the top-level `SHA256SUMS` from its extracted root. The supplementary 21-module JSON inventory shipped in that archive retained eight stale entries from v0.4.0. Its aggregate digest does not identify v0.4.1. The repository now provides a corrected [source inventory](docs/validation-core.json).

Run `python scripts/core_manifest.py` to check this checkout. After reviewing intentional changes, run `python scripts/core_manifest.py --write` and update the distribution checksums. The inventory covers direct `waveledger/*.py` files, excluding AppleDouble metadata and bytecode. The aggregate is SHA-256 of sorted UTF-8 lines, each containing the repository-relative POSIX path, one space, the lowercase SHA-256 of the file bytes and LF. This definition applies to the regenerated inventory. Historical benchmark snapshots may have a different scope.
