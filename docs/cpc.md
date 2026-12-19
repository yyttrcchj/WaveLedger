# WaveLedger 0.2.0.dev0

Use Linux with Python 3.10+ and an independently installed Multiwfn noGUI executable. The tests used 2026.12.3 and 2026.12.11. These instructions supersede older release notes for this development snapshot. Run the examples from the unpacked project root in a new working copy.

The [core source inventory](cpc-core.json) lists the byte count and SHA-256 digest of each Python module in the tested wheel. The benchmark records the same inventory for both tested native executables. When verifying these hashes, preserve the files' original line endings.

## Try a small input

```bash
python -m pip install .
export MULTIWFN_BINARY=/path/to/Multiwfn_noGUI
mkdir demo
for method in adch hirshfeld cm5; do
  waveledger run examples/CO.fch --analysis "$method" --threads 1 \
    --output-dir demo/runs --json > "demo/$method.json" || exit 1
done
waveledger-audit charges demo/runs/*/manifest.json --atoms 1 > demo/panel.json
waveledger-audit replay demo/runs/cm5-*/manifest.json --output-dir demo/replay > demo/replay.json
python examples/verify_co_demo.py demo
```

The CO example exercises execution without an upstream log. For 2026.12.11 the normalized CM5 values are +0.13035547 and −0.13035547 e in file order. Each replay check reports the two values, absolute difference and tolerance. Success returns exit status 0. Shell globs here assume an empty demo directory at the outset.

## Interpret results

`waveledger verify` checks recorded files. `waveledger replay` reruns a task. `waveledger-audit replay` verifies the old manifest, reruns the task, verifies the new manifest and compares the selected fields with the same executable. Only replay trusted manifests. They name files and an executable on your machine. A self-contained hash inventory cannot authenticate its author. Retain original inputs, settings, upstream logs and output directories. Old releases may lack required evidence or descriptors. Regenerate those runs using the new CLI.

`waveledger-audit compare OLD NEW` permits a different binary and reports `same_binary`. The input digest, supplied upstream file digests, parameters, thread count and settings must agree. A result outside tolerance produces JSON with `ok=false` and a nonzero exit code. The matching rule requires a unique same-kind point within 0.0001 bohr, without moving the input frame. AIM also requires identical connected atom labels when present. The audit checks the whole point set and does not establish that a client chose the requested ordinal.

| Quantity | Absolute tolerance |
|---|---|
| Charges in file order | 1e-7 e |
| Point coordinates | 1e-4 bohr |
| Density, signed density, G, V, H | 1e-7 in the respective atomic units |
| Laplacian, ELF, LOL | 1e-6 in atomic units or dimensionless |
| ESP and area | 1e-4 kcal/mol and 1e-4 Å² |

`waveledger-audit track 3 11 FIRST SECOND` reports a unique (3,−1) point per AIM manifest for that pair. It checks the ordered elements. The caller must supply consistent atom labels across structures, including equivalent atoms. A missing, ambiguous or incomplete match remains explicit and returns nonzero status. The displayed Hessian eigenvalues and H−(G+V) are diagnostics outside the replay field count.

`waveledger-audit charges A B C --atoms 11 12` takes one ADCH, one Hirshfeld and one CM5 manifest for the same wavefunction and computational settings. It sums the specified atoms, reports the spread and flags strictly opposite signs, including tiny values near zero. Interpret magnitudes and numerical precision separately. ALIE, bond metrics, IGMH and IRI use specialized commands. They are outside the numerical replay interface.

## Reproduce the study with the separate input archives

Extract `review_base.tgz` and `review_inputs.tgz` here to populate `calculations/`. These private archives contain the original Molden files, logs and conversion records. They omit GBW files. The source digest then remains a recorded value. Without the archives the CO example remains runnable. The frozen benchmark uses reference values in tasks.json. Historical derivation paths and the original source binaries are not needed to run it.

```bash
export PYTHONDONTWRITEBYTECODE=1
python -m pytest -q
for tag in 3 11; do
  export MULTIWFN_BINARY="/path/to/2026.12.$tag/Multiwfn_noGUI"
  python benchmark/v2/run_benchmark_v2.py --threads 1 \
    --binary "$MULTIWFN_BINARY" --output-dir "$PWD/b$tag" || exit 1
  python scripts/cpc_study.py "study$tag" || exit 1
  python scripts/native_control.py "study$tag" "direct$tag" || exit 1
done
python scripts/cpc_compare.py study3 study11 > cross.json
```

For the full automated test suite install `python -m pip install '.[dev]'` first. Run each study with a fresh output name. The direct control uses stdin and a separate table reader. Expected results are 53/53 decisions per binary, 15 verified replays per binary, 15 cross-build comparisons covering 1,218 fields, and nine 12-atom tables per binary for the direct control. The three-case control is specific to ORCA Molden files with `[Atoms] AU`. Treat C8 heavy-atom populations as sensitive to the core treatment.
