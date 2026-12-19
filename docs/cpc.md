# WaveLedger 0.2.0 user guide

Install the package from the [source root](../README.md) on Linux. Use a new working directory for each example. Test with the 2026.12.3 or 2026.12.11 noGUI executable. Other builds may have different prompts.

## First run

```bash
export MULTIWFN_BINARY=/absolute/path/to/Multiwfn_noGUI
python validation/check.py demo
```

Use a fresh output directory. The script checks two prescribed analytic wavefunctions, reruns both AIM analyses, tracks the same atom pair across the two files, compares three charge models and verifies that a mixed-input charge panel fails. Inspect `demo/summary.json` and compare it with `validation/observed-11.json` or `validation/observed-3.json`. The raw local records in `demo` contain absolute paths. Keep them at their original locations for replay.

For a single task, run the following from the source root.

```bash
waveledger run validation/model16.molden --analysis aim --threads 1 --output-dir trial --json > aim.json
waveledger-audit replay trial/aim-*/manifest.json --output-dir repeat
```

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


## Series verification

Follow the [plan schema](series.md) for angular series. See the [data dictionary](../validation/README.md) for runnable tests and the archived decision records. The optional reactivity and site planning modules use paths relative to the current user's home directory by default. Check site settings before use.
