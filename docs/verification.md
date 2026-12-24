# WaveLedger user guide

Use the Linux noGUI executable and installation procedure in the [README](../README.md). The complete public study is `python validation/reproduce.py NEW_DIRECTORY`. For a single result and numerical replay, start at the source root with `MULTIWFN_BINARY` exported.

```bash
waveledger run validation/model16.molden --analysis aim --threads 1 --output-dir trial --json > aim.json
waveledger-audit replay trial/aim-*/manifest.json --output-dir repeat
```

## Interpret results

`waveledger verify` checks recorded files. `waveledger replay` reruns a task. `waveledger-audit replay` verifies the old manifest, reruns the task, verifies the new manifest and compares the selected fields with the same executable. Only replay trusted manifests. They name files and an executable on your machine. A self-contained hash inventory cannot authenticate its author. Retain original inputs, settings, upstream logs and output directories. Old releases may lack required evidence or descriptors. Regenerate those runs using the new CLI.

`waveledger-audit compare OLD NEW` reports the executable identity and the numerical agreement for two recorded tasks. For the reference runs the digests must both equal the tested executable. The input digest, supplied upstream file digests, parameters, thread count and settings must agree. A result outside tolerance produces JSON with `ok=false` and a nonzero exit code. The matching rule requires a unique same-kind point within 0.0001 bohr, without moving the input frame. AIM also requires identical connected atom labels when present. The audit checks the whole point set and does not establish that a client chose the requested ordinal.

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

Follow the [plan schema](series.md) for angle and distance series. See the [data dictionary](../validation/README.md) for runnable tests and the archived decision records. The optional reactivity and site planning modules use paths relative to the current user's home directory by default. Check site settings before use.

## Check endpoint identity without a native installation

From the source root run `python -m waveledger cross-verify reviewer/reference.json --require-endpoints --json`. The example reads the bundled water dimer and traces a path between atoms 2 and 4. Substitute `reviewer/wrong-pair.json` to test rejection. See the [expected exit codes](../reviewer/expected.txt). When comparing trajectories, use `python reviewer/trajectory.py` to inspect how a multistart warning can change while the selected mapping stays fixed.
