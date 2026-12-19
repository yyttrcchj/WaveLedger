# Checking an angle or distance series

Run `waveledger-audit series plan.json records.json > report.json` on Linux. The command verifies existing local manifests, including their referenced files and binary. It does not run new calculations. Keep those files at their recorded locations.

Define the row identifiers, target angles (degrees) or distances (ångströms), atom labels and mappings before analysis. Populate digests from the trusted upstream files after optimization. Keep the plan separately. Inferring expectations from the results being checked defeats the row check.

This schema example uses four atoms. Replace the digest placeholders and extend the rows. The settings hash is for standard one-thread runs.

```json
{
  "elements": ["C","O","Br","Br"],
  "methods": ["aim","adch","cm5","hirshfeld"],
  "angle": [1,2,3], "tolerance": 0.1,
  "pairs": [[2,3],[3,4]], "fragment": [3,4],
  "parameters": {"claim_use":"quantitative"}, "threads": 1,
  "binary_sha256": "<binary>",
  "settings_sha256": "66f7870716889bc17ca032ef8f3245deddd5e49d08a356d352211cff3f6ff8b9",
  "rows": [
    {"id":"p1","target":120,"indices":[1,2,3,4],
     "input_sha256":"<Molden>",
     "evidence":{"upstream_log":"<log>","conversion":"<conversion.sha256>"}}
  ]
}
```

Records use absolute paths or paths relative to the records file. The outer object binds the record set to the SHA-256 of the exact plan bytes. Changing any plan field, including whitespace, requires a new record file.

```json
{"plan_sha256":"<SHA-256 of plan.json>",
 "records":[{"id":"p1","manifests":["aim/manifest.json","adch/manifest.json",
                                   "cm5/manifest.json","hirshfeld/manifest.json"]}]}
```

Use the same parameters and upstream files for all four tasks. For example, run each method with `--params '{"claim_use":"quantitative"}' --threads 1 --upstream-log orca.out --conversion conversion.sha256`. The ORCA log must supply a matching geometry. An ORCA Opt or OptTS log must also contain the explicit `THE OPTIMIZATION HAS CONVERGED` marker. Normal termination alone is insufficient. The command repeats geometry, convergence and conversion checks and measures the planned coordinate and pair distances from the wavefunction.

All labels are one-based. Entry i of indices gives the file atom corresponding to canonical atom i. The user supplies this permutation for each row, including identical elements. A bijective, element-preserving but scientifically wrong assignment can pass. Each input digest must be unique. File order is immaterial. Invalid tasks, unplanned IDs, missing or duplicate slots and unresolved contacts give a nonzero exit status. A missing endpoint assignment on any exported bond critical point leaves uniqueness unresolved. Absence applies only to the export. This test cannot infer branch continuity or authenticate a modified manifest. Numerical replay is a separate operation.

## Public end-to-end example

For a historical list-only records file, explicitly create a new JSON object with `plan_sha256` set to the SHA-256 of the plan bytes and `records` set to the original list. Place it alongside the original records to retain relative paths. Preserve the original plan and list separately. A later binding documents the pairing at migration time and provides no evidence about when the plan was first chosen.

`python validation/check.py demo` also runs a two-row H3 angular series through four native analyses per row. The occupied H1–H2 orbital is identical to model16, while H3 changes the target angle to 90° or 120°. The logs are clearly labelled synthetic parser fixtures. They test the software, not an electronic-structure calculation.

The driver checks the original and reversed record order and rejects swapped complete jobs, duplication, omission, a missing task, exchanged upstream logs, a changed plan and an unconverged optimization. `validation/reference_series.py` independently repeats the identity, plan-binding, geometry, settings, evidence and charge-sum checks without importing WaveLedger. Both implementations must agree on every control. Run only `python validation/series-check.py OUTPUT` to exercise this example separately.

## Self-consistent water series

`python validation/water_series.py validation/water water-run` runs nine rows from a declared design and seven controls. Use `distance: [1,4]` in place of `angle` for an O···O separation in ångströms. Tolerance has the units of the chosen coordinate. Each row may specify an `upstream_model` with `format`, `method` and `basis`. For the water case these are `pyscf`, `RHF` and the planned basis. The program reads the producer record and verifies the checkpoint and Molden digests, termination and geometry. At 3.2 Å the reordered input uses canonical-to-file indices `[4,6,5,1,3,2]` for this particular involution. Canonical contact H2···O4 is local pair 1–6. The independent atomic-orbital reference verifies both endpoints. A series result describes each exported topology at the sampled coordinates. It does not assign a unique continuation of a branch through a bifurcation.
