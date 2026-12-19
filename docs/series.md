# Checking an angular series

Run `waveledger-audit series plan.json records.json > report.json` on Linux. The command verifies existing local manifests, including their referenced files and binary. It does not run new calculations. Keep those files at their recorded locations.

Define the row identifiers, target angles (degrees), atom labels and mappings before analysis. Populate digests from the trusted upstream files after optimization. Keep the plan separately. Inferring expectations from the results being checked defeats the row check.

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

Records use absolute paths or paths relative to the records file.

```json
[{"id":"p1","manifests":["aim/manifest.json","adch/manifest.json",
                         "cm5/manifest.json","hirshfeld/manifest.json"]}]
```

Use the same parameters and upstream files for all four tasks. For example, run each method with `--params '{"claim_use":"quantitative"}' --threads 1 --upstream-log orca.out --conversion conversion.sha256`. The ORCA log must supply a matching geometry. Check optimization convergence independently. The command repeats geometry and conversion checks and measures the angle and distances from the wavefunction.

All labels are one-based. Entry i of indices gives the file atom corresponding to canonical atom i. The user supplies this permutation for each row, including identical elements. A bijective, element-preserving but scientifically wrong assignment can pass. Each input digest must be unique. File order is immaterial. Invalid tasks, unplanned IDs, missing or duplicate slots and unresolved contacts give a nonzero exit status. A missing endpoint assignment on any exported bond critical point leaves uniqueness unresolved. Absence applies only to the export. This test cannot infer branch continuity or authenticate a modified manifest. Numerical replay is a separate operation.
