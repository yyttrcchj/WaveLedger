# WaveLedger validation data, version 0.2.0

WaveLedger contributors, 2026. These materials are included in the software archive and covered by its MIT license. Cite the versioned software record and identify the validation directory. Files are UTF-8. All tests here use one native thread per process on Linux.

## Reproducible analytic test

Install WaveLedger 0.2.0 and set MULTIWFN_BINARY to a local Multiwfn noGUI executable. From the source root run `python validation/check.py demo`. From the separate data archive run `python check.py demo`. The command returns zero only when all checks pass. The two files model16.molden and model20.molden were generated with generate.py. Running the generator replaces those inputs in place. No electronic-structure program was used to construct them.

Each H centre has one normalized primitive (exponent 1 in atomic units) on the z axis at ±R/2 for R = 1.6 or 2.0 bohr. The occupied symmetric combination has coefficient c = [2(1 + S)]^(-1/2) on each centre with S = exp(−R²/2). The antisymmetric combination is empty. The orbital energies are placeholders. This is an analytic density test. It has no self-consistent energy or method assignment.

At the midpoint, ρ = 8c²(2/π)^(3/2) S and ∇²ρ = (2R² − 12)ρ in atomic units. Symmetry and charge neutrality give zero normalized charge on each H. expected.json contains analytic values and input hashes. observed-3.json and observed-11.json contain selected CLI outputs from the 0.2.0 wheel with Multiwfn 2026.12.3 and 2026.12.11. The driver checks a unique (3,−1) critical point on atoms 1 and 2 within 10⁻⁴ bohr of the origin. Absolute tolerances are 10⁻⁷ for density, 10⁻⁶ for its Laplacian and 10⁻⁷ e for each final charge. The driver also checks two numerical replays, charge panels and rejection of deliberately mixed inputs. The two observed files agree byte for byte.

## Study decision tables

decisions-3.json and decisions-11.json describe the experiments at the revision in each file (0.2.0.dev1). Each native build has the following records.

- `decisions` contains 53 task IDs, categories, analyses, expected and observed status, pass flag, execution and silent-error indicators where recorded, and elapsed seconds. Expected rejections, API errors and a forced timeout count as successful tests when their recorded outcomes agree.
- `sequence` reports acceptance and elapsed seconds for the 12-row control, reversed order, swapped jobs, duplication, omission, swapped logs and invalid atom mapping. The script checks identifiers and file hashes. WaveLedger also checks mapping and geometry. True denotes acceptance of the series.
- `order` contains 16 ADCH requests with two same-named inputs. Order 0 starts with the linear geometry and order 1 starts with the bent geometry. Stage 0 is the first request. pyMultiwfn 2.1.0 (6e39a7d73b5d59db91afb909b9f271ea0f458dd1) uses a shared cache, disabled cache (nocache) or isolated directories. wl denotes WaveLedger. jobs counts entries in the submitted job list for pyMultiwfn and successful single tasks for WaveLedger. current checks the stored input path and correct compares the final vector with direct native execution. seconds measures wall time and bytes_delta measures net directory growth. These are single observations.

These tables document software behavior. The [study restrictions](https://github.com/yyttrcchj/WaveLedger/blob/v0.2.0/docs/release-scope.md) cover the underlying molecular inputs. Only the analytic test is independently runnable from this directory.
Run `python validation/summarize.py` from the source root to tabulate the task outcomes, accepted sequence controls and second-request results without installing a native executable.
