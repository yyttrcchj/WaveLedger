# Public test inputs and expected results

The examples use Multiwfn 2026.12.11 Linux noGUI. Run `python validation/reproduce.py NEW_DIRECTORY` from an installed source distribution with `MULTIWFN_BINARY` set as in the [installation guide](../README.md). Each suite retains raw files and writes a report. The master `summary.json` records the binary digest, platform, Python version, elapsed times and output sizes. Output directories must be new. Paths inside locally generated manifests identify files on that machine.

| Suite | Scientific or software question | Reference |
|---|---|---|
| `gaussian` | Are two analytic midpoints and final charges recovered? Does the series reject exchanged rows? | `expected.json`, `observed-11.json`, independent `reference_series.py` |
| `h3-stdin` | Do direct native menu inputs produce the same nine decisions as the series reader? | Supplied synthetic H₃ data, net charge +1 e |
| `ordinal` | Does the same local CP number still denote atoms 3–4 after the separation changes and the model is rotated? | `results/ordinal.json`, analytic isolated-pair density |
| `curvature-stdin` | Does the native export show the predicted midpoint type for each of four separations? | `results/curvature-stdin.json` |
| `curvature-pty` | Can the production runner finish when the survey contains no bond critical point? | `results/curvature-pty.json` |
| `water-field` | Do native positions, densities, Laplacians, curvatures and endpoint labels match an independent atomic-orbital implementation? | `water/reference.json`, `results/water-field.json` |
| `water-series` | Does the planned hydrogen bond survive a real atom reordering and do the fragment charges agree? | `results/water-series.json`, nine structures and seven controls |

## Wavefunctions

`generate.py` generates the symmetric two-centre models and synthetic angle fixtures. For two normalized primitive Gaussians of exponent one at ±R/2 bohr, S = exp(−R²/2), c = [2(1 + S)]⁻¹ᐟ², and midpoint ρ = 8c²(2/π)³ᐟ² S. Its transverse Hessian eigenvalues are −4ρ and the axial value is (2R² − 4)ρ. The synthetic upstream logs exercise file handling. These prescribed densities carry no self-consistent energies. `ordinal_control.py` supplies the four-centre densities and the rigid-rotation control.

`water/` contains nine self-consistent closed-shell water dimers. Each monomer has O–H = 0.958 Å and H–O–H = 104.5°. Four O···O separations (2.7, 2.9, 3.2 and 3.5 Å) are calculated with cc-pVDZ and aug-cc-pVDZ. A separate aug-cc-pVDZ calculation reorders the atoms at 3.2 Å. Each subdirectory includes `water.chk`, `water.molden`, `producer.json` and `conversion.sha256`. The atomic-orbital reference locates the density saddle and integrates both gradient paths with all nuclei eligible as endpoints. The PySCF checkpoint permits inspection of the original orbital coefficients and occupations.

With PySCF 2.13.1, NumPy 2.3.4 and SciPy 1.16.0 on Linux, run the following from the source root in the appropriate Python environment. These optional commands reconstruct the field from the shipped checkpoints and regenerate the electronic structures from the coordinates. Fresh SCF runs can yield different orbital signs, rounding or binary serialization. Compare energies, densities and endpoints within the documented tolerances.

```bash
python validation/water_checkpoint.py validation/water checkpoint-check
python validation/water_reference.py regenerated-water
# Use the environment with the installed WaveLedger CLI for this next command.
python validation/water_native.py regenerated-water regenerated-native
```

## Optional comparison with pyMultiwfn

Install pyMultiwfn from [revision 6e39a7d](https://github.com/szczypinski-group/pyMultiwfn/tree/6e39a7d73b5d59db91afb909b9f271ea0f458dd1) in an environment with the WaveLedger CLI on PATH. `python validation/cache_control.py same-name-results` submits the 2.7 and 3.5 Å cc-pVDZ files, both named `water.molden`, in both orders. It compares each six-atom ADCH vector with an independent direct-stdin reference and also checks the stored input path. Shared cache, disabled cache and isolated output directories are all tested. The outcome applies to this revision and directory layout.

## Molecular study records

`decisions-11.json` records the 53 expected decisions, seven row-control scenarios and 16 same-basename requests from the separate molecular study. `python validation/summarize.py` tabulates those results without requiring a native executable. Expected rejections, API errors and a forced timeout are distinct from numerical checks. The associated molecular inputs have [separate access terms](../docs/release-scope.md). The Gaussian and PySCF examples above can be redistributed with the software.

### Version scope

The `version` in `decisions-11.json` is 0.3.0, the version used to record those decisions. Keep this identifier with the original results. The [v0.4.1 examples](../README.md) check endpoint recovery and alternative orientations using the current release. For ORCA exports with spherical g functions, read the [normalization correction](../CHANGELOG.md) before reusing numerical fields.
