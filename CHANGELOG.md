# WaveLedger changes

## Main branch since v0.4.1

The 21 Python modules match the archived release. The [corrected source inventory](docs/validation-core.json) covers direct Python modules under waveledger/ and excludes bytecode and AppleDouble metadata. Its SHA-256 hashes sorted UTF-8 lines containing a relative POSIX path, one space, the lowercase file digest and LF. After reviewing intended module changes run `python scripts/core_manifest.py --write`, regenerate SHA256SUMS and run the tests. The archived source remains unchanged.

## [v0.4.1](https://github.com/yyttrcchj/WaveLedger/releases/tag/v0.4.1)

- Normalize ORCA orca_2mkl radial contractions by analytic self-overlap. Earlier versions underestimated carbon def2-QZVP spherical g amplitudes by approximately √3.
- Require reference endpoints on request with `cross-verify --require-endpoints`. Detect duplicate and unmapped pairs.
- Flag competing fitted assignments with `audit_multistart=True` in `track_path_correspondence` while retaining the chosen map.
- Include water-dimer controls and two geometry histories with expected output.

## [v0.4.0](https://github.com/yyttrcchj/WaveLedger/releases/tag/v0.4.0)

Added an independent Gaussian orbital evaluator and molecular benchmark archives. Use this release for historical replays, observing the normalization correction above.

## [v0.3.0](https://github.com/yyttrcchj/WaveLedger/releases/tag/v0.3.0)

Unified the Python and command-line namespace under `waveledger`. The published decision table preserves the version that produced it.
