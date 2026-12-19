# WaveLedger 0.2.0 release scope

The release includes the MIT software, the [public validation materials](../validation/README.md) and tests. The release removes historical distribution files, vendor examples, site-specific paths and legacy research outputs from the current source snapshot. Use the appropriate historical tag when auditing an older version. Notes in docs/release-notes-v0.1.* and docs/design.md describe earlier work.

The public decision tables contain outcomes and timings. The ORCA academic agreement imposes conditions on redistribution of generated data and databases (sections 1 and 3). Wavefunctions, calculation logs, conversion records and study reference tables are held separately. The MIT license grants no rights in third-party software or restricted inputs.

The optional study runners require the corresponding inputs and fixtures. Authorized users of a prepared research workspace can run `python benchmark/v2/run_benchmark_v2.py --tasks review/tasks.json --binary "$MULTIWFN_BINARY" --output-dir results`. The historical task builders depend on original calculation directories. They are unnecessary for the public analytic test. Use `python validation/check.py demo` from the release root for that test.
