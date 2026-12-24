# Research drivers

These scripts use author-supplied study inputs. See [release scope](../docs/release-scope.md) for access limits and [validation](../validation/README.md) for the public test and decision tables. The v1 generator and runner support historical studies. Use the v2 runner for the 53-task protocol.

## Reproduce or inspect

Run `python validation/summarize.py` from the source root to inspect the [recorded outcomes](../validation/decisions-11.json). The version field identifies the historical run. The current software release is [v0.4.1](https://github.com/yyttrcchj/WaveLedger/releases/tag/v0.4.1).

The v2 runner needs a task definition, its matching fixtures and a Linux Multiwfn executable. A source checkout alone does not include the complete study environment. Inspect the arguments with `python benchmark/v2/run_benchmark_v2.py --help`. For standalone examples use the [quick start](../README.md).
