# Deterministic benchmark v2

For the 0.2.0.dev0 snapshot, see [the current protocol](../../docs/cpc.md). The verified runs on 2026.12.3 and 2026.12.11 each passed 53 decisions and 160 reference fields. Of these fields, 102 describe quantities or coordinates and 58 describe identity or classification. The counts and timing below document the older 0.1-series release. Its archived results directory is not part of the 0.2 development source package.

This benchmark measures deterministic software behavior only. It does not call an LLM, use a network API, or evaluate autonomous-agent performance.

## Contents

- `tasks.json`: 53 deterministic tasks over small-molecule fixtures (30 numerical tasks and 23 rejection/disclosure/error/watchdog controls).
- `generate_tasks.py`: task-generation utility; full regeneration additionally requires the authors' native case evidence, which is not distributed.
- `run_benchmark_v2.py`: deterministic runner using the public Python API.
- `fixtures/`: small test inputs and native-output fixtures.
- `results/release-20261206T1030Z/`: frozen manifest, raw result records and summary from the complete evidence workspace.

Raw per-task run directories, private calculation paths and model-experiment materials are intentionally excluded.

## Historical result from 6 December

- 53/53 tasks passed.
- 160/160 reference fields matched.
- 18/18 expected rejections behaved correctly.
- Zero silent errors; 31 native executions.
- 124.160525 seconds total operational time.
- Zero LLM calls.

Manifest SHA256: `5228c26c0327811ff3116f0b6e15c3b4d45e926d77a9595efe62c5a8bdf36568`.

These are engineering conformance results, not measurements of chemical accuracy or model ability.

## Reproduce

The software-only repository does not include the large C1–C4 wavefunctions and accepted per-task native evidence needed to regenerate or rerun all 53 tasks. Those files remain in the authors' separate evidence archive. The frozen results and their original paths are retained as run provenance; original workspace paths in metadata or engine logs do not imply that the referenced files are distributed. To rerun the complete benchmark, supply the original evidence in the paths recorded by the manifest or adapt the runner to an equivalent verified evidence tree.

With the wrapper installed, the required native executable, and the complete evidence tree available:

```bash
# Optional only when the complete native case evidence is available:
# python benchmark/v2/generate_tasks.py
python benchmark/v2/run_benchmark_v2.py \
  --threads 1 --timeout 600 \
  --output-dir benchmark/v2/results/my-run
```

Do not reuse old results after changing source, native binary or fixtures. The run manifest records source, bytecode, binary, runner, task and input hashes. A failed check or source drift produces a nonzero exit status.
