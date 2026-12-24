"""Compare two completed validation_study directories on their original host."""
import json
from pathlib import Path
import sys

from waveledger.audit import compare, read


def load_case(folder, key):
    output = json.loads((folder / (key + ".json")).read_text())
    return read(output["manifest_path"])


def main():
    old, new = map(Path, sys.argv[1:])
    report = {}
    for case in ("linear", "bent", "iodine"):
        for method in ("adch", "hirshfeld", "cm5", "aim", "esp"):
            key = case + "_" + method
            report[key] = compare(load_case(old, key), load_case(new, key))
    print(json.dumps(report, allow_nan=False))
    return 0 if all(item["ok"] for item in report.values()) else 1


if __name__ == "__main__":
    raise SystemExit(main())
