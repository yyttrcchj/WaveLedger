"""Check or regenerate the source-only integrity record, using Python 3.10+."""
import argparse
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
MANIFEST = ROOT / "docs/validation-core.json"


def snapshot(root):
    records = []
    for path in sorted((root / "waveledger").glob("*.py")):
        if path.name.startswith("._"):
            continue
        data = path.read_bytes()
        records.append({"path": path.relative_to(root).as_posix(),
                        "sha256": hashlib.sha256(data).hexdigest(), "bytes": len(data)})
    if not records:
        raise ValueError(f"No core modules found under {root}")
    payload = "".join(f"{r['path']} {r['sha256']}\n" for r in records).encode("utf-8")
    return {"files": records, "tree_sha256": hashlib.sha256(payload).hexdigest()}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="update the working tree manifest")
    args = parser.parse_args()
    current = snapshot(ROOT)
    if args.write:
        MANIFEST.write_bytes((json.dumps(current, indent=2) + "\n").encode())
    if json.loads(MANIFEST.read_bytes()) != current:
        raise SystemExit("Core manifest mismatch. Review module changes before using --write.")
    print(len(current["files"]), "modules", current["tree_sha256"])


if __name__ == "__main__":
    main()
