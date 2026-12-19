"""Summarize the public decision tables without a native installation."""
from collections import Counter
import json
from pathlib import Path

root = Path(__file__).resolve().parent
for suffix in ("3", "11"):
    data = json.loads((root / f"decisions-{suffix}.json").read_text())
    rows, seq = data["decisions"], data["sequence"]
    if len({x["id"] for x in rows}) != len(rows):
        raise ValueError("duplicate task ID")
    print(data["native"], sum(r["pass"] for r in rows), "/", len(rows),
          dict(Counter(r["status"] for r in rows)))
    for key in ("script", "waveledger"):
        print(key, "accepted", [name for name, row in seq.items() if row[key]])
    for mode in ("shared", "nocache", "isolated", "wl"):
        second = [r for r in data["order"] if r["stage"] == 1 and r["mode"] == mode]
        if len(second) != 2 or {r["order"] for r in second} != {0, 1}:
            raise ValueError("missing or duplicated order")
        print(mode, "second requests", {k: sum(r[k] for r in second)
              for k in ("jobs", "current", "correct")})
