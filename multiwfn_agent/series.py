"""Verify an angular series against an independent plan of trusted inputs."""
from collections import defaultdict
import json
import math
from pathlib import Path

from .audit import CHARGES, charge_panel, evidence_hashes, pair_row, read
from .guardrails import inspect_wavefunction


def indices(values, n, size=None):
    if (not isinstance(values, list) or not values or (size and len(values) != size)
            or any(type(i) is not int or not 1 <= i <= n for i in values)
            or len(set(values)) != len(values)):
        raise ValueError("expected distinct 1-based atom indices")
    return [i - 1 for i in values]


def geometry(plan, row, metadata):
    elements = plan["elements"]
    n = len(elements)
    order = indices(row["indices"], n, n)
    if len(metadata["elements"]) != n or [metadata["elements"][i] for i in order] != elements:
        raise ValueError("incompatible atom mapping")
    scale = {"angstrom": 1., "bohr": 0.529177210903}[metadata["coordinates_unit"]]
    flat = metadata["coordinates"]
    if len(flat) != n * 3 or not all(map(math.isfinite, flat)):
        raise ValueError("invalid coordinates")
    xyz = [[scale * v for v in flat[3*i:3*i+3]] for i in order]
    a, b, c = [xyz[i] for i in indices(plan["angle"], n, 3)]
    norm = math.dist(a, b) * math.dist(b, c)
    if not norm:
        raise ValueError("undefined angle")
    cos = sum((x-y)*(z-y) for x, y, z in zip(a, b, c)) / norm
    angle = math.degrees(math.acos(max(-1., min(1., cos))))
    target = row["target"]
    if not 0 <= target <= 180 or abs(angle - target) > plan["tolerance"]:
        raise ValueError(f"angle {angle:.6f} outside target tolerance")
    return angle, xyz


def check_row(plan, row, paths):
    tasks = [read(p) for p in paths]
    by_method = {m["task"]["analysis"]: m for m in tasks}
    if set(by_method) != CHARGES | {"aim"} or len(tasks) != 4:
        raise ValueError("expected one AIM, ADCH, CM5 and Hirshfeld result")
    for m in tasks:
        if m["input"]["sha256"] != row["input_sha256"]:
            raise ValueError("wrong wavefunction")
        if evidence_hashes(m) != row["evidence"]:
            raise ValueError("wrong upstream evidence")
        for key in ("threads", "parameters"):
            if m["task"][key] != plan[key]:
                raise ValueError("unexpected " + key)
        if (m["software"]["binary_sha256"] != plan["binary_sha256"]
                or not plan["settings_sha256"] or m["settings_sha256"] != plan["settings_sha256"]):
            raise ValueError("unexpected binary or settings")
        for key in ("input_sha256", "settings_sha256", "binary_sha256", "analysis"):
            expected = {"input_sha256": row["input_sha256"], "analysis": m["task"]["analysis"]}
            if m["result"][key] != (expected[key] if key in expected else plan[key]):
                raise ValueError("inconsistent result " + key)
    aim = by_method["aim"]
    links = aim["upstream_files"]
    md = inspect_wavefunction(aim["input"]["path"], upstream_log=links["upstream_log"]["path"],
                              conversion=links["conversion"]["path"])
    if (not md["ok"] or md.get("geometry_binding", {}).get("status") != "pass"
            or md.get("conversion", {}).get("status") != "verified"):
        raise ValueError("unverified geometry or conversion")
    if any(m["input"]["metadata"]["elements"] != md["elements"] for m in tasks):
        raise ValueError("inconsistent input elements")
    angle, xyz = geometry(plan, row, md)
    order = row["indices"]
    fragment = [order[i] for i in indices(plan["fragment"], len(order))]
    panel = charge_panel([by_method[k] for k in sorted(CHARGES)], fragment)
    summary = aim["result"]["summary"]
    unresolved = any(p["type"] == "(3,-1)" and len(p.get("atom_pair") or []) != 2
                     for p in summary["critical_points"])
    pairs = []
    for pair in plan["pairs"]:
        i, j = indices(pair, len(order), 2)
        data = pair_row(summary, [order[i], order[j]])
        if unresolved and data["status"] != "ambiguous":
            data = {"status": "unknown_connectivity"}
        pairs.append(dict(data, labels=pair, distance_angstrom=math.dist(xyz[i], xyz[j])))
    ok = all(p["status"] == "matched" for p in pairs)
    return dict(status="matched" if ok else "unresolved", angle_deg=angle,
                pairs=pairs, fragment=panel, target=row["target"])


def series(plan, records, base=Path(".")):
    """Reassemble by ID. A duplicate invalidates that slot, even if the files agree."""
    rows = plan["rows"]
    if (not rows or not plan["pairs"] or not 0 <= plan["tolerance"] <= 180
            or sorted(plan["methods"]) != sorted(CHARGES | {"aim"})):
        raise ValueError("invalid series specification")
    ids = [r["id"] for r in rows]
    hashes = [r["input_sha256"] for r in rows]
    if len(set(ids)) != len(rows) or len(set(hashes)) != len(rows):
        raise ValueError("duplicate plan ID or input")
    grouped = defaultdict(list)
    for record in records:
        grouped[record["id"]].append(record["manifests"])
    output = []
    for row in rows:
        key = row["id"]
        slots = grouped.pop(key, [])
        if len(slots) != 1:
            result = dict(status="duplicate" if slots else "missing")
        else:
            try:
                result = check_row(plan, row, [base / p for p in slots[0]])
            except (OSError, ValueError, IndexError, KeyError, TypeError, AttributeError, OverflowError) as exc:
                result = dict(status="rejected", reason=str(exc))
        output.append(dict(id=key, **result))
    return dict(ok=not grouped and all(r["status"] == "matched" for r in output),
                rows=output, unexpected=list(grouped))


def from_files(plan, records):
    def load(path):
        obj = json.loads(Path(path).read_text(encoding="utf8"))
        json.dumps(obj, allow_nan=False)
        return obj
    return series(load(plan), load(records), Path(records).resolve().parent)
