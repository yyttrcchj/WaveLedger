"""Verify an angle or distance series against an independent plan of trusted inputs."""
from collections import defaultdict
import json
import math
from pathlib import Path

from .audit import CHARGES, charge_panel, evidence_hashes, pair_row, read
from .guardrails import inspect_wavefunction
from .provenance import sha256_file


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
    if ('angle' in plan) == ('distance' in plan):
        raise ValueError('specify one angle in degrees or one distance in angstrom')
    if not all(type(v) in (int, float) and math.isfinite(v) for v in (row['target'], plan['tolerance'])) or plan['tolerance'] < 0:
        raise ValueError('expected finite coordinate target and nonnegative tolerance')
    if 'distance' in plan:
        a,b = [xyz[i] for i in indices(plan['distance'],n,2)]
        value = math.dist(a,b)
        if row['target'] <= 0 or abs(value-row['target']) > plan['tolerance']:
            raise ValueError(f'distance {value:.8f} outside target tolerance (angstrom)')
        return value, xyz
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
    if (not md["ok"] or md.get('upstream_mismatch') or md.get('upstream_conflict') or md.get("geometry_binding", {}).get("status") != "pass"
            or md.get("conversion", {}).get("status") != "verified"):
        raise ValueError("unverified geometry or conversion")
    upstream = md.get("upstream_log") or {}
    if upstream.get('format') not in {'orca', 'gaussian', 'pyscf'} or not upstream.get('termination_verified'):
        raise ValueError('unverified upstream calculation or termination')
    if 'upstream_model' in row:
        model = row['upstream_model']
        if (not isinstance(model, dict) or not model or set(model) - {'format', 'method', 'basis'}
                or any(not isinstance(v, str) or not v or upstream.get(k) != v for k, v in model.items())):
            raise ValueError('upstream electronic-structure model differs from the plan')
    if (upstream.get("format") == "orca" and upstream.get("job_type") in ("opt", "ts-opt")
            and (upstream.get("optimization_converged") is not True or not upstream.get("termination_verified"))):
        raise ValueError("upstream optimization has no verified convergence marker")
    if any(m["input"]["metadata"]["elements"] != md["elements"] for m in tasks):
        raise ValueError("inconsistent input elements")
    angle, xyz = geometry(plan, row, md)
    order = row["indices"]
    fragment = [order[i] for i in indices(plan["fragment"], len(order))]
    panel = charge_panel([by_method[k] for k in sorted(CHARGES)], fragment)
    summary = aim["result"]["summary"]
    pairs = []
    for pair in plan["pairs"]:
        i, j = indices(pair, len(order), 2)
        data = pair_row(summary, [order[i], order[j]])
        pairs.append(dict(data, labels=pair, distance_angstrom=math.dist(xyz[i], xyz[j])))
    ok = all(p["status"] == "matched" for p in pairs)
    field = 'distance_angstrom' if 'distance' in plan else 'angle_deg'
    return dict(status="matched" if ok else "unresolved", pairs=pairs, fragment=panel,
                target=row["target"], **{field:angle})


def series(plan, records, base=Path(".")):
    """Reassemble by ID. A duplicate invalidates that slot, even if the files agree."""
    rows = plan["rows"]
    if (not rows or not plan["pairs"] or ('angle' in plan) == ('distance' in plan)
            or type(plan['tolerance']) not in (int,float) or not math.isfinite(plan['tolerance']) or plan['tolerance'] < 0
            or ('angle' in plan and plan['tolerance'] > 180)
            or sorted(plan["methods"]) != sorted(CHARGES | {"aim"})):
        raise ValueError("invalid series specification")
    ids = [r["id"] for r in rows]
    hashes = [r["input_sha256"] for r in rows]
    if len(set(ids)) != len(rows) or len(set(hashes)) != len(rows):
        raise ValueError("duplicate plan ID or input")
    grouped = defaultdict(list)
    for record in records:
        if (not isinstance(record, dict) or not isinstance(record.get("id"), str)
                or not isinstance(record.get("manifests"), list)
                or not record["manifests"]
                or any(not isinstance(path, str) or not path for path in record["manifests"])):
            raise ValueError("each record requires a string ID and nonempty manifest path list")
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
    spec = load(plan)
    expected = load(records)
    if not isinstance(expected, dict) or expected.get("plan_sha256") != sha256_file(plan):
        raise ValueError("records do not identify the SHA-256 of this exact plan")
    rows = expected.get("records")
    if not isinstance(rows, list):
        raise ValueError("records must be a list")
    result = series(spec, rows, Path(records).resolve().parent)
    result["plan_sha256"] = expected["plan_sha256"]
    return result
