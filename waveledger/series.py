"""Verify a distance, angle, dihedral, or scalar-coordinate series against an independent plan."""
from collections import defaultdict
import json
import math
from pathlib import Path

from .audit import CHARGES, charge_panel, evidence_hashes, pair_row, read
from .guardrails import inspect_wavefunction
from .provenance import sha256_file

SUPPORTED_SERIES_METHODS = CHARGES | {"aim", "esp", "alie", "bond_metrics", "igmh", "iri"}
_COORDINATE_KEYS = ("distance", "angle", "dihedral", "coordinate")


def indices(values, n, size=None):
    if (
        not isinstance(values, list)
        or not values
        or (size and len(values) != size)
        or any(type(i) is not int or not 1 <= i <= n for i in values)
        or len(set(values)) != len(values)
    ):
        raise ValueError("expected distinct 1-based atom indices")
    return [i - 1 for i in values]


def _cross(u, v):
    return [
        u[1] * v[2] - u[2] * v[1],
        u[2] * v[0] - u[0] * v[2],
        u[0] * v[1] - u[1] * v[0],
    ]


def _dot(u, v):
    return u[0] * v[0] + u[1] * v[1] + u[2] * v[2]


def _norm(u):
    return math.sqrt(_dot(u, u))


def _dihedral_deg(a, b, c, d):
    """Signed IUPAC dihedral angle a-b-c-d in degrees within (-180, 180]."""
    b1 = [b[k] - a[k] for k in range(3)]
    b2 = [c[k] - b[k] for k in range(3)]
    b3 = [d[k] - c[k] for k in range(3)]
    n1 = _cross(b1, b2)
    n2 = _cross(b2, b3)
    norm1, norm2, norm_b2 = _norm(n1), _norm(n2), _norm(b2)
    if norm1 == 0.0 or norm2 == 0.0 or norm_b2 == 0.0:
        raise ValueError("undefined dihedral angle (collinear atoms)")
    b2_hat = [v / norm_b2 for v in b2]
    m1 = _cross(n1, b2_hat)
    x = _dot(n1, n2)
    y = _dot(m1, n2)
    return math.degrees(math.atan2(-y, x))


def _angular_diff_deg(a, b):
    diff = abs(a - b) % 360.0
    return min(diff, 360.0 - diff)


def _coordinate_kind(plan):
    present = [k for k in _COORDINATE_KEYS if k in plan]
    if len(present) != 1:
        raise ValueError(
            "specify exactly one coordinate type: distance, angle, dihedral, or coordinate"
        )
    return present[0]


def geometry(plan, row, metadata):
    elements = plan["elements"]
    n = len(elements)
    order = indices(row["indices"], n, n)
    if len(metadata["elements"]) != n or [metadata["elements"][i] for i in order] != elements:
        raise ValueError("incompatible atom mapping")
    scale = {"angstrom": 1.0, "bohr": 0.529177210903}[metadata["coordinates_unit"]]
    flat = metadata["coordinates"]
    if len(flat) != n * 3 or not all(map(math.isfinite, flat)):
        raise ValueError("invalid coordinates")
    xyz = [[scale * v for v in flat[3 * i : 3 * i + 3]] for i in order]

    coord_kind = _coordinate_kind(plan)
    if (
        not all(type(v) in (int, float) and math.isfinite(v) for v in (row["target"], plan["tolerance"]))
        or plan["tolerance"] < 0
    ):
        raise ValueError("expected finite coordinate target and nonnegative tolerance")

    if coord_kind == "distance":
        a, b = [xyz[i] for i in indices(plan["distance"], n, 2)]
        value = math.dist(a, b)
        if row["target"] <= 0 or abs(value - row["target"]) > plan["tolerance"]:
            raise ValueError(f"distance {value:.8f} outside target tolerance (angstrom)")
        return value, xyz

    if coord_kind == "angle":
        a, b, c = [xyz[i] for i in indices(plan["angle"], n, 3)]
        norm = math.dist(a, b) * math.dist(b, c)
        if not norm:
            raise ValueError("undefined angle")
        cos_val = sum((x - y) * (z - y) for x, y, z in zip(a, b, c)) / norm
        angle = math.degrees(math.acos(max(-1.0, min(1.0, cos_val))))
        target = row["target"]
        if not 0 <= target <= 180 or abs(angle - target) > plan["tolerance"]:
            raise ValueError(f"angle {angle:.6f} outside target tolerance")
        return angle, xyz

    if coord_kind == "dihedral":
        a, b, c, d = [xyz[i] for i in indices(plan["dihedral"], n, 4)]
        dihedral = _dihedral_deg(a, b, c, d)
        target = row["target"]
        if not -180 <= target <= 180 or _angular_diff_deg(dihedral, target) > plan["tolerance"]:
            raise ValueError(f"dihedral {dihedral:.6f} outside target tolerance")
        return dihedral, xyz

    # General 1D scalar reaction coordinate (e.g., IRC s, NEB image coordinate)
    observed = row.get("coordinate", row["target"])
    if type(observed) not in (int, float) or not math.isfinite(observed):
        raise ValueError("expected finite scalar coordinate value")
    if abs(observed - row["target"]) > plan["tolerance"]:
        raise ValueError(f"coordinate {observed:.8f} outside target tolerance")
    return float(observed), xyz


def _partial_charge_summary(manifests_by_method, fragment, elements):
    """Compute fragment charge summary for full (ADCH+Hirshfeld+CM5) or partial charge subsets."""
    present = sorted(set(manifests_by_method) & CHARGES)
    if not present:
        return None
    if set(present) == CHARGES:
        return charge_panel([manifests_by_method[k] for k in sorted(CHARGES)], fragment)
    totals = {}
    ref_sha = None
    for method in present:
        item = manifests_by_method[method]
        ref_sha = ref_sha or item["input"]["sha256"]
        atoms = item["result"]["summary"]["atoms"]
        if (
            [atom["element"] for atom in atoms] != elements
            or any(
                atom["index"] != index or not math.isfinite(atom["charge"])
                for index, atom in enumerate(atoms, 1)
            )
        ):
            raise ValueError("inconsistent atom labels or charges")
        totals[method] = math.fsum(atoms[index - 1]["charge"] for index in fragment)
    lower, upper = min(totals.values()), max(totals.values())
    return {
        "ok": True,
        "input_sha256": ref_sha,
        "indices": fragment,
        "charge_e": totals,
        "range_e": upper - lower,
        "opposite_signs": lower < 0 < upper,
    }


def _row_parameters_for(plan, method):
    params_by_method = plan.get("parameters_by_method")
    if isinstance(params_by_method, dict) and method in params_by_method:
        return params_by_method[method]
    return plan.get("parameters")


def check_row(plan, row, paths):
    expected_methods = set(plan["methods"])
    tasks = [read(p) for p in paths]
    by_method = {m["task"]["analysis"]: m for m in tasks}
    if set(by_method) != expected_methods or len(tasks) != len(expected_methods):
        raise ValueError(f"expected manifests for methods {sorted(expected_methods)}")

    for m in tasks:
        method_name = m["task"]["analysis"]
        if m["input"]["sha256"] != row["input_sha256"]:
            raise ValueError("wrong wavefunction")
        if "evidence" in row and evidence_hashes(m) != row["evidence"]:
            raise ValueError("wrong upstream evidence")
        if "threads" in plan and m["task"]["threads"] != plan["threads"]:
            raise ValueError("unexpected threads")
        expected_params = _row_parameters_for(plan, method_name)
        if expected_params is not None and m["task"]["parameters"] != expected_params:
            raise ValueError("unexpected parameters")
        if "binary_sha256" in plan and m["software"]["binary_sha256"] != plan["binary_sha256"]:
            raise ValueError("unexpected binary or settings")
        expected_settings = (
            (plan.get("settings_sha256_by_method") or {}).get(method_name)
            if isinstance(plan.get("settings_sha256_by_method"), dict)
            else plan.get("settings_sha256")
        )
        if expected_settings is not None:
            if not expected_settings or m["settings_sha256"] != expected_settings:
                raise ValueError("unexpected binary or settings")
        elif "settings_sha256" in plan and not plan["settings_sha256"]:
            raise ValueError("unexpected binary or settings")

        res_block = m.get("result") or {}
        for key in ("input_sha256", "settings_sha256", "binary_sha256", "analysis"):
            if key not in res_block:
                continue
            if key == "input_sha256":
                expected_val = row["input_sha256"]
            elif key == "analysis":
                expected_val = method_name
            elif key == "settings_sha256":
                expected_val = expected_settings if expected_settings is not None else m["settings_sha256"]
            else:
                expected_val = plan.get("binary_sha256", m["software"]["binary_sha256"])
            if res_block[key] != expected_val:
                raise ValueError("inconsistent result " + key)

    primary = by_method.get("aim") or tasks[0]
    links = primary.get("upstream_files") or {}
    upstream_log_path = (links.get("upstream_log") or {}).get("path")
    conversion_path = (links.get("conversion") or {}).get("path")
    md = inspect_wavefunction(
        primary["input"]["path"],
        upstream_log=upstream_log_path,
        conversion=conversion_path,
    )
    if not md["ok"] or md.get("upstream_mismatch") or md.get("upstream_conflict"):
        raise ValueError("unverified geometry or conversion")
    if upstream_log_path is not None:
        if md.get("geometry_binding", {}).get("status") != "pass":
            raise ValueError("unverified geometry or conversion")
        conv_status = (md.get("conversion") or {}).get("status")
        if conv_status not in {"verified", "not_applicable"}:
            raise ValueError("unverified geometry or conversion")
        upstream = md.get("upstream_log") or {}
        if upstream.get("format") not in {"orca", "gaussian", "pyscf"} or not upstream.get("termination_verified"):
            raise ValueError("unverified upstream calculation or termination")
    else:
        # Native single-file wavefunction (e.g. Gaussian .fchk/.wfx) without separate upstream log
        conv_status = (md.get("conversion") or {}).get("status")
        if conv_status is not None and conv_status not in {"verified", "not_applicable"}:
            raise ValueError("unverified geometry or conversion")
        if md.get("provenance_status") != "verified" and not plan.get("allow_unverified", False):
            raise ValueError("unverified upstream calculation or termination")
        upstream = md.get("upstream_log") or {}

    if "upstream_model" in row:
        model = row["upstream_model"]
        if (
            not isinstance(model, dict)
            or not model
            or set(model) - {"format", "method", "basis"}
            or any(not isinstance(v, str) or not v or upstream.get(k) != v for k, v in model.items())
        ):
            raise ValueError("upstream electronic-structure model differs from the plan")
    if (
        upstream.get("format") == "orca"
        and upstream.get("job_type") in ("opt", "ts-opt")
        and (upstream.get("optimization_converged") is not True or not upstream.get("termination_verified"))
    ):
        raise ValueError("upstream optimization has no verified convergence marker")
    if any(m["input"]["metadata"]["elements"] != md["elements"] for m in tasks):
        raise ValueError("inconsistent input elements")

    coord_value, xyz = geometry(plan, row, md)
    order = row["indices"]

    panel = None
    if plan.get("fragment") and (expected_methods & CHARGES):
        fragment = [order[i] for i in indices(plan["fragment"], len(order))]
        panel = _partial_charge_summary(by_method, fragment, md["elements"])

    pairs = []
    if "aim" in by_method and plan.get("pairs"):
        summary = by_method["aim"]["result"]["summary"]
        for pair in plan["pairs"]:
            i, j = indices(pair, len(order), 2)
            data = pair_row(summary, [order[i], order[j]])
            pairs.append(dict(data, labels=pair, distance_angstrom=math.dist(xyz[i], xyz[j])))

    extra_methods = {}
    for ext in ("esp", "alie", "bond_metrics", "igmh", "iri"):
        if ext not in by_method:
            continue
        res = by_method[ext]["result"]
        if ext == "bond_metrics":
            mapped_bonds = {}
            for pair in plan.get("pairs") or []:
                i, j = indices(pair, len(order), 2)
                p1, p2 = sorted((order[i], order[j]))
                key = f"{p1}-{p2}"
                mapped_bonds[f"{pair[0]}-{pair[1]}"] = {
                    sub: mat.get(key) for sub, mat in (res.get("methods") or {}).items()
                }
            extra_methods[ext] = {
                "is_open_shell": res.get("is_open_shell", False),
                "method_status": res.get("method_status"),
                "tracked_pairs": mapped_bonds if mapped_bonds else None,
            }
        elif ext in ("esp", "alie"):
            extra_methods[ext] = res.get("summary")
        else:
            extra_methods[ext] = {
                "counts": res.get("counts"),
                "integrals": res.get("integrals"),
                "iri_minimum_per_bin": res.get("iri_minimum_per_bin"),
            }

    ok = all(p["status"] == "matched" for p in pairs) if pairs else True
    coord_kind = _coordinate_kind(plan)
    field = {
        "distance": "distance_angstrom",
        "angle": "angle_deg",
        "dihedral": "dihedral_deg",
        "coordinate": "coordinate",
    }[coord_kind]
    out = dict(
        status="matched" if ok else "unresolved",
        pairs=pairs,
        fragment=panel,
        target=row["target"],
        **{field: coord_value},
    )
    if extra_methods:
        out["analyses"] = extra_methods
    return out


def series(plan, records, base=Path(".")):
    """Reassemble by ID. A duplicate invalidates that slot, even if the files agree."""
    rows = plan["rows"]
    coord_keys = [k for k in _COORDINATE_KEYS if k in plan]
    methods = plan.get("methods")
    if (
        not rows
        or len(coord_keys) != 1
        or type(plan["tolerance"]) not in (int, float)
        or not math.isfinite(plan["tolerance"])
        or plan["tolerance"] < 0
        or ("angle" in plan and plan["tolerance"] > 180)
        or ("dihedral" in plan and plan["tolerance"] > 180)
        or not isinstance(methods, list)
        or not methods
        or len(set(methods)) != len(methods)
        or not (set(methods) <= SUPPORTED_SERIES_METHODS)
        or ("aim" in methods and "pairs" in plan and not plan["pairs"])
    ):
        raise ValueError("invalid series specification")
    ids = [r["id"] for r in rows]
    hashes = [r["input_sha256"] for r in rows]
    if len(set(ids)) != len(rows) or len(set(hashes)) != len(rows):
        raise ValueError("duplicate plan ID or input")
    grouped = defaultdict(list)
    for record in records:
        if (
            not isinstance(record, dict)
            or not isinstance(record.get("id"), str)
            or not isinstance(record.get("manifests"), list)
            or not record["manifests"]
            or any(not isinstance(path, str) or not path for path in record["manifests"])
        ):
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
    return dict(
        ok=not grouped and all(r["status"] == "matched" for r in output),
        rows=output,
        unexpected=list(grouped),
    )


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
