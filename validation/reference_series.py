"""Independent standard-library check of a public angular-series demonstration.

This module deliberately does not import WaveLedger. It repeats the identity,
plan-binding, input-evidence, settings, geometry and charge-sum checks for the
synthetic H3 fixtures. It is a second implementation, not a replacement for the
full native manifest verifier.
"""
import hashlib
import json
import math
import re
from pathlib import Path


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def read_molden(path):
    lines = Path(path).read_text(encoding="utf8").splitlines()
    elements, coordinates = [], []
    try:
        atom_header = next(i for i, line in enumerate(lines)
                           if line.strip() == "[Atoms]" or line.strip().startswith("[Atoms] "))
        start = atom_header + 1
        while lines[start].strip() and not lines[start].startswith("["):
            fields = lines[start].split()
            if len(fields) < 6:
                raise ValueError("short atom line")
            elements.append(fields[0])
            unit = lines[atom_header].split()[1].upper()
            scale = {"AU": 1.0, "ANGSTROM": 1/0.529177210903, "ANGS": 1/0.529177210903,
                     "BOHR": 1.0}[unit]
            coordinates.append([float(v) * scale for v in fields[3:6]])
            start += 1
    except (ValueError, IndexError, KeyError) as exc:
        raise ValueError("invalid Molden atom block") from exc
    if not elements or not all(math.isfinite(v) for xyz in coordinates for v in xyz):
        raise ValueError("missing Molden coordinates")
    return elements, coordinates


def verify(plan_path, records_path):
    plan_path, records_path = Path(plan_path), Path(records_path)
    plan = json.loads(plan_path.read_text(encoding="utf8"))
    record_set = json.loads(records_path.read_text(encoding="utf8"))
    if not isinstance(record_set,dict) or record_set.get("plan_sha256") != digest(plan_path):
        raise ValueError("plan digest mismatch")
    grouped, errors = {}, []
    for record in record_set["records"]:
        grouped.setdefault(record["id"], []).append(record)
    rows = []
    expected_methods = {"aim", "adch", "hirshfeld", "cm5"}
    if set(plan["methods"]) != expected_methods or len(plan["methods"]) != 4:
        raise ValueError("invalid methods")
    for expected in plan["rows"]:
        try:
            slots = grouped.pop(expected["id"], [])
            if len(slots) != 1:
                raise ValueError("missing or duplicate row")
            manifests = [json.loads((records_path.parent / p).read_text(encoding="utf8"))
                         for p in slots[0]["manifests"]]
            methods = [m["task"]["analysis"] for m in manifests]
            if len(methods) != 4 or set(methods) != expected_methods:
                raise ValueError("missing or duplicate method")
            for manifest in manifests:
                if manifest["result"]["status"] != "success":
                    raise ValueError("unsuccessful native task")
                if manifest["input"]["sha256"] != expected["input_sha256"]:
                    raise ValueError("input digest mismatch")
                for key in ("threads", "parameters"):
                    if manifest["task"][key] != plan[key]:
                        raise ValueError("execution settings mismatch")
                if manifest["settings_sha256"] != plan["settings_sha256"]:
                    raise ValueError("settings digest mismatch")
                if manifest["software"]["binary_sha256"] != plan["binary_sha256"]:
                    raise ValueError("binary digest mismatch")
                evidence = {k: v["sha256"] for k, v in manifest["upstream_files"].items()}
                if evidence != expected["evidence"]:
                    raise ValueError("upstream evidence mismatch")
                for key in ("upstream_log", "conversion"):
                    if Path(manifest["task"][key]) != Path(manifest["upstream_files"][key]["path"]):
                        raise ValueError("task and evidence paths disagree")
                for name, record in manifest["upstream_files"].items():
                    if digest(record["path"]) != record["sha256"]:
                        raise ValueError("upstream file changed")
            aim = next(m for m in manifests if m["task"]["analysis"] == "aim")
            if digest(aim["input"]["path"]) != expected["input_sha256"]:
                raise ValueError("wavefunction file changed")
            conversion = Path(aim["upstream_files"]["conversion"]["path"]).read_text(encoding="utf8")
            records = [line.split(maxsplit=1) for line in conversion.splitlines() if line.strip()]
            export = [line for line in records if len(line) == 2
                      and Path(line[1].strip()).name == Path(aim["input"]["path"]).name]
            if len(export) != 1 or export[0][0] != digest(aim["input"]["path"]):
                raise ValueError("conversion export digest mismatch")
            elements, xyz = read_molden(aim["input"]["path"])
            log = Path(aim["upstream_files"]["upstream_log"]["path"]).read_text(encoding="utf8")
            if re.search(r'OPTIMIZATION (?:DID NOT CONVERGE|HAS NOT CONVERGED)',log,re.I):
                raise ValueError("optimization did not converge")
            if re.search(r'^\|\s*\d+>\s*!.*?\bopt(?:ts)?\b',log,re.I|re.M) and (
                    'THE OPTIMIZATION HAS CONVERGED' not in log.upper() or 'ORCA TERMINATED NORMALLY' not in log.upper()):
                raise ValueError("no explicit optimization convergence marker")
            order = [i - 1 for i in expected["indices"]]
            if sorted(order) != list(range(len(elements))):
                raise ValueError("invalid atom permutation")
            if [elements[i] for i in order] != plan["elements"]:
                raise ValueError("element mapping mismatch")
            a, b, c = [[xyz[order[i - 1]][j] for j in range(3)]
                       for i in plan["angle"]]
            u = [x - y for x, y in zip(a, b)]
            v = [z - y for z, y in zip(c, b)]
            denominator = math.sqrt(sum(x*x for x in u) * sum(x*x for x in v))
            if not denominator:
                raise ValueError("undefined angle")
            cosine = sum(x*y for x, y in zip(u, v)) / denominator
            angle = math.degrees(math.acos(max(-1.0, min(1.0, cosine))))
            if abs(angle - expected["target"]) > plan["tolerance"]:
                raise ValueError("angle outside tolerance")
            points = aim["result"]["summary"]["critical_points"]
            matched = all(len(p.get('atom_pair') or []) == 2 for p in points if p['type']=='(3,-1)')
            for pair in plan["pairs"]:
                labels = sorted(order[i - 1] + 1 for i in pair)
                hits = [p for p in points if p["type"] == "(3,-1)"
                        and sorted(p.get("atom_pair") or []) == labels]
                matched = matched and len(hits) == 1
            charges = {}
            for method in ("adch", "hirshfeld", "cm5"):
                task = next(m for m in manifests if m["task"]["analysis"] == method)
                atoms = task["result"]["summary"]["atoms"]
                if (len(atoms)!=len(elements) or any(a['element']!=e or a['index']!=i or not math.isfinite(a['charge'])
                                                     for i,(a,e) in enumerate(zip(atoms,elements),1))):
                    raise ValueError('invalid charge table')
                charges[method] = math.fsum(atoms[order[i - 1]]["charge"]
                                            for i in plan["fragment"])
            if not matched:
                raise ValueError("contact absent or ambiguous")
            rows.append({"id": expected["id"], "ok": True, "angle_deg": angle,
                         "fragment_charge_e": charges})
        except (OSError, ValueError, KeyError, IndexError, TypeError) as exc:
            errors.append({"id": expected.get("id"), "reason": str(exc)})
    if grouped:
        errors.append({"reason": "unexpected rows", "ids": sorted(grouped)})
    return {"ok": not errors, "rows": rows, "errors": errors}


if __name__ == "__main__":
    import sys
    try:
        result = verify(sys.argv[1], sys.argv[2])
    except (OSError, ValueError, KeyError, IndexError, TypeError) as exc:
        result = {"ok": False, "errors": [str(exc)], "rows": []}
    print(json.dumps(result, indent=2))
    raise SystemExit(0 if result["ok"] else 1)
