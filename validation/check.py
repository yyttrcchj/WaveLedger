"""Exercise an installed WaveLedger CLI on the two analytic inputs."""
import hashlib
import json
import math
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent


def check(condition, message):
    if not condition:
        raise ValueError(message)


def main(output):
    output.mkdir(parents=True)
    expected = json.loads((HERE / "expected.json").read_text())

    def run(label, *args, negative=False):
        proc = subprocess.run(args, text=True, capture_output=True, timeout=180)
        (output / (label + ".json")).write_text(proc.stdout)
        if proc.returncode != (1 if negative else 0):
            raise RuntimeError(f"{label}: {proc.stderr[-500:]} {proc.stdout[-500:]}")
        return json.loads(proc.stdout)

    points, results, panels = [], [], []
    for row in expected:
        model = HERE / row["file"]
        check(hashlib.sha256(model.read_bytes()).hexdigest() == row["sha256"], model)
        manifests = {}
        result = {"file": model.name}
        for method in ("aim", "adch", "cm5", "hirshfeld"):
            name = model.stem + "-" + method
            task = run(name, "waveledger", "run", model, "--analysis", method,
                       "--threads", "1", "--output-dir", output / "work", "--json")
            check(task["status"] == "success", name)
            manifests[method] = task["manifest_path"]
            if method != "aim":
                atoms = task["summary"]["atoms"]
                charges = [a["charge"] for a in atoms]
                check(len(charges) == 2 and all(abs(q) <= 1e-7 for q in charges), name)
                result[method] = charges
        points.append(manifests.pop("aim"))
        panels.append(manifests)
        panel = run(model.stem + "-charges", "waveledger-audit", "charges",
                    *manifests.values(), "--atoms", "1")
        check(panel["ok"] and panel["range_e"] <= 2e-7, "panel")
        replay = run(model.stem + "-replay", "waveledger-audit", "replay",
                     points[-1], "--output-dir", output / "replay")
        check(replay["ok"] and replay["same_binary"], "replay")
        results.append(result)
    matches = run("track", "waveledger-audit", "track", "1", "2", *points)
    check(matches["ok"] and len(matches["points"]) == 2, "track")
    for row, point, result in zip(expected, matches["points"], results):
        check(point["status"] == "matched" and point["pair"] == [1, 2], "atom labels")
        check(math.dist(point["xyz_bohr"], [0, 0, 0]) <= 1e-4, "midpoint")
        for key, tol in (("rho", 1e-7), ("laplacian", 1e-6)):
            value = point["values"][key]
            check(abs(value - row[key]) <= tol, key)
            result[key] = value
    mixed = run("mixed", "waveledger-audit", "charges", panels[0]["adch"],
                panels[1]["cm5"], panels[0]["hirshfeld"], "--atoms", "1", negative=True)
    check(not mixed["ok"] and "different inputs" in mixed["error"], "mixed inputs")
    summary = {"models": results, "replays": 2, "mixed_rejected": True}
    summary["series"] = series_demo(output)
    (output / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary))


def series_demo(output, collect=None):
    """Run the public series test and independent, predefined negative controls."""
    import copy
    import os
    from multiwfn_agent.provenance import sha256_file
    work = output / "series"
    work.mkdir(parents=True)
    spec = json.loads((HERE / "series-plan-template.json").read_text())
    spec["binary_sha256"] = sha256_file(os.environ["MULTIWFN_BINARY"])
    plan = work / "plan.json"
    plan.write_text(json.dumps(spec, indent=2) + "\n")
    frozen_digest = sha256_file(plan)
    records = []
    for row in spec["rows"]:
        model = HERE / f"series{row['target']}.molden"
        manifests = []
        for method in spec["methods"]:
            if collect is not None:
                manifests.append(str(collect(work, model, method, row, spec)))
                continue
            proc = subprocess.run(["waveledger", "run", model, "--analysis", method,
                                   "--params", json.dumps(spec["parameters"]), "--threads", "1",
                                   "--upstream-log", HERE / f"series{row['target']}.out",
                                   "--conversion", HERE / f"series{row['target']}.conversion.sha256",
                                   "--output-dir", work / "runs", "--json"],
                                  text=True, capture_output=True, timeout=180)
            task = json.loads(proc.stdout)
            if proc.returncode or task["status"] != "success":
                raise RuntimeError(f"series task {row['id']}/{method}: {proc.stderr[-500:]}")
            manifests.append(task["manifest_path"])
        records.append({"id": row["id"], "manifests": manifests})

    def save(name, rows, plan_path=plan, binding=frozen_digest):
        path = work / (name + "-records.json")
        path.write_text(json.dumps({"plan_sha256": binding, "records": rows}) + "\n")
        proc = subprocess.run([sys.executable, "-m", "multiwfn_agent.audit", "series", plan_path, path],
                              text=True, capture_output=True, timeout=180)
        report = json.loads(proc.stdout)
        if proc.returncode not in (0, 1):
            raise RuntimeError(proc.stderr)
        from reference_series import verify
        try:
            reference = verify(plan_path, path)
        except (OSError, ValueError, KeyError, IndexError, TypeError) as exc:
            reference = {"ok": False, "errors": [str(exc)], "rows": []}
        (work / (name + "-reference.json")).write_text(json.dumps(reference, indent=2) + "\n")
        (work / (name + "-report.json")).write_text(json.dumps(report, indent=2) + "\n")
        check((proc.returncode == 0) == report["ok"] == reference["ok"], "checker disagreement: " + name)
        if report["ok"]:
            check([r["id"] for r in report["rows"]] == [r["id"] for r in reference["rows"]], "row identity")
            for a,b in zip(report["rows"], reference["rows"]):
                check(abs(a["angle_deg"]-b["angle_deg"]) < 1e-8 and
                      a["fragment"]["charge_e"] == b["fragment_charge_e"], "reference values")
        return report

    checks = {}
    report = save("original", records)
    check(report["ok"] and all(r["status"] == "matched" for r in report["rows"]), "series baseline")
    for row in report["rows"]:
        check(abs(row["angle_deg"] - row["target"]) < 1e-8 and all(
              abs(q-1.0) < 1e-7 for q in row["fragment"]["charge_e"].values()), "series values")
    densities = [r["pairs"][0]["values"]["rho"] for r in report["rows"]]
    check(all(abs(q-0.4420177501825158) < 1e-7 for q in densities), "fixed H1-H2 density")
    checks["original"] = report["ok"]
    checks["reversed"] = save("reversed", list(reversed(records)))["ok"]
    check(checks["reversed"], "row order")
    swapped = copy.deepcopy(records)
    swapped[0]["manifests"], swapped[1]["manifests"] = swapped[1]["manifests"], swapped[0]["manifests"]
    checks["swapped_rows_rejected"] = not save("swapped", swapped)["ok"]
    repeated = copy.deepcopy(records)
    repeated.append(copy.deepcopy(records[0]))
    checks["duplicate_rejected"] = not save("duplicate", repeated)["ok"]
    checks["omission_rejected"] = not save("omission", records[:1])["ok"]
    swapped_logs = copy.deepcopy(records)
    for item in swapped_logs:
        for i, path in enumerate(item["manifests"]):
            m = json.loads(Path(path).read_text(encoding="utf8"))
            if m["task"]["analysis"] == "aim":
                m["task"]["upstream_log"] = str(HERE / f"series{120 if item['id'] == 'p90' else 90}.out")
                clone = work / (item["id"] + "-wrong-link.json")
                clone.write_text(json.dumps(m)); item["manifests"][i] = str(clone)
    checks["wrong_upstream_rejected"] = not save("wrong-upstream", swapped_logs)["ok"]
    missing = copy.deepcopy(records)
    missing[0]["manifests"].pop()
    checks["failed_or_missing_task_rejected"] = not save("missing-task", missing)["ok"]
    changed = copy.deepcopy(spec)
    changed["tolerance"] = 2.0
    changed_plan = work / "changed-plan.json"
    changed_plan.write_text(json.dumps(changed, indent=2) + "\n")
    checks["changed_plan_rejected"] = not save("changed-plan", records, changed_plan)["ok"]
    modified = work / "unconverged.out"
    modified.write_text((HERE / "series90.out").read_text().replace("THE OPTIMIZATION HAS CONVERGED",
                                                               "THE OPTIMIZATION DID NOT CONVERGE"))
    upstream_hash = sha256_file(modified)
    unconverged_spec = copy.deepcopy(spec)
    unconverged_spec["rows"][0]["evidence"]["upstream_log"] = upstream_hash
    unconverged_plan = work / "unconverged-plan.json"
    unconverged_plan.write_text(json.dumps(unconverged_spec, indent=2) + "\n")
    unconverged = copy.deepcopy(records)
    for i, path in enumerate(unconverged[0]["manifests"]):
        m = json.loads(Path(path).read_text(encoding="utf8"))
        m["task"]["upstream_log"] = m["reproducibility"]["task"]["upstream_log"] = str(modified)
        m["upstream_files"]["upstream_log"].update(path=str(modified), sha256=upstream_hash, bytes=modified.stat().st_size)
        clone = work / ("unconverged-" + m["task"]["analysis"] + ".json")
        clone.write_text(json.dumps(m)); unconverged[0]["manifests"][i] = str(clone)
    negative = save("unconverged", unconverged, unconverged_plan, sha256_file(unconverged_plan))
    checks["unconverged_optimization_rejected"] = (not negative["ok"] and
        "convergence" in negative["rows"][0].get("reason", "") and negative["rows"][1]["status"] == "matched")
    check(all(checks.values()), str(checks))
    return checks


if __name__ == "__main__":
    main(Path(sys.argv[1]).resolve())
