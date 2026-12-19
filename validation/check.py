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
    (output / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary))


if __name__ == "__main__":
    main(Path(sys.argv[1]).resolve())
