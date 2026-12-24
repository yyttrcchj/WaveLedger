"""Independent stdin control for the three 12-atom systems in validation_study.py."""
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    binary = Path(os.environ["MULTIWFN_BINARY"]).resolve()
    study = Path(sys.argv[1]).resolve()
    target = Path(sys.argv[2]).resolve()
    target.mkdir()
    results = {}
    for label, folder in [("linear", "acetone-br2/orca"), ("bent", "acetone-br2/orca-min"),
                          ("iodine", "acetone-i2/orca-min")]:
        wave = Path("calculations", folder, "orca.molden").resolve()
        atom_block = wave.read_text().split("[Atoms] AU", 1)[1].split("[", 1)[0]
        symbols = [line.split()[0] for line in atom_block.splitlines() if line.strip()]
        if len(symbols) != 12:
            raise ValueError("expected a 12-atom Molden input")
        for method, choice in [("hirshfeld", 1), ("cm5", 16), ("adch", 11)]:
            name = label + "_" + method
            run = target / name
            run.mkdir()
            settings = run / "settings.ini"
            settings.write_text("  nthreads= 1\n  isilent= 1\n")
            process = subprocess.run([str(binary), str(wave)], cwd=run, check=True, timeout=90,
                                     text=True, capture_output=True, input=f"7\n{choice}\n1\nn\n0\nq\n")
            (run / "stdout.txt").write_text(process.stdout)
            text = process.stdout.split("Final atomic charges:")
            if len(text) != 2:
                raise ValueError("non-unique final table")
            charges = []
            for index, line in enumerate(text[1].strip().splitlines()[:12], 1):
                atom, value = line.split(":")
                if "".join(atom.split()) != f"Atom{index}({symbols[index - 1]})":
                    raise ValueError("incorrect atom label")
                charges.append(float(value))
            wrapper = json.loads((study / (name + ".json")).read_text())
            manifest = json.loads(Path(wrapper["manifest_path"]).read_text())
            if digest(wave) != manifest["input"]["sha256"] or digest(binary) != manifest["software"]["binary_sha256"]:
                raise ValueError("input or executable mismatch")
            reference = [atom["charge"] for atom in wrapper["summary"]["atoms"]]
            if len(reference) != 12 or len(charges) != 12:
                raise ValueError("incomplete table")
            results[name] = dict(charges=charges, input_hash=digest(wave), binary_hash=digest(binary),
                                 max_delta=max(abs(value - ref) for value, ref in zip(charges, reference)))
    (target / "report.json").write_text(json.dumps(results, indent=2, allow_nan=False))
    return int(any(row["max_delta"] > 1e-7 for row in results.values()))


if __name__ == "__main__":
    raise SystemExit(main())
