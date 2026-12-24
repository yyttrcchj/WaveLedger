"""Run the public validation examples from an installed Linux WaveLedger package."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import platform
import subprocess
import sys
import time
from importlib.metadata import version

from waveledger._pty import PROMPT_PROFILES, supported_versions
from waveledger.runner import build_version

HERE = Path(__file__).resolve().parent
RELEASE = "2026.12.11"
EXECUTABLE_SHA256 = PROMPT_PROFILES[RELEASE].linux_nogui_sha256
PINNED_DIGESTS = {
    ver: profile.linux_nogui_sha256 for ver, profile in PROMPT_PROFILES.items()
}


def run(dest, *, allow_untested_version: bool = False, allow_custom_binary: bool = False):
    if sys.platform != "linux":
        raise SystemExit("Use Linux with a pseudo-terminal.")
    binary_path = Path(os.environ["MULTIWFN_BINARY"])
    digest = hashlib.sha256(binary_path.read_bytes()).hexdigest()
    ver_info = build_version(str(binary_path))
    observed_release = ver_info["version"]
    matched_release = next(
        (ver for ver, sha in PINNED_DIGESTS.items() if sha == digest),
        None,
    )
    if matched_release is None and not allow_custom_binary:
        pinned_desc = ", ".join(f"{v}={s}" for v, s in PINNED_DIGESTS.items())
        raise SystemExit(
            f"Binary SHA-256 {digest} does not match a pinned Linux noGUI release ({pinned_desc}). "
            "Pass --allow-custom-binary to override."
        )
    if observed_release not in PROMPT_PROFILES and not allow_untested_version:
        raise SystemExit(
            f"Unsupported Multiwfn version {observed_release}; expected one of "
            f"{', '.join(supported_versions())}. Pass --allow-untested-version to override."
        )
    effective_release = matched_release or observed_release
    dest = dest.resolve()
    dest.mkdir(parents=True, exist_ok=False)
    jobs = [
        ("gaussian", "check.py", [], "summary.json"),
        ("h3-stdin", "native_series.py", [], None),
        ("ordinal", "ordinal_control.py", [], "report.json"),
        ("curvature-stdin", "topology_transition.py", [], "report.json"),
        ("curvature-pty", "transition_pty.py", [], "summary.json"),
        ("water-field", "water_native.py", [HERE / "water"], "summary.json"),
        ("water-series", "water_series.py", [HERE / "water"], "summary.json"),
    ]
    result = dict(
        waveledger=version("waveledger"),
        python=platform.python_version(),
        multiwfn=effective_release,
        binary_sha256=digest,
        binary_pinned=matched_release is not None,
        version_pinned=observed_release in PROMPT_PROFILES,
        allow_untested_version=allow_untested_version,
        allow_custom_binary=allow_custom_binary,
        threads=1,
        platform=platform.system() + " " + platform.machine(),
        tests=[],
    )
    for name, script, args, report in jobs:
        start = time.monotonic()
        d = dest / name
        log = dest / (name + ".log")
        print("Running", name, flush=True)
        with log.open("wb") as f:
            p = subprocess.run(
                [sys.executable, HERE / script, *args, d],
                stdout=f,
                stderr=subprocess.STDOUT,
                env={**os.environ, "OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1"},
            )
        if not p.returncode and report is None:
            data = json.loads(log.read_text())
            (d / "summary.json").write_text(json.dumps(data, indent=2) + "\n")
            report = "summary.json"
        if p.returncode:
            raise SystemExit(f"{name} exited {p.returncode}. See {log}.")
        data = json.loads((d / report).read_text())
        if "version" in data and data["version"] != effective_release:
            raise ValueError(name + " version")
        if "binary_sha256" in data and data["binary_sha256"] != digest:
            raise ValueError(name + " digest")
        result["tests"].append(
            dict(
                name=name,
                report=f"{name}/{report}",
                elapsed_s=round(time.monotonic() - start, 3),
                bytes=sum(f.stat().st_size for f in d.rglob("*") if f.is_file()),
                passed=True,
            )
        )
    (dest / "summary.json").write_text(json.dumps(result, indent=2) + "\n")
    print("Passed all seven suites. See", dest / "summary.json")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("new_output_directory", type=Path)
    p.add_argument("--allow-untested-version", action="store_true")
    p.add_argument("--allow-custom-binary", action="store_true")
    parsed = p.parse_args()
    run(
        parsed.new_output_directory,
        allow_untested_version=parsed.allow_untested_version,
        allow_custom_binary=parsed.allow_custom_binary,
    )
