"""Isolated, prompt-driven execution of Multiwfn (2026.12.11 / 2026.12.3).

The runner deliberately does not pipe a pre-built answer script into Multiwfn.
Every response is sent only after its matching prompt/state has been observed.
"""

from __future__ import annotations

import hashlib
import os
import re
import shutil
import time
import uuid
from pathlib import Path
from typing import Any

from ._pty import (
    DEFAULT_PROFILE_VERSION,
    PROMPT_PROFILES,
    VERSION_RE as _VERSION_RE,
    check_binary_pin,
    normalise_terminal_text as _normalise,
    resolve_omp_stacksize,
    run_pty_session,
    supported_versions,
)

SUPPORTED_ANALYSES = ("adch", "aim", "esp", "hirshfeld", "cm5")

# These are interface markers, not claims that the numerical result is valid.
_MAIN = "Main function menu"
_POPULATION = "Population analysis and atomic charges"
_ADCH_CHOICE = "Atomic dipole corrected Hirshfeld atomic charge (ADCH)"
_ATOMIC_DENSITY = "This task requests atomic densities"
_ADCH_SUMMARY = "Atomic dipole moment corrected (ADC) charges"
_TOPOLOGY = "Topology analysis"
_CP_SUMMARY = "Summary of found CPs"
_CPPROP_DONE = "Done! The results have been outputted to"
_CP_FILE_DONE = _CPPROP_DONE + " CPprop.txt"
_BPCP_DONE = "Done! All critical points and bond paths have been exported to bpcp.txt"
_PROCESS_PATHS = "Process paths"
_AFTER_SURVEY = "<select paths from exported CP types>"
_SURFACE_MENU = "Quantitative Molecular Surface Analysis"
_SURFACE_POST = "Post-processing menu"
_SURFACE_FINISHED = "Surface analysis finished!"


def sha256_file(path: str | os.PathLike[str]) -> str:
    """Return a streaming SHA-256 digest of a file."""
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def fingerprint(value: str) -> str:
    """Short stable fingerprint for a version/settings/binary identifier."""
    return hashlib.sha256(value.encode("utf-8")).hexdigest()[:16]


def resolve_binary(binary: str | None = None) -> Path:
    """Resolve an executable using the documented precedence."""
    if binary:
        candidate = Path(binary).expanduser()
        if not candidate.is_file():
            raise FileNotFoundError(f"Multiwfn binary not found: {candidate}")
        return candidate.resolve()
    env = os.environ.get("MULTIWFN_BINARY")
    if env:
        return resolve_binary(env)
    root = Path(__file__).resolve().parent.parent
    candidates = (
        root / "Multiwfn_2026.12.11_bin_Linux_noGUI" / "Multiwfn_noGUI",
        root / "Multiwfn_2026.12.3_bin_Linux_noGUI" / "Multiwfn_noGUI",
        root / "build" / "Multiwfn_noGUI",
    )
    for candidate in candidates:
        if candidate.is_file():
            return candidate.resolve()
    which = shutil.which("Multiwfn_noGUI") or shutil.which("Multiwfn")
    if which:
        return Path(which).resolve()
    raise FileNotFoundError(
        "Multiwfn executable not found; set MULTIWFN_BINARY or pass binary="
    )


def build_version(binary: str | None = None) -> dict[str, Any]:
    """Return version and binary provenance without executing the program.

    Multiwfn embeds its release string in the noGUI executable. The actual
    banner is also checked by execute() before an analysis is accepted.
    """
    executable = resolve_binary(binary)
    match = None
    overlap = b""
    with executable.open("rb") as handle:
        while True:
            chunk = handle.read(1024 * 1024)
            if not chunk:
                break
            match = _VERSION_RE.search((overlap + chunk).decode("latin-1", errors="ignore"))
            if match:
                break
            overlap = (overlap + chunk)[-128:]
    version = match.group(1) if match else "unknown"
    digest = sha256_file(executable)
    pin = check_binary_pin(version, digest)
    return {
        "version": version,
        "binary_path": str(executable),
        "binary_sha256": digest,
        "binary_bytes": executable.stat().st_size,
        "build_fingerprint": fingerprint(f"{version}:{digest}"),
        "version_pinned": version in PROMPT_PROFILES,
        "binary_pinned": pin["binary_pinned"],
    }


def _number(parameters: dict[str, Any], key: str, default: float, *, positive: bool = True) -> float:
    value = parameters.get(key, default)
    if isinstance(value, bool):
        raise ValueError(f"{key} must be a finite number")
    try:
        result = float(value)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"{key} must be a finite number") from exc
    if result != result or abs(result) == float("inf") or (positive and result <= 0):
        raise ValueError(f"{key} must be a finite{' positive' if positive else ''} number")
    return result


def _settings(threads: int) -> str:
    if isinstance(threads, bool) or not isinstance(threads, int) or threads < 1:
        raise ValueError("threads must be a positive integer")
    # Multiwfn uses compiled defaults for omitted options. A minimal file avoids
    # copying a user's mutable settings.ini into the run.
    return (
        "; Generated by waveledger; deterministic per-run settings\n"
        f"  nthreads= {threads} // Parallel thread count\n"
        "  isilent= 1 // Never open interactive plotting windows\n"
    )


def _plan(analysis: str, parameters: dict[str, Any]) -> list[tuple[str, str]]:
    """Build (expected prompt/state, response) pairs for the known menus."""
    report_keys = {
        "target", "bond_target", "bond_specific", "reporting", "search_nuclei",
        "timeout", "threads", "claim_use", "allow_approximate", "orbital_index",
        "state_index", "spin_treatment", "omp_stacksize",
        "allow_untested_version", "allow_custom_binary",
    }
    if analysis in ("adch", "hirshfeld", "cm5"):
        unknown = set(parameters) - {"atom_density_mode", "export_chg"} - report_keys
        if unknown:
            raise ValueError(f"unknown population parameters: {', '.join(sorted(unknown))}")
        mode = parameters.get("atom_density_mode", 1)
        if mode not in (1, "1"):
            raise ValueError("atom_density_mode=2 requires an external density workflow; use 1")
        plan = [
            (_MAIN, "7"),
            (_POPULATION, {"adch": "11", "hirshfeld": "1", "cm5": "16"}[analysis]),
            (_ATOMIC_DENSITY, "1"),
            ("If outputting atom coordinates with charges", "y" if parameters.get("export_chg", True) else "n"),
            # A popup-free calculation returns to the population menu.
            (_POPULATION, "0"),
            (_MAIN, "q"),
        ]
    elif analysis == "aim":
        unknown = set(parameters) - {"search_mode", "atom_pairs", "search_nuclei", "export_bpcp"} - report_keys
        if unknown:
            raise ValueError(f"unknown AIM parameters: {', '.join(sorted(unknown))}")
        mode = parameters.get("search_mode", "atomic_pairs")
        modes = {
            "all": "3",
            "full": "3",
            "atomic_pairs": "3",
            "pairs": "3",
            "nuclear": "2",
            "nuclei": "2",
            "3": "3",
            "2": "2",
            "exhaustive": "exhaustive",
            "complete": "exhaustive",
        }
        if mode not in modes:
            raise ValueError("search_mode must be 'all', 'atomic_pairs'/'pairs', 'nuclear'/'nuclei', or 'exhaustive'/'complete'")
        if parameters.get("atom_pairs"):
            raise ValueError("UNSUPPORTED_PARAMETER_VALUE: targeted atom_pairs search is not implemented; use search_mode='all'")
        if parameters.get("search_nuclei", True) is not True:
            raise ValueError("search_nuclei=false is unsupported for endpoint assignment")
        if "export_bpcp" in parameters and not isinstance(parameters["export_bpcp"], bool):
            raise ValueError("export_bpcp must be boolean")
        if modes[mode] == "exhaustive":
            plan = [
                (_MAIN, "2"),
                (_TOPOLOGY, "-11"),
                ("Electron density", "1"),
                (_TOPOLOGY, "3"),
                ("new critical points", "2"),
                ("new critical points", "4"),
                (_TOPOLOGY, "5"),
                (_TOPOLOGY, "6"),
                ("Distribute starting points in sphere(s)", "-1"),
                ("Distribute starting points in sphere(s)", "-9"),
                (_TOPOLOGY, "7"),
                ("Input the index of the CP", "-1"),
                (_CP_FILE_DONE, _AFTER_SURVEY),
                ("Modify or export CPs", "4"),
                ("CPs.txt", "0"),
                (_TOPOLOGY, "-10"),
                (_MAIN, "q"),
            ]
        else:
            plan = [(_MAIN, "2"), (_TOPOLOGY, "-11"), ("Electron density", "1"), (_TOPOLOGY, modes[mode])]
            if modes[mode] == "3":
                plan.append(("new critical points", "2"))
            plan.extend([
                ("new critical points", "7"),
                ("Input the index of the CP", "-1"),
                (_CP_FILE_DONE, _AFTER_SURVEY),
                ("Modify or export CPs", "4"),
                ("CPs.txt", "0"),
            ])
            plan.extend([(_TOPOLOGY, "-10"), (_MAIN, "q")])
    elif analysis == "esp":
        unknown = set(parameters) - {"surface_isovalue", "grid_spacing_bohr", "export_surface", "export_pqr"} - report_keys
        if unknown:
            raise ValueError(f"unknown ESP parameters: {', '.join(sorted(unknown))}")
        isovalue = _number(parameters, "surface_isovalue", 0.001)
        spacing = _number(parameters, "grid_spacing_bohr", 0.25)
        plan = _esp_start_plan(
            isovalue,
            spacing,
            bool(parameters.get("export_surface", True)),
            bool(parameters.get("export_pqr", True)),
        )
    else:
        raise ValueError(f"unsupported analysis {analysis!r}; choose from {SUPPORTED_ANALYSES}")
    return plan


def _esp_start_plan(
    isovalue: float,
    spacing: float,
    export_surface: bool = True,
    export_pqr: bool = True,
) -> list[tuple[str, str]]:
    """Build the exact ESP surface prompt sequence.

    Any non-default isovalue and/or grid spacing MUST be configured before a
    single ``"0"`` launches surface evaluation.
    """
    steps: list[tuple[str, str]] = [(_MAIN, "12")]
    menu = _SURFACE_MENU
    if isovalue != 0.001:
        steps.extend([
            (menu, "1"),
            ("Isosurface of electron density", "1"),
            ("Input the isovalue", f"{isovalue:g}"),
        ])
    if spacing != 0.25:
        steps.extend([
            (menu, "3"),
            ("Input a value (in Bohr)", f"{spacing:g}"),
        ])
    steps.append((menu, "0"))
    if export_surface:
        steps.append(("1 Export surface extrema as surfanalysis.txt", "1"))
        if export_pqr:
            steps.append(("Results have been outputted to surfanalysis.txt", "2"))
        else:
            steps.append(("Results have been outputted to surfanalysis.txt", "-1"))
            steps.append(("-1 Return to main menu", "-1"))
    if export_pqr:
        if export_surface:
            marker = "Results have been outputted to surfanalysis.pdb"
        else:
            steps.append(("1 Export surface extrema as surfanalysis.txt", "1"))
            marker = "Results have been outputted to surfanalysis.txt"
        steps.extend([
            (marker, "8"),
            ("Surface extrema have been outputted", "-1"),
            ("Quantitative Molecular Surface Analysis", "-1"),
        ])
    if not (export_surface or export_pqr):
        steps.append(("-1 Return to upper-level menu", "-1"))
    steps.extend([(_MAIN, "q")])
    return steps


def _cp_inventory(path: Path) -> dict[int, int]:
    text = path.read_text(encoding="utf-8", errors="replace")
    headers = re.findall(r"(?m)^\s*-+\s*CP\s+(\d+),\s*Type\s*\(3,([+-]?[13])\)\s*-+\s*$", text)
    points = {int(i): int(k) for i, k in headers}
    if not points or len(points) != len(headers):
        raise ValueError("AIM survey or final export has an empty or duplicate critical-point inventory")
    return points


def _survey_steps(
    path: Path,
    expected_count: int,
    *,
    export_bpcp: bool = False,
) -> list[tuple[str, str]]:
    """Only a complete, nonempty native inventory can justify skipping paths."""
    points = _cp_inventory(path)
    if len(points) != expected_count:
        raise ValueError("AIM survey export disagrees with the native search count")
    if -1 in points.values():
        steps: list[tuple[str, str]] = [
            (_CP_FILE_DONE, "8"),
            ("Totally found", "7"),
            ("Input the index of the CP", "-1"),
        ]
        if export_bpcp:
            steps.extend([
                (_CP_FILE_DONE, "-5"),
                (_PROCESS_PATHS, "9"),
                (_BPCP_DONE, "0"),
                (_TOPOLOGY, "-4"),
            ])
        else:
            steps.append((_CP_FILE_DONE, "-4"))
        return steps
    return [(_CP_FILE_DONE, "-4")]


def _adch_finite(text: str) -> bool:
    values = re.findall(r"Corrected charge:\s*([-+]?(?:nan|inf(?:inity)?|[\d.]+(?:[EeDd][-+]?\d+)?))", text, re.I)
    if not values:
        return False
    try:
        return all(abs(float(value.replace("D", "E").replace("d", "e"))) < float("inf") for value in values)
    except ValueError:
        return False


def _write_result_files(workdir: Path, stdout_bytes: bytearray, stderr_bytes: bytearray) -> tuple[str, str]:
    stdout_path = workdir / "stdout.txt"
    stderr_path = workdir / "stderr.txt"
    stdout_path.write_bytes(stdout_bytes)
    stderr_path.write_bytes(stderr_bytes)
    return str(stdout_path), str(stderr_path)


def _parse_safely(analysis: str, stdout: str, workdir: str, metadata: Any = None) -> tuple[dict[str, Any], list[str]]:
    try:
        from .parsers import parse
    except ImportError:
        return {}, []
    try:
        parsed = parse(analysis, stdout, workdir, metadata=metadata)
        if not isinstance(parsed, dict):
            return {}, ["parser returned a non-dictionary result"]
        return parsed, []
    except TypeError as exc:
        if "metadata" not in str(exc):
            return {}, [f"parser failed: {type(exc).__name__}: {exc}"]
        try:
            parsed = parse(analysis, stdout, workdir)
        except Exception as inner:
            return {}, [f"parser failed: {type(inner).__name__}: {inner}"]
        if not isinstance(parsed, dict):
            return {}, ["parser returned a non-dictionary result"]
        return parsed, []
    except Exception as exc:  # A parser defect must not erase raw evidence.
        return {}, [f"parser failed: {type(exc).__name__}: {exc}"]


def _finite_summary(value: Any) -> bool:
    """Reject NaN/Infinity anywhere in a parser-provided summary."""
    import math
    if isinstance(value, float):
        return math.isfinite(value)
    if isinstance(value, dict):
        return all(_finite_summary(item) for item in value.values())
    if isinstance(value, (list, tuple)):
        return all(_finite_summary(item) for item in value)
    return True


def _artifacts(workdir: Path) -> list[dict[str, Any]]:
    artifacts: list[dict[str, Any]] = []
    reserved = {"stdout.txt": "stdout", "stderr.txt": "stderr", "settings.ini": "settings"}
    for path in sorted(workdir.rglob("*")):
        if not path.is_file():
            continue
        kind = reserved.get(path.name, "analysis_output")
        if path.name.endswith(".chg"):
            kind = "charges"
        elif path.name == "CPprop.txt":
            kind = "critical_point_properties"
        elif path.name == "bpcp.txt":
            kind = "bond_paths"
        elif path.name.startswith("surfanalysis"):
            kind = "surface_extrema"
        elif path.suffix in (".pqr", ".pdb", ".cub", ".txt") and path.name not in reserved:
            kind = "surface" if path.name.startswith(("vtx", "extrema", "surf")) else "analysis_output"
        artifacts.append({
            "path": str(path),
            "sha256": sha256_file(path),
            "bytes": path.stat().st_size,
            "kind": kind,
        })
    return artifacts


def execute(
    input_path: str,
    analysis: str,
    parameters: dict,
    timeout: int = 300,
    threads: int = 1,
    output_dir: str | None = None,
    binary: str | None = None,
    **kwargs: Any,
) -> dict:
    """Run one isolated Multiwfn analysis and return a JSON-safe evidence record.

    ``allow_unverified`` is accepted for interface compatibility; scientific
    input policy belongs to :mod:`waveledger.guardrails`, not this executor.
    ``allow_untested_version`` and ``allow_custom_binary`` allow controlled
    execution of non-pinned Multiwfn versions/builds while explicitly recording
    that override in provenance.
    """
    started = time.monotonic()
    if analysis not in SUPPORTED_ANALYSES:
        raise ValueError(f"unsupported analysis {analysis!r}; choose from {SUPPORTED_ANALYSES}")
    if not isinstance(parameters, dict):
        raise ValueError("parameters must be a dictionary")
    if isinstance(timeout, bool) or not isinstance(timeout, (int, float)) or timeout <= 0 or timeout != timeout or timeout == float("inf"):
        raise ValueError("timeout must be a finite positive number of seconds")
    if isinstance(threads, bool) or not isinstance(threads, int) or threads < 1:
        raise ValueError("threads must be a positive integer")
    source = Path(input_path).expanduser().resolve()
    if not source.is_file():
        raise FileNotFoundError(f"input wavefunction not found: {source}")

    allow_untested_version = bool(
        kwargs.get("allow_untested_version", parameters.get("allow_untested_version", False))
    )
    allow_custom_binary = bool(
        kwargs.get("allow_custom_binary", parameters.get("allow_custom_binary", False))
    )
    strict_binary_pin = bool(kwargs.get("strict_binary_pin", False))
    omp_stacksize = resolve_omp_stacksize(
        kwargs.get("omp_stacksize", parameters.get("omp_stacksize")),
        default="256M",
    )
    export_bpcp = bool(parameters.get("export_bpcp", False))

    plan = _plan(analysis, parameters)  # Validate before creating a run.
    base = Path(output_dir or (Path.cwd() / "runs")).expanduser().resolve()
    runid = f"{analysis}-{time.strftime('%Y%m%dT%H%M%SZ', time.gmtime())}-{uuid.uuid4().hex[:10]}"
    workdir = base / runid
    workdir.mkdir(parents=True, exist_ok=False)
    copied = workdir / source.name
    shutil.copy2(source, copied)
    settings = _settings(threads)
    (workdir / "settings.ini").write_text(settings, encoding="utf-8")
    input_hash = sha256_file(source)
    settings_hash = sha256_file(workdir / "settings.ini")

    stdout_bytes = bytearray()
    stderr_bytes = bytearray()
    warnings: list[str] = []
    status = "error"
    exit_code: int | None = None
    summary: dict[str, Any] = {}
    version = "unknown"
    command: list[str] = []
    success = False
    plan_index = 0
    last_response = ""
    binary_sha256: str | None = None
    binary_path_str: str | None = None
    t_setup_s = 0.0
    t_native_s = 0.0
    peak_rss_kb: int | None = None
    runtime_provenance: dict[str, Any] = {
        "allow_untested_version": allow_untested_version,
        "allow_custom_binary": allow_custom_binary,
        "omp_stacksize": omp_stacksize,
        "supported_versions": list(supported_versions()),
        "version_pinned": False,
        "untested_version": False,
        "binary_pinned": False,
    }

    def _aim_step_hook(
        active_plan: list[tuple[str, str]],
        idx: int,
        normalised: str,
        position: int,
    ) -> tuple[str, str]:
        marker, response = active_plan[idx]
        if analysis == "aim" and (
            response == _AFTER_SURVEY or (marker in ("new critical points", _TOPOLOGY) and response == "7")
        ):
            counts = re.findall(
                r"Totally (?:find|found) (\d+) new critical points",
                normalised[: position + len(marker)],
            )
            if not counts or sum(map(int, counts)) == 0:
                raise ValueError("AIM search returned no critical-point inventory; no pair can be assessed")
            if response == _AFTER_SURVEY:
                survey = workdir / "CPprop.txt"
                steps = _survey_steps(survey, sum(map(int, counts)), export_bpcp=export_bpcp)
                shutil.copyfile(survey, workdir / "survey-CPprop.txt")
                active_plan[idx : idx + 1] = steps
                return steps[0]
        return marker, response

    try:
        executable = resolve_binary(binary)
        binary_path_str = str(executable)
        version_info = build_version(binary_path_str)
        version = version_info["version"]
        binary_sha256 = version_info["binary_sha256"]
        pin_check = check_binary_pin(
            version,
            binary_sha256,
            allow_custom_binary=allow_custom_binary,
            strict=strict_binary_pin,
        )
        runtime_provenance["binary_pinned"] = pin_check["binary_pinned"]
        command = [binary_path_str, str(copied)]
        t_setup_s = round(time.monotonic() - started, 6)

        pty_res = run_pty_session(
            command,
            workdir,
            plan,
            timeout=timeout,
            threads=threads,
            omp_stacksize=omp_stacksize,
            stdout_path=workdir / "stdout.txt",
            stderr_path=workdir / "stderr.txt",
            merge_stderr=False,
            check_version_banner=True,
            allow_untested_version=allow_untested_version,
            step_hook=_aim_step_hook if analysis == "aim" else None,
        )
        stdout_bytes = pty_res["stdout_bytes"]
        stderr_bytes = pty_res["stderr_bytes"]
        exit_code = pty_res["exit_code"]
        plan_index = pty_res["responses_sent"]
        last_response = pty_res["last_response"]
        t_native_s = pty_res["elapsed_seconds"]
        peak_rss_kb = pty_res["peak_rss_kb"]
        if pty_res["observed_version"]:
            version = pty_res["observed_version"]
            pin_check = check_binary_pin(
                version,
                binary_sha256,
                allow_custom_binary=allow_custom_binary,
                strict=strict_binary_pin,
            )
            runtime_provenance["binary_pinned"] = pin_check["binary_pinned"]
        vinfo = pty_res["version_info"]
        runtime_provenance["version_pinned"] = vinfo["version_pinned"]
        runtime_provenance["untested_version"] = vinfo["untested_version"]
        runtime_provenance["profile_version"] = vinfo["profile_version"]
        runtime_provenance["rlimit_stack"] = pty_res.get("rlimit_stack")
        if vinfo["untested_version"]:
            warnings.append(
                f"untested Multiwfn version {version!r} permitted via allow_untested_version=True"
            )

        if pty_res["timed_out"]:
            status = "timeout"
            warnings.append(
                f"watchdog expired after {timeout:g} seconds at prompt step {plan_index}/{len(plan)}"
            )
        else:
            text = pty_res["stdout_text"]
            normalised = _normalise(text)
            analysis_ok = {
                "hirshfeld": "Hirshfeld charge of atom" in normalised and "Final atomic charges:" in normalised and "CM5 charges" not in normalised,
                "cm5": "Summing up all CM5 charges" in normalised and "Final atomic charges:" in normalised,
                "adch": _ADCH_SUMMARY in normalised and _adch_finite(text),
                "aim": _CPPROP_DONE in normalised and "CPprop.txt" in normalised,
                "esp": _SURFACE_FINISHED in normalised and (
                    "Results have been outputted to surfanalysis.txt" in normalised
                    or (not parameters.get("export_surface", True) and parameters.get("export_pqr", True)
                        and "Surface extrema have been outputted" in normalised)
                    or (not parameters.get("export_surface", True) and not parameters.get("export_pqr", True))
                ),
            }[analysis]
            observed_banner = _VERSION_RE.search(text)
            banner_version = observed_banner.group(1) if observed_banner else None
            banner_ok = bool(
                banner_version
                and (banner_version in PROMPT_PROFILES or allow_untested_version)
            )
            if exit_code == 0 and analysis_ok and plan_index == len(plan) and banner_ok:
                if analysis == "aim" and _cp_inventory(workdir / "CPprop.txt") != _cp_inventory(workdir / "survey-CPprop.txt"):
                    raise ValueError("final native CP indices or types differ from the original survey")
                status = "success"
                success = True
            else:
                warnings.append(
                    f"completion check failed: exit_code={exit_code}, prompts={plan_index}/{len(plan)}, analysis_marker={analysis_ok}"
                )
    except Exception as exc:
        status = "error"
        warnings.append(f"{type(exc).__name__}: {exc}")
    finally:
        stdout_file = workdir / "stdout.txt"
        stderr_file = workdir / "stderr.txt"
        if not stdout_bytes and stdout_file.is_file():
            stdout_bytes = bytearray(stdout_file.read_bytes())
        if not stderr_bytes and stderr_file.is_file():
            stderr_bytes = bytearray(stderr_file.read_bytes())
        stdout_path, stderr_path = _write_result_files(workdir, stdout_bytes, stderr_bytes)

    stdout = stdout_bytes.decode("utf-8", errors="replace")
    match = _VERSION_RE.search(stdout)
    if match:
        version = match.group(1)

    t_parse_start = time.monotonic()
    parsed, parser_warnings = _parse_safely(analysis, stdout, str(workdir), kwargs.get("metadata"))
    t_parse_s = round(time.monotonic() - t_parse_start, 6)
    warnings.extend(parser_warnings)
    parser_status = parsed.get("status")
    if parser_warnings and any(item.startswith("parser failed:") for item in parser_warnings) and status != "timeout":
        status = "error"
        success = False
        warnings.append("PARSE_FAILED: parser output could not be accepted")
    if success and parser_status in ("error", "timeout", "partial"):
        status = "error"
        warnings.append("parser rejected completed analysis output")
    summary = parsed.get("summary", {}) if isinstance(parsed.get("summary", {}), dict) else {}
    if success and (summary.get("complete") is False or not _finite_summary(summary)):
        status = "error"
        warnings.append("parser summary is incomplete or contains nonfinite values")
    warnings.extend(str(item) for item in parsed.get("warnings", []) if isinstance(parsed, dict))
    if analysis == "adch" and success and not _adch_finite(stdout):
        status = "error"
        warnings.append("ADCH output contains nonfinite corrected charges")
    if analysis == "aim" and success and not ((workdir / "CPprop.txt").is_file() and (workdir / "CPprop.txt").stat().st_size):
        status = "error"
        warnings.append("AIM completion marker present but CPprop.txt is missing or empty")
    if analysis == "esp" and success and parameters.get("export_surface", True):
        if not ((workdir / "surfanalysis.txt").is_file() and (workdir / "surfanalysis.txt").stat().st_size):
            status = "error"
            warnings.append("ESP completion marker present but surfanalysis.txt is missing or empty")

    t_hash_start = time.monotonic()
    artifacts = _artifacts(workdir)
    input_artifact = next((item for item in artifacts if item["path"] == str(copied)), None)
    if input_artifact:
        input_artifact["kind"] = "input"
    settings_artifact = next((item for item in artifacts if item["path"] == str(workdir / "settings.ini")), None)
    if settings_artifact:
        settings_artifact["kind"] = "settings"
    t_hash_s = round(time.monotonic() - t_hash_start, 6)
    disk_bytes = sum(item["bytes"] for item in artifacts)

    return {
        "status": status,
        "analysis": analysis,
        "workdir": str(workdir),
        "exit_code": exit_code,
        "stdout_path": stdout_path,
        "stderr_path": stderr_path,
        "artifacts": artifacts,
        "summary": summary,
        "warnings": warnings,
        "elapsed_seconds": round(time.monotonic() - started, 6),
        "timing": {
            "t_setup_s": t_setup_s,
            "t_native_s": t_native_s,
            "t_parse_s": t_parse_s,
            "t_hash_s": t_hash_s,
        },
        "peak_rss_kb": peak_rss_kb,
        "disk_bytes": disk_bytes,
        "runtime": runtime_provenance,
        "command": command,
        "version": version,
        "input_sha256": input_hash,
        "settings_sha256": settings_hash,
        "settings_path": str(workdir / "settings.ini"),
        "settings": settings,
        "binary_path": binary_path_str if command else None,
        "binary_sha256": binary_sha256 if command else None,
        "build_fingerprint": fingerprint(f"{version}:{binary_sha256}") if (command and binary_sha256) else None,
        "transcript": {
            "driver": "pty-prompt-state-machine-v2",
            "responses": [response for _, response in plan],
            "responses_sent": plan_index,
            "last_response": last_response,
            "success_markers_verified": success,
        },
    }
