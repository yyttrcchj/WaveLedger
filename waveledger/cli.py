"""Compact CLI for validated Multiwfn analyses.

The argparse fallback keeps the command-line interface usable without the
optional Typer dependency.  Importing this module never starts a calculation.
"""
from __future__ import annotations

import argparse
import inspect as _pyinspect
import json
import math
import os
import sys
from enum import Enum
from pathlib import Path
from typing import Any

from . import guardrails
from . import runner as executor

try:
    from . import provenance
except ImportError:  # allow --help/--version while optional modules are unavailable
    provenance = None

ANALYSES = ("adch", "aim", "esp", "hirshfeld", "cm5")


class AnalysisChoice(str, Enum):
    adch = "adch"
    hirshfeld = "hirshfeld"
    cm5 = "cm5"
    aim = "aim"
    esp = "esp"


def _nonfinite_paths(value: Any, prefix: str = "result") -> list[str]:
    """Locate NaN/Infinity anywhere in a structured analysis response."""
    if isinstance(value, float) and not math.isfinite(value):
        return [prefix]
    if isinstance(value, dict):
        return [path for key, item in value.items()
                for path in _nonfinite_paths(item, f"{prefix}.{key}")]
    if isinstance(value, (list, tuple)):
        return [path for index, item in enumerate(value)
                for path in _nonfinite_paths(item, f"{prefix}[{index}]")]
    return []


def _compact(value: Any, *, remove_bulk: bool = True) -> Any:
    """Remove optional bulk/non-finite fields while preserving numeric structure."""
    if isinstance(value, float) and not math.isfinite(value):
        return None
    if isinstance(value, dict):
        return {
            key: _compact(item, remove_bulk=remove_bulk)
            for key, item in value.items()
            if not (remove_bulk and key in {"stdout", "stderr", "transcript", "settings_content", "content"})
        }
    if isinstance(value, list):
        return [_compact(item, remove_bulk=remove_bulk) for item in value]
    return value


def _json(value: Any) -> str:
    return json.dumps(_compact(value), ensure_ascii=False, separators=(",", ":"), default=str)


def _write_json(path: Path, value: Any) -> None:
    path.write_text(json.dumps(_compact(value, remove_bulk=False), ensure_ascii=False, indent=2, default=str, allow_nan=False) + "\n", encoding="utf-8")


def _positive_int(value: str) -> int:
    try:
        number = int(value)
    except ValueError as exc:
        raise argparse.ArgumentTypeError("must be an integer") from exc
    if number < 1:
        raise argparse.ArgumentTypeError("must be positive")
    return number


def _reject_json_constant(value: str) -> None:
    raise ValueError(f"non-finite JSON number {value!r} is not allowed")


def _json_loads(text: str) -> Any:
    return json.loads(text, parse_constant=_reject_json_constant)


def _params(values: list[str] | None) -> dict[str, Any]:
    """Parse repeated key=value options or one JSON object (never eval)."""
    result: dict[str, Any] = {}
    for raw in values or []:
        if raw.lstrip().startswith("{"):
            try:
                decoded = _json_loads(raw)
            except ValueError as exc:
                raise ValueError(f"invalid --params JSON: {exc}") from exc
            if not isinstance(decoded, dict):
                raise ValueError("--params JSON must be an object")
            result.update(decoded)
            continue
        if "=" not in raw:
            raise ValueError(f"invalid --params item {raw!r}; expected key=value or a JSON object")
        key, text = raw.split("=", 1)
        key = key.strip()
        if not key:
            raise ValueError("--params key cannot be empty")
        try:
            result[key] = _json_loads(text)
        except json.JSONDecodeError:
            result[key] = text
    return result


PARAMETER_ALLOWLIST = {
    analysis: set(guardrails.PARAMETER_SCHEMA.get(analysis, {})) | set(guardrails.COMMON_PARAMETERS)
    for analysis in ANALYSES
}


def _validate_parameter_keys(analysis: str, parameters: dict[str, Any]) -> None:
    allowed = PARAMETER_ALLOWLIST.get(analysis, set())
    unknown = sorted(set(parameters) - allowed)
    if unknown:
        raise ValueError(f"unknown {analysis} parameter(s): {', '.join(unknown)}; allowed: {', '.join(sorted(allowed))}")


def _policy(allow_unverified: bool) -> dict[str, Any]:
    return {"allow_unverified": bool(allow_unverified)}


def _provenance_kwargs(func: Any, desired: dict[str, Any]) -> tuple[dict[str, Any], list[str]]:
    """Filter optional provenance kwargs to those the guardrail function accepts.

    Explicitly requested but unsupported arguments are reported so a caller never
    believes a sidecar/upstream-log cross-check ran when it silently did not.
    """
    try:
        params = _pyinspect.signature(func).parameters
        if any(param.kind == param.VAR_KEYWORD for param in params.values()):
            accepted = set(desired)
        else:
            accepted = {
                name
                for name, param in params.items()
                if param.kind in (param.KEYWORD_ONLY, param.POSITIONAL_OR_KEYWORD)
            }
    except (TypeError, ValueError):
        accepted = set(desired)
    used = {key: value for key, value in desired.items() if value is not None and key in accepted}
    unsupported = [key for key, value in desired.items() if value is not None and key not in accepted]
    return used, unsupported


def _run(args: argparse.Namespace) -> tuple[dict[str, Any], int]:
    try:
        parameters = _params(getattr(args, "params", None))
    except ValueError as exc:
        return {"status": "error", "error": str(exc)}, 2
    try:
        _validate_parameter_keys(args.analysis, parameters)
    except ValueError as exc:
        return {"status": "error", "error": str(exc)}, 2
    input_path = str(args.file)
    sidecar = getattr(args, "sidecar", None)
    upstream_log = getattr(args, "upstream_log", None)
    conversion = getattr(args, "conversion", None)
    prov_kwargs, unsupported = _provenance_kwargs(
        guardrails.validate_input,
        {"sidecar": sidecar, "upstream_log": upstream_log, "conversion": conversion},
    )
    if unsupported:
        return {"status": "error",
                "error": f"guardrails do not support requested provenance input(s): {', '.join(unsupported)}"}, 2
    try:
        validation = guardrails.validate_input(
            input_path, args.analysis, parameters,
            allow_unverified=bool(getattr(args, "allow_unverified", False)),
            **prov_kwargs,
        )
    except Exception as exc:
        return {"status": "error", "error": f"input validation failed: {type(exc).__name__}: {exc}"}, 2
    if not validation.get("ok"):
        validation = dict(validation)
        if "WAVEFUNCTION_REQUIRED" in validation.get("error_codes", []):
            validation["suggestions"] = validation.get("suggestions") or [
                "This file contains geometry only; export a wavefunction (.fchk/.fch, .wfn, .wfx, or .molden) from the quantum-chemistry job before requesting ADCH/AIM/ESP."
            ]
        return {"status": "error", "error": "input validation failed",
                "validation": _compact(validation)}, 2
    allow_untested = bool(getattr(args, "allow_untested_version", False))
    allow_custom = bool(getattr(args, "allow_custom_binary", False))
    omp_stacksize = getattr(args, "omp_stacksize", None)
    if allow_untested:
        parameters["allow_untested_version"] = True
    if allow_custom:
        parameters["allow_custom_binary"] = True
    if omp_stacksize is not None:
        parameters["omp_stacksize"] = omp_stacksize
    policy = _policy(getattr(args, "allow_unverified", False))
    if allow_untested:
        policy["allow_untested_version"] = True
    if allow_custom:
        policy["allow_custom_binary"] = True
    task = {
        "analysis": args.analysis,
        "input_path": input_path,
        "parameters": parameters,
        "timeout": args.timeout,
        "threads": args.threads,
        "binary_path": getattr(args, "binary", None),
        "policy": policy,
    }
    if sidecar is not None:
        task["sidecar"] = str(sidecar)
    if upstream_log is not None:
        task["upstream_log"] = str(upstream_log)
    if conversion is None:
        conversion = ((validation.get("metadata") or {}).get("conversion") or {}).get("path")
    if conversion is not None:
        task["conversion"] = str(conversion)
    try:
        result = executor.execute(
            input_path, args.analysis, parameters,
            timeout=args.timeout, threads=args.threads,
            output_dir=getattr(args, "output_dir", None),
            binary=getattr(args, "binary", None), metadata=validation.get("metadata"),
            allow_unverified=bool(getattr(args, "allow_unverified", False)),
            strict_binary_pin=True,
        )
    except Exception as exc:  # stable machine-readable CLI boundary
        return {"status": "error", "error": f"{type(exc).__name__}: {exc}", "task": task}, 1
    if not isinstance(result, dict):
        return {"status": "error", "error": "executor returned a non-object result"}, 1
    workdir = Path(result.get("workdir") or getattr(args, "output_dir", None) or ".")
    try:
        if provenance is None:
            raise RuntimeError("provenance module is not installed")
        manifest_source = (
            dict(result, input_metadata=validation.get("metadata"))
            if validation.get("metadata") is not None and "input_metadata" not in result
            else result
        )
        manifest = provenance.make_manifest(manifest_source, task=task)
        _write_json(workdir / "manifest.json", manifest)
        _write_json(workdir / "result.json", result)
    except (OSError, ValueError, TypeError, RuntimeError) as exc:
        return {"status": "error", "error": f"could not persist provenance: {exc}"}, 1
    response = dict(result)
    response["manifest_path"] = str(workdir / "manifest.json")
    response["result_path"] = str(workdir / "result.json")
    response["validation"] = _compact(validation)
    summary = result.get("summary") or {}
    partial = result.get("status") == "success" and isinstance(summary, dict) and (
        summary.get("complete") is False or summary.get("status") in {"partial", "error", "timeout"}
    )
    if partial:
        response["status"] = "error"
        response["warnings"] = list(response.get("warnings") or []) + ["analysis summary is incomplete or partial"]
    exit_code = 0 if not partial and result.get("status") == "success" else (3 if result.get("status") == "timeout" else 1)
    return _compact(response), exit_code


def _inspect(args: argparse.Namespace) -> tuple[dict[str, Any], int]:
    prov_kwargs, unsupported = _provenance_kwargs(
        guardrails.inspect_wavefunction,
        {
            "sidecar": getattr(args, "sidecar", None),
            "upstream_log": getattr(args, "upstream_log", None),
            "conversion": getattr(args, "conversion", None),
        },
    )
    if unsupported:
        return {"status": "error",
                "error": f"guardrails do not support requested provenance input(s): {', '.join(unsupported)}"}, 2
    try:
        result = guardrails.inspect_wavefunction(args.file, **prov_kwargs)
    except Exception as exc:
        return {"status": "error", "error": f"{type(exc).__name__}: {exc}"}, 1
    return _compact(result), 0


def _load_manifest(path: str) -> dict[str, Any]:
    manifest = _json_loads(Path(path).read_text(encoding="utf-8"))
    if not isinstance(manifest, dict):
        raise ValueError("manifest must be a JSON object")
    return manifest


def _replay(args: argparse.Namespace) -> tuple[dict[str, Any], int]:
    extended = {"alie", "bond_metrics", "igmh", "iri"}
    try:
        manifest = _load_manifest(args.manifest)
        task = manifest.get("task")
        if not isinstance(task, dict):
            raise ValueError("manifest has no task object")
        analysis = task.get("analysis")
        if analysis not in ANALYSES and analysis not in extended:
            raise ValueError(
                f"manifest analysis must be one of {', '.join(ANALYSES + tuple(sorted(extended)))}"
            )
        input_path = task.get("input_path")
        parameters = task.get("parameters", {})
        if not isinstance(input_path, str) or not isinstance(parameters, dict):
            raise ValueError("manifest task has invalid input_path or parameters")
        timeout = task.get("timeout", 300)
        threads = task.get("threads", 1)
        if (
            isinstance(timeout, bool)
            or not isinstance(timeout, (int, float))
            or timeout <= 0
            or isinstance(threads, bool)
            or not isinstance(threads, int)
            or threads < 1
        ):
            raise ValueError("manifest has invalid timeout or threads")
        binary = task.get("binary_path")
        policy = task.get("policy") or {}

        if analysis in extended:
            upstream_log = task.get("upstream_log") or policy.get("upstream_log")
            if analysis == "alie":
                handler = _load_analysis("alie", "analyze_alie")
                alie_params = dict(parameters)
                if binary:
                    alie_params["binary"] = binary
                alie_params["timeout"] = timeout
                result = handler(
                    input_path,
                    upstream_log=upstream_log,
                    params=alie_params,
                    threads=threads,
                    output_dir=args.output_dir,
                )
            elif analysis == "bond_metrics":
                handler = _load_analysis("bond_metrics", "analyze_bond_metrics")
                result = handler(
                    input_path,
                    upstream_log=upstream_log,
                    bonds=parameters.get("bonds"),
                    threads=threads,
                    output_dir=args.output_dir,
                    binary=binary,
                    timeout=timeout,
                    allow_untested_version=bool(policy.get("allow_untested_version", False)),
                    allow_custom_binary=bool(policy.get("allow_custom_binary", False)),
                )
            else:
                handler = _load_analysis("igmh", "analyze_igmh" if analysis == "igmh" else "analyze_iri")
                igmh_params = {
                    k: v for k, v in parameters.items()
                    if k in {"grid_quality", "grid_spacing_bohr", "dg_threshold", "export_scatter", "omp_stacksize"}
                }
                igmh_params["timeout"] = timeout
                if binary:
                    igmh_params["binary"] = binary
                result = handler(
                    input_path,
                    fragments=parameters.get("fragments") if analysis == "igmh" else None,
                    upstream_log=upstream_log,
                    params=igmh_params,
                    threads=threads,
                    output_dir=args.output_dir,
                )
            if isinstance(result, dict):
                result["replayed_from"] = str(Path(args.manifest).resolve())
            return _finalise_analysis(result, args.output_dir)

        _validate_parameter_keys(analysis, parameters)
        prov_kwargs, unsupported = _provenance_kwargs(
            guardrails.validate_input,
            {"sidecar": task.get("sidecar"), "upstream_log": task.get("upstream_log"), "conversion": task.get("conversion")},
        )
        if unsupported:
            raise ValueError(f"guardrails do not support recorded provenance input(s): {', '.join(unsupported)}")
        validation = guardrails.validate_input(
            input_path, analysis, parameters,
            allow_unverified=bool(policy.get("allow_unverified", False)),
            **prov_kwargs,
        )
        if not validation.get("ok"):
            return {"status": "error", "error": "replay input validation failed",
                    "validation": _compact(validation)}, 2
        result = executor.execute(
            input_path, analysis, parameters, timeout=timeout, threads=threads,
            output_dir=args.output_dir, binary=binary, metadata=validation.get("metadata"),
        )
    except (OSError, ValueError, TypeError, KeyError) as exc:
        return {"status": "error", "error": f"invalid manifest or replay input: {exc}"}, 2
    except Exception as exc:
        return {"status": "error", "error": f"replay failed: {type(exc).__name__}: {exc}"}, 1
    if not isinstance(result, dict):
        return {"status": "error", "error": "executor returned a non-object result"}, 1
    workdir = Path(result.get("workdir") or args.output_dir or ".")
    replay_task = dict(task)
    replay_task.update({"binary_path": binary, "timeout": timeout, "threads": threads})
    if args.output_dir:
        replay_task["output_dir"] = str(args.output_dir)
    try:
        if provenance is None:
            raise RuntimeError("provenance module is not installed")
        manifest_out = provenance.make_manifest(result, task=replay_task)
        manifest_out["replayed_from"] = str(Path(args.manifest).resolve())
        _write_json(workdir / "manifest.json", manifest_out)
        _write_json(workdir / "result.json", result)
    except (OSError, ValueError, TypeError, RuntimeError) as exc:
        return {"status": "error", "error": f"could not persist replay provenance: {exc}"}, 1
    response = dict(result)
    response["manifest_path"] = str(workdir / "manifest.json")
    response["result_path"] = str(workdir / "result.json")
    response["replayed_from"] = str(Path(args.manifest).resolve())
    summary = result.get("summary") or {}
    partial = result.get("status") == "success" and isinstance(summary, dict) and (
        summary.get("complete") is False or summary.get("status") in {"partial", "error", "timeout"}
    )
    if partial:
        response["status"] = "error"
        response["warnings"] = list(response.get("warnings") or []) + ["analysis summary is incomplete or partial"]
    code = 0 if not partial and result.get("status") == "success" else (3 if result.get("status") == "timeout" else 1)
    return _compact(response), code


def _verify(args: argparse.Namespace) -> tuple[dict[str, Any], int]:
    try:
        if provenance is None:
            raise RuntimeError("provenance module is not installed")
        result = provenance.verify_manifest(args.manifest)
    except Exception as exc:
        return {"ok": False, "error": f"{type(exc).__name__}: {exc}"}, 1
    return _compact(result), 0 if result.get("ok") else 1


def _cite(args: argparse.Namespace) -> tuple[dict[str, Any], int]:
    analysis = getattr(args, "analysis", None) or "all"
    try:
        if provenance is None:
            raise RuntimeError("provenance module is not installed")
        citations = provenance.citations(analysis)
    except AttributeError:
        citations = list(provenance.MULTIWFN_CITATIONS) + [provenance.ADCH_CITATION]
    return {"analysis": analysis, "citations": citations}, 0


def _doctor(args: argparse.Namespace) -> tuple[dict[str, Any], int]:
    checks: dict[str, Any] = {"python": sys.version.split()[0], "python_ok": sys.version_info >= (3, 10)}
    binary = getattr(args, "binary", None) or os.environ.get("MULTIWFN_BINARY")
    if not binary:
        for candidate in (
            "Multiwfn_2026.12.11_bin_Linux_noGUI/Multiwfn_noGUI",
            "build/Multiwfn_noGUI",
        ):
            if Path(candidate).is_file():
                binary = candidate
                break
        else:
            binary = "Multiwfn_2026.12.11_bin_Linux_noGUI/Multiwfn_noGUI"
    checks["binary"] = str(binary)
    checks["binary_found"] = Path(binary).is_file()
    try:
        checks["version"] = executor.build_version(binary) if hasattr(executor, "build_version") else None
    except Exception as exc:
        checks["version_error"] = str(exc)
    checks["typer_available"] = importlib_available("typer")
    checks["fastmcp_available"] = importlib_available("fastmcp")
    try:
        from .backends import discover_backends
        backends = _compact(discover_backends())
    except ImportError:
        backends = {"available": False, "discovery_only": True,
                    "verified_runnable": False, "jobs_submitted": 0}
    except Exception as exc:
        backends = {"available": True, "discovery_only": True, "verified_runnable": False,
                    "jobs_submitted": 0, "error": f"{type(exc).__name__}: {exc}"}
    checks["backends"] = backends
    checks["discovery_only"] = True
    checks["verified_runnable"] = False  # Multiwfn doctor is not a backend job validation
    checks["jobs_submitted"] = 0
    checks["ok"] = bool(checks["python_ok"] and checks["binary_found"])
    return checks, 0 if checks["ok"] else 1


def importlib_available(name: str) -> bool:
    from importlib.util import find_spec
    try:
        return find_spec(name) is not None
    except (ImportError, ValueError):
        return False


# --- Dedicated analysis commands (ALIE / bond metrics / IGMH / IRI / BDD) ------
# These wrap the self-contained analysis modules. Each returns a compact JSON
# object with artifact handles and manifest paths; giant cube/grid text is never
# printed. Imports are lazy so the core CLI keeps working if a module is absent.

def _load_analysis(module: str, func: str) -> Any:
    import importlib
    mod = importlib.import_module(f".{module}", package=__package__)
    return getattr(mod, func)


def _finalise_analysis(result: Any, output_dir: str | None) -> tuple[dict[str, Any], int]:
    if not isinstance(result, dict):
        return {"status": "error", "error": "analysis returned a non-object result"}, 1
    response = _compact(result)
    status = str(result.get("status", "error"))
    summary = result.get("summary")
    incomplete = result.get("complete") is False or (
        isinstance(summary, dict) and summary.get("complete") is False)
    if status == "success" and incomplete:
        response["status"] = "error"
        response["warnings"] = list(response.get("warnings") or []) + ["analysis summary is incomplete"]
        status = "error"
    nonfinite = _nonfinite_paths(result)
    if status == "success" and nonfinite:
        response["status"] = "error"
        response["warnings"] = list(response.get("warnings") or []) + [
            "analysis returned non-finite numeric result(s): " + ", ".join(nonfinite[:10])
        ]
        status = "error"
    workdir = result.get("workdir") or output_dir
    if workdir:
        try:
            _write_json(Path(workdir) / "result.json", result)
        except OSError as exc:
            response["status"] = "error"
            response["error"] = f"could not persist result.json: {exc}"
            return response, 1
    return response, (0 if status == "success" else (3 if status == "timeout" else 1))


def _run_direct_analysis(args: argparse.Namespace, module: str, func: str) -> tuple[dict[str, Any], int]:
    try:
        handler = _load_analysis(module, func)
    except (ImportError, AttributeError) as exc:
        return {"status": "error", "error": f"analysis module unavailable: {exc}"}, 1
    kwargs: dict[str, Any] = {
        "input_path": str(args.file),
        "upstream_log": getattr(args, "upstream_log", None),
        "threads": args.threads,
        "output_dir": getattr(args, "output_dir", None),
    }
    if getattr(args, "params", None):
        try:
            kwargs["params"] = _params(args.params)
        except ValueError as exc:
            return {"status": "error", "error": str(exc)}, 2
    if hasattr(args, "fragments") and getattr(args, "fragments", None):
        try:
            kwargs["fragments"] = _json_loads(args.fragments)
        except ValueError as exc:
            return {"status": "error", "error": f"invalid --fragments JSON: {exc}"}, 2
    if hasattr(args, "bonds") and getattr(args, "bonds", None):
        try:
            kwargs["bonds"] = _json_loads(args.bonds)
        except ValueError as exc:
            return {"status": "error", "error": f"invalid --bonds JSON: {exc}"}, 2
    try:
        result = handler(**kwargs)
    except (ValueError, FileNotFoundError) as exc:
        return {"status": "error", "error": f"{type(exc).__name__}: {exc}"}, 2
    except Exception as exc:
        return {"status": "error", "error": f"{type(exc).__name__}: {exc}"}, 1
    return _finalise_analysis(result, getattr(args, "output_dir", None))


def _alie(args: argparse.Namespace) -> tuple[dict[str, Any], int]:
    return _run_direct_analysis(args, "alie", "analyze_alie")


def _bond_metrics(args: argparse.Namespace) -> tuple[dict[str, Any], int]:
    return _run_direct_analysis(args, "bond_metrics", "analyze_bond_metrics")


def _igmh(args: argparse.Namespace) -> tuple[dict[str, Any], int]:
    return _run_direct_analysis(args, "igmh", "analyze_igmh")


def _iri(args: argparse.Namespace) -> tuple[dict[str, Any], int]:
    return _run_direct_analysis(args, "igmh", "analyze_iri")


def _bdd(args: argparse.Namespace) -> tuple[dict[str, Any], int]:
    try:
        workflow = _load_analysis("reactivity", "run_bdd_workflow")
    except (ImportError, AttributeError) as exc:
        return {"status": "error", "error": f"reactivity module unavailable: {exc}"}, 1
    try:
        result = workflow(
            str(args.structure), str(args.workdir), method=args.method, nprocs=args.nprocs,
            maxcore=args.maxcore, charge=args.charge, multiplicity=args.multiplicity,
            top_n=args.top_n,
        )
    except (ValueError, FileNotFoundError) as exc:
        return {"status": "error", "error": f"{type(exc).__name__}: {exc}"}, 2
    except Exception as exc:
        return {"status": "error", "error": f"{type(exc).__name__}: {exc}"}, 1
    return _finalise_analysis(result, str(args.workdir))


def _load_geometry_angstrom(path: str) -> tuple[list[str], list[list[float]]]:
    """Load elements and Angstrom coordinates from XYZ, JSON, or wavefunction files."""
    p = Path(path).expanduser().resolve()
    if not p.is_file():
        raise FileNotFoundError(f"structure file not found: {p}")
    suffix = p.suffix.lower()
    if suffix == ".xyz":
        lines = [line.strip() for line in p.read_text(encoding="utf-8").splitlines()]
        if len(lines) < 3:
            raise ValueError(f"invalid XYZ file: {p}")
        n = int(lines[0].split()[0])
        elems, pts = [], []
        for line in lines[2 : 2 + n]:
            fields = line.split()
            elems.append(fields[0].capitalize())
            pts.append([float(fields[1]), float(fields[2]), float(fields[3])])
        if len(elems) != n:
            raise ValueError(f"truncated XYZ file: {p}")
        return elems, pts
    if suffix == ".json":
        obj = _json_loads(p.read_text(encoding="utf-8"))
        coords = obj.get("coordinates_angstrom", obj.get("coordinates"))
        elems = obj.get("elements")
        if not elems or coords is None:
            raise ValueError(f"JSON structure requires 'elements' and 'coordinates_angstrom': {p}")
        if coords and not isinstance(coords[0], list):
            coords = [coords[3 * i : 3 * i + 3] for i in range(len(elems))]
        return [str(e).capitalize() for e in elems], [[float(v) for v in row] for row in coords]
    md = guardrails.inspect_wavefunction(p)
    if not md.get("ok") or not md.get("elements") or not md.get("coordinates"):
        raise ValueError(f"could not extract geometry from wavefunction {p}: {md.get('errors')}")
    factor = guardrails.BOHR_TO_ANGSTROM if md.get("coordinates_unit") == "bohr" else 1.0
    flat = md["coordinates"]
    pts = [[flat[3 * i + k] * factor for k in range(3)] for i in range(len(md["elements"]))]
    return list(md["elements"]), pts


def _correspond(args: argparse.Namespace) -> tuple[dict[str, Any], int]:
    try:
        from . import correspondence
        path_json = getattr(args, "path_json", None)
        if path_json:
            payload = _json_loads(Path(path_json).read_text(encoding="utf-8"))
            frames = payload.get("frames", payload) if isinstance(payload, dict) else payload
            report = correspondence.track_path_correspondence(
                frames,
                tau_margin=float(getattr(args, "tau_margin", 0.05)),
                fail_closed=bool(getattr(args, "fail_closed", False)),
            )
            return _compact(report), 0 if report.get("ok") else 1
        file_a = getattr(args, "file_a", None)
        file_b = getattr(args, "file_b", None)
        if not file_a or not file_b:
            return {"status": "error", "error": "provide FILE_A FILE_B or --path-json PATH"}, 2
        elems_a, pts_a = _load_geometry_angstrom(file_a)
        elems_b, pts_b = _load_geometry_angstrom(file_b)
        tracked_pairs = _json_loads(args.tracked_pairs) if getattr(args, "tracked_pairs", None) else None
        tracked_frags = _json_loads(args.tracked_fragments) if getattr(args, "tracked_fragments", None) else None
        report = correspondence.solve_global_correspondence(
            elems_a, pts_a, elems_b, pts_b,
            tol=float(getattr(args, "tol", 1e-2)),
            tracked_pairs=tracked_pairs,
            tracked_fragments=tracked_frags,
            fail_on_symmetry_degeneracy=bool(getattr(args, "fail_on_symmetry", False)),
        )
        return _compact(report), 0 if report.get("ok") else 1
    except (OSError, ValueError, TypeError, KeyError) as exc:
        return {"status": "error", "error": f"{type(exc).__name__}: {exc}"}, 2
    except Exception as exc:
        return {"status": "error", "error": f"{type(exc).__name__}: {exc}"}, 1


def _topology_audit(args: argparse.Namespace) -> tuple[dict[str, Any], int]:
    try:
        from . import topology
        expected_chi = None if getattr(args, "no_poincare_hopf", False) else int(getattr(args, "expected_chi", 1))
        series_json = getattr(args, "series_json", None)
        if series_json:
            payload = _json_loads(Path(series_json).read_text(encoding="utf-8"))
            frames = payload.get("frames", payload) if isinstance(payload, dict) else payload
            report = topology.track_topology_series(frames, expected_chi=expected_chi)
            return _compact(report), 0 if report.get("ok") else 1
        manifest = getattr(args, "manifest", None)
        if not manifest:
            return {"status": "error", "error": "provide MANIFEST or --series-json PATH"}, 2
        report = topology.audit_manifest_topology(
            manifest,
            expected_chi=expected_chi,
            nna_threshold_bohr=float(getattr(args, "nna_threshold_bohr", 0.1)),
        )
        return _compact(report), 0 if report.get("ok") else 1
    except (OSError, ValueError, TypeError, KeyError) as exc:
        return {"status": "error", "error": f"{type(exc).__name__}: {exc}"}, 2
    except Exception as exc:
        return {"status": "error", "error": f"{type(exc).__name__}: {exc}"}, 1


def _batch(args: argparse.Namespace) -> tuple[dict[str, Any], int]:
    try:
        from . import batch
        report = batch.run_batch_from_file(
            args.plan,
            workers=int(args.workers),
            threads=int(args.threads),
            resume=bool(getattr(args, "resume", False)),
            omp_stacksize=str(getattr(args, "omp_stacksize", "512M")),
            output_dir=getattr(args, "output_dir", None),
            binary=getattr(args, "binary", None),
            allow_untested_version=True if getattr(args, "allow_untested_version", False) else None,
            allow_custom_binary=True if getattr(args, "allow_custom_binary", False) else None,
            strict_binary_pin=True,
        )
        return _compact(report), 0 if report.get("ok") else 1
    except (OSError, ValueError, TypeError, KeyError) as exc:
        return {"status": "error", "error": f"{type(exc).__name__}: {exc}"}, 2
    except Exception as exc:
        return {"status": "error", "error": f"{type(exc).__name__}: {exc}"}, 1


def _series_cmd(args: argparse.Namespace) -> tuple[dict[str, Any], int]:
    try:
        from . import series
        report = series.from_files(args.plan, args.records)
        return _compact(report), 0 if report.get("ok") else 1
    except (OSError, ValueError, TypeError, KeyError) as exc:
        return {"status": "error", "error": f"{type(exc).__name__}: {exc}"}, 2
    except Exception as exc:
        return {"status": "error", "error": f"{type(exc).__name__}: {exc}"}, 1


def _cross_verify(args: argparse.Namespace) -> tuple[dict[str, Any], int]:
    try:
        from . import density_engine
        report = density_engine.cross_verify_aim_manifest(
            args.manifest,
            wavefunction_path=getattr(args, "wavefunction", None),
            pos_tol_bohr=float(getattr(args, "pos_tol_bohr", 1e-4)),
            require_endpoints=getattr(args, "require_endpoints", False),
            rho_tol=float(getattr(args, "rho_tol", 1e-6)),
            lap_tol=float(getattr(args, "lap_tol", 1e-5)),
        )
        return _compact(report), 0 if report.get("ok") else 1
    except (OSError, ValueError, TypeError, KeyError) as exc:
        return {"status": "error", "error": f"{type(exc).__name__}: {exc}"}, 2
    except Exception as exc:
        return {"status": "error", "error": f"{type(exc).__name__}: {exc}"}, 1


def _mcp_cmd(args: argparse.Namespace) -> tuple[dict[str, Any], int]:
    from . import mcp_server
    if mcp_server.mcp is None:
        return {"status": "error", "error": "FastMCP is not installed; install waveledger[mcp]"}, 1
    mcp_server.main()
    return {"status": "success"}, 0


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="waveledger",
        description="Validated, reproducible Multiwfn analyses, topology audits, correspondence, and parallel batching.",
    )
    sub = parser.add_subparsers(dest="command", required=True)
    inspect_parser = sub.add_parser("inspect", help="inspect wavefunction metadata without running Multiwfn")
    inspect_parser.add_argument("file", metavar="FILE")
    inspect_parser.add_argument("--sidecar", metavar="PATH", help="engine JSON export for a same-run integrity cross-check")
    inspect_parser.add_argument("--upstream-log", metavar="PATH", help="ORCA .out / Gaussian .log used to bind method provenance")
    inspect_parser.add_argument("--conversion", metavar="PATH", help="conversion.sha256/.json record for ORCA/Gaussian exports")
    inspect_parser.set_defaults(handler=_inspect)

    run_parser = sub.add_parser("run", help="validate and run one wavefunction analysis")
    run_parser.add_argument("file", metavar="FILE")
    run_parser.add_argument("--analysis", choices=ANALYSES, required=True)
    run_parser.add_argument("--params", action="append", metavar="JSON|KEY=VALUE",
                            help="JSON object or repeated key=value (repeatable)")
    run_parser.add_argument("--timeout", type=_positive_int, default=300, metavar="SECONDS")
    run_parser.add_argument("--threads", type=_positive_int, default=1, metavar="N")
    run_parser.add_argument("--binary", metavar="PATH")
    run_parser.add_argument("--output-dir", metavar="PATH")
    run_parser.add_argument("--allow-unverified", action="store_true")
    run_parser.add_argument("--allow-untested-version", action="store_true")
    run_parser.add_argument("--allow-custom-binary", action="store_true")
    run_parser.add_argument("--omp-stacksize", metavar="SIZE", help="OpenMP stack size (e.g. 512M)")
    run_parser.add_argument("--sidecar", metavar="PATH", help="engine JSON export for a same-run integrity cross-check")
    run_parser.add_argument("--upstream-log", metavar="PATH", help="ORCA .out / Gaussian .log used to bind method provenance")
    run_parser.add_argument("--conversion", metavar="PATH", help="conversion.sha256/.json record for ORCA/Gaussian exports")
    run_parser.add_argument("--json", action="store_true", help="emit compact JSON (the default)")
    run_parser.set_defaults(handler=_run)

    replay_parser = sub.add_parser("replay", help="re-execute a recorded manifest in a new directory")
    replay_parser.add_argument("manifest", metavar="MANIFEST")
    replay_parser.add_argument("--output-dir", required=True, metavar="PATH")
    replay_parser.add_argument("--json", action="store_true", help="emit compact JSON (default)")
    replay_parser.set_defaults(handler=_replay)

    verify_parser = sub.add_parser("verify", help="verify manifest, input, binary and artifact hashes")
    verify_parser.add_argument("manifest", metavar="MANIFEST")
    verify_parser.add_argument("--json", action="store_true", help="emit compact JSON (default)")
    verify_parser.set_defaults(handler=_verify)

    cite_parser = sub.add_parser("cite", help="print mandatory Multiwfn and method citations")
    cite_parser.add_argument("--analysis", default="all", help="analysis name or 'all' (default: all)")
    cite_parser.set_defaults(handler=_cite)

    doctor_parser = sub.add_parser("doctor", help="check Python, dependencies and Multiwfn binary")
    doctor_parser.add_argument("--binary", metavar="PATH")
    doctor_parser.set_defaults(handler=_doctor)

    alie_parser = sub.add_parser("alie", help="average local ionization energy surface extrema")
    alie_parser.add_argument("file", metavar="FILE")
    alie_parser.add_argument("--upstream-log", metavar="PATH")
    alie_parser.add_argument("--params", action="append", metavar="JSON|KEY=VALUE")
    alie_parser.add_argument("--threads", type=_positive_int, default=8, metavar="N")
    alie_parser.add_argument("--output-dir", metavar="PATH")
    alie_parser.add_argument("--json", action="store_true")
    alie_parser.set_defaults(handler=_alie)

    bond_parser = sub.add_parser("bond-metrics", help="Mayer/Wiberg/Laplacian bond orders")
    bond_parser.add_argument("file", metavar="FILE")
    bond_parser.add_argument("--upstream-log", metavar="PATH")
    bond_parser.add_argument("--bonds", metavar="JSON", help="atom pairs, e.g. '[[1,2],[3,4]]'")
    bond_parser.add_argument("--threads", type=_positive_int, default=8, metavar="N")
    bond_parser.add_argument("--output-dir", metavar="PATH")
    bond_parser.add_argument("--json", action="store_true")
    bond_parser.set_defaults(handler=_bond_metrics)

    for name, handler, blurb in (("igmh", _igmh, "IGMH weak-interaction analysis"),
                                 ("iri", _iri, "IRI weak-interaction analysis")):
        p = sub.add_parser(name, help=blurb)
        p.add_argument("file", metavar="FILE")
        p.add_argument("--fragments", metavar="JSON", help="two fragment atom lists: exact 1-based indices, NOT endpoint ranges; e.g. '[[1,2,3],[4,5]]' (IGMH only)")
        p.add_argument("--upstream-log", metavar="PATH")
        p.add_argument("--params", action="append", metavar="JSON|KEY=VALUE")
        p.add_argument("--threads", type=_positive_int, default=8, metavar="N")
        p.add_argument("--output-dir", metavar="PATH")
        p.add_argument("--json", action="store_true")
        p.set_defaults(handler=handler)

    bdd_parser = sub.add_parser("bdd", help="bond dual descriptor (runs local ORCA N/N+1/N-1 then Multiwfn BDD)")
    bdd_parser.add_argument("structure", metavar="STRUCTURE")
    bdd_parser.add_argument("--workdir", required=True, metavar="PATH")
    bdd_parser.add_argument("--method", default="B3LYP 6-31G*")
    bdd_parser.add_argument("--nprocs", type=_positive_int, default=16)
    bdd_parser.add_argument("--maxcore", type=_positive_int, default=2000)
    bdd_parser.add_argument("--charge", type=int, default=0)
    bdd_parser.add_argument("--multiplicity", type=_positive_int, default=1)
    bdd_parser.add_argument("--top-n", dest="top_n", type=_positive_int, default=5)
    bdd_parser.add_argument("--json", action="store_true")
    bdd_parser.set_defaults(handler=_bdd)

    corr_parser = sub.add_parser("correspond", help="symmetry/chirality-aware atom correspondence solver (Mode A global / Mode B path)")
    corr_parser.add_argument("file_a", nargs="?", metavar="FILE_A")
    corr_parser.add_argument("file_b", nargs="?", metavar="FILE_B")
    corr_parser.add_argument("--tol", type=float, default=1e-2, help="SO(3) RMSD tolerance in Angstrom")
    corr_parser.add_argument("--tracked-pairs", metavar="JSON", help="tracked 1-based pairs to audit for symmetry degeneracy")
    corr_parser.add_argument("--tracked-fragments", metavar="JSON", help="tracked 1-based fragments to audit for symmetry degeneracy")
    corr_parser.add_argument("--fail-on-symmetry", action="store_true")
    corr_parser.add_argument("--path-json", metavar="PATH", help="JSON frame sequence for Mode B path tracking")
    corr_parser.add_argument("--tau-margin", type=float, default=0.05, help="runner-up RMSD uniqueness margin (Angstrom)")
    corr_parser.add_argument("--fail-closed", action="store_true")
    corr_parser.add_argument("--json", action="store_true")
    corr_parser.set_defaults(handler=_correspond)

    topo_parser = sub.add_parser("topology-audit", help="QTAIM stationarity, Poincare-Hopf completeness, NNA, and catastrophe tracker")
    topo_parser.add_argument("manifest", nargs="?", metavar="MANIFEST")
    topo_parser.add_argument("--expected-chi", type=int, default=1)
    topo_parser.add_argument("--no-poincare-hopf", action="store_true")
    topo_parser.add_argument("--nna-threshold-bohr", type=float, default=0.1)
    topo_parser.add_argument("--series-json", metavar="PATH", help="ordered AIM frame series JSON for Layer 3 catastrophe tracking")
    topo_parser.add_argument("--json", action="store_true")
    topo_parser.set_defaults(handler=_topology_audit)

    batch_parser = sub.add_parser("batch", help="two-level (W, T) parallel batch scheduler with verified content-addressed resume")
    batch_parser.add_argument("plan", metavar="PLAN")
    batch_parser.add_argument("--workers", type=_positive_int, default=1, metavar="W")
    batch_parser.add_argument("--threads", type=_positive_int, default=1, metavar="T")
    batch_parser.add_argument("--resume", action="store_true", help="reuse verified content-addressed cached manifests")
    batch_parser.add_argument("--omp-stacksize", default="512M", metavar="SIZE")
    batch_parser.add_argument("--output-dir", metavar="PATH")
    batch_parser.add_argument("--binary", metavar="PATH")
    batch_parser.add_argument("--allow-untested-version", action="store_true")
    batch_parser.add_argument("--allow-custom-binary", action="store_true")
    batch_parser.add_argument("--json", action="store_true")
    batch_parser.set_defaults(handler=_batch)

    series_parser = sub.add_parser("series", help="verify a distance/angle/dihedral/coordinate series against a plan")
    series_parser.add_argument("plan", metavar="PLAN")
    series_parser.add_argument("records", metavar="RECORDS")
    series_parser.add_argument("--json", action="store_true")
    series_parser.set_defaults(handler=_series_cmd)

    cv_parser = sub.add_parser("cross-verify", help="independently cross-verify Multiwfn AIM BCPs using pure-stdlib AO density engine")
    cv_parser.add_argument("manifest", metavar="MANIFEST")
    cv_parser.add_argument("--wavefunction", metavar="PATH", help="optional Molden/JSON wavefunction override")
    cv_parser.add_argument("--pos-tol-bohr", type=float, default=1e-4)
    cv_parser.add_argument("--rho-tol", type=float, default=1e-6)
    cv_parser.add_argument("--lap-tol", type=float, default=1e-5)
    cv_parser.add_argument("--json", action="store_true")
    cv_parser.add_argument("--require-endpoints", action="store_true", help="fail if a reference BCP lacks assigned endpoints")
    cv_parser.set_defaults(handler=_cross_verify)

    mcp_parser = sub.add_parser("mcp", help="start the optional FastMCP server (requires waveledger[mcp])")
    mcp_parser.set_defaults(handler=_mcp_cmd)
    return parser


def main(argv: list[str] | None = None) -> Any:
    """Console entry point; returns an exit code when called as a function."""
    args = _parser().parse_args(argv)
    payload, code = args.handler(args)
    print(_json(payload))
    return code


# Typer is optional: use argparse verbatim when it is absent.  Typer's rich
# formatting is deliberately not needed to make this interface dependable.
try:
    import typer
except ImportError:  # pragma: no cover - depends on environment
    typer = None


if typer is not None:
    _app = typer.Typer(
        name="waveledger", help="Validated, reproducible Multiwfn analyses.",
        add_completion=False, no_args_is_help=True, pretty_exceptions_enable=False,
        context_settings={"help_option_names": ["-h", "--help"]},
    )

    @_app.command("inspect")
    def inspect_command(
        file: str,
        sidecar: str | None = typer.Option(None, "--sidecar", help="engine JSON export for integrity cross-check"),
        upstream_log: str | None = typer.Option(None, "--upstream-log", help="ORCA .out / Gaussian .log for method provenance"),
        conversion: str | None = typer.Option(None, "--conversion", help="conversion.sha256/.json record for exports"),
    ) -> None:
        """Inspect wavefunction metadata without running Multiwfn."""
        raise typer.Exit(_emit(_inspect(argparse.Namespace(file=file, sidecar=sidecar, upstream_log=upstream_log, conversion=conversion))))

    @_app.command("run")
    def run_command(
        file: str,
        analysis: AnalysisChoice = typer.Option(..., "--analysis", help="adch, hirshfeld, cm5, aim, esp"),
        params: list[str] | None = typer.Option(None, "--params", help="JSON object or repeated key=value"),
        timeout: int = typer.Option(300, "--timeout", min=1, help="watchdog seconds"),
        threads: int = typer.Option(1, "--threads", min=1),
        binary: str | None = typer.Option(None, "--binary"),
        output_dir: str | None = typer.Option(None, "--output-dir"),
        allow_unverified: bool = typer.Option(False, "--allow-unverified"),
        allow_untested_version: bool = typer.Option(False, "--allow-untested-version"),
        allow_custom_binary: bool = typer.Option(False, "--allow-custom-binary"),
        omp_stacksize: str | None = typer.Option(None, "--omp-stacksize"),
        sidecar: str | None = typer.Option(None, "--sidecar", help="engine JSON export for integrity cross-check"),
        upstream_log: str | None = typer.Option(None, "--upstream-log", help="ORCA .out / Gaussian .log for method provenance"),
        conversion: str | None = typer.Option(None, "--conversion", help="conversion.sha256/.json record for exports"),
        json_output: bool = typer.Option(False, "--json", help="emit compact JSON (default)"),
    ) -> None:
        """Validate and run one wavefunction analysis."""
        raise typer.Exit(_emit(_run(argparse.Namespace(
            file=file, analysis=analysis.value, params=params, timeout=timeout,
            threads=threads, binary=binary, output_dir=output_dir,
            allow_unverified=allow_unverified, allow_untested_version=allow_untested_version,
            allow_custom_binary=allow_custom_binary, omp_stacksize=omp_stacksize,
            sidecar=sidecar, upstream_log=upstream_log, conversion=conversion, json=json_output,
        ))))

    @_app.command("replay")
    def replay_command(
        manifest: str,
        output_dir: str = typer.Option(..., "--output-dir"),
        json_output: bool = typer.Option(False, "--json", help="emit compact JSON (default)"),
    ) -> None:
        """Re-execute a recorded manifest in a new directory."""
        raise typer.Exit(_emit(_replay(argparse.Namespace(manifest=manifest, output_dir=output_dir))))

    @_app.command("verify")
    def verify_command(
        manifest: str,
        json_output: bool = typer.Option(False, "--json", help="emit compact JSON (default)"),
    ) -> None:
        """Verify manifest, input, binary and artifact hashes."""
        raise typer.Exit(_emit(_verify(argparse.Namespace(manifest=manifest))))

    @_app.command("cite")
    def cite_command(
        analysis: str = typer.Option("all", "--analysis", help="analysis name or 'all'"),
    ) -> None:
        """Print mandatory Multiwfn and method citations."""
        raise typer.Exit(_emit(_cite(argparse.Namespace(analysis=analysis))))

    @_app.command("doctor")
    def doctor_command(binary: str | None = typer.Option(None, "--binary")) -> None:
        """Check Python, dependencies and Multiwfn binary."""
        raise typer.Exit(_emit(_doctor(argparse.Namespace(binary=binary))))

    @_app.command("alie")
    def alie_command(
        file: str,
        upstream_log: str | None = typer.Option(None, "--upstream-log"),
        params: list[str] | None = typer.Option(None, "--params"),
        threads: int = typer.Option(8, "--threads", min=1),
        output_dir: str | None = typer.Option(None, "--output-dir"),
        json_output: bool = typer.Option(False, "--json"),
    ) -> None:
        """Average local ionization energy surface-extrema analysis."""
        raise typer.Exit(_emit(_alie(argparse.Namespace(
            file=file, upstream_log=upstream_log, params=params, threads=threads,
            output_dir=output_dir, json=json_output))))

    @_app.command("bond-metrics")
    def bond_metrics_command(
        file: str,
        upstream_log: str | None = typer.Option(None, "--upstream-log"),
        bonds: str | None = typer.Option(None, "--bonds"),
        threads: int = typer.Option(8, "--threads", min=1),
        output_dir: str | None = typer.Option(None, "--output-dir"),
        json_output: bool = typer.Option(False, "--json"),
    ) -> None:
        """Mayer/Wiberg/Laplacian bond-order analysis."""
        raise typer.Exit(_emit(_bond_metrics(argparse.Namespace(
            file=file, upstream_log=upstream_log, bonds=bonds, threads=threads,
            output_dir=output_dir, json=json_output))))

    @_app.command("igmh")
    def igmh_command(
        file: str,
        fragments: str | None = typer.Option(None, "--fragments", help="two fragment atom lists: exact 1-based indices, NOT endpoint ranges; e.g. '[[1,2,3],[4,5]]' (IGMH only)"),
        upstream_log: str | None = typer.Option(None, "--upstream-log"),
        params: list[str] | None = typer.Option(None, "--params"),
        threads: int = typer.Option(8, "--threads", min=1),
        output_dir: str | None = typer.Option(None, "--output-dir"),
        json_output: bool = typer.Option(False, "--json"),
    ) -> None:
        """IGMH weak-interaction analysis."""
        raise typer.Exit(_emit(_igmh(argparse.Namespace(
            file=file, fragments=fragments, upstream_log=upstream_log, params=params,
            threads=threads, output_dir=output_dir, json=json_output))))

    @_app.command("iri")
    def iri_command(
        file: str,
        fragments: str | None = typer.Option(None, "--fragments", help="two fragment atom lists: exact 1-based indices, NOT endpoint ranges; e.g. '[[1,2,3],[4,5]]' (IGMH only)"),
        upstream_log: str | None = typer.Option(None, "--upstream-log"),
        params: list[str] | None = typer.Option(None, "--params"),
        threads: int = typer.Option(8, "--threads", min=1),
        output_dir: str | None = typer.Option(None, "--output-dir"),
        json_output: bool = typer.Option(False, "--json"),
    ) -> None:
        """IRI weak-interaction analysis."""
        raise typer.Exit(_emit(_iri(argparse.Namespace(
            file=file, fragments=fragments, upstream_log=upstream_log, params=params,
            threads=threads, output_dir=output_dir, json=json_output))))

    @_app.command("bdd")
    def bdd_command(
        structure: str,
        workdir: str = typer.Option(..., "--workdir"),
        method: str = typer.Option("B3LYP 6-31G*", "--method"),
        nprocs: int = typer.Option(16, "--nprocs", min=1),
        maxcore: int = typer.Option(2000, "--maxcore", min=1),
        charge: int = typer.Option(0, "--charge"),
        multiplicity: int = typer.Option(1, "--multiplicity", min=1),
        top_n: int = typer.Option(5, "--top-n", min=1),
        json_output: bool = typer.Option(False, "--json"),
    ) -> None:
        """Bond dual descriptor; runs local ORCA N/N+1/N-1 then Multiwfn BDD."""
        raise typer.Exit(_emit(_bdd(argparse.Namespace(
            structure=structure, workdir=workdir, method=method, nprocs=nprocs,
            maxcore=maxcore, charge=charge, multiplicity=multiplicity, top_n=top_n,
            json=json_output))))

    @_app.command("correspond")
    def correspond_command(
        file_a: str | None = typer.Argument(None),
        file_b: str | None = typer.Argument(None),
        tol: float = typer.Option(1e-2, "--tol"),
        tracked_pairs: str | None = typer.Option(None, "--tracked-pairs"),
        tracked_fragments: str | None = typer.Option(None, "--tracked-fragments"),
        fail_on_symmetry: bool = typer.Option(False, "--fail-on-symmetry"),
        path_json: str | None = typer.Option(None, "--path-json"),
        tau_margin: float = typer.Option(0.05, "--tau-margin"),
        fail_closed: bool = typer.Option(False, "--fail-closed"),
        json_output: bool = typer.Option(False, "--json"),
    ) -> None:
        """Symmetry/chirality-aware atom correspondence solver."""
        raise typer.Exit(_emit(_correspond(argparse.Namespace(
            file_a=file_a, file_b=file_b, tol=tol, tracked_pairs=tracked_pairs,
            tracked_fragments=tracked_fragments, fail_on_symmetry=fail_on_symmetry,
            path_json=path_json, tau_margin=tau_margin, fail_closed=fail_closed,
            json=json_output))))

    @_app.command("topology-audit")
    def topology_audit_command(
        manifest: str | None = typer.Argument(None),
        expected_chi: int = typer.Option(1, "--expected-chi"),
        no_poincare_hopf: bool = typer.Option(False, "--no-poincare-hopf"),
        nna_threshold_bohr: float = typer.Option(0.1, "--nna-threshold-bohr"),
        series_json: str | None = typer.Option(None, "--series-json"),
        json_output: bool = typer.Option(False, "--json"),
    ) -> None:
        """QTAIM stationarity, Poincare-Hopf completeness, NNA, and catastrophe tracker."""
        raise typer.Exit(_emit(_topology_audit(argparse.Namespace(
            manifest=manifest, expected_chi=expected_chi, no_poincare_hopf=no_poincare_hopf,
            nna_threshold_bohr=nna_threshold_bohr, series_json=series_json, json=json_output))))

    @_app.command("batch")
    def batch_command(
        plan: str,
        workers: int = typer.Option(1, "--workers", min=1),
        threads: int = typer.Option(1, "--threads", min=1),
        resume: bool = typer.Option(False, "--resume"),
        omp_stacksize: str = typer.Option("512M", "--omp-stacksize"),
        output_dir: str | None = typer.Option(None, "--output-dir"),
        binary: str | None = typer.Option(None, "--binary"),
        allow_untested_version: bool = typer.Option(False, "--allow-untested-version"),
        allow_custom_binary: bool = typer.Option(False, "--allow-custom-binary"),
        json_output: bool = typer.Option(False, "--json"),
    ) -> None:
        """Two-level (W, T) parallel batch scheduler with verified resume."""
        raise typer.Exit(_emit(_batch(argparse.Namespace(
            plan=plan, workers=workers, threads=threads, resume=resume,
            omp_stacksize=omp_stacksize, output_dir=output_dir, binary=binary,
            allow_untested_version=allow_untested_version,
            allow_custom_binary=allow_custom_binary, json=json_output))))

    @_app.command("series")
    def series_command(
        plan: str,
        records: str,
        json_output: bool = typer.Option(False, "--json"),
    ) -> None:
        """Verify a distance/angle/dihedral/coordinate series against a plan."""
        raise typer.Exit(_emit(_series_cmd(argparse.Namespace(
            plan=plan, records=records, json=json_output))))

    @_app.command("cross-verify")
    def cross_verify_command(
        manifest: str,
        wavefunction: str | None = typer.Option(None, "--wavefunction"),
        pos_tol_bohr: float = typer.Option(1e-4, "--pos-tol-bohr"),
        require_endpoints: bool = typer.Option(False, "--require-endpoints"),
        rho_tol: float = typer.Option(1e-6, "--rho-tol"),
        lap_tol: float = typer.Option(1e-5, "--lap-tol"),
        json_output: bool = typer.Option(False, "--json"),
    ) -> None:
        """Independently cross-verify Multiwfn AIM BCPs with the pure-stdlib AO density engine."""
        raise typer.Exit(_emit(_cross_verify(argparse.Namespace(
            manifest=manifest, wavefunction=wavefunction, pos_tol_bohr=pos_tol_bohr,
            require_endpoints=require_endpoints, rho_tol=rho_tol, lap_tol=lap_tol, json=json_output))))

    @_app.command("mcp")
    def mcp_command() -> None:
        """Start the optional FastMCP server (requires waveledger[mcp])."""
        raise typer.Exit(_emit(_mcp_cmd(argparse.Namespace())))
else:  # pragma: no cover - depends on environment
    _app = None


def _emit(pair: tuple[dict[str, Any], int]) -> int:
    payload, code = pair
    print(_json(payload))
    return code


def app_main() -> None:
    """Entry point used by installed console scripts."""
    if _app is not None:
        _app()
    else:
        raise SystemExit(main())


if __name__ == "__main__":  # pragma: no cover
    app_main()
