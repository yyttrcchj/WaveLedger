"""Reproducible Mayer, Wiberg and Laplacian bond orders via Multiwfn 9.

All unique off-diagonal atom pairs are exported to JSON. ``bonds=None`` means
all pairs; a sequence of 1-based pairs selects/reorders the returned bonds.
The full matrices are retained in each method's ``methods`` mapping, and for
open-shell wavefunctions all spin-resolved blocks (``alpha``, ``beta``,
``total``, ``mixed_density``) are parsed strictly and exposed under
``method_blocks`` without ever confusing the alpha block for the total matrix.
"""
from __future__ import annotations

import json
import math
import re
import shutil
import time
import uuid
from pathlib import Path
from typing import Any, Mapping, Sequence

from . import guardrails, provenance
from ._pty import (
    check_binary_pin,
    normalise_terminal_text as _normalise,
    resolve_omp_stacksize,
    run_pty_session,
)
from .runner import build_version, resolve_binary, sha256_file

ANALYSIS = "bond_metrics"
SCHEMA_VERSION = "1.0"
METHODS = ("mayer", "wiberg", "lbo")
MATRIX_LABELS = {
    "mayer": "Bond order matrix",
    "wiberg": "Bond order matrix",
    "lbo": "Laplacian bond order matrix",
}
MAIN_MENU = "Main function menu"
BOND_MENU = "Bond order analysis"
MATRIX_PROMPT = "If outputting bond order matrix to bndmat.txt in current folder? (y/n)"
NUMBER = r"[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[EeDd][-+]?\d+)?"
ROW_RE = re.compile(rf"^\s*(\d+)\s+({NUMBER}(?:\s+{NUMBER}){{0,4}})\s*$")
BLOCK_HEADER_RE = re.compile(r"^\s*\*{2,}\s*(.+?)\s*\*{2,}\s*$")


def normalize_bonds(
    bonds: Sequence[Sequence[int]] | None,
    atom_count: int | None = None,
) -> list[list[int]] | None:
    """Validate/canonicalize distinct 1-based pairs; None means all pairs."""
    if bonds is None:
        return None
    if isinstance(bonds, (str, bytes, Mapping)):
        raise ValueError("bonds must be a sequence of 1-based (i,j) pairs")
    result, seen = [], set()
    for pair in bonds:
        if isinstance(pair, (str, bytes, Mapping)):
            raise ValueError("each bond must be a sequence of two atom indices")
        values = list(pair)
        if len(values) != 2 or any(isinstance(x, bool) or not isinstance(x, int) for x in values):
            raise ValueError("each bond must contain exactly two integer atom indices")
        i, j = sorted(values)
        if i < 1 or j < 1 or i == j:
            raise ValueError("bond indices must be distinct positive 1-based integers")
        if atom_count is not None and (i > atom_count or j > atom_count):
            raise ValueError(f"bond {(i, j)} exceeds atom count {atom_count}")
        if (i, j) not in seen:
            result.append([i, j])
            seen.add((i, j))
    return result


def _classify_block_header(header_text: str, expected_label: str) -> str | None:
    """Classify a Multiwfn showmatgau matrix title into a canonical spin block."""
    lowered = header_text.strip().lower()
    if "for alpha electrons" in lowered or "for alpha spin" in lowered:
        return "alpha"
    if "for beta electrons" in lowered or "for beta spin" in lowered:
        return "beta"
    if "for all electrons" in lowered or "all electrons" in lowered or "total delocalization index matrix" in lowered:
        return "total"
    if "from mixed density" in lowered:
        return "mixed_density"
    if expected_label.lower() in lowered:
        return "single"
    return None


def _parse_single_matrix_lines(
    lines: Sequence[str],
    atom_count: int,
    block_name: str,
) -> dict[tuple[int, int], float]:
    """Parse one 5-column Gaussian-style matrix block into upper-triangular pairs."""
    header: list[int] = []
    records: dict[int, dict[int, float]] = {}
    for raw in lines:
        line = raw.strip()
        if not line or line.startswith("Note"):
            continue
        fields = line.split()
        if fields and all(re.fullmatch(r"\d+", token) for token in fields):
            header = [int(token) for token in fields]
            continue
        match = ROW_RE.match(line)
        if not match or not header:
            if re.search(r"\b(?:nan|[-+]?inf(?:inity)?)\b", line, re.I):
                raise ValueError(f"non-finite bond order in matrix ({block_name})")
            raise ValueError(f"unrecognized bndmat.txt line in {block_name}: {line!r}")
        row_index = int(match.group(1))
        values = [float(token.replace("D", "E").replace("d", "e")) for token in match.group(2).split()]
        if len(values) > len(header):
            raise ValueError(f"matrix row has more values than its column header ({block_name})")
        if any(not math.isfinite(value) for value in values):
            raise ValueError(f"non-finite bond order in matrix ({block_name})")
        records.setdefault(row_index, {}).update(zip(header[: len(values)], values))

    if not records:
        raise ValueError(f"bond order matrix has no numeric rows ({block_name})")
    all_cols = {col for row_map in records.values() for col in row_map}
    dimension = max(max(records), max(all_cols) if all_cols else 0)
    if dimension != atom_count or len(records) != atom_count:
        raise ValueError(
            f"matrix dimension {dimension}/{len(records)} != atom count {atom_count} ({block_name})"
        )
    if any(row not in records or row not in records[row] for row in range(1, atom_count + 1)):
        raise ValueError(f"bond order matrix is incomplete ({block_name})")
    result: dict[tuple[int, int], float] = {}
    for i in range(1, atom_count + 1):
        for j in range(i + 1, atom_count + 1):
            if j not in records[i] or i not in records[j]:
                raise ValueError(f"missing matrix entry {i},{j} ({block_name})")
            a, b = records[i][j], records[j][i]
            if not math.isclose(a, b, rel_tol=1e-10, abs_tol=1e-10):
                raise ValueError(f"asymmetric bond order matrix entry {i},{j} ({block_name})")
            result[(i, j)] = a
    return result


def parse_bond_matrix_structured(
    text: str,
    atom_count: int,
    expected_label: str = "Bond order matrix",
) -> dict[str, Any]:
    """Strictly parse closed-shell (1-block) or open-shell (4-block) ``bndmat.txt``.

    Multiwfn ``bondorder.f90:266-273`` emits a single ``Bond order matrix`` for
    restricted closed-shell wavefunctions and four explicitly labelled blocks
    (``for alpha electrons``, ``for beta electrons``, ``for all electrons``,
    ``from mixed density``) for unrestricted/ROHF open-shell Mayer and Wiberg
    calculations, while LBO always emits one ``Laplacian bond order matrix``.

    This parser never silently substitutes the alpha matrix for the total
    matrix; if spin-resolved blocks are present, ``for all electrons`` is
    mandatory.
    """
    if expected_label.lower() not in text.lower():
        raise ValueError(f"missing matrix label {expected_label!r}")

    lines = text.splitlines()
    raw_blocks: list[tuple[str, str, list[str]]] = []
    current_key: str | None = None
    current_title: str | None = None
    current_lines: list[str] = []

    for line in lines:
        stripped = line.strip()
        header_match = BLOCK_HEADER_RE.match(stripped)
        if header_match:
            title = header_match.group(1).strip()
            block_key = _classify_block_header(title, expected_label)
            if block_key is not None:
                if current_key is not None:
                    raw_blocks.append((current_key, current_title or "", current_lines))
                current_key = block_key
                current_title = title
                current_lines = []
                continue
        elif expected_label.lower() in stripped.lower() and not ROW_RE.match(stripped):
            block_key = _classify_block_header(stripped, expected_label)
            if block_key is not None:
                if current_key is not None:
                    raw_blocks.append((current_key, current_title or "", current_lines))
                current_key = block_key
                current_title = stripped
                current_lines = []
                continue
        if current_key is not None:
            current_lines.append(line)

    if current_key is not None:
        raw_blocks.append((current_key, current_title or "", current_lines))

    if not raw_blocks:
        raise ValueError(f"missing matrix label {expected_label!r}")

    parsed_blocks: dict[str, dict[tuple[int, int], float]] = {}
    block_labels: dict[str, str] = {}
    for key, title, block_lines in raw_blocks:
        canonical_key = "total" if key == "single" else key
        if canonical_key in parsed_blocks:
            raise ValueError(f"duplicate bond order matrix block {canonical_key!r}")
        parsed_blocks[canonical_key] = _parse_single_matrix_lines(block_lines, atom_count, title)
        block_labels[canonical_key] = title

    is_open_shell = any(k in parsed_blocks for k in ("alpha", "beta", "mixed_density"))
    if is_open_shell:
        if "total" not in parsed_blocks:
            raise ValueError(
                "open-shell bond order file is missing the required 'for all electrons' total block; "
                "refusing to substitute alpha/beta component"
            )
        if "alpha" not in parsed_blocks or "beta" not in parsed_blocks:
            raise ValueError(
                "open-shell bond order file is missing alpha or beta spin component block"
            )
    elif "total" not in parsed_blocks:
        raise ValueError(f"missing total matrix block for {expected_label!r}")

    return {
        "is_open_shell": is_open_shell,
        "total": parsed_blocks["total"],
        "blocks": parsed_blocks,
        "block_labels": block_labels,
    }


def parse_bond_matrix(
    text: str,
    atom_count: int,
    expected_label: str = "Bond order matrix",
    *,
    return_blocks: bool = False,
) -> dict[tuple[int, int], float] | dict[str, Any]:
    """Parse Multiwfn Gaussian-style 5-column frames into off-diagonal pairs.

    Returns the total bond-order matrix (``for all electrons`` for open-shell,
    single matrix for closed-shell/LBO). Pass ``return_blocks=True`` (or call
    :func:`parse_bond_matrix_structured`) to retrieve all spin-resolved blocks.
    """
    structured = parse_bond_matrix_structured(text, atom_count, expected_label)
    if return_blocks:
        return structured
    return structured["total"]


def _plan(method: str = "mayer") -> list[tuple[str, str]]:
    """One independent native session per bond-order method."""
    code = {"mayer": "1", "wiberg": "3", "lbo": "8"}[method]
    completion = (
        "Done, bond order matrix has been outputted to bndmat.txt"
        if method == "lbo"
        else "Result have been outputted to bndmat.txt"
    )
    return [
        (MAIN_MENU, "9"),
        (BOND_MENU, code),
        (MATRIX_PROMPT, "y"),
        (completion, "0"),
        (MAIN_MENU, "q"),
    ]


def _settings(threads: int) -> str:
    return (
        "; Generated by waveledger.bond_metrics\n"
        f"  nthreads= {threads}\n  isilent= 1\n"
        "  iautointgrid= 1\n  bndordthres= 0.05\n"
    )


def _execute_single(
    input_path: str | Path,
    workdir: Path,
    method: str,
    threads: int = 8,
    timeout: float = 300,
    binary: str | None = None,
    *,
    allow_untested_version: bool = False,
    allow_custom_binary: bool = False,
    omp_stacksize: str | None = None,
) -> dict[str, Any]:
    """Run one method in a fresh absolute-path sandbox with streaming logs."""
    source, workdir = Path(input_path).resolve(), Path(workdir).expanduser().resolve()
    workdir.mkdir(parents=True, exist_ok=False)
    copied = workdir / source.name
    shutil.copy2(source, copied)
    settings_path = workdir / "settings.ini"
    settings_path.write_text(_settings(threads), encoding="utf-8")
    executable = resolve_binary(binary)
    version = build_version(str(executable))
    plan = _plan(method)
    terminal_path = workdir / "terminal.txt"
    stdout_path = workdir / "stdout.txt"
    stderr_path = workdir / "stderr.txt"
    stack = resolve_omp_stacksize(omp_stacksize, default="256M")
    started = time.monotonic()

    def _match_bond_prompt(normalised: str, cursor: int, marker: str) -> int:
        position = normalised.find(_normalise(marker), cursor)
        if position < 0:
            return -1
        tail = normalised[position:]
        if marker == MATRIX_PROMPT and tail.strip() != _normalise(marker).strip():
            return -1
        if marker == MAIN_MENU and "300 Other functions (Part 3)" not in tail:
            return -1
        if marker == BOND_MENU and "20 Bond order density (BOD) and natural adaptive orbital (NAdO) analyses" not in tail:
            return -1
        return position

    def _on_step_sent(marker: str, _response: str, _sent_count: int) -> None:
        if marker.startswith(("Result have been outputted", "Done, bond order matrix")):
            matrix = workdir / "bndmat.txt"
            if not matrix.is_file():
                raise RuntimeError("native export completion without bndmat.txt")
            shutil.copy2(matrix, workdir / f"{method}_bndmat.txt")

    exit_code: int | None = None
    status = "error"
    plan_index = 0
    peak_rss_kb: int | None = None
    runtime_info: dict[str, Any] = {
        "allow_untested_version": allow_untested_version,
        "allow_custom_binary": allow_custom_binary,
        "omp_stacksize": stack,
    }
    try:
        pty_res = run_pty_session(
            [str(executable), str(copied)],
            workdir,
            plan,
            timeout=timeout,
            threads=threads,
            omp_stacksize=stack,
            stdout_path=stdout_path,
            stderr_path=stderr_path,
            terminal_path=terminal_path,
            merge_stderr=False,
            check_version_banner=True,
            allow_untested_version=allow_untested_version,
            send_immediately=False,
            matcher=_match_bond_prompt,
            on_step_sent=_on_step_sent,
            wait_timeout=10.0,
        )
        exit_code = pty_res["exit_code"]
        plan_index = pty_res["responses_sent"]
        peak_rss_kb = pty_res["peak_rss_kb"]
        if pty_res["observed_version"]:
            version = dict(version, version=pty_res["observed_version"])
        pin = check_binary_pin(version["version"], version["binary_sha256"], allow_custom_binary=allow_custom_binary)
        runtime_info.update(pty_res["version_info"])
        runtime_info["binary_pinned"] = pin["binary_pinned"]
        runtime_info["rlimit_stack"] = pty_res.get("rlimit_stack")
        if pty_res["timed_out"]:
            status = "timeout"
        elif plan_index == len(plan) and exit_code == 0:
            status = "success"
        else:
            status = "error"
    except Exception as exc:
        status = "error"
        existing_err = stderr_path.read_bytes() if stderr_path.is_file() else b""
        stderr_path.write_bytes(existing_err + f"{type(exc).__name__}: {exc}\n".encode("utf-8"))
        if not stdout_path.is_file():
            stdout_path.write_bytes(b"")
        if not terminal_path.is_file():
            terminal_path.write_bytes(stdout_path.read_bytes())

    return {
        "status": status,
        "exit_code": exit_code,
        "workdir": str(workdir),
        "method": method,
        "stdout_path": str(stdout_path),
        "stderr_path": str(stderr_path),
        "terminal_path": str(terminal_path),
        "settings_path": str(settings_path),
        "settings": settings_path.read_text(encoding="utf-8"),
        "settings_sha256": sha256_file(settings_path),
        "input_sha256": sha256_file(copied),
        "version": version,
        "binary_path": str(executable),
        "binary_sha256": version["binary_sha256"],
        "build_fingerprint": version["build_fingerprint"],
        "command": [str(executable), str(copied)],
        "responses": [r for _, r in plan],
        "responses_sent": plan_index,
        "elapsed_seconds": round(time.monotonic() - started, 6),
        "peak_rss_kb": peak_rss_kb,
        "runtime": runtime_info,
    }


def execute_local(
    input_path: str | Path,
    workdir: Path,
    threads: int = 8,
    timeout: float = 900,
    binary: str | None = None,
    *,
    allow_untested_version: bool = False,
    allow_custom_binary: bool = False,
    omp_stacksize: str | None = None,
) -> dict[str, Any]:
    """Run independent Mayer/Wiberg/LBO sessions; retain partial failure evidence."""
    source, workdir = Path(input_path).resolve(), Path(workdir).expanduser().resolve()
    workdir.mkdir(parents=True, exist_ok=False)
    sessions = {}
    for method in METHODS:
        sessions[method] = _execute_single(
            source,
            workdir / method,
            method,
            threads=threads,
            timeout=timeout,
            binary=binary,
            allow_untested_version=allow_untested_version,
            allow_custom_binary=allow_custom_binary,
            omp_stacksize=omp_stacksize,
        )
    first = sessions["mayer"]
    required_ok = all(sessions[m]["status"] == "success" for m in ("mayer", "wiberg"))
    status = "success" if required_ok else "error"
    return {
        "status": status,
        "exit_code": first["exit_code"],
        "workdir": str(workdir),
        "stdout_path": first["stdout_path"],
        "stderr_path": first["stderr_path"],
        "terminal_path": first["terminal_path"],
        "settings_path": first["settings_path"],
        "settings": first["settings"],
        "settings_sha256": first["settings_sha256"],
        "input_sha256": first["input_sha256"],
        "version": first["version"],
        "binary_path": first["binary_path"],
        "binary_sha256": first["binary_sha256"],
        "build_fingerprint": first["build_fingerprint"],
        "command": first["command"],
        "responses": [r for s in sessions.values() for r in s["responses"][: s["responses_sent"]]],
        "responses_sent": sum(s["responses_sent"] for s in sessions.values()),
        "sessions": sessions,
        "elapsed_seconds": round(sum(s["elapsed_seconds"] for s in sessions.values()), 6),
        "runtime": first.get("runtime"),
    }


def _distance_angstrom(md: Mapping[str, Any], i: int, j: int) -> float | None:
    coordinates = md.get("coordinates")
    if not coordinates or md.get("coordinates_unit") not in {"angstrom", "bohr"}:
        return None
    factor = 0.529177210903 if md["coordinates_unit"] == "bohr" else 1.0
    return math.dist(coordinates[3 * (i - 1) : 3 * i], coordinates[3 * (j - 1) : 3 * j]) * factor


def _artifact(path: Path, kind: str) -> dict[str, Any]:
    return {
        "path": str(path.resolve()),
        "sha256": sha256_file(path),
        "bytes": path.stat().st_size,
        "kind": kind,
    }


def analyze_bond_metrics(
    input_path: str,
    upstream_log: str | None = None,
    bonds: Sequence[Sequence[int]] | None = None,
    threads: int = 8,
    output_dir: str | None = None,
    *,
    binary: str | None = None,
    timeout: float = 900,
    allow_untested_version: bool = False,
    allow_custom_binary: bool = False,
    omp_stacksize: str | None = None,
) -> dict:
    """Run Mayer/Wiberg and attempt LBO, returning compact evidence and handles.

    Mayer and Wiberg are required for success. LBO is reported independently;
    its failure is an explicit partial result, never fabricated bond orders.
    For open-shell wavefunctions, ``methods[method]`` contains the total
    (``for all electrons``) bond orders and ``method_blocks[method]`` preserves
    all parsed blocks (``alpha``, ``beta``, ``total``, ``mixed_density``).
    """
    if isinstance(threads, bool) or not isinstance(threads, int) or threads < 1:
        raise ValueError("threads must be a positive integer")
    source = Path(input_path).expanduser().resolve()
    if not source.is_file():
        raise FileNotFoundError(f"input wavefunction not found: {source}")
    md = guardrails.inspect_wavefunction(source, upstream_log=upstream_log)
    if not md.get("ok"):
        raise ValueError(f"wavefunction rejected ({md.get('error_code')}): {'; '.join(md.get('errors', []))}")
    if md.get("periodic"):
        raise ValueError("periodic wavefunctions are unsupported for bond-order analysis")
    requested_pairs = normalize_bonds(bonds, md["atom_count"])
    base = Path(output_dir or (Path.cwd() / "runs")).expanduser().resolve()
    workdir = base / f"bondmetrics-{time.strftime('%Y%m%dT%H%M%SZ', time.gmtime())}-{uuid.uuid4().hex[:10]}"
    execution = execute_local(
        source,
        workdir,
        threads=threads,
        timeout=timeout,
        binary=binary,
        allow_untested_version=allow_untested_version,
        allow_custom_binary=allow_custom_binary,
        omp_stacksize=omp_stacksize,
    )
    result: dict[str, Any] = {
        "schema_version": SCHEMA_VERSION,
        "analysis": ANALYSIS,
        "status": execution["status"],
        "input_path": str(source),
        "upstream_log": str(Path(upstream_log).resolve()) if upstream_log else None,
        "input_metadata": md,
        "requested_bonds": requested_pairs,
        "selection": "specified" if requested_pairs is not None else "all_unique_pairs",
        "workdir": execution["workdir"],
        "stdout_path": execution["stdout_path"],
        "stderr_path": execution["stderr_path"],
        "execution": execution,
        "is_open_shell": False,
        "methods": {},
        "method_blocks": {},
        "bonds": [],
        "method_status": {m: s["status"] for m, s in execution["sessions"].items()},
        "warnings": list(md.get("parse_warnings", [])),
        "menu_paths": {
            "mayer": [9, 1, "output bndmat.txt=y"],
            "wiberg": [9, 3, "output bndmat.txt=y"],
            "lbo": [9, 8, "output bndmat.txt=y"],
        },
        "limitations": [
            "Bond orders are method-dependent wavefunction indices, not formal integer bond orders.",
            "LBO uses Becke fuzzy space with modified Tian-Lu radii and Multiwfn's adaptive 45 x 302 grid.",
            "All unique pairs are calculated; geometrically nonbonded pairs may have nonzero indices.",
            "Matrix entries are printed to 8 decimals; LBO does not replace topology or other bonding evidence.",
        ],
    }
    matrices: dict[str, dict[tuple[int, int], float]] = {}
    structured_by_method: dict[str, dict[str, Any]] = {}
    artifacts: list[dict[str, Any]] = []
    for method in METHODS:
        session = execution["sessions"][method]
        matrix_path = Path(session["workdir"]) / f"{method}_bndmat.txt"
        if session["status"] == "success" and matrix_path.is_file():
            try:
                structured = parse_bond_matrix_structured(
                    matrix_path.read_text(encoding="utf-8"),
                    md["atom_count"],
                    MATRIX_LABELS[method],
                )
                structured_by_method[method] = structured
                matrices[method] = structured["total"]
                if structured["is_open_shell"]:
                    result["is_open_shell"] = True
                artifacts.append(_artifact(matrix_path, "bond_order_matrix"))
            except (OSError, ValueError) as exc:
                result["method_status"][method] = "error"
                result["warnings"].append(f"{method} matrix parse failed: {exc}")
        else:
            result["warnings"].append(f"{method} did not complete; no bond orders reported for this method")
    if not all(m in matrices for m in ("mayer", "wiberg")):
        result["status"] = "error"
        result["error"] = "Mayer and Wiberg are required; inspect per-session evidence"
        return result
    pairs = requested_pairs if requested_pairs is not None else [list(pair) for pair in matrices["mayer"]]
    for i, j in pairs:
        values = {method: matrix[(i, j)] for method, matrix in matrices.items()}
        bond_record: dict[str, Any] = {
            "atom_i": i,
            "atom_j": j,
            "element_i": md["elements"][i - 1],
            "element_j": md["elements"][j - 1],
            "distance_angstrom": _distance_angstrom(md, i, j),
            "bond_order": values,
            "has_negative_component": any(value < 0 for value in values.values()),
        }
        if result["is_open_shell"]:
            bond_record["spin_blocks"] = {
                method: {
                    block_name: block_mat[(i, j)]
                    for block_name, block_mat in structured_by_method[method]["blocks"].items()
                }
                for method in matrices
            }
        result["bonds"].append(bond_record)
    result["methods"] = {
        method: {f"{i}-{j}": value for (i, j), value in matrix.items()}
        for method, matrix in matrices.items()
    }
    result["method_blocks"] = {
        method: {
            "is_open_shell": structured_by_method[method]["is_open_shell"],
            "blocks": {
                block_name: {f"{i}-{j}": value for (i, j), value in block_mat.items()}
                for block_name, block_mat in structured_by_method[method]["blocks"].items()
            },
        }
        for method in matrices
    }
    for session in execution["sessions"].values():
        for key, kind in (
            ("stdout_path", "stdout"),
            ("stderr_path", "stderr"),
            ("terminal_path", "terminal"),
            ("settings_path", "settings"),
        ):
            artifacts.append(_artifact(Path(session[key]), kind))
    result["artifacts"] = artifacts
    result["version"] = execution["version"]
    result["binary_path"] = execution["binary_path"]
    result["binary_sha256"] = execution["binary_sha256"]
    result["input_sha256"] = execution["input_sha256"]
    result["build_fingerprint"] = execution["build_fingerprint"]
    result["settings_path"] = execution["settings_path"]
    result["settings"] = execution["settings"]
    result["settings_sha256"] = execution["settings_sha256"]
    result["runtime"] = execution.get("runtime")
    result_path = workdir / "result.json"
    task = {
        "analysis": ANALYSIS,
        "input_path": str(source),
        "parameters": {"mayer": True, "wiberg": True, "lbo": True, "bonds": requested_pairs},
        "units": {"bond_order": "dimensionless", "distance": "angstrom"},
        "menu_paths": result["menu_paths"],
        "timeout": timeout,
        "threads": threads,
        "binary_path": execution["binary_path"],
        "policy": {
            "allow_untested_version": allow_untested_version,
            "allow_custom_binary": allow_custom_binary,
        },
    }
    manifest_result = dict(result, artifacts=artifacts)
    manifest = provenance.make_manifest(manifest_result, task)
    provenance.write_manifest(workdir / "manifest.json", manifest)
    result["manifest_path"] = str(workdir / "manifest.json")
    result_path.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    result["artifacts"].append(_artifact(result_path, "result"))
    result["artifacts"].append(_artifact(workdir / "manifest.json", "manifest"))
    return result
