"""Unified POSIX pseudo-terminal driver and Multiwfn version prompt registry.

Consolidates prompt-gated Multiwfn execution across runner, ALIE, bond_metrics,
IGMH/IRI, and reactivity (BDD) modules. Pure Python standard library only.
"""
from __future__ import annotations

import errno
import mmap
import os
import re
import select
import signal
import subprocess
import time
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Callable, Mapping, Sequence

try:
    import pty
except ImportError:  # pragma: no cover - non-POSIX host
    pty = None  # type: ignore[assignment]

try:
    import termios
except ImportError:  # pragma: no cover - non-POSIX host
    termios = None  # type: ignore[assignment]

try:
    import resource
except ImportError:  # pragma: no cover - non-POSIX host
    resource = None  # type: ignore[assignment]


VERSION_RE = re.compile(r"Version\s+(\d{4}\.\d+\.\d+)", re.I)
_ANSI_RE = re.compile(r"\x1b(?:\[[0-?]*[ -/]*[@-~]|\][^\x07]*(?:\x07|\x1b\\))")
_STACKSIZE_RE = re.compile(r"^\d+[KMGkmg]?$")


@dataclass(frozen=True)
class PromptProfile:
    """Version-specific Multiwfn banner, pinned hash, and menu markers."""

    version: str
    linux_nogui_sha256: str
    markers: Mapping[str, str] = field(default_factory=dict)
    notes: str = ""


_COMMON_MARKERS: dict[str, str] = {
    "main_menu": "Main function menu",
    "main_menu_tail": "300 Other functions (Part 3)",
    "population_menu": "Population analysis and atomic charges",
    "adch_choice": "Atomic dipole corrected Hirshfeld atomic charge (ADCH)",
    "atomic_density": "This task requests atomic densities",
    "adch_summary": "Atomic dipole moment corrected (ADC) charges",
    "topology_menu": "Topology analysis",
    "cp_summary": "Summary of found CPs",
    "cpprop_done": "Done! The results have been outputted to",
    "cp_file_done": "Done! The results have been outputted to CPprop.txt",
    "bpcp_done": "Done! All critical points and bond paths have been exported to bpcp.txt",
    "process_paths_menu": "Process paths",
    "surface_menu": "Quantitative Molecular Surface Analysis",
    "surface_post": "Post-processing menu",
    "surface_finished": "Surface analysis finished!",
    "bond_menu": "Bond order analysis",
    "bond_menu_tail": "20 Bond order density (BOD) and natural adaptive orbital (NAdO) analyses",
    "bond_matrix_prompt": "If outputting bond order matrix to bndmat.txt in current folder? (y/n)",
    "weak_interaction_menu": "Visual study of weak interaction",
    "cdft_menu": "Conceptual density functional theory",
    "cdft_bdd_export": "Do you want to export BDD of all bonds",
    "cdft_bdd_done": "Exporting finished!",
}

PROMPT_PROFILES: dict[str, PromptProfile] = {
    "2026.12.11": PromptProfile(
        version="2026.12.11",
        linux_nogui_sha256="d2647db4cc1339f622dde11e2c72428f81a1a41101eb48b794cf15777db9ea28",
        markers=dict(_COMMON_MARKERS),
        notes="Verified Linux noGUI release 2026.12.11.",
    ),
    "2026.12.3": PromptProfile(
        version="2026.12.3",
        linux_nogui_sha256="8f12724dc702fa3fcd33f30514614dfef7933899303656af5ade3dab953eb628",
        markers=dict(_COMMON_MARKERS),
        notes="Verified Linux noGUI release 2026.12.3.",
    ),
}

DEFAULT_PROFILE_VERSION = "2026.12.11"


def supported_versions() -> tuple[str, ...]:
    """Return natively supported Multiwfn release strings."""
    return tuple(PROMPT_PROFILES.keys())


def get_prompt_profile(
    version: str | None,
    *,
    allow_untested_version: bool = False,
) -> PromptProfile:
    """Resolve a PromptProfile for ``version`` or fail closed unless allowed."""
    if version in PROMPT_PROFILES:
        return PROMPT_PROFILES[version]
    if allow_untested_version:
        base = PROMPT_PROFILES[DEFAULT_PROFILE_VERSION]
        return PromptProfile(
            version=str(version or "unknown"),
            linux_nogui_sha256="",
            markers=dict(base.markers),
            notes=f"Untested Multiwfn version {version!r} permitted via allow_untested_version=True.",
        )
    expected = ", ".join(supported_versions())
    raise RuntimeError(
        f"unsupported Multiwfn version {version}; expected one of {expected}"
    )


def validate_version_banner(
    version: str | None,
    *,
    allow_untested_version: bool = False,
) -> dict[str, Any]:
    """Validate an observed Multiwfn banner version against PROMPT_PROFILES."""
    pinned = version in PROMPT_PROFILES
    if not pinned and not allow_untested_version:
        expected = ", ".join(supported_versions())
        raise RuntimeError(
            f"unsupported Multiwfn version {version}; expected one of {expected}"
        )
    return {
        "observed_version": version,
        "version_pinned": pinned,
        "untested_version": not pinned,
        "profile_version": version if pinned else DEFAULT_PROFILE_VERSION,
    }


def check_binary_pin(
    version: str | None,
    binary_sha256: str | None,
    *,
    allow_custom_binary: bool = False,
    strict: bool = False,
) -> dict[str, Any]:
    """Check whether ``binary_sha256`` matches the pinned release digest."""
    profile = PROMPT_PROFILES.get(str(version or ""))
    expected_sha = profile.linux_nogui_sha256 if profile else None
    pinned = bool(expected_sha and binary_sha256 and binary_sha256 == expected_sha)
    if strict and not pinned and not allow_custom_binary:
        raise RuntimeError(
            f"binary SHA-256 {binary_sha256!r} does not match pinned digest "
            f"{expected_sha!r} for Multiwfn {version!r}; pass --allow-custom-binary to override"
        )
    return {
        "binary_pinned": pinned,
        "expected_binary_sha256": expected_sha,
        "custom_binary": not pinned,
        "allow_custom_binary": bool(allow_custom_binary),
    }


def normalise_terminal_text(text: str) -> str:
    """Strip ANSI escape codes and collapse runs of whitespace."""
    return re.sub(r"\s+", " ", _ANSI_RE.sub("", text).replace("\r", ""))


def resolve_omp_stacksize(
    omp_stacksize: str | None = None,
    *,
    default: str = "256M",
) -> str:
    """Resolve and validate OpenMP stack size string (e.g. ``512M``)."""
    chosen = (
        omp_stacksize
        if omp_stacksize is not None
        else (
            os.environ.get("WAVELEDGER_OMP_STACKSIZE")
            or os.environ.get("OMP_STACKSIZE")
            or default
        )
    )
    value = str(chosen).strip()
    if not _STACKSIZE_RE.fullmatch(value):
        raise ValueError(
            f"invalid OMP_STACKSIZE {chosen!r}; expected digits with optional K/M/G suffix (e.g. '512M')"
        )
    return value


def parse_stacksize_bytes(stacksize: str) -> int:
    """Convert a validated stacksize string (e.g. ``256M``, ``1G``) to bytes."""
    value = resolve_omp_stacksize(stacksize)
    suffix = value[-1].upper()
    multipliers = {"K": 1024, "M": 1024**2, "G": 1024**3}
    if suffix in multipliers:
        return int(value[:-1]) * multipliers[suffix]
    return int(value)


def _format_rlimit_value(value: int | None) -> int | str | None:
    if value is None:
        return None
    inf = getattr(resource, "RLIM_INFINITY", -1) if resource is not None else -1
    if value == inf:
        return "unlimited"
    return int(value)


def _compute_target_stack_limit(
    soft: int,
    hard: int,
    requested_bytes: int | None = None,
    *,
    infinity: int | None = None,
) -> int:
    """Compute the highest permissible soft RLIMIT_STACK value without lowering it."""
    if requested_bytes is not None:
        if isinstance(requested_bytes, bool) or not isinstance(requested_bytes, int) or requested_bytes <= 0:
            raise ValueError("rlimit_stack_bytes must be a positive integer or None")
    inf = (
        infinity
        if infinity is not None
        else (getattr(resource, "RLIM_INFINITY", -1) if resource is not None else -1)
    )
    if soft == inf:
        return soft
    if requested_bytes is None:
        if hard == inf:
            return hard
        return max(soft, hard)
    if hard == inf:
        return max(soft, requested_bytes)
    return min(hard, max(soft, requested_bytes))


def plan_rlimit_stack(
    requested_bytes: int | None = None,
    *,
    enabled: bool = True,
) -> dict[str, Any]:
    """Inspect current POSIX ``RLIMIT_STACK`` and compute the child target limit."""
    if requested_bytes is not None:
        if isinstance(requested_bytes, bool) or not isinstance(requested_bytes, int) or requested_bytes <= 0:
            raise ValueError("rlimit_stack_bytes must be a positive integer or None")
    if resource is None or not hasattr(resource, "RLIMIT_STACK"):
        return {
            "supported": False,
            "enabled": bool(enabled),
            "soft_before": None,
            "hard": None,
            "target_soft": None,
            "elevated": False,
        }
    try:
        soft, hard = resource.getrlimit(resource.RLIMIT_STACK)
    except (OSError, ValueError):
        return {
            "supported": False,
            "enabled": bool(enabled),
            "soft_before": None,
            "hard": None,
            "target_soft": None,
            "elevated": False,
        }
    target = _compute_target_stack_limit(soft, hard, requested_bytes) if enabled else soft
    return {
        "supported": True,
        "enabled": bool(enabled),
        "soft_before": _format_rlimit_value(soft),
        "hard": _format_rlimit_value(hard),
        "target_soft": _format_rlimit_value(target),
        "elevated": bool(enabled and target != soft),
    }


def make_rlimit_stack_preexec(
    requested_bytes: int | None = None,
) -> Callable[[], bool] | None:
    """Return a POSIX ``preexec_fn`` that raises child ``RLIMIT_STACK`` safely.

    Multiwfn allocates large Fortran arrays on the main-thread stack for large
    systems (>=72 atoms), causing SIGSEGV exit 174 under default Linux 8 MiB
    ``ulimit -s`` even when ``OMP_STACKSIZE`` is large. Raising soft
    ``RLIMIT_STACK`` up to the hard limit (or ``RLIM_INFINITY``) inside the
    spawned child prevents main-thread stack crashes without mutating the
    parent process and never fails if the OS/container restricts ``setrlimit``.
    """
    if requested_bytes is not None:
        if isinstance(requested_bytes, bool) or not isinstance(requested_bytes, int) or requested_bytes <= 0:
            raise ValueError("rlimit_stack_bytes must be a positive integer or None")
    if resource is None or not hasattr(resource, "RLIMIT_STACK"):
        return None

    def _elevate_rlimit_stack() -> bool:
        try:
            cur_soft, cur_hard = resource.getrlimit(resource.RLIMIT_STACK)
            target = _compute_target_stack_limit(cur_soft, cur_hard, requested_bytes)
            if target != cur_soft:
                resource.setrlimit(resource.RLIMIT_STACK, (target, cur_hard))
                return resource.getrlimit(resource.RLIMIT_STACK)[0] == target
        except (OSError, ValueError):
            return False
        return False

    return _elevate_rlimit_stack


def build_multiwfn_env(
    threads: int,
    *,
    omp_stacksize: str | None = None,
    default_stacksize: str = "256M",
    extra: Mapping[str, str] | None = None,
) -> dict[str, str]:
    """Create a deterministic, isolated environment for one Multiwfn run."""
    if isinstance(threads, bool) or not isinstance(threads, int) or threads < 1:
        raise ValueError("threads must be a positive integer")
    stack = resolve_omp_stacksize(omp_stacksize, default=default_stacksize)
    env = os.environ.copy()
    env.update(
        {
            "OMP_NUM_THREADS": str(threads),
            "OMP_STACKSIZE": stack,
            "MKL_NUM_THREADS": str(threads),
            "OPENBLAS_NUM_THREADS": str(threads),
            "LC_ALL": "C",
            "LANG": "C",
            "TERM": "xterm",
        }
    )
    if extra:
        env.update(extra)
    # Never inherit a plotting backend or external settings location.
    env.pop("Multiwfnpath", None)
    return env


def _peak_rss_kb() -> int | None:
    if resource is None:
        return None
    try:
        self_kb = int(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        child_kb = int(resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss)
        return max(self_kb, child_kb)
    except (OSError, ValueError):
        return None


def _disable_pty_echo(fd: int) -> None:
    if termios is None:
        return
    try:
        attrs = termios.tcgetattr(fd)
        attrs[3] = attrs[3] & ~termios.ECHO
        termios.tcsetattr(fd, termios.TCSANOW, attrs)
    except (OSError, termios.error):
        pass


def _kill_process_group(proc: subprocess.Popen[Any]) -> None:
    if proc.poll() is not None:
        return
    try:
        os.killpg(proc.pid, signal.SIGTERM)
        proc.wait(timeout=2)
    except (ProcessLookupError, subprocess.TimeoutExpired, AttributeError, OSError):
        try:
            os.killpg(proc.pid, signal.SIGKILL)
        except (ProcessLookupError, AttributeError, OSError):
            try:
                proc.kill()
            except OSError:
                pass
        try:
            proc.wait(timeout=5)
        except subprocess.TimeoutExpired:
            pass


def run_pty_session(
    command: Sequence[str],
    workdir: Path,
    plan: list[tuple[str, str]],
    *,
    timeout: float = 300.0,
    threads: int = 1,
    omp_stacksize: str | None = None,
    default_stacksize: str = "256M",
    stdout_path: Path | None = None,
    stderr_path: Path | None = None,
    terminal_path: Path | None = None,
    merge_stderr: bool = False,
    check_version_banner: bool = True,
    allow_untested_version: bool = False,
    quiet_interval: float = 0.08,
    send_immediately: bool = True,
    disable_echo: bool = False,
    step_hook: Callable[[list[tuple[str, str]], int, str, int], tuple[str, str]] | None = None,
    matcher: Callable[[str, int, str], int] | None = None,
    on_step_sent: Callable[[str, str, int], None] | None = None,
    env_extra: Mapping[str, str] | None = None,
    wait_timeout: float = 5.0,
    rlimit_stack_bytes: int | None = None,
    elevate_rlimit_stack: bool = True,
) -> dict[str, Any]:
    """Execute an interactive Multiwfn session over a POSIX PTY with streaming logs.

    Parameters
    ----------
    plan:
        Mutable list of ``(expected_marker, response)`` pairs. ``step_hook`` may
        splice additional steps into ``plan`` dynamically (e.g. AIM survey path
        selection).
    step_hook:
        Optional callback ``(plan, plan_index, normalised_text, position) -> (marker, response)``
        invoked right before sending a matched step.
    matcher:
        Optional callback ``(normalised_text, search_from, marker) -> position``
        returning ``>= 0`` when the prompt is ready or ``-1`` otherwise.
    on_step_sent:
        Optional callback ``(marker, response, plan_index_after) -> None`` invoked
        immediately after writing ``response`` to the PTY master.
    """
    if pty is None:
        raise RuntimeError(
            "POSIX pseudo-terminal (pty) is unavailable on this platform; "
            "run Multiwfn execution on Linux/macOS"
        )

    workdir = Path(workdir)
    env = build_multiwfn_env(
        threads,
        omp_stacksize=omp_stacksize,
        default_stacksize=default_stacksize,
        extra=env_extra,
    )
    rlimit_stack_info = plan_rlimit_stack(
        rlimit_stack_bytes,
        enabled=elevate_rlimit_stack,
    )
    rlimit_preexec = (
        make_rlimit_stack_preexec(rlimit_stack_bytes)
        if elevate_rlimit_stack
        else None
    )
    stdout_bytes = bytearray()
    stderr_bytes = bytearray()
    responses_sent = 0
    last_response = ""
    timed_out = False
    exit_code: int | None = None
    observed_version: str | None = None
    version_checked = False
    version_info: dict[str, Any] = {
        "observed_version": None,
        "version_pinned": False,
        "untested_version": False,
        "profile_version": DEFAULT_PROFILE_VERSION,
    }
    proc: subprocess.Popen[Any] | None = None
    master: int | None = None
    started = time.monotonic()
    deadline = started + float(timeout)
    last_output_at = started
    search_from = 0

    def _default_match(normalised: str, cursor: int, marker: str) -> int:
        return normalised.find(normalise_terminal_text(marker), cursor)

    match_fn = matcher or _default_match

    def _try_advance(normalised: str) -> bool:
        nonlocal responses_sent, last_response, search_from, last_output_at
        if responses_sent >= len(plan):
            return False
        marker, response = plan[responses_sent]
        position = match_fn(normalised, search_from, marker)
        if position < 0:
            return False
        if step_hook is not None:
            marker, response = step_hook(plan, responses_sent, normalised, position)
        assert master is not None
        os.write(master, (response + "\n").encode("ascii"))
        responses_sent += 1
        last_response = response
        search_from = position + len(normalise_terminal_text(marker))
        last_output_at = time.monotonic()
        if on_step_sent is not None:
            on_step_sent(marker, response, responses_sent)
        return True

    live_out = stdout_path.open("wb") if stdout_path is not None else None
    live_err = (
        stderr_path.open("wb")
        if (stderr_path is not None and not merge_stderr)
        else None
    )
    live_term = (
        terminal_path.open("wb")
        if (terminal_path is not None and terminal_path != stdout_path)
        else None
    )
    try:
        master, slave = pty.openpty()
        if disable_echo:
            _disable_pty_echo(slave)
        # Popen waits for exec. Record the result of the child's setrlimit
        # before exec, separately from the requested target in the plan.
        outcome = None
        hook = rlimit_preexec
        try:
            if rlimit_preexec is not None and rlimit_stack_info["elevated"]:
                outcome = mmap.mmap(-1, 1)
                def report_stack_change():
                    outcome[0] = int(bool(rlimit_preexec()))
                hook = report_stack_change
            proc = subprocess.Popen(
                list(command),
                cwd=workdir,
                env=env,
                stdin=slave,
                stdout=slave,
                stderr=subprocess.STDOUT if merge_stderr else subprocess.PIPE,
                start_new_session=True,
                preexec_fn=hook,
                close_fds=True,
            )
            if outcome is not None:
                rlimit_stack_info["elevated"] = bool(outcome[0])
        finally:
            if outcome is not None:
                outcome.close()
            os.close(slave)
        os.set_blocking(master, False)
        stderr_fd: int | None = None
        if not merge_stderr and proc.stderr is not None:
            stderr_fd = proc.stderr.fileno()
            os.set_blocking(stderr_fd, False)

        watch_fds = [master] + ([stderr_fd] if stderr_fd is not None else [])
        while True:
            now = time.monotonic()
            if now >= deadline:
                timed_out = True
                break
            wait_s = max(0.0, min(0.1, deadline - now))
            readable, _, _ = select.select(watch_fds, [], [], wait_s)
            changed = False
            if master in readable:
                try:
                    chunk = os.read(master, 65536)
                except OSError as exc:
                    if exc.errno != errno.EIO:
                        raise
                    chunk = b""
                if chunk:
                    last_output_at = time.monotonic()
                    stdout_bytes.extend(chunk)
                    if live_out is not None:
                        live_out.write(chunk)
                        live_out.flush()
                    if live_term is not None:
                        live_term.write(chunk)
                        live_term.flush()
                    changed = True
                elif proc.poll() is not None:
                    break
            if stderr_fd is not None and stderr_fd in readable:
                try:
                    chunk = os.read(stderr_fd, 65536)
                except OSError:
                    chunk = b""
                if chunk:
                    last_output_at = time.monotonic()
                    stderr_bytes.extend(chunk)
                    if live_err is not None:
                        live_err.write(chunk)
                        live_err.flush()
                    changed = True

            if changed:
                text = stdout_bytes.decode("utf-8", errors="replace")
                if check_version_banner and not version_checked:
                    banner = VERSION_RE.search(text)
                    if banner:
                        observed_version = banner.group(1)
                        version_info = validate_version_banner(
                            observed_version,
                            allow_untested_version=allow_untested_version,
                        )
                        version_checked = True
                if send_immediately and responses_sent < len(plan):
                    _try_advance(normalise_terminal_text(text))
            else:
                if proc.poll() is not None and responses_sent >= len(plan):
                    break
                if (
                    responses_sent < len(plan)
                    and time.monotonic() - last_output_at >= quiet_interval
                ):
                    text = stdout_bytes.decode("utf-8", errors="replace")
                    if check_version_banner and not version_checked:
                        banner = VERSION_RE.search(text)
                        if banner:
                            observed_version = banner.group(1)
                            version_info = validate_version_banner(
                                observed_version,
                                allow_untested_version=allow_untested_version,
                            )
                            version_checked = True
                    _try_advance(normalise_terminal_text(text))
                elif proc.poll() is not None:
                    # Process exited before all prompts were reached; drain one last time.
                    try:
                        tail = os.read(master, 65536)
                    except OSError:
                        tail = b""
                    if tail:
                        stdout_bytes.extend(tail)
                        if live_out is not None:
                            live_out.write(tail)
                            live_out.flush()
                        if live_term is not None:
                            live_term.write(tail)
                            live_term.flush()
                        continue
                    break

        if not timed_out and proc is not None:
            try:
                exit_code = proc.wait(timeout=wait_timeout)
            except subprocess.TimeoutExpired:
                timed_out = True
    finally:
        if proc is not None:
            _kill_process_group(proc)
            if proc.stderr is not None:
                try:
                    remaining = proc.stderr.read() or b""
                    if remaining:
                        stderr_bytes.extend(remaining)
                        if live_err is not None:
                            live_err.write(remaining)
                            live_err.flush()
                except OSError:
                    pass
                proc.stderr.close()
        if master is not None:
            try:
                os.close(master)
            except OSError:
                pass
        for handle in (live_out, live_err, live_term):
            if handle is not None:
                try:
                    handle.close()
                except OSError:
                    pass

    stdout_text = stdout_bytes.decode("utf-8", errors="replace")
    if observed_version is None:
        banner = VERSION_RE.search(stdout_text)
        if banner:
            observed_version = banner.group(1)
            version_info = {
                "observed_version": observed_version,
                "version_pinned": observed_version in PROMPT_PROFILES,
                "untested_version": observed_version not in PROMPT_PROFILES,
                "profile_version": (
                    observed_version
                    if observed_version in PROMPT_PROFILES
                    else DEFAULT_PROFILE_VERSION
                ),
            }

    return {
        "stdout_bytes": stdout_bytes,
        "stderr_bytes": stderr_bytes,
        "stdout_text": stdout_text,
        "exit_code": exit_code,
        "timed_out": timed_out,
        "responses_sent": responses_sent,
        "last_response": last_response,
        "observed_version": observed_version,
        "version_info": version_info,
        "omp_stacksize": env["OMP_STACKSIZE"],
        "rlimit_stack": rlimit_stack_info,
        "elapsed_seconds": round(time.monotonic() - started, 6),
        "peak_rss_kb": _peak_rss_kb(),
    }
