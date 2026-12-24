"""Tests for PromptProfile registry, PySCF/2 provenance, extended series/audit, and citations."""
from __future__ import annotations

import json
import math
import sys
from copy import deepcopy
from pathlib import Path

import pytest

from waveledger import _pty, audit, cli, guardrails, provenance, series


# --------------------------------------------------------------------------- #
# PromptProfile & binary pin tests
# --------------------------------------------------------------------------- #
def test_prompt_profiles_support_both_releases():
    assert set(_pty.supported_versions()) >= {"2026.12.11", "2026.12.3"}
    for ver in ("2026.12.11", "2026.12.3"):
        profile = _pty.get_prompt_profile(ver)
        assert profile.version == ver
        assert len(profile.linux_nogui_sha256) == 64
        vinfo = _pty.validate_version_banner(ver)
        assert vinfo["version_pinned"] is True
        assert vinfo["untested_version"] is False


def test_untested_version_fail_closed_and_override():
    with pytest.raises(RuntimeError, match="unsupported Multiwfn version"):
        _pty.validate_version_banner("2025.1.1", allow_untested_version=False)
    vinfo = _pty.validate_version_banner("2025.1.1", allow_untested_version=True)
    assert vinfo["version_pinned"] is False
    assert vinfo["untested_version"] is True
    assert vinfo["observed_version"] == "2025.1.1"


def test_binary_pin_strict_and_override():
    sha_11 = _pty.PROMPT_PROFILES["2026.12.11"].linux_nogui_sha256
    assert _pty.check_binary_pin("2026.12.11", sha_11, strict=True)["binary_pinned"] is True
    with pytest.raises(RuntimeError, match="allow-custom-binary"):
        _pty.check_binary_pin("2026.12.11", "0" * 64, strict=True, allow_custom_binary=False)
    res = _pty.check_binary_pin("2026.12.11", "0" * 64, strict=True, allow_custom_binary=True)
    assert res["binary_pinned"] is False and res["custom_binary"] is True


def test_omp_stacksize_resolution_and_validation(monkeypatch):
    monkeypatch.delenv("WAVELEDGER_OMP_STACKSIZE", raising=False)
    monkeypatch.delenv("OMP_STACKSIZE", raising=False)
    assert _pty.resolve_omp_stacksize(None, default="256M") == "256M"
    assert _pty.resolve_omp_stacksize("512M") == "512M"
    assert _pty.parse_stacksize_bytes("256M") == 256 * 1024 * 1024
    assert _pty.parse_stacksize_bytes("64K") == 64 * 1024
    assert _pty.parse_stacksize_bytes("1G") == 1024**3
    assert _pty.parse_stacksize_bytes("4096") == 4096
    monkeypatch.setenv("WAVELEDGER_OMP_STACKSIZE", "1G")
    assert _pty.resolve_omp_stacksize(None, default="256M") == "1G"
    with pytest.raises(ValueError, match="OMP_STACKSIZE"):
        _pty.resolve_omp_stacksize("512MB")


def test_rlimit_stack_target_and_graceful_restriction(monkeypatch):
    # Pure arithmetic checks work identically on Windows and POSIX
    INF = -1
    assert _pty._compute_target_stack_limit(8 * 1024**2, INF, None, infinity=INF) == INF
    assert _pty._compute_target_stack_limit(8 * 1024**2, 64 * 1024**2, None, infinity=INF) == 64 * 1024**2
    assert _pty._compute_target_stack_limit(8 * 1024**2, 64 * 1024**2, 32 * 1024**2, infinity=INF) == 32 * 1024**2
    assert _pty._compute_target_stack_limit(8 * 1024**2, 16 * 1024**2, 32 * 1024**2, infinity=INF) == 16 * 1024**2
    assert _pty._compute_target_stack_limit(INF, INF, 32 * 1024**2, infinity=INF) == INF
    with pytest.raises(ValueError, match="rlimit_stack_bytes"):
        _pty._compute_target_stack_limit(8 * 1024**2, INF, 0, infinity=INF)

    # Simulated POSIX resource module where setrlimit raises PermissionError/OSError -> never crashes!
    class _FakeResource:
        RLIMIT_STACK = 3
        RLIM_INFINITY = -1

        def __init__(self, fail_set: bool = False):
            self.fail_set = fail_set
            self.calls: list[tuple[int, tuple[int, int]]] = []

        def getrlimit(self, kind):
            assert kind == self.RLIMIT_STACK
            return (8 * 1024 * 1024, self.RLIM_INFINITY)

        def setrlimit(self, kind, limits):
            self.calls.append((kind, limits))
            if self.fail_set:
                raise PermissionError("OS restricted RLIMIT_STACK")

    fake_ok = _FakeResource(fail_set=False)
    monkeypatch.setattr(_pty, "resource", fake_ok)
    plan = _pty.plan_rlimit_stack()
    assert plan["supported"] is True
    assert plan["enabled"] is True
    assert plan["soft_before"] == 8 * 1024 * 1024
    assert plan["hard"] == "unlimited"
    assert plan["target_soft"] == "unlimited"
    assert plan["elevated"] is True
    preexec = _pty.make_rlimit_stack_preexec()
    assert preexec is not None
    preexec()
    assert fake_ok.calls == [(3, (-1, -1))]

    fake_denied = _FakeResource(fail_set=True)
    monkeypatch.setattr(_pty, "resource", fake_denied)
    preexec_denied = _pty.make_rlimit_stack_preexec()
    assert preexec_denied is not None
    preexec_denied()  # must swallow OSError gracefully and never crash!
    assert len(fake_denied.calls) == 1


@pytest.mark.skipif(sys.platform == "win32", reason="RLIMIT_STACK PTY spawn test requires POSIX host")
def test_run_pty_session_elevates_child_rlimit_stack(tmp_path):
    import resource as _res

    orig_soft, orig_hard = _res.getrlimit(_res.RLIMIT_STACK)
    # Temporarily lower parent soft limit to 8 MiB (if hard permits) so elevation is observable
    lowered = 8 * 1024 * 1024
    can_lower = orig_hard == _res.RLIM_INFINITY or orig_hard >= 16 * 1024 * 1024
    driver = tmp_path / "check_stack.py"
    driver.write_text(
        "#!/usr/bin/env python3\n"
        "import resource\n"
        "s, h = resource.getrlimit(resource.RLIMIT_STACK)\n"
        "print(f'CHILD_RLIMIT {s} {h}', flush=True)\n",
        encoding="utf-8",
    )
    driver.chmod(0o755)
    try:
        if can_lower and (orig_soft == _res.RLIM_INFINITY or orig_soft > lowered):
            _res.setrlimit(_res.RLIMIT_STACK, (lowered, orig_hard))
        res = _pty.run_pty_session(
            [sys.executable, str(driver)],
            tmp_path,
            [],
            timeout=10,
            check_version_banner=False,
        )
    finally:
        try:
            _res.setrlimit(_res.RLIMIT_STACK, (orig_soft, orig_hard))
        except (OSError, ValueError):
            pass

    assert res["exit_code"] == 0
    assert res["rlimit_stack"]["supported"] is True
    assert res["rlimit_stack"]["enabled"] is True
    line = [l for l in res["stdout_text"].splitlines() if "CHILD_RLIMIT" in l][-1]
    child_soft, child_hard = map(int, line.split()[-2:])
    if can_lower:
        # Probe independently in a disposable process. Some macOS runtimes
        # reject the advertised hard limit even in a freshly spawned child.
        import subprocess
        probe = subprocess.run([sys.executable, "-c",
            "import resource as r; s,h=r.getrlimit(r.RLIMIT_STACK); "
            "r.setrlimit(r.RLIMIT_STACK,(h,h))"], capture_output=True)
        if probe.returncode:
            assert b"ValueError" in probe.stderr or b"Error:" in probe.stderr
            assert child_soft == min(orig_soft, lowered)
            assert res["rlimit_stack"]["elevated"] is False
        else:
            assert child_soft == child_hard
            assert res["rlimit_stack"]["elevated"] is True


# --------------------------------------------------------------------------- #
# guardrails waveledger.pyscf/2 schema tests
# --------------------------------------------------------------------------- #
_OPEN_SHELL_MOLDEN = """[Molden Format]
[Title]
UKS doublet radical test
[Atoms] Angs
O 1 8 0.000000 0.000000 0.000000
H 2 1 0.970000 0.000000 0.000000
[MO]
 Sym= A
 Ene= -19.0
 Spin= Alpha
 Occup= 1.0
   1 1.0
 Sym= A
 Ene= -19.0
 Spin= Beta
 Occup= 1.0
   1 1.0
 Sym= A
 Ene= -1.0
 Spin= Alpha
 Occup= 1.0
   1 1.0
 Sym= A
 Ene= -1.0
 Spin= Beta
 Occup= 1.0
   1 1.0
 Sym= A
 Ene= -0.5
 Spin= Alpha
 Occup= 1.0
   1 1.0
 Sym= A
 Ene= -0.5
 Spin= Beta
 Occup= 1.0
   1 1.0
 Sym= A
 Ene= -0.4
 Spin= Alpha
 Occup= 1.0
   1 1.0
 Sym= A
 Ene= -0.4
 Spin= Beta
 Occup= 1.0
   1 1.0
 Sym= A
 Ene= -0.3
 Spin= Alpha
 Occup= 1.0
   1 1.0
"""


def test_pyscf_v2_open_shell_uks_and_ecp(tmp_path):
    molden = tmp_path / "oh.molden"
    molden.write_text(_OPEN_SHELL_MOLDEN, encoding="utf-8")
    msha = provenance.sha256_file(molden)

    # Open-shell UKS doublet (9 electrons, charge 0, mult 2) without separate .chk
    producer = tmp_path / "producer.json"
    producer.write_text(json.dumps({
        "schema": "waveledger.pyscf/2",
        "method": "B3LYP",
        "spin_treatment": "UKS",
        "xc": "b3lyp",
        "basis": "def2-TZVP",
        "charge": 0,
        "multiplicity": 2,
        "electron_count": 9,
        "converged": True,
        "energy_Eh": -75.7345,
        "producer_version": "pyscf 2.7.0",
        "molden_sha256": msha,
        "elements": ["O", "H"],
        "coordinates_angstrom": [[0.0, 0.0, 0.0], [0.97, 0.0, 0.0]],
    }), encoding="utf-8")
    md = guardrails.inspect_wavefunction(molden, upstream_log=producer)
    assert md["ok"] is True
    assert md["provenance_status"] == "verified"
    assert md["method"] == "B3LYP"
    assert md["basis"] == "def2-TZVP"
    assert md["multiplicity"] == 2
    assert md["upstream_log"]["method_class"] == "dft"
    assert md["conversion"]["status"] == "not_applicable"

    # Invalid parity (9 electrons, singlet mult=1) must fail closed
    bad = json.loads(producer.read_text())
    bad["multiplicity"] = 1
    producer.write_text(json.dumps(bad), encoding="utf-8")
    md_bad = guardrails.inspect_wavefunction(molden, upstream_log=producer)
    assert md_bad["ok"] is False

    # ECP support: O (Z=8) + H (Z=1) = 9 total, 2 core + 7 valence? Let's test 2 core + 9 valence on F-H (Z=10+1=11)
    ecp_record = {
        "schema": "waveledger.pyscf/2",
        "method": "RKS",
        "xc": "pbe0",
        "basis": "def2-TZVP",
        "charge": 0,
        "multiplicity": 1,
        "electron_count": 8,
        "has_ecp": True,
        "core_electrons": 2,
        "converged": True,
        "energy_Eh": -100.1,
        "producer_version": "pyscf 2.7.0",
        "molden_sha256": msha,
        "elements": ["F", "H"],
        "coordinates_angstrom": [[0.0, 0.0, 0.0], [0.92, 0.0, 0.0]],
    }
    parsed, warns = guardrails._parse_pyscf_producer(ecp_record)
    assert parsed["has_ecp"] is True and parsed["core_electrons"] == 2 and not warns


# --------------------------------------------------------------------------- #
# Extended series.py coordinate types & arbitrary method subsets
# --------------------------------------------------------------------------- #
def test_series_dihedral_and_scalar_coordinate():
    # 4-atom chain with +90 deg dihedral
    md = {
        "elements": ["H", "O", "O", "H"],
        "coordinates_unit": "angstrom",
        "coordinates": [1.0, 0.0, 0.0,  0.0, 0.0, 0.0,  0.0, 1.0, 0.0,  0.0, 1.0, 1.0],
    }
    plan_dih = {
        "elements": ["H", "O", "O", "H"],
        "dihedral": [1, 2, 3, 4],
        "tolerance": 1.0,
        "methods": ["aim"],
        "pairs": [[2, 3]],
        "rows": [{"id": "d90", "target": -90.0, "indices": [1, 2, 3, 4], "input_sha256": "a"}],
    }
    val, _ = series.geometry(plan_dih, plan_dih["rows"][0], md)
    assert abs(val - (-90.0)) < 1e-6

    # Wrap-around test near +/-180 deg: dihedral ~ 180, target -179.5 within tol 1.0
    md_trans = {
        "elements": ["H", "O", "O", "H"],
        "coordinates_unit": "angstrom",
        "coordinates": [1.0, 0.0, 0.0,  0.0, 0.0, 0.0,  0.0, 1.0, 0.0,  -1.0, 1.0, 0.0],
    }
    val_trans, _ = series.geometry(plan_dih, {"target": -179.5, "indices": [1, 2, 3, 4]}, md_trans)
    assert abs(abs(val_trans) - 180.0) < 1e-6

    # General 1D scalar reaction coordinate (e.g., IRC s)
    plan_irc = {
        "elements": ["H", "O", "O", "H"],
        "coordinate": "irc_s",
        "tolerance": 1e-3,
        "methods": ["aim"],
        "pairs": [[2, 3]],
        "rows": [{"id": "s0", "target": -1.25, "coordinate": -1.2502, "indices": [1, 2, 3, 4], "input_sha256": "a"}],
    }
    val_irc, _ = series.geometry(plan_irc, plan_irc["rows"][0], md)
    assert val_irc == pytest.approx(-1.2502)


def test_series_accepts_not_applicable_conversion_and_subset_methods(monkeypatch):
    plan = {
        "elements": ["H", "H"],
        "distance": [1, 2],
        "tolerance": 0.05,
        "methods": ["bond_metrics"],
        "pairs": [[1, 2]],
        "threads": 1,
        "parameters": {"mayer": True, "wiberg": True, "lbo": True, "bonds": None},
        "binary_sha256": "binsha",
        "settings_sha256": "setsha",
        "rows": [{"id": "r1", "target": 0.74, "indices": [1, 2], "input_sha256": "insha", "evidence": {}}],
    }
    fake_manifest = {
        "task": {"analysis": "bond_metrics", "threads": 1, "parameters": plan["parameters"]},
        "input": {"path": "h2.fchk", "sha256": "insha", "metadata": {"elements": ["H", "H"]}},
        "upstream_files": {},
        "software": {"binary_sha256": "binsha"},
        "settings_sha256": "setsha",
        "result": {
            "status": "success",
            "analysis": "bond_metrics",
            "is_open_shell": False,
            "method_status": {"mayer": "success", "wiberg": "success", "lbo": "success"},
            "methods": {"mayer": {"1-2": 1.0}, "wiberg": {"1-2": 1.0}, "lbo": {"1-2": 0.9}},
        },
    }
    monkeypatch.setattr(series, "read", lambda _p: fake_manifest)
    monkeypatch.setattr(series, "evidence_hashes", lambda _m: {})
    monkeypatch.setattr(series, "inspect_wavefunction", lambda *a, **k: {
        "ok": True,
        "provenance_status": "verified",
        "conversion": {"status": "not_applicable"},
        "elements": ["H", "H"],
        "coordinates_unit": "angstrom",
        "coordinates": [0.0, 0.0, 0.0, 0.74, 0.0, 0.0],
    })
    row_res = series.check_row(plan, plan["rows"][0], ["m.json"])
    assert row_res["status"] == "matched"
    assert row_res["analyses"]["bond_metrics"]["tracked_pairs"]["1-2"]["mayer"] == 1.0


# --------------------------------------------------------------------------- #
# Extended audit.compare & citations
# --------------------------------------------------------------------------- #
def test_audit_compare_extended_analyses():
    base = {
        "task": {"analysis": "bond_metrics", "threads": 1, "parameters": {"mayer": True}},
        "input": {"sha256": "insha"},
        "software": {"binary_sha256": "binsha"},
        "settings_sha256": "setsha",
        "result": {"methods": {"mayer": {"1-2": 1.05}, "wiberg": {"1-2": 1.12}}},
    }
    other = deepcopy(base)
    assert audit.compare(base, other)["ok"] is True
    other["result"]["methods"]["mayer"]["1-2"] = 1.50
    assert audit.compare(base, other)["ok"] is False

    # ALIE
    alie_a = deepcopy(base)
    alie_a["task"]["analysis"] = "alie"
    alie_a["result"] = {
        "extrema": [{"kind": "minimum", "coordinates_bohr": [0.0, 0.0, 1.0], "value_eV": 10.5, "value_au": 0.385868}],
        "summary": {"area_angstrom2": 32.1, "surface_average_eV": 12.3},
    }
    alie_b = deepcopy(alie_a)
    assert audit.compare(alie_a, alie_b)["ok"] is True

    # IGMH
    igmh_a = deepcopy(base)
    igmh_a["task"]["analysis"] = "igmh"
    igmh_a["result"] = {
        "counts": {"all_grid_points": 100, "at_or_above_threshold": 5},
        "integrals": {"integral_delta_g": 0.2, "integral_delta_g_inter": 0.05, "integral_delta_g_intra": 0.15},
    }
    assert audit.compare(igmh_a, deepcopy(igmh_a))["ok"] is True

    # IRI
    iri_a = deepcopy(base)
    iri_a["task"]["analysis"] = "iri"
    iri_a["result"] = {
        "counts": {"all_grid_points": 100, "weak_region": 10},
        "iri_minimum_per_bin": {"weak_attractive": 0.42},
    }
    assert audit.compare(iri_a, deepcopy(iri_a))["ok"] is True


def test_citations_cover_all_analyses(capsys):
    all_cites = provenance.citations("all")
    keys = {c["key"] for c in all_cites}
    assert {"multiwfn_2012", "multiwfn_2024", "adch_2012", "bader_1990", "alie_1990", "lbo_2013", "igmh_2022", "iri_2021", "cdft_2022"} <= keys
    assert all("doi" in c for c in all_cites)
    code = cli.main(["cite", "--analysis", "igmh"])
    out = json.loads(capsys.readouterr().out)
    assert code == 0
    assert any(c["key"] == "igmh_2022" for c in out["citations"])
