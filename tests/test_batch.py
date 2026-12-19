"""Unit and POSIX integration tests for waveledger.batch (parallel scheduler + verified resume)."""
from __future__ import annotations

import json
import sys
from pathlib import Path

import pytest

from waveledger import batch, cli, provenance


def test_cache_key_determinism_and_sensitivity():
    base = dict(
        input_sha256="a" * 64,
        settings_sha256="b" * 64,
        binary_sha256="c" * 64,
        analysis="adch",
        parameters={"threads": 2, "omp_stacksize": "512M"},
        upstream_digests={"upstream_log": "d" * 64},
    )
    k1 = batch.compute_cache_key(**base)
    # Different dict insertion order must yield the identical SHA-256 cache key
    reordered = dict(base, parameters={"omp_stacksize": "512M", "threads": 2})
    assert batch.compute_cache_key(**reordered) == k1
    assert len(k1) == 64

    # Any change in input, settings, binary, analysis, params, or upstream digest changes the key
    for field, val in [
        ("input_sha256", "1" * 64),
        ("settings_sha256", "2" * 64),
        ("binary_sha256", "3" * 64),
        ("analysis", "aim"),
        ("parameters", {"threads": 4, "omp_stacksize": "512M"}),
        ("upstream_digests", {"upstream_log": "e" * 64}),
    ]:
        mutated = dict(base)
        mutated[field] = val
        assert batch.compute_cache_key(**mutated) != k1


def test_verify_cached_manifest_fail_closed_on_tampering(tmp_path):
    inp = tmp_path / "mol.fch"
    inp.write_text("dummy fch\n", encoding="utf-8")
    binary = tmp_path / "Multiwfn_fake"
    binary.write_text("#!/bin/sh\n", encoding="utf-8")
    binary.chmod(0o755)
    settings = tmp_path / "settings.ini"
    settings.write_text("nthreads= 1\nisilent= 1\n", encoding="utf-8")
    stdout = tmp_path / "stdout.txt"
    stdout.write_text("Version 2026.12.11\n", encoding="utf-8")
    stderr = tmp_path / "stderr.txt"
    stderr.write_text("", encoding="utf-8")

    cache_key = "f" * 64
    result = {
        "status": "success",
        "analysis": "adch",
        "workdir": str(tmp_path),
        "stdout_path": str(stdout),
        "stderr_path": str(stderr),
        "settings_path": str(settings),
        "settings": settings.read_text(),
        "settings_sha256": provenance.sha256_file(settings),
        "input_sha256": provenance.sha256_file(inp),
        "binary_path": str(binary),
        "binary_sha256": provenance.sha256_file(binary),
        "version": "2026.12.11",
        "build_fingerprint": "0123456789abcdef",
        "artifacts": [{"path": str(stdout), "kind": "stdout"}],
        "warnings": [],
    }
    task = {
        "analysis": "adch",
        "input_path": str(inp),
        "parameters": {},
        "timeout": 30,
        "threads": 1,
        "binary_path": str(binary),
        "policy": {"batch_cache_key": cache_key},
    }
    manifest = provenance.make_manifest(result, task)
    manifest["batch_cache_key"] = cache_key
    mpath = tmp_path / "manifest.json"
    provenance.write_manifest(mpath, manifest)

    ok, reason, loaded = batch._verify_cached_manifest(mpath, cache_key)
    assert ok is True and reason is None and loaded is not None

    # Wrong cache key must fail closed
    ok_key, reason_key, _ = batch._verify_cached_manifest(mpath, "0" * 64)
    assert ok_key is False and "mismatch" in (reason_key or "")

    # Tamper with artifact -> verify_manifest must detect SHA-256 mismatch and reject cache hit!
    stdout.write_text("TAMPERED OUTPUT\n", encoding="utf-8")
    ok_tamper, reason_tamper, _ = batch._verify_cached_manifest(mpath, cache_key)
    assert ok_tamper is False and "integrity failed" in (reason_tamper or "")


FAKE_ADCH_BINARY = r'''#!/usr/bin/env python3
import os, sys
print("Version 2026.12.11", flush=True)
print("STACK", os.environ.get("OMP_STACKSIZE"), "THREADS", os.environ.get("OMP_NUM_THREADS"), flush=True)
print("Main function menu", flush=True)
assert input().strip() == "7"
print("Population analysis and atomic charges", flush=True)
assert input().strip() == "11"
print("This task requests atomic densities", flush=True)
assert input().strip() == "1"
print("Atomic dipole moment corrected (ADC) charges", flush=True)
print("Atom:    1H   Corrected charge:    0.000000  Before:    0.000000", flush=True)
print("Atom:    2H   Corrected charge:    0.000000  Before:    0.000000", flush=True)
print("Summing up all corrected charges: 0.0", flush=True)
print("Final atomic charges:", flush=True)
print("Atom 1(H): 0.00000000", flush=True)
print("Atom 2(H): 0.00000000", flush=True)
print("Calculation took up 0 seconds wall clock time", flush=True)
print("If outputting atom coordinates with charges", flush=True)
assert input().strip() == "y"
open("h2.chg", "w").write("H 0 0 0 0\nH 0 0 1 0\n")
print("Population analysis and atomic charges", flush=True)
assert input().strip() == "0"
print("Main function menu", flush=True)
assert input().strip() == "q"
'''

MINIMAL_H2_MOLDEN = """[Molden Format]
[Title]
RHF/STO-3G
[Atoms] AU
H 1 1 0.000000 0.000000 0.000000
H 2 1 0.000000 0.000000 1.400000
[MO]
 Sym= A1
 Ene= -0.500000
 Spin= Alpha
 Occup= 2.000000
   1  0.500000
   2  0.500000
"""


@pytest.mark.skipif(sys.platform == "win32", reason="PTY execution requires POSIX host")
def test_parallel_batch_and_verified_resume_end_to_end(tmp_path):
    binary = tmp_path / "Multiwfn_fake"
    binary.write_text(FAKE_ADCH_BINARY, encoding="utf-8")
    binary.chmod(0o755)
    f1 = tmp_path / "h2_a.molden"
    f2 = tmp_path / "h2_b.molden"
    f1.write_text(MINIMAL_H2_MOLDEN, encoding="utf-8")
    f2.write_text(MINIMAL_H2_MOLDEN.replace("1.400000", "1.450000"), encoding="utf-8")

    out_dir = tmp_path / "batch_out"
    plan = {
        "schema_version": "1.0",
        "output_dir": str(out_dir),
        "binary": str(binary),
        "defaults": {"timeout": 30, "allow_unverified": True},
        "tasks": [
            {"id": "mol_a", "input_path": str(f1), "analysis": "adch", "parameters": {}},
            {"id": "mol_b", "input_path": str(f2), "analysis": "adch", "parameters": {}},
        ],
    }

    # First run: W=2 parallel workers, T=2 threads, 512M stack
    first = batch.run_batch(plan, workers=2, threads=2, resume=False, omp_stacksize="512M")
    assert first["ok"] is True
    assert first["succeeded"] == 2
    assert first["cache_hits"] == 0
    assert first["total_cores"] == 4
    assert first["total_disk_bytes"] > 0
    for task in first["tasks"]:
        assert task["status"] == "success"
        assert task["cache_status"] == "miss"
        assert "t_preflight_s" in task["timing"]
        assert "t_native_s" in task["timing"]
        stdout_text = (Path(task["workdir"]) / "stdout.txt").read_text()
        assert "STACK 512M THREADS 2" in stdout_text

    # Second run with resume=True: both must be verified cache hits!
    second = batch.run_batch(plan, workers=2, threads=2, resume=True, omp_stacksize="512M")
    assert second["ok"] is True
    assert second["cache_hits"] == 2
    assert all(t["cache_status"] == "hit" for t in second["tasks"])

    # Tamper with mol_a's stdout.txt on disk -> resume must FAIL-CLOSED for mol_a and recompute ONLY mol_a!
    mol_a_workdir = Path(first["tasks"][0]["workdir"])
    (mol_a_workdir / "stdout.txt").write_text("CORRUPTED\n", encoding="utf-8")
    third = batch.run_batch(plan, workers=2, threads=2, resume=True, omp_stacksize="512M")
    assert third["ok"] is True
    assert third["cache_hits"] == 1
    assert third["cache_invalidated"] == 1
    assert third["tasks"][0]["cache_status"] == "invalidated_recomputed"
    assert third["tasks"][1]["cache_status"] == "hit"
