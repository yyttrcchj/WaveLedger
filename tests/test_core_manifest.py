import hashlib
import json
from pathlib import Path
import runpy

ROOT = Path(__file__).resolve().parents[1]
snapshot = runpy.run_path(str(ROOT / "scripts/core_manifest.py"))["snapshot"]


def test_core_manifest_matches_checkout():
    assert snapshot(ROOT) == json.loads((ROOT / "docs/validation-core.json").read_bytes())


def test_core_manifest_scope_and_format(tmp_path):
    core = tmp_path / "waveledger"
    core.mkdir()
    (core / "b.py").write_bytes(b"x")
    (core / "a.py").write_bytes(b"")
    (core / "cache.pyc").write_bytes(b"ignored")
    a, b = (hashlib.sha256(data).hexdigest() for data in (b"", b"x"))
    expected = f"waveledger/a.py {a}\nwaveledger/b.py {b}\n".encode()
    first = snapshot(tmp_path)
    assert first["tree_sha256"] == hashlib.sha256(expected).hexdigest()
    assert [r["bytes"] for r in first["files"]] == [0, 1]
    (core / "b.py").write_bytes(b"y")
    assert snapshot(tmp_path)["tree_sha256"] != first["tree_sha256"]
    (core / "c.py").write_bytes(b"")
    assert len(snapshot(tmp_path)["files"]) == 3
