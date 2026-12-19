import math
import pytest
from multiwfn_agent import series as s


def plan():
    return dict(elements=["O", "H", "H"], angle=[2, 1, 3], tolerance=0.1,
                methods=["aim", "adch", "hirshfeld", "cm5"], pairs=[[1, 2]], fragment=[2],
                rows=[dict(id=x, target=90, indices=[1, 2, 3], input_sha256=x) for x in "ab"])


def test_mapped_geometry():
    p = plan()
    row = dict(p["rows"][0], indices=[2, 3, 1])
    md = dict(elements=["H", "O", "H"], coordinates_unit="bohr",
              coordinates=[1, 0, 0, 0, 0, 0, 0, 2, 0])
    theta, xyz = s.geometry(p, row, md)
    assert theta == 90 and math.isclose(xyz[1][1], 1.058354421806)
    with pytest.raises(ValueError):
        s.geometry(p, dict(row, target=91), md)


def test_distance_in_canonical_order():
    p=plan(); del p['angle']; p['distance']=[1,3]; p['tolerance']=1.e-9
    md=dict(elements=['H','O','H'], coordinates_unit='bohr', coordinates=[1,0,0,0,0,0,0,2,0])
    row=dict(indices=[2,3,1], target=0.529177210903)
    assert math.isclose(s.geometry(p,row,md)[0],row['target'])
    for target in [0,-1,float('nan'),float('inf'),True,1]:
        with pytest.raises(ValueError): s.geometry(p,dict(row,target=target),md)
    with pytest.raises(ValueError): s.geometry(dict(p,angle=[1,2,3]),row,md)
    with pytest.raises(ValueError): s.geometry(dict(p,distance=[1,1]),row,md)


@pytest.mark.parametrize("mapping", [[], [1, 2, 2], [1, 3, 4], [1, 3], [2, 1, 3], [True, 2, 3]])
def test_bad_map(mapping):
    with pytest.raises(ValueError):
        s.geometry(plan(), dict(indices=mapping), dict(elements=["O", "H", "H"]))


def test_slots(monkeypatch):
    monkeypatch.setattr(s, "check_row", lambda p, r, paths: dict(status="matched"))
    a, b, c = [dict(id=x, manifests=["task.json"]) for x in "abc"]
    assert s.series(plan(), [b, a]) == dict(ok=True, rows=[dict(id=i, status="matched")
                                                         for i in "ab"], unexpected=[])
    bad = s.series(plan(), [a, c, a])
    assert not bad["ok"] and bad["unexpected"] == ["c"]
    assert [x["status"] for x in bad["rows"]] == ["duplicate", "missing"]


@pytest.mark.parametrize("key", ["id", "input_sha256"])
def test_bad_design(key):
    p = plan()
    p["rows"][1][key] = "a"
    with pytest.raises(ValueError):
        s.series(p, [])


def test_missing_tasks():
    with pytest.raises(ValueError, match="nonempty"):
        s.series(plan(), [dict(id="a", manifests=[])])


def test_from_files_binds_exact_plan(tmp_path, monkeypatch):
    import json
    from multiwfn_agent.provenance import sha256_file
    plan = tmp_path / "plan.json"
    plan.write_text(json.dumps({"rows": [], "methods": [], "tolerance": 1,
                               "pairs": [[1, 2]], "elements": ["H", "H"]}))
    captured = {}

    def fake_series(spec, records, base):
        captured.update(spec=spec, records=records, base=base)
        return {"ok": True}

    monkeypatch.setattr(s, "series", fake_series)
    records = tmp_path / "records.json"
    records.write_text(json.dumps({"plan_sha256": sha256_file(plan), "records": []}))
    assert s.from_files(plan, records)["plan_sha256"] == sha256_file(plan)
    assert captured["base"] == tmp_path
    plan.write_text(plan.read_text() + "\n")
    with pytest.raises(ValueError, match="exact plan"):
        s.from_files(plan, records)
    records.write_text(json.dumps([]))
    with pytest.raises(ValueError, match="exact plan"):
        s.from_files(plan, records)


@pytest.mark.parametrize("converged", [True, False, None])
def test_opt_series_requires_explicit_convergence(monkeypatch, converged):
    p = dict(elements=["H", "H", "H"], methods=["aim", "adch", "hirshfeld", "cm5"],
             angle=[2, 1, 3], tolerance=0.1, pairs=[[1, 2]], fragment=[1],
             threads=1, parameters={}, binary_sha256="binary", settings_sha256="settings",
             rows=[dict(id="a", target=90, indices=[1, 2, 3], input_sha256="input", evidence={})])

    def fake_read(path):
        return {"task": {"analysis": path, "threads": 1, "parameters": {}},
                "input": {"path": "a.molden", "sha256": "input", "metadata": {"elements": ["H", "H", "H"]}},
                "upstream_files": {"upstream_log": {"path": "a.out"}, "conversion": {"path": "a.sha256"}}, "software": {"binary_sha256": "binary"},
                "settings_sha256": "settings",
                "result": {"input_sha256": "input", "settings_sha256": "settings",
                           "binary_sha256": "binary", "analysis": path,
                           "summary": {"critical_points": []}}}

    monkeypatch.setattr(s, "read", fake_read)
    monkeypatch.setattr(s, "evidence_hashes", lambda m: {})
    metadata = {"ok": True, "geometry_binding": {"status": "pass"},
                "conversion": {"status": "verified"}, "elements": ["H", "H", "H"],
                "coordinates_unit": "bohr", "coordinates": [0, 0, 0, 0, 1, 0, 1, 0, 0],
                "upstream_log": {"format": "orca", "termination_verified": True, "job_type": "opt"}}
    if converged is not None:
        metadata["upstream_log"]["optimization_converged"] = converged
    monkeypatch.setattr(s, "inspect_wavefunction", lambda *a, **k: metadata)
    monkeypatch.setattr(s, "charge_panel", lambda *a: {})
    paths = list(p["methods"])
    if converged is True:
        assert s.check_row(p, p["rows"][0], paths)["status"] == "unresolved"
    else:
        with pytest.raises(ValueError, match="convergence"):
            s.check_row(p, p["rows"][0], paths)
