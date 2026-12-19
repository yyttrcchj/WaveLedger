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


@pytest.mark.parametrize("mapping", [[], [1, 2, 2], [1, 3, 4], [1, 3], [2, 1, 3], [True, 2, 3]])
def test_bad_map(mapping):
    with pytest.raises(ValueError):
        s.geometry(plan(), dict(indices=mapping), dict(elements=["O", "H", "H"]))


def test_slots(monkeypatch):
    monkeypatch.setattr(s, "check_row", lambda p, r, paths: dict(status="matched"))
    a, b, c = [dict(id=x, manifests=[]) for x in "abc"]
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
    assert s.series(plan(), [dict(id="a", manifests=[])])["rows"][0]["status"] == "rejected"
