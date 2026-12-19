from copy import deepcopy

import pytest

from multiwfn_agent import audit
from multiwfn_agent.indexed_fit import indexed_fit
from multiwfn_agent.parsers import parse_population


TABLE = """Hirshfeld charge of atom 1(C)
Normalize sum of atomic populations to actual number of electrons...
Final atomic charges:
Atom 1(C ): -0.1
Atom 2(O ): 0.1
Calculation took up 1 seconds wall clock time"""


@pytest.mark.parametrize("before,after", [
    ("2(O", "3(O"), ("2(O", "2(N"), ("0.1", "NaN"), ("-0.1", "-0.2"),
    ("Normalize", "Corrected charge: 0.2\nNormalize"),
    ("Normalize", "Summing up all CM5 charges\nNormalize"), ("Calculation took", ""),
])
def test_population_rejects_inconsistent_tables(before, after):
    metadata = {"charge": 0, "atom_count": 2, "elements": ["C", "O"]}
    assert parse_population("hirshfeld", TABLE, metadata)["status"] == "success"
    assert parse_population("hirshfeld", TABLE.replace(before, after), metadata)["status"] == "error"
    assert parse_population("cm5", TABLE, metadata)["status"] == "error"
    assert parse_population("cm5", "Summing up all CM5 charges\n" + TABLE, metadata)["status"] == "success"


def record(method):
    return {"task": {"analysis": method, "threads": 1, "parameters": {}},
            "software": {"binary_sha256": "same"}, "settings_sha256": "same",
            "input": {"sha256": "input", "metadata": {"elements": ["C", "O"]}},
            "result": {"summary": {"atoms": [{"element": "C", "index": 1, "charge": 0.2},
                                             {"element": "O", "index": 2, "charge": -0.2}]}}}


def test_sign_and_identity():
    records = [record(method) for method in ("adch", "hirshfeld", "cm5")]
    records[0]["result"]["summary"]["atoms"][0]["charge"] = -0.1
    panel = audit.charge_panel(records, [1])
    assert panel["opposite_signs"] and panel["range_e"] == pytest.approx(0.3)
    with pytest.raises(ValueError):
        audit.charge_panel(records, [1, 1])
    records[0]["input"]["sha256"] = "other"
    with pytest.raises(ValueError):
        audit.charge_panel(records, [1])


def test_charge_drift_and_upstream_change():
    first = record("cm5")
    second = deepcopy(first)
    second["result"]["summary"]["atoms"][0]["charge"] += 1e-4
    assert not audit.compare(first, second)["ok"]
    second["upstream_files"] = {"conversion": {"sha256": "changed"}}
    with pytest.raises(ValueError, match="evidence"):
        audit.compare(first, second)


@pytest.mark.parametrize('known,expected', [(0,'unknown_connectivity'), (1,'unknown_connectivity'), (2,'ambiguous')])
def test_unassigned_bcp_precludes_unique_assignment(known, expected):
    point = dict.fromkeys(audit.BCP, 0.01)
    point.update(index=1, type='(3,-1)', atom_pair=[1, 2])
    points = [dict(point,index=i+1) for i in range(known)]
    points.append(dict(point, index=known+1, atom_pair=None))
    assert audit.pair_row({'critical_points':points}, [1,2])['status'] == expected


def test_match_points_and_track(monkeypatch):
    first = record("aim")
    point = dict.fromkeys(audit.BCP, 0.01)
    point.update(index=6, type="(3,-1)", atom_pair=[1, 2], coordinates_bohr=[1, 2, 3])
    first["result"]["summary"] = {"critical_points": [point]}
    second = deepcopy(first)
    summary = second["result"]["summary"]
    summary["critical_points"][0].update(index=8, atom_pair=[2, 1])
    assert audit.compare(first, second)["ok"]
    monkeypatch.setattr(audit, "read", {"a": first, "b": second}.get)
    assert [row["cp_index"] for row in audit.track(["a", "b"], [1, 2])["points"]] == [6, 8]
    summary["critical_points"].append(point)
    assert audit.pair_row(summary, [1, 2])["status"] == "ambiguous"
    summary["critical_points"].clear()
    assert audit.pair_row(summary, [1, 2])["status"] == "absent"
    second["input"]["metadata"]["elements"].reverse()
    with pytest.raises(ValueError):
        audit.track(["a", "b"], [1, 2])


def test_esp_reordered_and_ambiguous():
    first = record("esp")
    minimum = {"kind": "min", "coordinates_bohr": [1, 0, 0], "value_kcal_mol": -5}
    maximum = {"kind": "max", "coordinates_bohr": [0, 1, 0], "value_kcal_mol": 4}
    first["result"]["summary"] = {"extrema": [minimum, maximum], "surface_area_angstrom2": 50}
    second = deepcopy(first)
    second["result"]["summary"]["extrema"].reverse()
    assert audit.compare(first, second)["ok"]
    second["result"]["summary"]["extrema"] = [minimum, minimum]
    with pytest.raises(ValueError, match="ambiguous"):
        audit.compare(first, second)


def test_proper_rotation_and_mirror():
    symbols = ["C", "O", "O", "H"]
    source = [0, 0, 0, 1, 0, 0, 0, 2, 0, 0, 0, 3]
    rotated = [1, 1, 1, 1, 2, 1, -1, 1, 1, 1, 1, 4]
    assert indexed_fit(symbols, source, symbols, rotated)["status"] == "pass"
    mirrored = source.copy()
    mirrored[-1] *= -1
    assert indexed_fit(symbols, source, symbols, mirrored)["status"] == "fail"
    swapped = source[:3] + source[6:9] + source[3:6] + source[9:]
    assert indexed_fit(symbols, source, symbols, swapped)["status"] == "fail"
