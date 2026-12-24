import pytest
from waveledger.backends import _prospective_gaussian_inputs
from waveledger.topology import track_topology_series


def test_shell_globs_ignore_appledouble_only_among_hidden_files(tmp_path):
    for name in ("._water.gjf", "water.gjf", "control.com"):
        (tmp_path / name).touch()
    assert _prospective_gaussian_inputs(tmp_path, tmp_path / "water.gjf") == ["control.com", "water.gjf"]


def frame(*pairs, mapping=None):
    cps = [{"index": n, "type": "(3,-1)", "atom_pair": pair,
            "rho": 0.1, "laplacian": 0.1} for n, pair in enumerate(pairs, 1)]
    return {"aim_summary": {"critical_points": cps}, "indices_1based": mapping}


def test_reversed_duplicate_rejected():
    with pytest.raises(ValueError, match="multiple BCPs"):
        track_topology_series([frame([1, 2], [2, 1])])


@pytest.mark.parametrize("bad", [[], [1, 1], [0, 1], [2, True], [1, 3]])
def test_invalid_permutation_rejected(bad):
    with pytest.raises(ValueError, match="permutation"):
        track_topology_series([frame([1, 2], mapping=bad)])


def test_unmapped_endpoint_rejected():
    with pytest.raises(ValueError, match="unmapped"):
        track_topology_series([frame([1, 3], mapping=[2, 1])])
