"""Comprehensive unit tests for waveledger.correspondence (Mode A, Symmetry, Mode B)."""
from __future__ import annotations

import json
import math
import random
from pathlib import Path

import pytest

from waveledger import cli, correspondence as corr


def _rot_matrix(rx: float, ry: float, rz: float) -> list[list[float]]:
    cx, sx = math.cos(rx), math.sin(rx)
    cy, sy = math.cos(ry), math.sin(ry)
    cz, sz = math.cos(rz), math.sin(rz)
    mx = [[1, 0, 0], [0, cx, -sx], [0, sx, cx]]
    my = [[cy, 0, sy], [0, 1, 0], [-sy, 0, cy]]
    mz = [[cz, -sz, 0], [sz, cz, 0], [0, 0, 1]]
    return corr._matmul3(mz, corr._matmul3(my, mx))


def _transform(pts: list[list[float]], rot: list[list[float]], shift: list[float]) -> list[list[float]]:
    return [[corr._dot(rot[r], p) + shift[r] for r in range(3)] for p in pts]


def _chiral_chfclbr() -> tuple[list[str], list[list[float]]]:
    elems = ["C", "H", "F", "Cl", "Br"]
    pts = [
        [0.0, 0.0, 0.0],
        [1.09, 0.0, 0.0],
        [-0.45, 1.28, 0.0],
        [-0.59, -0.83, 1.44],
        [-0.65, -0.91, -1.58],
    ]
    return elems, pts


def _benzene() -> tuple[list[str], list[list[float]]]:
    r_cc = 1.39
    r_ch = 2.48
    elems = ["C"] * 6 + ["H"] * 6
    pts = []
    for k in range(6):
        ang = k * math.pi / 3.0
        pts.append([r_cc * math.cos(ang), r_cc * math.sin(ang), 0.0])
    for k in range(6):
        ang = k * math.pi / 3.0
        pts.append([r_ch * math.cos(ang), r_ch * math.sin(ang), 0.0])
    return elems, pts


def _methane() -> tuple[list[str], list[list[float]]]:
    d = 1.09 / math.sqrt(3.0)
    return ["C", "H", "H", "H", "H"], [
        [0.0, 0.0, 0.0],
        [d, d, d],
        [d, -d, -d],
        [-d, d, -d],
        [-d, -d, d],
    ]


def _water() -> tuple[list[str], list[list[float]]]:
    return ["O", "H", "H"], [[0.0, 0.0, 0.0], [0.757, 0.586, 0.0], [-0.757, 0.586, 0.0]]


def _methyl_chloride() -> tuple[list[str], list[list[float]]]:
    elems = ["C", "Cl", "H", "H", "H"]
    r_h = 1.03
    z_h = -0.36
    pts = [[0.0, 0.0, 0.0], [0.0, 0.0, 1.78]]
    for k in range(3):
        ang = 2.0 * math.pi * k / 3.0
        pts.append([r_h * math.cos(ang), r_h * math.sin(ang), z_h])
    return elems, pts


def _malonaldehyde_c2v() -> tuple[list[str], list[list[float]]]:
    # Symmetric C2v transition-state-like malonaldehyde (shared H on C2 axis)
    elems = ["C", "C", "C", "O", "O", "H", "H", "H", "H"]
    pts = [
        [0.0, 0.0, 0.0],          # C1 (central)
        [-1.25, 0.72, 0.0],       # C2
        [1.25, 0.72, 0.0],        # C3
        [-1.25, 2.00, 0.0],       # O4
        [1.25, 2.00, 0.0],        # O5
        [0.0, 2.15, 0.0],         # H6 (bridging on C2 axis)
        [0.0, -1.08, 0.0],        # H7 (central CH on C2 axis)
        [-2.20, 0.20, 0.0],       # H8
        [2.20, 0.20, 0.0],        # H9
    ]
    return elems, pts


# --------------------------------------------------------------------------- #
# Mode A: Global correspondence & chirality rejection
# --------------------------------------------------------------------------- #
def test_hungarian_exact_small():
    cost = [[4.0, 1.0, 3.0], [2.0, 0.0, 5.0], [3.0, 2.0, 2.0]]
    perm, total = corr.hungarian_min_assignment(cost)
    assert perm == [1, 0, 2]
    assert total == pytest.approx(5.0)


def test_global_correspondence_recovers_scrambled_rotated_chiral_molecule():
    elems, pts = _chiral_chfclbr()
    rot = _rot_matrix(0.7, -1.1, 2.3)
    pts_b_raw = _transform(pts, rot, [3.5, -2.1, 7.2])
    # Scramble order in B: perm_inv maps B_idx -> A_idx
    order_b = [3, 0, 4, 1, 2]
    elems_b = [elems[i] for i in order_b]
    pts_b = [pts_b_raw[i] for i in order_b]

    res = corr.solve_global_correspondence(elems, pts, elems_b, pts_b, tol=1e-4)
    assert res["ok"] is True
    assert res["status"] == "matched"
    assert res["rmsd_angstrom"] < 1e-10
    assert res["det_rotation"] == pytest.approx(1.0, abs=1e-10)
    assert res["chiral_mismatch"] is False
    # Verify mapping: canonical i -> B index perm[i] corresponds back to original i
    for canon_i, b_idx in enumerate(res["permutation_0based"]):
        assert order_b[b_idx] == canon_i


def test_global_correspondence_strictly_rejects_enantiomer_mirror():
    elems, pts = _chiral_chfclbr()
    # Mirror reflection across z=0 plane -> opposite enantiomer
    mirrored = [[p[0], p[1], -p[2]] for p in pts]
    res = corr.solve_global_correspondence(elems, pts, elems, mirrored, tol=1e-2)
    assert res["ok"] is False
    assert res["status"] == "chiral_mismatch"
    assert res["chiral_mismatch"] is True
    assert res["det_rotation"] == pytest.approx(1.0, abs=1e-10)
    assert res["rmsd_angstrom"] > 0.3
    assert res["mirror_rmsd_angstrom"] < 1e-10


def test_global_correspondence_benzene_scrambled_and_rotated():
    elems, pts = _benzene()
    rng = random.Random(42)
    perm_b = list(range(len(elems)))
    rng.shuffle(perm_b)
    rot = _rot_matrix(1.3, 0.4, -0.8)
    pts_b_raw = _transform(pts, rot, [-1.0, 2.0, 0.5])
    elems_b = [elems[i] for i in perm_b]
    pts_b = [pts_b_raw[i] for i in perm_b]

    res = corr.solve_global_correspondence(elems, pts, elems_b, pts_b, tol=1e-3)
    assert res["ok"] is True
    assert res["rmsd_angstrom"] < 1e-10
    assert res["orbit_size"] == 12  # D6 proper rotation subgroup of D6h!


# --------------------------------------------------------------------------- #
# Symmetry orbit enumeration
# --------------------------------------------------------------------------- #
@pytest.mark.parametrize("factory,expected_orbit_size", [
    (_chiral_chfclbr, 1),
    (_water, 2),
    (_methyl_chloride, 3),
    (_malonaldehyde_c2v, 2),
    (_benzene, 12),
    (_methane, 12),
])
def test_symmetry_orbit_enumeration_exact_proper_point_groups(factory, expected_orbit_size):
    elems, pts = factory()
    sym = corr.enumerate_symmetry_orbits(elems, pts, tol=1e-2)
    assert sym["orbit_size"] == expected_orbit_size
    for auto in sym["automorphisms"]:
        assert auto["det_rotation"] == pytest.approx(1.0, abs=1e-6)


def test_symmetry_degeneracy_fail_closed_for_tracked_pairs():
    elems, pts = _water()
    # Tracking O(1)-H(2) is non-unique under C2 symmetry (swaps H2 <-> H3)!
    res = corr.solve_global_correspondence(
        elems, pts, elems, pts,
        tracked_pairs=[[1, 2]],
        fail_on_symmetry_degeneracy=True,
    )
    assert res["ok"] is False
    assert res["status"] == "symmetry_ambiguous"
    assert res["tracked_uniqueness"]["unique"] is False
    assert len(res["tracked_uniqueness"]["degenerate_pairs"]) == 1
    assert res["ambiguous_atoms"] == [2, 3]

    # Tracking fragment {2, 3} (both H atoms together) IS invariant under C2!
    res_inv = corr.solve_global_correspondence(
        elems, pts, elems, pts,
        tracked_fragments=[[2, 3]],
        fail_on_symmetry_degeneracy=True,
    )
    assert res_inv["ok"] is True
    assert res_inv["tracked_uniqueness"]["unique"] is True


# --------------------------------------------------------------------------- #
# Mode B: Path tracking across bond breaking/formation + runner-up margin
# --------------------------------------------------------------------------- #
def test_path_tracking_across_proton_transfer_with_reorientation_and_reindexing():
    # Collinear/bent O-H...O proton transfer where O-H breaks and H-O forms,
    # while frames undergo arbitrary SO(3) rotation + atom index permutation.
    base_elems = ["O", "H", "O", "C", "H"]
    frames = []
    # Move H(1) from x=0.95 (bonded to O0 at x=0) to x=1.65 (bonded to O2 at x=2.60)
    for k, hx in enumerate([0.95, 1.15, 1.30, 1.45, 1.65]):
        pts = [
            [0.0, 0.0, 0.0],
            [hx, 0.05, 0.0],
            [2.60, 0.0, 0.0],
            [-1.35, 0.80, 0.0],
            [-1.40, 1.85, 0.25],
        ]
        rot = _rot_matrix(0.3 * k, -0.5 * k, 0.2 * k)
        pts_rot = _transform(pts, rot, [float(k), -0.5 * k, 1.0])
        perm = [0, 1, 2, 3, 4] if k % 2 == 0 else [2, 4, 0, 3, 1]
        frames.append({
            "id": f"irc_{k}",
            "coordinate": float(k),
            "elements": [base_elems[i] for i in perm],
            "coordinates_angstrom": [pts_rot[i] for i in perm],
        })

    tracked = corr.track_path_correspondence(frames, tau_margin=0.05, fail_closed=True)
    assert tracked["ok"] is True
    assert tracked["status"] == "matched"
    assert tracked["min_margin_angstrom"] > 0.1
    # Check that odd frames recover the exact inverse of perm=[2, 4, 0, 3, 1]:
    # canonical 0->2 (1-based 3), 1->4 (5), 2->0 (1), 3->3 (4), 4->1 (2)
    assert tracked["frames"][1]["indices_1based"] == [3, 5, 1, 4, 2]
    assert tracked["frames"][2]["indices_1based"] == [1, 2, 3, 4, 5]


def test_path_tracking_detects_ambiguous_small_margin_fail_closed():
    # Two hydrogen atoms nearly swapping midway -> runner-up margin collapses below tau_margin!
    frames = [
        {
            "id": "f0",
            "elements": ["O", "H", "H"],
            "coordinates_angstrom": [[0.0, 0.0, 0.0], [0.96, 0.1, 0.0], [-0.96, 0.1, 0.0]],
        },
        {
            "id": "f1",
            "elements": ["O", "H", "H"],
            "coordinates_angstrom": [[0.0, 0.0, 0.0], [0.96, 0.1, 0.0], [-0.96, 0.1, 0.0]],
        },
    ]
    # Because H2O has C2 symmetry, swapping the two H atoms yields exact 0.0 RMSD too => margin = 0!
    tracked = corr.track_path_correspondence(frames, tau_margin=0.05, fail_closed=True)
    assert tracked["ok"] is False
    assert tracked["status"] == "ambiguous"
    assert tracked["frames"][1]["margin_angstrom"] < 1e-9


def test_cli_correspond_xyz(capsys, tmp_path):
    elems, pts = _chiral_chfclbr()
    rot = _rot_matrix(0.5, 0.9, -0.4)
    pts_b = _transform(pts, rot, [1.0, 2.0, 3.0])

    def _write_xyz(path: Path, el, co):
        lines = [str(len(el)), "test"] + [f"{e} {p[0]:.8f} {p[1]:.8f} {p[2]:.8f}" for e, p in zip(el, co)]
        path.write_text("\n".join(lines) + "\n", encoding="utf-8")

    fa, fb = tmp_path / "a.xyz", tmp_path / "b.xyz"
    _write_xyz(fa, elems, pts)
    _write_xyz(fb, list(reversed(elems)), list(reversed(pts_b)))
    code = cli.main(["correspond", str(fa), str(fb)])
    payload = json.loads(capsys.readouterr().out)
    assert code == 0 and payload["ok"] is True
    assert payload["indices_1based"] == [5, 4, 3, 2, 1]
