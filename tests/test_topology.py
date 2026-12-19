"""Comprehensive unit tests for enhanced CPprop/bpcp parsing and waveledger.topology."""
from __future__ import annotations

import json
import math
from pathlib import Path

import pytest

from waveledger import cli, parsers, topology


SAMPLE_CPPROP = """ ----------------   CP     1,     Type (3,-3)   ----------------
 Corresponding nucleus:     1(O )
 Position (Bohr):       0.000000000000    0.000000000000    0.000000000000
 Density of all electrons:  2.9500000000E+02
 Lagrangian kinetic energy G(r):  1.0000000000E+01
 Hamiltonian kinetic energy K(r):  2.5000000000E+02
 Potential energy density V(r): -2.6000000000E+02
 Energy density E(r) or H(r): -2.5000000000E+02
 Laplacian of electron density: -9.6000000000E+02
 Electron localization function (ELF):  9.9999000000E-01
 Localized orbital locator (LOL):  9.9990000000E-01
 Sign(lambda2)*rho: -2.9500000000E+02
 Norm of gradient is:  1.0000000000E-08
 Eigenvalues of Hessian: -3.2000000000E+02 -3.2000000000E+02 -3.2000000000E+02
 Eigenvectors (columns) of Hessian:
  1.0000000000E+00  0.0000000000E+00  0.0000000000E+00
  0.0000000000E+00  1.0000000000E+00  0.0000000000E+00
  0.0000000000E+00  0.0000000000E+00  1.0000000000E+00
 Determinant of Hessian: -3.2768000000E+07
 Ellipticity of electron density:     0.000000
 eta index:     1.000000
 Stiffness:     1.000000

 ----------------   CP     2,     Type (3,-3)   ----------------
 Corresponding nucleus:     2(H )
 Position (Bohr):       1.800000000000    0.000000000000    0.000000000000
 Density of all electrons:  4.5000000000E-01
 Lagrangian kinetic energy G(r):  2.0000000000E-01
 Hamiltonian kinetic energy K(r):  5.0000000000E-01
 Potential energy density V(r): -7.0000000000E-01
 Energy density E(r) or H(r): -5.0000000000E-01
 Laplacian of electron density: -1.2000000000E+00
 Electron localization function (ELF):  9.9000000000E-01
 Localized orbital locator (LOL):  9.8000000000E-01
 Sign(lambda2)*rho: -4.5000000000E-01
 Norm of gradient is:  2.0000000000E-08
 Eigenvalues of Hessian: -4.0000000000E-01 -4.0000000000E-01 -4.0000000000E-01
 Determinant of Hessian: -6.4000000000E-02

 ----------------   CP     3,     Type (3,-1)   ----------------
 Connected atoms:     1(O )   --     2(H )
 Position (Bohr):       1.200000000000    0.000000000000    0.000000000000
 Density of all electrons:  3.6000000000E-01
 Lagrangian kinetic energy G(r):  5.0000000000E-02
 Hamiltonian kinetic energy K(r):  3.5000000000E-01
 Potential energy density V(r): -4.0000000000E-01
 Energy density E(r) or H(r): -3.5000000000E-01
 Laplacian of electron density: -1.2000000000E+00
 Electron localization function (ELF):  9.5000000000E-01
 Localized orbital locator (LOL):  8.8000000000E-01
 Sign(lambda2)*rho: -3.6000000000E-01
 Norm of gradient is:  3.5000000000E-11
 Eigenvalues of Hessian: -1.5000000000E+00 -1.2000000000E+00  1.5000000000E+00
 Eigenvectors (columns) of Hessian:
  0.0000000000E+00  0.0000000000E+00  1.0000000000E+00
  1.0000000000E+00  0.0000000000E+00  0.0000000000E+00
  0.0000000000E+00  1.0000000000E+00  0.0000000000E+00
 Determinant of Hessian:  2.7000000000E+00
 Ellipticity of electron density:     0.250000
 eta index:     1.000000
 Stiffness:     0.800000
"""

SAMPLE_BPCP = """ -----------------------------------
 ----- Information of all CPs  -----
 -----------------------------------
  Index            XYZ Coordinate (Bohr)            Type
      1    0.00000000    0.00000000    0.00000000   (3,-3)   Nucleus:    1(O )
      2    1.80000000    0.00000000    0.00000000   (3,-3)   Nucleus:    2(H )
      3    1.20000000    0.00000000    0.00000000   (3,-1)    1(O ) --    2(H )


 -------------------------------------
 ----- Information of bond paths -----
 -------------------------------------

 ***** Information of bond path corresponding to CP    3 (BCP    1):
 Indices of the two paths constituting the bond path:     1     2
 Starting from (3,-3) CP      1, corresponding to atom    1
 Passing through (3,-1) CP    3
 Ending at (3,-3) CP          2, corresponding to atom    2
 Points on the bond path:
  Index              X/Y/Z Coordinate (Bohr)              Dist.
      1    0.0000000000    0.0000000000    0.0000000000   0.00000
      2    0.9000000000    0.3000000000    0.0000000000   0.94868
      3    1.8000000000    0.0000000000    0.0000000000   1.89737
 Note: Point    2 corresponds to BCP
"""


def test_enhanced_cpprop_and_bpcp_parsers():
    records = parsers._parse_cpprop(SAMPLE_CPPROP)
    assert len(records) == 3
    bcp = records[2]
    assert bcp["norm_of_gradient"] == pytest.approx(3.5e-11)
    assert bcp["k_r"] == pytest.approx(0.35)
    assert bcp["ellipticity"] == pytest.approx(0.25)
    assert bcp["eta_index"] == pytest.approx(1.0)
    assert bcp["stiffness"] == pytest.approx(0.8)
    assert bcp["det_hessian"] == pytest.approx(2.7)
    assert len(bcp["hessian_eigenvectors"]) == 3
    assert records[0]["corresponding_nucleus"] == 1

    bpcp = parsers.parse_bpcp(SAMPLE_BPCP)
    assert bpcp["bond_path_count"] == 1
    bp = bpcp["bond_paths"][0]
    assert bp["atom_pair"] == [1, 2]
    assert bp["bcp_point_index"] == 2
    assert bp["straight_distance_bohr"] == pytest.approx(1.8)
    expected_arc = 2.0 * math.hypot(0.9, 0.3)
    assert bp["path_length_bohr"] == pytest.approx(expected_arc)
    assert bp["curvature"] == pytest.approx((expected_arc - 1.8) / 1.8)


def test_layer1_stationarity_passes_clean_and_rejects_violations():
    records = parsers._parse_cpprop(SAMPLE_CPPROP)
    for rec in records:
        res = topology.audit_cp_stationarity(rec)
        assert res["ok"] is True, res["failures"]

    # Corrupt gradient norm
    bad_grad = dict(records[2], norm_of_gradient=0.05)
    assert topology.audit_cp_stationarity(bad_grad)["ok"] is False

    # Corrupt Hessian signature (give BCP 3 negative eigenvalues)
    bad_sig = dict(records[2], hessian_eigenvalues_au=[-0.5, -0.4, -0.3])
    res_sig = topology.audit_cp_stationarity(bad_sig)
    assert res_sig["ok"] is False and not res_sig["checks"]["hessian_signature"]["ok"]

    # Corrupt virial theorem
    bad_virial = dict(records[2], V_au=-0.1)
    res_v = topology.audit_cp_stationarity(bad_virial)
    assert res_v["ok"] is False and not res_v["checks"]["local_virial"]["ok"]

    # Corrupt H + K duality
    bad_hk = dict(records[2], k_r=0.99)
    res_hk = topology.audit_cp_stationarity(bad_hk)
    assert res_hk["ok"] is False and not res_hk["checks"]["kinetic_duality"]["ok"]


def test_layer2_completeness_and_nna_recognition():
    # Genuine NNA (like Li2): 2 nuclei + 1 NNA at midpoint (3 attractors) + 2 BCPs -> chi = 3 - 2 = 1!
    nna_summary = {
        "critical_points": [
            {"index": 1, "type": "(3,-3)", "coordinates_bohr": [0.0, 0.0, 0.0], "rho": 13.0, "laplacian": -100.0, "norm_of_gradient": 1e-9, "hessian_eigenvalues_au": [-33.3, -33.3, -33.4]},
            {"index": 2, "type": "(3,-3)", "coordinates_bohr": [5.0, 0.0, 0.0], "rho": 13.0, "laplacian": -100.0, "norm_of_gradient": 1e-9, "hessian_eigenvalues_au": [-33.3, -33.3, -33.4]},
            {"index": 3, "type": "(3,-3)", "coordinates_bohr": [2.5, 0.0, 0.0], "rho": 0.015, "laplacian": -0.008, "norm_of_gradient": 1e-10, "hessian_eigenvalues_au": [-0.003, -0.003, -0.002]},
            {"index": 4, "type": "(3,-1)", "coordinates_bohr": [1.8, 0.0, 0.0], "rho": 0.012, "laplacian": 0.004, "G_au": 0.003, "V_au": -0.005, "H_au": -0.002, "k_r": 0.002, "norm_of_gradient": 1e-10, "hessian_eigenvalues_au": [-0.004, -0.004, 0.012], "atom_pair": [1, 3]},
            {"index": 5, "type": "(3,-1)", "coordinates_bohr": [3.2, 0.0, 0.0], "rho": 0.012, "laplacian": 0.004, "G_au": 0.003, "V_au": -0.005, "H_au": -0.002, "k_r": 0.002, "norm_of_gradient": 1e-10, "hessian_eigenvalues_au": [-0.004, -0.004, 0.012], "atom_pair": [2, 3]},
        ]
    }
    atoms = [
        {"index": 1, "element": "Li", "xyz_bohr": [0.0, 0.0, 0.0]},
        {"index": 2, "element": "Li", "xyz_bohr": [5.0, 0.0, 0.0]},
    ]
    report = topology.audit_topology_completeness(nna_summary, atoms=atoms)
    assert report["ok"] is True
    assert report["status"] == "complete_with_nna"
    assert report["poincare_hopf"]["chi_observed"] == 1
    assert report["nna_count"] == 1
    assert report["non_nuclear_attractors"][0]["cp_index"] == 3
    assert report["missing_nuclei"] == []

    # Now drop one BCP -> chi becomes 2 != 1 -> incomplete!
    broken_summary = {"critical_points": nna_summary["critical_points"][:-1]}
    bad_report = topology.audit_topology_completeness(broken_summary, atoms=atoms)
    assert bad_report["ok"] is False
    assert bad_report["status"] == "incomplete"
    assert bad_report["poincare_hopf"]["ok"] is False


def _mk_bcp(idx, pair, rho, lap, g, v, h, lam2, ell):
    lam1 = lam2 * (1.0 + ell)
    lam3 = lap - lam1 - lam2
    return {
        "index": idx, "type": "(3,-1)", "atom_pair": list(pair),
        "rho": rho, "laplacian": lap, "G_au": g, "V_au": v, "H_au": h, "k_r": -h,
        "norm_of_gradient": 1e-10, "hessian_eigenvalues_au": [lam1, lam2, lam3],
        "ellipticity": ell,
    }


def _mk_nuc(idx):
    return {"index": idx, "type": "(3,-3)", "rho": 10.0, "laplacian": -30.0, "norm_of_gradient": 1e-9, "hessian_eigenvalues_au": [-10.0, -10.0, -10.0]}


def _mk_rcp(idx):
    return {"index": idx, "type": "(3,+1)", "rho": 0.01, "laplacian": 0.05, "norm_of_gradient": 1e-10, "hessian_eigenvalues_au": [-0.01, 0.03, 0.03]}


def test_layer3_fold_conflict_cremer_kraka_and_precursors():
    # 3-atom system undergoing:
    # Frame 0 -> Frame 1: Fold catastrophe (ring closure: BCP (1,3) + RCP born simultaneously, chi=1 preserved)
    # Frame 1 -> Frame 2: Cremer-Kraka transition on (1,3) from closed-shell -> intermediate -> covalent + precursor spike
    # Frame 2 -> Frame 3: Conflict catastrophe (no RCP; edge (1,2) annihilates as edge (1,3) switches)
    f0 = {
        "id": "q0", "coordinate": 0.0,
        "aim_summary": {"critical_points": [
            _mk_nuc(1), _mk_nuc(2), _mk_nuc(3),
            _mk_bcp(4, [1, 2], 0.25, -0.6, 0.05, -0.25, -0.20, -0.45, 0.05),
            _mk_bcp(5, [2, 3], 0.25, -0.6, 0.05, -0.25, -0.20, -0.45, 0.05),
        ]},
    }
    # Frame 1: Fold catastrophe spawns BCP(1,3) + RCP(7) (closed-shell noncovalent: lap>0, H>0, soft lam2, high ell)
    f1 = {
        "id": "q1", "coordinate": 1.0,
        "aim_summary": {"critical_points": [
            _mk_nuc(1), _mk_nuc(2), _mk_nuc(3),
            _mk_bcp(4, [1, 2], 0.25, -0.6, 0.05, -0.25, -0.20, -0.45, 0.05),
            _mk_bcp(5, [2, 3], 0.25, -0.6, 0.05, -0.25, -0.20, -0.45, 0.05),
            _mk_bcp(6, [1, 3], 0.02, 0.08, 0.025, -0.03, 0.005, -0.01, 2.5),
            _mk_rcp(7),
        ]},
    }
    # Frame 2: BCP(1,3) strengthens to intermediate (lap>0, H<0) -> Wait: let's check virial: 2G+V = lap/4 => 2(0.04)+(-0.06)=0.02=0.08/4, H=G+V=-0.02 < 0!
    f2 = {
        "id": "q2", "coordinate": 2.0,
        "aim_summary": {"critical_points": [
            _mk_nuc(1), _mk_nuc(2), _mk_nuc(3),
            _mk_bcp(4, [1, 2], 0.25, -0.6, 0.05, -0.25, -0.20, -0.45, 0.05),
            _mk_bcp(5, [2, 3], 0.25, -0.6, 0.05, -0.25, -0.20, -0.45, 0.05),
            _mk_bcp(6, [1, 3], 0.08, 0.08, 0.04, -0.06, -0.02, -0.08, 0.20),
            _mk_rcp(7),
        ]},
    }
    # Fix f1 virial consistency: 2G+V = lap/4 = 0.02, H = G+V = 0.005 => G=0.015, V=-0.010, H=0.005!
    f1["aim_summary"]["critical_points"][5] = _mk_bcp(6, [1, 3], 0.02, 0.08, 0.015, -0.010, 0.005, -0.01, 2.5)
    # Also fix f0/f1/f2 (1,2) & (2,3) virial: lap=-0.6 => lap/4=-0.15; G=0.05, V=-0.25 => 2G+V=-0.15, H=-0.20 (exact!)

    res = topology.track_topology_series([f0, f1, f2])
    assert res["ok"] is True
    assert res["catastrophe_count"] == 1
    cat = res["catastrophes"][0]
    assert cat["mechanism"] == "fold_catastrophe"
    assert cat["coordinate_interval"] == [0.0, 1.0]
    assert cat["bcp_born"] == [[1, 3]]
    assert cat["delta_counts"]["(3,+1)"] == 1
    assert len(res["cremer_kraka_transitions"]) == 1
    tr = res["cremer_kraka_transitions"][0]
    assert tr["pair"] == [1, 3]
    assert tr["from_regime"] == "closed_shell_noncovalent"
    assert tr["to_regime"] == "intermediate_partially_covalent"
    assert any("ellipticity_spike" in p["signals"] and "lambda2_softening" in p["signals"] for p in res["precursors"])

    # Conflict catastrophe test: edge (1,2) annihilates while adjacent edge (1,3) is born, no RCP change
    c0 = {
        "id": "c0", "coordinate": 0.0,
        "aim_summary": {"critical_points": [
            _mk_nuc(1), _mk_nuc(2), _mk_nuc(3),
            _mk_bcp(4, [1, 2], 0.25, -0.6, 0.05, -0.25, -0.20, -0.45, 0.05),
            _mk_bcp(5, [2, 3], 0.25, -0.6, 0.05, -0.25, -0.20, -0.45, 0.05),
        ]},
    }
    c1 = {
        "id": "c1", "coordinate": 1.0,
        "aim_summary": {"critical_points": [
            _mk_nuc(1), _mk_nuc(2), _mk_nuc(3),
            _mk_bcp(4, [1, 3], 0.25, -0.6, 0.05, -0.25, -0.20, -0.45, 0.05),
            _mk_bcp(5, [2, 3], 0.25, -0.6, 0.05, -0.25, -0.20, -0.45, 0.05),
        ]},
    }
    conflict_res = topology.track_topology_series([c0, c1])
    assert conflict_res["catastrophes"][0]["mechanism"] == "conflict_catastrophe"


def test_cli_topology_audit_manifest(capsys, tmp_path):
    records = parsers._parse_cpprop(SAMPLE_CPPROP)
    manifest = {
        "task": {"analysis": "aim"},
        "input": {"metadata": {"elements": ["O", "H"], "coordinates_unit": "bohr", "coordinates": [0, 0, 0, 1.8, 0, 0]}},
        "raw_output_paths": {"workdir": str(tmp_path)},
        "result": {"summary": {"critical_points": records}},
    }
    (tmp_path / "bpcp.txt").write_text(SAMPLE_BPCP, encoding="utf-8")
    mpath = tmp_path / "manifest.json"
    mpath.write_text(json.dumps(manifest), encoding="utf-8")
    code = cli.main(["topology-audit", str(mpath)])
    payload = json.loads(capsys.readouterr().out)
    assert code == 0 and payload["ok"] is True
    assert payload["bcps"][0]["cremer_kraka"] == "shared_covalent"
    assert payload["bcps"][0]["bond_path_curvature"] > 0.05


def test_track_topology_series_does_not_misclassify_unassigned_bcp_as_catastrophe():
    """When an upstream tracer drops atom_pair on a near-catastrophe BCP while
    type counts are unchanged (delta_counts == 0), track_topology_series must
    record an unassigned_bcp_event instead of emitting a spurious catastrophe."""
    def _nuc(i):
        return {"index": i, "type": "(3,-3)", "corresponding_nucleus": i, "norm_of_gradient": 1e-8, "hessian_eigenvalues_au": [-1.0, -1.0, -1.0]}

    def _bcp(i, pair):
        return {"index": i, "type": "(3,-1)", "atom_pair": pair, "rho": 0.011, "laplacian": 0.05, "G_au": 0.01, "V_au": -0.0075, "H_au": 0.0025, "k_r": -0.0025, "norm_of_gradient": 1e-10, "hessian_eigenvalues_au": [-0.01, -0.0006, 0.0606]}

    def _rcp(i):
        return {"index": i, "type": "(3,+1)", "norm_of_gradient": 1e-10, "hessian_eigenvalues_au": [-0.01, 0.005, 0.05]}

    f20 = {"id": "theta_020", "coordinate": 20.0, "aim_summary": {"critical_points": [_nuc(1), _nuc(2), _nuc(3), _bcp(4, [1, 2]), _bcp(5, [2, 3]), _bcp(6, [1, 3]), _rcp(7)]}}
    # At 25 deg, CP 6 still exists (same 3 BCPs, 1 RCP), but upstream Multiwfn left atom_pair=None
    f25 = {"id": "theta_025", "coordinate": 25.0, "aim_summary": {"critical_points": [_nuc(1), _nuc(2), _nuc(3), _bcp(4, [1, 2]), _bcp(5, [2, 3]), _bcp(6, None), _rcp(7)]}}
    # At 30 deg, CP 6 + RCP 7 annihilate via genuine Fold catastrophe (-1 BCP, -1 RCP)
    f30 = {"id": "theta_030", "coordinate": 30.0, "aim_summary": {"critical_points": [_nuc(1), _nuc(2), _nuc(3), _bcp(4, [1, 2]), _bcp(5, [2, 3])]}}

    res = topology.track_topology_series([f20, f25, f30])
    assert res["ok"] is True
    assert res["catastrophe_count"] == 1
    assert res["catastrophes"][0]["interval_ids"] == ["theta_025", "theta_030"]
    assert res["catastrophes"][0]["mechanism"] == "fold_catastrophe"
    assert len(res["unassigned_bcp_events"]) == 1
    assert res["unassigned_bcp_events"][0]["interval_ids"] == ["theta_020", "theta_025"]
    assert res["unassigned_bcp_events"][0]["missing_assigned_pairs"] == [[1, 3]]
