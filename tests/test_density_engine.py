"""Comprehensive unit tests for waveledger.density_engine (pure-stdlib AO solver)."""
from __future__ import annotations

import json
import math
from pathlib import Path

import pytest

from waveledger import cli, density_engine as de

ROOT = Path(__file__).resolve().parents[1]
WATER_DIR = ROOT / "validation" / "water"


def test_molden_bcp_matches_pyscf_reference_to_machine_precision():
    ref_file = WATER_DIR / "reference.json"
    if not ref_file.is_file():
        pytest.skip("water validation reference not present")
    ref_data = json.loads(ref_file.read_text(encoding="utf-8"))
    # Test representative cc-pVDZ, aug-cc-pVDZ, and permuted cases
    checked = 0
    for row in ref_data["rows"]:
        if row["id"] not in {"cc-pvdz-27", "aug-cc-pvdz-27", "aug-cc-pvdz-32-permuted"}:
            continue
        molden = WATER_DIR / row["id"] / "water.molden"
        wfn = de.load_molden_wavefunction(molden)
        pair = row["target_local_pair"]
        res = de.find_bcp_between(wfn, pair[0], pair[1])
        expected = row["reference"]
        assert res["ok"] is True
        assert res["endpoints"] == expected["endpoints"]
        assert math.dist(res["xyz_bohr"], expected["xyz_bohr"]) < 1e-10
        assert res["rho"] == pytest.approx(expected["rho"], abs=1e-12)
        assert res["laplacian"] == pytest.approx(expected["laplacian"], abs=1e-11)
        for obs, exp in zip(res["eigenvalues"], expected["eigenvalues"]):
            assert obs == pytest.approx(exp, abs=1e-11)
        # Verify exact local QTAIM virial & energy identities on the independent engine
        assert abs(2.0 * res["G_au"] + res["V_au"] - 0.25 * res["laplacian"]) < 1e-13
        assert abs(res["H_au"] - (res["G_au"] + res["V_au"])) < 1e-13
        checked += 1
    assert checked == 3


def test_analytical_grad_and_hessian_match_finite_differences_spherical_and_cartesian():
    # Minimal 2-atom system with s, p, and d shells (both 5D spherical and 6D Cartesian)
    for spherical in (True, False):
        n_d = 5 if spherical else 6
        n_ao = 1 + 3 + n_d
        coeffs = [0.4 / math.sqrt(k + 1) for k in range(n_ao)]
        wfn = de.load_json_wavefunction({
            "elements": ["O", "H"],
            "atomic_numbers": [8, 1],
            "coords_bohr": [[0.0, 0.0, 0.0], [1.8, 0.2, -0.1]],
            "shells": [
                {"atom_index": 0, "angular_momentum": 0, "spherical": spherical, "exponents": [1.2, 0.4], "coefficients": [0.6, 0.5]},
                {"atom_index": 0, "angular_momentum": 1, "spherical": spherical, "exponents": [0.8], "coefficients": [1.0]},
                {"atom_index": 1, "angular_momentum": 2, "spherical": spherical, "exponents": [0.7], "coefficients": [1.0]},
            ],
            "occupied_mos": [{"occupation": 2.0, "coefficients": coeffs}],
        })
        pt = [0.65, -0.35, 0.45]
        ev = de.evaluate_density(wfn, pt)
        h = 1e-5
        for axis in range(3):
            p_plus = list(pt)
            p_minus = list(pt)
            p_plus[axis] += h
            p_minus[axis] -= h
            ev_p = de.evaluate_density(wfn, p_plus)
            ev_m = de.evaluate_density(wfn, p_minus)
            num_g = (ev_p["rho"] - ev_m["rho"]) / (2.0 * h)
            assert ev["gradient"][axis] == pytest.approx(num_g, rel=1e-6, abs=1e-8)
            for j in range(3):
                num_h = (ev_p["gradient"][j] - ev_m["gradient"][j]) / (2.0 * h)
                assert ev["hessian"][axis][j] == pytest.approx(num_h, rel=1e-6, abs=1e-8)

        # Also verify density_matrix evaluation path matches occupied_mos path identically
        dm = [[2.0 * coeffs[i] * coeffs[j] for j in range(n_ao)] for i in range(n_ao)]
        wfn_dm = de.load_json_wavefunction({
            "elements": ["O", "H"],
            "atomic_numbers": [8, 1],
            "coords_bohr": [[0.0, 0.0, 0.0], [1.8, 0.2, -0.1]],
            "shells": [
                {"atom_index": 0, "angular_momentum": 0, "spherical": spherical, "exponents": [1.2, 0.4], "coefficients": [0.6, 0.5]},
                {"atom_index": 0, "angular_momentum": 1, "spherical": spherical, "exponents": [0.8], "coefficients": [1.0]},
                {"atom_index": 1, "angular_momentum": 2, "spherical": spherical, "exponents": [0.7], "coefficients": [1.0]},
            ],
            "density_matrix": dm,
        })
        ev_dm = de.evaluate_density(wfn_dm, pt)
        assert ev_dm["rho"] == pytest.approx(ev["rho"], abs=1e-14)
        assert ev_dm["laplacian"] == pytest.approx(ev["laplacian"], abs=1e-14)
        assert ev_dm["G_au"] == pytest.approx(ev["G_au"], abs=1e-14)


def test_cross_verify_aim_manifest_and_cli(capsys, tmp_path):
    molden = WATER_DIR / "cc-pvdz-27" / "water.molden"
    if not molden.is_file():
        pytest.skip("water validation fixture not present")
    ref_data = json.loads((WATER_DIR / "reference.json").read_text(encoding="utf-8"))
    ref = next(r for r in ref_data["rows"] if r["id"] == "cc-pvdz-27")["reference"]

    manifest = {
        "task": {"analysis": "aim"},
        "input": {"path": str(molden)},
        "result": {
            "summary": {
                "critical_points": [
                    {
                        "index": 2,
                        "type": "(3,-1)",
                        "coordinates_bohr": ref["xyz_bohr"],
                        "rho": ref["rho"],
                        "laplacian": ref["laplacian"],
                        "hessian_eigenvalues_au": ref["eigenvalues"],
                        "atom_pair": [2, 4],
                    }
                ]
            }
        },
    }
    mpath = tmp_path / "aim_manifest.json"
    mpath.write_text(json.dumps(manifest), encoding="utf-8")

    # Clean manifest passes via CLI
    code = cli.main(["cross-verify", str(mpath)])
    payload = json.loads(capsys.readouterr().out)
    assert code == 0 and payload["ok"] is True
    assert payload["passed_count"] == 1
    assert payload["bcps"][0]["independent_endpoints"] == [2, 4]

    # Wrong endpoint assignment must FAIL CLOSED
    manifest["result"]["summary"]["critical_points"][0]["atom_pair"] = [1, 4]
    mpath.write_text(json.dumps(manifest), encoding="utf-8")
    code_bad = cli.main(["cross-verify", str(mpath)])
    payload_bad = json.loads(capsys.readouterr().out)
    assert code_bad == 1 and payload_bad["ok"] is False
    assert payload_bad["bcps"][0]["checks"]["endpoints_ok"] is False
    assert payload_bad["bcps"][0]["endpoint_status"] == "mismatch"
    assert payload["bcps"][0]["endpoint_status"] == "matched"
    manifest["result"]["summary"]["critical_points"][0].pop("atom_pair")
    mpath.write_text(json.dumps(manifest), encoding="utf-8")
    for strict in (False, True):
        args = ["cross-verify", str(mpath)] + (["--require-endpoints"] if strict else [])
        assert cli.main(args) == int(strict)
        row = json.loads(capsys.readouterr().out)["bcps"][0]
        assert row["endpoint_status"] == "missing_reference"
        assert row["independent_endpoints"] == [2, 4]
        assert row["checks"]["endpoints_ok"] == (not strict)



def test_pyproject_and_cli_expose_mcp_entrypoint():
    toml_text = (ROOT / "pyproject.toml").read_text(encoding="utf-8")
    assert 'waveledger-mcp = "waveledger.mcp_server:main"' in toml_text
    assert "dependencies = []" in toml_text
    parser = cli._parser()
    # Verify 'mcp' and 'cross-verify' are registered subcommands
    args_cv = parser.parse_args(["cross-verify", "m.json"])
    assert args_cv.command == "cross-verify"
    args_mcp = parser.parse_args(["mcp"])
    assert args_mcp.command == "mcp"


def test_orca_2mkl_molden_normalization_and_7f_signs_match_standard(tmp_path):
    """ORCA orca_2mkl pre-multiplied GTO contractions and 7F f+/-3 sign flips must
    reproduce the exact same real-space density, gradient, and Hessian as standard Molden."""
    # Build a 2-atom H2-like test molecule with s(2), p(1), d(1, 5D), and f(1, 7F) shells
    exps_s = [1.5, 0.4]
    raw_cs_s = [0.6, 0.5]
    norm_s = de._contracted_radial_norm(exps_s, raw_cs_s, 0)
    orca_cs_s = [c * de._prim_norm_radial(a, 0) * norm_s * math.sqrt(de._double_factorial(-1)) for a, c in zip(exps_s, raw_cs_s)]

    a_p, a_d, a_f = 0.8, 0.7, 0.65
    orca_c_p = de._prim_norm_radial(a_p, 1) * math.sqrt(de._double_factorial(1))
    orca_c_d = de._prim_norm_radial(a_d, 2) * math.sqrt(de._double_factorial(3))
    orca_c_f = de._prim_norm_radial(a_f, 3) * math.sqrt(de._double_factorial(5))

    # 1(s) + 3(p) + 5(5d) + 7(7f) = 16 AOs on atom 1, 1(s) on atom 2 -> 17 AOs
    std_mo = [0.25, 0.12, -0.09, 0.15, 0.08, -0.05, 0.04, 0.06, -0.03,
              0.07, -0.04, 0.05, -0.02, 0.03, 0.06, -0.05, 0.22]
    # Under ORCA 7F convention, f+3 (idx 14) and f-3 (idx 15) have opposite sign
    orca_mo = list(std_mo)
    orca_mo[14] = -orca_mo[14]
    orca_mo[15] = -orca_mo[15]

    def _fmt_mo(vec):
        return "\n".join(f"  {k + 1:3d}  {v:.12f}" for k, v in enumerate(vec))

    std_text = f"""[Molden Format]
[Title]
Standard Molden test
[Atoms] AU
C 1 6 0.0 0.0 0.0
H 2 1 1.9 0.2 -0.1
[GTO]
  1 0
s 2 1.0
  {exps_s[0]:.10f}  {raw_cs_s[0]:.10f}
  {exps_s[1]:.10f}  {raw_cs_s[1]:.10f}
p 1 1.0
  {a_p:.10f}  1.0
d 1 1.0
  {a_d:.10f}  1.0
f 1 1.0
  {a_f:.10f}  1.0

  2 0
s 1 1.0
  0.9000000000  1.0

[5D]
[7F]
[MO]
 Sym= A
 Ene= -0.5
 Spin= Alpha
 Occup= 2.0
{_fmt_mo(std_mo)}
"""
    orca_c_s2 = de._prim_norm_radial(0.9, 0)
    orca_text = f"""[Molden Format]
[Title]
 Molden file created by orca_2mkl for BaseName=test
[Atoms] AU
C 1 6 0.0 0.0 0.0
H 2 1 1.9 0.2 -0.1
[GTO]
  1 0
s 2 1.0
  {exps_s[0]:.10f}  {orca_cs_s[0]:.12f}
  {exps_s[1]:.10f}  {orca_cs_s[1]:.12f}
p 1 1.0
  {a_p:.10f}  {orca_c_p:.12f}
d 1 1.0
  {a_d:.10f}  {orca_c_d:.12f}
f 1 1.0
  {a_f:.10f}  {orca_c_f:.12f}

  2 0
s 1 1.0
  0.9000000000  {orca_c_s2:.12f}

[5D]
[7F]
[MO]
 Sym= A
 Ene= -0.5
 Spin= Alpha
 Occup= 2.0
{_fmt_mo(orca_mo)}
"""
    p_std = tmp_path / "std.molden"
    p_orca = tmp_path / "orca.molden"
    p_std.write_text(std_text, encoding="utf-8")
    p_orca.write_text(orca_text, encoding="utf-8")

    w_std = de.load_molden_wavefunction(p_std)
    w_orca = de.load_molden_wavefunction(p_orca)
    assert w_std.molden_flavor == "standard"
    assert w_orca.molden_flavor == "orca_2mkl"

    pt = [0.75, -0.45, 0.35]
    ev_std = de.evaluate_density(w_std, pt)
    ev_orca = de.evaluate_density(w_orca, pt)
    assert ev_orca["rho"] == pytest.approx(ev_std["rho"], rel=1e-11, abs=1e-12)
    assert ev_orca["laplacian"] == pytest.approx(ev_std["laplacian"], rel=1e-11, abs=1e-12)
    assert ev_orca["G_au"] == pytest.approx(ev_std["G_au"], rel=1e-11, abs=1e-12)
    for g1, g2 in zip(ev_orca["gradient"], ev_std["gradient"]):
        assert g1 == pytest.approx(g2, rel=1e-11, abs=1e-12)


def test_cross_verify_aim_manifest_verifies_nna_attractors(tmp_path):
    """cross_verify_aim_manifest independently verifies (3,-3) NNAs alongside BCPs."""
    # Construct a synthetic 2-atom wavefunction with a smooth non-nuclear maximum at the origin
    # by placing a tight s-function at atom 0 (-3,0,0), atom 1 (+3,0,0), plus diffuse bonding s-AOs
    # centered at (0,0,0) via a ghost-like shell? Simpler: two widely separated diffuse s-shells
    # with constructive overlap at midpoint -> verify local maximum at origin when alpha*R^2 < 1!
    # For phi = e^{-a(x+d)^2} + e^{-a(x-d)^2}: at x=0, d^2phi/dx^2 = (-2a + 4a^2 d^2) * 2 e^{-a d^2}.
    # Choosing a=0.2, d=1.0 -> 4*0.04*1 - 0.4 = -0.24 < 0 -> genuine (3,-3) maximum at x=0!
    wfn_json = {
        "elements": ["Li", "Li"],
        "atomic_numbers": [3, 3],
        "coords_bohr": [[-1.0, 0.0, 0.0], [1.0, 0.0, 0.0]],
        "shells": [
            {"atom_index": 0, "angular_momentum": 0, "spherical": True, "exponents": [0.2], "coefficients": [1.0]},
            {"atom_index": 1, "angular_momentum": 0, "spherical": True, "exponents": [0.2], "coefficients": [1.0]},
        ],
        "occupied_mos": [{"occupation": 2.0, "coefficients": [0.5, 0.5]}],
    }
    wfn_file = tmp_path / "nna_wfn.json"
    wfn_file.write_text(json.dumps(wfn_json), encoding="utf-8")
    wfn = de.load_json_wavefunction(wfn_file)
    nna_ev = de.evaluate_density(wfn, [0.0, 0.0, 0.0])
    nna_eigs, _ = de._eigh_3x3(nna_ev["hessian"])
    assert all(e < 0.0 for e in nna_eigs)

    # Also add tight core shells on each Li at +-2.5 Bohr with diffuse bonding s-AOs (a=0.05 -> 2*a*d^2 = 0.625 < 1)
    # so there are 2 Li nuclei, 1 genuine NNA at (0,0,0), and 2 Li-NNA BCPs!
    wfn_json_full = {
        "elements": ["Li", "Li"],
        "atomic_numbers": [3, 3],
        "coords_bohr": [[-2.5, 0.0, 0.0], [2.5, 0.0, 0.0]],
        "shells": [
            {"atom_index": 0, "angular_momentum": 0, "spherical": True, "exponents": [4.0], "coefficients": [1.0]},
            {"atom_index": 1, "angular_momentum": 0, "spherical": True, "exponents": [4.0], "coefficients": [1.0]},
            {"atom_index": 0, "angular_momentum": 0, "spherical": True, "exponents": [0.05], "coefficients": [1.0]},
            {"atom_index": 1, "angular_momentum": 0, "spherical": True, "exponents": [0.05], "coefficients": [1.0]},
        ],
        "occupied_mos": [
            {"occupation": 2.0, "coefficients": [1.0, 0.0, 0.0, 0.0]},
            {"occupation": 2.0, "coefficients": [0.0, 1.0, 0.0, 0.0]},
            {"occupation": 2.0, "coefficients": [0.0, 0.0, 0.5, 0.5]},
        ],
    }
    wfn_file.write_text(json.dumps(wfn_json_full), encoding="utf-8")
    wfn = de.load_json_wavefunction(wfn_file)
    nna_ref = de.refine_bcp(wfn, [0.0, 0.0, 0.0])
    assert nna_ref["converged"] and all(e < 0.0 for e in nna_ref["eigenvalues"])
    bcp_ref = de.refine_bcp(wfn, [-1.5, 0.0, 0.0])
    assert bcp_ref["is_bcp"] is True

    manifest = {
        "task": {"analysis": "aim"},
        "input": {"path": str(wfn_file)},
        "result": {
            "summary": {
                "critical_points": [
                    {
                        "index": 1,
                        "type": "(3,-3)",
                        "is_non_nuclear_attractor": True,
                        "coordinates_bohr": nna_ref["xyz_bohr"],
                        "rho": nna_ref["rho"],
                        "laplacian": nna_ref["laplacian"],
                        "G_au": nna_ref["G_au"],
                        "hessian_eigenvalues_au": nna_ref["eigenvalues"],
                    },
                    {
                        "index": 2,
                        "type": "(3,-1)",
                        "coordinates_bohr": bcp_ref["xyz_bohr"],
                        "rho": bcp_ref["rho"],
                        "laplacian": bcp_ref["laplacian"],
                        "G_au": bcp_ref["G_au"],
                        "hessian_eigenvalues_au": bcp_ref["eigenvalues"],
                        "atom_pair": None,
                    },
                ]
            }
        },
    }
    mpath = tmp_path / "nna_manifest.json"
    mpath.write_text(json.dumps(manifest), encoding="utf-8")
    rep = de.cross_verify_aim_manifest(mpath)
    assert rep["ok"] is True
    assert rep["nna_count"] == 1 and rep["nna_passed_count"] == 1
    assert rep["bcp_count"] == 1 and rep["passed_count"] == 1

    # Tamper NNA rho -> must fail closed!
    manifest["result"]["summary"]["critical_points"][0]["rho"] *= 1.5
    mpath.write_text(json.dumps(manifest), encoding="utf-8")
    rep_bad = de.cross_verify_aim_manifest(mpath)
    assert rep_bad["ok"] is False
    assert rep_bad["nna_passed_count"] == 0


@pytest.mark.parametrize("scale", [1., 2.])
def test_orca_carbon_9g_radial_normalization(tmp_path, scale):
    """Spherical g contraction from ORCA def2-QZVP, independent of export scale."""
    path = tmp_path / "g.molden"
    path.write_text(f"""[Molden Format]
[Title]
 Molden file created by orca_2mkl for BaseName=test
[Atoms] AU
C 1 6 0.0 0.0 0.0
[GTO]
 1 0
 g 1 1.0
  1.0110000000 {6.7847699297 * scale}

[5D]
[7F]
[9G]
[MO]
 Sym= A
 Ene= -0.5
 Spin= Alpha
 Occup= 2.0
""" + "".join(f"{i} {float(i == 1)}\n" for i in range(1, 10)))
    wf = de.load_molden_wavefunction(path)
    assert wf.molden_flavor == "orca_2mkl"
    assert wf.shells[0].eff_coeffs[0] == pytest.approx(de._prim_norm_radial(1.011, 4))
