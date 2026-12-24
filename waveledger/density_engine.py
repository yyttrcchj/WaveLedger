"""Independent pure-stdlib AO real-space electron density and QTAIM solver.

Evaluates exact electron density ``rho(r)``, gradient ``grad rho(r)``, Hessian
``H(r)``, Laplacian ``laplacian(r)``, and Lagrangian kinetic energy density
``G(r)`` directly from Gaussian atomic orbitals (Molden ``.molden`` /
``.molden.input`` or JSON basis/density-matrix representation) with **zero**
third-party runtime dependencies.

Provides:
- :func:`load_molden_wavefunction` / :func:`load_json_wavefunction`
- :func:`evaluate_density` (exact analytical 0th, 1st, 2nd AO derivatives)
- :func:`refine_bcp` (damped Newton-Raphson ``(3,-1)`` saddle refinement)
- :func:`trace_bond_path` (4th-order Runge-Kutta gradient-ascent endpoint tracer)
- :func:`cross_verify_aim_manifest` (dual-engine audit against Multiwfn AIM)
"""
from __future__ import annotations

import json
import math
import re
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Mapping, Sequence

BOHR_TO_ANGSTROM = 0.529177210903
ANGSTROM_TO_BOHR = 1.0 / BOHR_TO_ANGSTROM
_PI = math.pi
_SQRT3 = math.sqrt(3.0)
_SQRT5 = math.sqrt(5.0)
_SQRT15 = math.sqrt(15.0)
_SQRT3_8 = math.sqrt(3.0 / 8.0)
_SQRT5_8 = math.sqrt(5.0 / 8.0)


def _double_factorial(n: int) -> int:
    if n <= 0:
        return 1
    out = 1
    for k in range(n, 0, -2):
        out *= k
    return out


def _prim_norm_radial(alpha: float, l: int) -> float:
    """Standard Gaussian primitive normalization for axial x^l exp(-alpha r^2)."""
    return ((2.0 * alpha / _PI) ** 0.75) * ((4.0 * alpha) ** (0.5 * l)) / math.sqrt(_double_factorial(2 * l - 1))


def _prim_norm_cart(alpha: float, lx: int, ly: int, lz: int) -> float:
    l = lx + ly + lz
    denom = math.sqrt(
        _double_factorial(2 * lx - 1)
        * _double_factorial(2 * ly - 1)
        * _double_factorial(2 * lz - 1)
    )
    return ((2.0 * alpha / _PI) ** 0.75) * ((4.0 * alpha) ** (0.5 * l)) / denom


def _contracted_radial_norm(exponents: Sequence[float], coeffs: Sequence[float], l: int) -> float:
    """Self-overlap normalization factor for a contracted radial Gaussian shell."""
    # <sum_i c_i N_i x^l e^{-a_i r^2} | sum_j c_j N_j x^l e^{-a_j r^2}>
    # = sum_{i,j} c_i c_j N_i N_j * (2l-1)!! / (2*(a_i+a_j))^l * (pi/(a_i+a_j))^{3/2}
    # Simplifies with N_i:
    # S_ij = (2 * sqrt(a_i * a_j) / (a_i + a_j))^(l + 3/2)
    power = l + 1.5
    s = 0.0
    m = len(exponents)
    for i in range(m):
        ai, ci = exponents[i], coeffs[i]
        s += ci * ci
        for j in range(i + 1, m):
            aj, cj = exponents[j], coeffs[j]
            ov = (2.0 * math.sqrt(ai * aj) / (ai + aj)) ** power
            s += 2.0 * ci * cj * ov
    return 1.0 / math.sqrt(s) if s > 0.0 else 1.0


@dataclass(frozen=True)
class GaussianShell:
    """One contracted Gaussian shell centered on an atom (Bohr coordinates)."""

    atom_index: int  # 0-based
    center: tuple[float, float, float]
    angular_momentum: int  # 0=s, 1=p, 2=d, 3=f, 4=g
    spherical: bool
    exponents: tuple[float, ...]
    # Effective contraction coefficients ALREADY multiplied by radial prim_norm & shell norm
    eff_coeffs: tuple[float, ...]
    ao_offset: int
    n_ao: int
    angular_signs: tuple[float, ...] | None = None


@dataclass
class WavefunctionData:
    """Self-contained Gaussian AO wavefunction in atomic units (Bohr)."""

    elements: list[str]
    atomic_numbers: list[int]
    coords_bohr: list[tuple[float, float, float]]
    shells: list[GaussianShell]
    n_ao: int
    # Either occupied MO list [(occ, [c_0, ..., c_{n_ao-1}]), ...] OR symmetric density matrix
    occupied_mos: list[tuple[float, list[float]]] | None = None
    density_matrix: list[list[float]] | None = None
    source_path: str | None = None
    molden_flavor: str = "standard"


# --------------------------------------------------------------------------- #
# Angular polynomial + exact 0th/1st/2nd derivatives for s, p, 5d/6d, 7f/10f, 9g
# --------------------------------------------------------------------------- #
# Each basis component in a shell is represented as a list of monomial terms:
#   sum_m coeff_m * x^ax * y^ay * z^az
# This unifies spherical (5D/7F/9G) and Cartesian (6D/10F/15G) shells with
# exact analytical derivatives up to 2nd order and zero code duplication!

def _monomial_derivs(
    terms: Sequence[tuple[float, int, int, int]],
    x: float,
    y: float,
    z: float,
) -> tuple[float, float, float, float, float, float, float, float, float, float]:
    """Return (P, Px, Py, Pz, Pxx, Pxy, Pxz, Pyy, Pyz, Pzz) for a homogeneous polynomial."""
    p = px = py = pz = pxx = pxy = pxz = pyy = pyz = pzz = 0.0
    for c, ax, ay, az in terms:
        xp = x ** ax if ax else 1.0
        yp = y ** ay if ay else 1.0
        zp = z ** az if az else 1.0
        p += c * xp * yp * zp
        if ax:
            xm1 = x ** (ax - 1) if ax > 1 else 1.0
            px += c * ax * xm1 * yp * zp
            if ax > 1:
                xm2 = x ** (ax - 2) if ax > 2 else 1.0
                pxx += c * ax * (ax - 1) * xm2 * yp * zp
            if ay:
                ym1 = y ** (ay - 1) if ay > 1 else 1.0
                pxy += c * ax * ay * xm1 * ym1 * zp
            if az:
                zm1 = z ** (az - 1) if az > 1 else 1.0
                pxz += c * ax * az * xm1 * yp * zm1
        if ay:
            ym1 = y ** (ay - 1) if ay > 1 else 1.0
            py += c * ay * xp * ym1 * zp
            if ay > 1:
                ym2 = y ** (ay - 2) if ay > 2 else 1.0
                pyy += c * ay * (ay - 1) * xp * ym2 * zp
            if az:
                zm1 = z ** (az - 1) if az > 1 else 1.0
                pyz += c * ay * az * xp * ym1 * zm1
        if az:
            zm1 = z ** (az - 1) if az > 1 else 1.0
            pz += c * az * xp * yp * zm1
            if az > 1:
                zm2 = z ** (az - 2) if az > 2 else 1.0
                pzz += c * az * (az - 1) * xp * yp * zm2
    return p, px, py, pz, pxx, pxy, pxz, pyy, pyz, pzz


# Molden standard basis ordering and exact normalization relative to axial x^l normalization:
_ANGULAR_BASIS: dict[tuple[int, bool], list[list[tuple[float, int, int, int]]]] = {
    (0, True): [[(1.0, 0, 0, 0)]],
    (0, False): [[(1.0, 0, 0, 0)]],
    (1, True): [[(1.0, 1, 0, 0)], [(1.0, 0, 1, 0)], [(1.0, 0, 0, 1)]],
    (1, False): [[(1.0, 1, 0, 0)], [(1.0, 0, 1, 0)], [(1.0, 0, 0, 1)]],
    # 5D Molden order: d0, d+1, d-1, d+2, d-2
    (2, True): [
        [(1.0, 0, 0, 2), (-0.5, 2, 0, 0), (-0.5, 0, 2, 0)],
        [(_SQRT3, 1, 0, 1)],
        [(_SQRT3, 0, 1, 1)],
        [(0.5 * _SQRT3, 2, 0, 0), (-0.5 * _SQRT3, 0, 2, 0)],
        [(_SQRT3, 1, 1, 0)],
    ],
    # 6D Molden order: xx, yy, zz, xy, xz, yz (relative to axial norm sqrt(3)!)
    (2, False): [
        [(1.0, 2, 0, 0)],
        [(1.0, 0, 2, 0)],
        [(1.0, 0, 0, 2)],
        [(_SQRT3, 1, 1, 0)],
        [(_SQRT3, 1, 0, 1)],
        [(_SQRT3, 0, 1, 1)],
    ],
    # 7F Molden order: f0, f+1, f-1, f+2, f-2, f+3, f-3
    (3, True): [
        [(1.0, 0, 0, 3), (-1.5, 2, 0, 1), (-1.5, 0, 2, 1)],
        [(4.0 * _SQRT3_8, 1, 0, 2), (-_SQRT3_8, 3, 0, 0), (-_SQRT3_8, 1, 2, 0)],
        [(4.0 * _SQRT3_8, 0, 1, 2), (-_SQRT3_8, 2, 1, 0), (-_SQRT3_8, 0, 3, 0)],
        [(0.5 * _SQRT15, 2, 0, 1), (-0.5 * _SQRT15, 0, 2, 1)],
        [(_SQRT15, 1, 1, 1)],
        [(_SQRT5_8, 3, 0, 0), (-3.0 * _SQRT5_8, 1, 2, 0)],
        [(3.0 * _SQRT5_8, 2, 1, 0), (-_SQRT5_8, 0, 3, 0)],
    ],
    # 10F Molden order: xxx, yyy, zzz, xyy, xxy, xxz, xzz, yzz, yyz, xyz
    (3, False): [
        [(1.0, 3, 0, 0)],
        [(1.0, 0, 3, 0)],
        [(1.0, 0, 0, 3)],
        [(_SQRT5, 1, 2, 0)],
        [(_SQRT5, 2, 1, 0)],
        [(_SQRT5, 2, 0, 1)],
        [(_SQRT5, 1, 0, 2)],
        [(_SQRT5, 0, 1, 2)],
        [(_SQRT5, 0, 2, 1)],
        [(_SQRT15, 1, 1, 1)],
    ],
    # 9G Molden order: g0, g+1, g-1, g+2, g-2, g+3, g-3, g+4, g-4
    (4, True): [
        [(1.0, 0, 0, 4), (-3.0, 2, 0, 2), (-3.0, 0, 2, 2), (0.375, 4, 0, 0), (0.75, 2, 2, 0), (0.375, 0, 4, 0)],
        [(math.sqrt(5.0 / 2.0) * 2.0, 1, 0, 3), (-math.sqrt(5.0 / 2.0) * 1.5, 3, 0, 1), (-math.sqrt(5.0 / 2.0) * 1.5, 1, 2, 1)],
        [(math.sqrt(5.0 / 2.0) * 2.0, 0, 1, 3), (-math.sqrt(5.0 / 2.0) * 1.5, 2, 1, 1), (-math.sqrt(5.0 / 2.0) * 1.5, 0, 3, 1)],
        [(math.sqrt(5.0) * 1.5, 2, 0, 2), (-math.sqrt(5.0) * 1.5, 0, 2, 2), (-math.sqrt(5.0) * 0.25, 4, 0, 0), (math.sqrt(5.0) * 0.25, 0, 4, 0)],
        [(math.sqrt(5.0) * 3.0, 1, 1, 2), (-math.sqrt(5.0) * 0.5, 3, 1, 0), (-math.sqrt(5.0) * 0.5, 1, 3, 0)],
        [(math.sqrt(35.0 / 8.0), 3, 0, 1), (-3.0 * math.sqrt(35.0 / 8.0), 1, 2, 1)],
        [(3.0 * math.sqrt(35.0 / 8.0), 2, 1, 1), (-math.sqrt(35.0 / 8.0), 0, 3, 1)],
        [(math.sqrt(35.0 / 64.0), 4, 0, 0), (-6.0 * math.sqrt(35.0 / 64.0), 2, 2, 0), (math.sqrt(35.0 / 64.0), 0, 4, 0)],
        [(math.sqrt(35.0 / 4.0), 3, 1, 0), (-math.sqrt(35.0 / 4.0), 1, 3, 0)],
    ],
}

_SHELL_L = {"s": 0, "p": 1, "d": 2, "f": 3, "g": 4}

# ORCA orca_2mkl spherical harmonic phase differences vs standard Molden order:
# 5D matches Molden; 7F negates f+3, f-3; 9G negates g+3, g-3, g+4, g-4.
_ORCA_SPHERICAL_SIGNS: dict[int, tuple[float, ...]] = {
    3: (1.0, 1.0, 1.0, 1.0, 1.0, -1.0, -1.0),
    4: (1.0, 1.0, 1.0, 1.0, 1.0, -1.0, -1.0, -1.0, -1.0),
}


# --------------------------------------------------------------------------- #
# Loaders: Molden & JSON
# --------------------------------------------------------------------------- #
def _fnum(token: str) -> float:
    return float(token.replace("D", "E").replace("d", "e"))


def load_molden_wavefunction(path: str | Path) -> WavefunctionData:
    """Parse a Molden file (``.molden`` / ``.molden.input``) into AO shells and occupied MOs."""
    p = Path(path).expanduser().resolve()
    text = p.read_text(encoding="utf-8", errors="replace")
    lines = text.splitlines()

    # Detect spherical flags ([5D], [7F], [9G], [5D7F], [5D10F], etc.)
    lower_tags = {line.strip().lower() for line in lines if line.strip().startswith("[")}
    sph_d = any(tag in lower_tags for tag in ("[5d]", "[5d7f]", "[5d10f]"))
    sph_f = any(tag in lower_tags for tag in ("[7f]", "[5d7f]"))
    sph_g = "[9g]" in lower_tags
    # If none of the explicit Cartesian flags ([6d], [10f]) appear and [5d] was seen, default higher to spherical
    if "[6d]" in lower_tags:
        sph_d = False
    if "[10f]" in lower_tags:
        sph_f = False

    # Parse sections
    title_lines: list[str] = []
    elements: list[str] = []
    atomic_numbers: list[int] = []
    coords_bohr: list[tuple[float, float, float]] = []
    raw_shells: list[tuple[int, str, list[float], list[float]]] = []
    occupied_mos: list[tuple[float, list[float]]] = []

    section = ""
    atom_unit_factor = 1.0
    gto_atom_idx: int | None = None
    i = 0
    n_lines = len(lines)
    while i < n_lines:
        stripped = lines[i].strip()
        if not stripped:
            if section == "[gto]":
                gto_atom_idx = None
            i += 1
            continue
        if stripped.startswith("["):
            sec_token = stripped.split()[0].lower()
            section = sec_token
            if section == "[atoms]":
                atom_unit_factor = ANGSTROM_TO_BOHR if "ang" in stripped.lower() else 1.0
            i += 1
            continue

        if section == "[title]":
            title_lines.append(stripped)
            i += 1
            continue

        if section == "[atoms]":
            fields = stripped.split()
            if len(fields) >= 6:
                elements.append(fields[0].capitalize())
                atomic_numbers.append(int(fields[2]))
                coords_bohr.append((
                    _fnum(fields[3]) * atom_unit_factor,
                    _fnum(fields[4]) * atom_unit_factor,
                    _fnum(fields[5]) * atom_unit_factor,
                ))
            i += 1
            continue

        if section == "[gto]":
            fields = stripped.split()
            if gto_atom_idx is None:
                if len(fields) >= 1 and fields[0].isdigit():
                    gto_atom_idx = int(fields[0]) - 1
                i += 1
                continue
            shell_type = fields[0].lower()
            if shell_type in _SHELL_L or shell_type == "sp":
                n_prim = int(fields[1])
                exps: list[float] = []
                cs: list[float] = []
                cs_p: list[float] = []
                for k in range(n_prim):
                    i += 1
                    pfields = lines[i].strip().split()
                    exps.append(_fnum(pfields[0]))
                    cs.append(_fnum(pfields[1]))
                    if shell_type == "sp" and len(pfields) >= 3:
                        cs_p.append(_fnum(pfields[2]))
                if shell_type == "sp":
                    raw_shells.append((gto_atom_idx, "s", exps, cs))
                    raw_shells.append((gto_atom_idx, "p", exps, cs_p))
                else:
                    raw_shells.append((gto_atom_idx, shell_type, exps, cs))
                i += 1
                continue
            if fields[0].isdigit():
                gto_atom_idx = int(fields[0]) - 1
            i += 1
            continue

        if section == "[mo]":
            # Parse one MO block at a time
            occ: float | None = None
            coeffs_map: dict[int, float] = {}
            while i < n_lines:
                s = lines[i].strip()
                if not s:
                    i += 1
                    continue
                if s.startswith("["):
                    break
                if "=" in s:
                    key, val = (tok.strip() for tok in s.split("=", 1))
                    if key.lower() == "sym" and coeffs_map:
                        break
                    if key.lower() == "occup":
                        occ = _fnum(val)
                    i += 1
                    continue
                fields = s.split()
                if len(fields) == 2 and fields[0].isdigit():
                    coeffs_map[int(fields[0]) - 1] = _fnum(fields[1])
                i += 1
            if occ is not None and abs(occ) > 1e-12 and coeffs_map:
                max_idx = max(coeffs_map) + 1
                vec = [coeffs_map.get(k, 0.0) for k in range(max_idx)]
                occupied_mos.append((occ, vec))
            continue

        i += 1

    if not coords_bohr or not raw_shells:
        raise ValueError(f"Molden file {p} lacks [Atoms] or [GTO] data")

    title_text = " ".join(title_lines).lower()
    is_orca_2mkl = "orca_2mkl" in title_text
    molden_flavor = "orca_2mkl" if is_orca_2mkl else "standard"

    # Build GaussianShell list
    shells: list[GaussianShell] = []
    ao_offset = 0
    for atom_idx, stype, exps, cs in raw_shells:
        l = _SHELL_L[stype]
        sph = {0: True, 1: True, 2: sph_d, 3: sph_f, 4: sph_g}[l]
        if (l, sph) not in _ANGULAR_BASIS:
            raise ValueError(f"unsupported angular momentum l={l} spherical={sph}")
        n_ao_shell = len(_ANGULAR_BASIS[(l, sph)])
        if is_orca_2mkl:
            # ORCA writes primitive-normalized radial coefficients. The
            # overall scale can vary between shells. Recover coefficients
            # of normalized primitives, then impose unit self-overlap on
            # the contraction. This preserves the ORCA harmonic phases.
            if any(not math.isfinite(a) or a <= 0 for a in exps):
                raise ValueError("invalid ORCA Gaussian exponent")
            raw = [c / _prim_norm_radial(a, l) for a, c in zip(exps, cs)]
            if not any(raw) or not all(math.isfinite(c) for c in raw):
                raise ValueError("invalid ORCA Gaussian contraction")
            scale = _contracted_radial_norm(exps, raw, l)
            eff_c = tuple(c * scale for c in cs)
            ang_signs = _ORCA_SPHERICAL_SIGNS.get(l) if sph else None
        else:
            # PySCF / standard Molden stores unnormalized primitive contraction coefficients c_k;
            # each primitive gets radial norm N_prim(alpha, l) and the contracted shell is normalized.
            norm_c = _contracted_radial_norm(exps, cs, l)
            eff_c = tuple(c * _prim_norm_radial(a, l) * norm_c for a, c in zip(exps, cs))
            ang_signs = None
        shells.append(
            GaussianShell(
                atom_index=atom_idx,
                center=coords_bohr[atom_idx],
                angular_momentum=l,
                spherical=sph,
                exponents=tuple(exps),
                eff_coeffs=eff_c,
                ao_offset=ao_offset,
                n_ao=n_ao_shell,
                angular_signs=ang_signs,
            )
        )
        ao_offset += n_ao_shell

    n_ao = ao_offset
    # Pad/validate MO coefficient vectors to n_ao
    normalized_mos: list[tuple[float, list[float]]] = []
    for occ, vec in occupied_mos:
        if len(vec) < n_ao:
            vec = vec + [0.0] * (n_ao - len(vec))
        elif len(vec) > n_ao:
            raise ValueError(f"MO coefficient count {len(vec)} exceeds AO count {n_ao}")
        normalized_mos.append((occ, vec))
    if not normalized_mos:
        raise ValueError(f"Molden file {p} contains no occupied molecular orbitals")

    return WavefunctionData(
        elements=elements,
        atomic_numbers=atomic_numbers,
        coords_bohr=coords_bohr,
        shells=shells,
        n_ao=n_ao,
        occupied_mos=normalized_mos,
        source_path=str(p),
        molden_flavor=molden_flavor,
    )


def load_json_wavefunction(source: str | Path | Mapping[str, Any]) -> WavefunctionData:
    """Load an AO basis + density-matrix (or occupied MOs) JSON specification."""
    obj = json.loads(Path(source).read_text(encoding="utf-8")) if not isinstance(source, Mapping) else dict(source)
    elements = [str(e).capitalize() for e in obj["elements"]]
    atomic_numbers = [int(z) for z in obj.get("atomic_numbers", [0] * len(elements))]
    coords_bohr = [tuple(float(v) for v in row) for row in obj["coords_bohr"]]
    shells: list[GaussianShell] = []
    ao_offset = 0
    for sh in obj["shells"]:
        atom_idx = int(sh["atom_index"])
        l = int(sh["angular_momentum"])
        sph = bool(sh.get("spherical", True))
        exps = [float(a) for a in sh["exponents"]]
        cs = [float(c) for c in sh["coefficients"]]
        if sh.get("prenormalized", False):
            eff_c = tuple(cs)
        else:
            norm_c = _contracted_radial_norm(exps, cs, l)
            eff_c = tuple(c * _prim_norm_radial(a, l) * norm_c for a, c in zip(exps, cs))
        n_ao_shell = len(_ANGULAR_BASIS[(l, sph)])
        shells.append(
            GaussianShell(
                atom_index=atom_idx,
                center=coords_bohr[atom_idx],
                angular_momentum=l,
                spherical=sph,
                exponents=tuple(exps),
                eff_coeffs=eff_c,
                ao_offset=ao_offset,
                n_ao=n_ao_shell,
            )
        )
        ao_offset += n_ao_shell

    n_ao = ao_offset
    dm = obj.get("density_matrix")
    mos = obj.get("occupied_mos")
    occ_mos = [(float(item["occupation"]), [float(c) for c in item["coefficients"]]) for item in mos] if mos else None
    dm_mat = [[float(v) for v in row] for row in dm] if dm is not None else None
    if occ_mos is None and dm_mat is None:
        raise ValueError("JSON wavefunction requires 'density_matrix' or 'occupied_mos'")
    return WavefunctionData(
        elements=elements,
        atomic_numbers=atomic_numbers,
        coords_bohr=coords_bohr,
        shells=shells,
        n_ao=n_ao,
        occupied_mos=occ_mos,
        density_matrix=dm_mat,
        source_path=str(source) if not isinstance(source, Mapping) else None,
    )


# --------------------------------------------------------------------------- #
# Exact AO & Real-Space Density Evaluator (0th, 1st, 2nd derivatives)
# --------------------------------------------------------------------------- #
def _eval_aos_deriv2(
    wfn: WavefunctionData,
    r: Sequence[float],
) -> tuple[
    list[float], list[float], list[float], list[float],
    list[float], list[float], list[float], list[float], list[float], list[float],
]:
    """Evaluate all N_ao basis functions and their 1st and 2nd derivatives at ``r`` (Bohr)."""
    rx, ry, rz = float(r[0]), float(r[1]), float(r[2])
    n = wfn.n_ao
    v0 = [0.0] * n
    vx = [0.0] * n
    vy = [0.0] * n
    vz = [0.0] * n
    vxx = [0.0] * n
    vxy = [0.0] * n
    vxz = [0.0] * n
    vyy = [0.0] * n
    vyz = [0.0] * n
    vzz = [0.0] * n

    for sh in wfn.shells:
        cx, cy, cz = sh.center
        dx, dy, dz = rx - cx, ry - cy, rz - cz
        r2 = dx * dx + dy * dy + dz * dz

        # Radial contracted Gaussian R(r^2) = sum_k c_k exp(-a_k r^2)
        # Derivatives wrt s = r^2:
        #   R0 = sum c_k e_k
        #   R1 = dR/d(r^2) = sum (-a_k) c_k e_k
        #   R2 = d^2R/d(r^2)^2 = sum (a_k^2) c_k e_k
        # Then dR/dx = 2*dx*R1, d^2R/dx^2 = 2*R1 + 4*dx^2*R2, d^2R/dxdy = 4*dx*dy*R2
        r0 = r1 = r2_d = 0.0
        for a, c in zip(sh.exponents, sh.eff_coeffs):
            ar2 = a * r2
            if ar2 > 80.0:
                continue
            e = c * math.exp(-ar2)
            r0 += e
            ae = a * e
            r1 -= ae
            r2_d += a * ae
        if r0 == 0.0 and r1 == 0.0 and r2_d == 0.0:
            continue

        g_x = 2.0 * dx * r1
        g_y = 2.0 * dy * r1
        g_z = 2.0 * dz * r1
        two_r1 = 2.0 * r1
        four_r2 = 4.0 * r2_d
        h_xx = two_r1 + four_r2 * dx * dx
        h_yy = two_r1 + four_r2 * dy * dy
        h_zz = two_r1 + four_r2 * dz * dz
        h_xy = four_r2 * dx * dy
        h_xz = four_r2 * dx * dz
        h_yz = four_r2 * dy * dz

        idx = sh.ao_offset
        l = sh.angular_momentum
        if l == 0:
            v0[idx] = r0
            vx[idx] = g_x
            vy[idx] = g_y
            vz[idx] = g_z
            vxx[idx] = h_xx
            vxy[idx] = h_xy
            vxz[idx] = h_xz
            vyy[idx] = h_yy
            vyz[idx] = h_yz
            vzz[idx] = h_zz
            continue

        signs = sh.angular_signs
        for comp_i, terms in enumerate(_ANGULAR_BASIS[(l, sh.spherical)]):
            p, px, py, pz, pxx, pxy, pxz, pyy, pyz, pzz = _monomial_derivs(terms, dx, dy, dz)
            if signs is not None and signs[comp_i] < 0.0:
                p, px, py, pz = -p, -px, -py, -pz
                pxx, pxy, pxz, pyy, pyz, pzz = -pxx, -pxy, -pxz, -pyy, -pyz, -pzz
            v0[idx] = p * r0
            vx[idx] = px * r0 + p * g_x
            vy[idx] = py * r0 + p * g_y
            vz[idx] = pz * r0 + p * g_z
            vxx[idx] = pxx * r0 + 2.0 * px * g_x + p * h_xx
            vyy[idx] = pyy * r0 + 2.0 * py * g_y + p * h_yy
            vzz[idx] = pzz * r0 + 2.0 * pz * g_z + p * h_zz
            vxy[idx] = pxy * r0 + px * g_y + py * g_x + p * h_xy
            vxz[idx] = pxz * r0 + px * g_z + pz * g_x + p * h_xz
            vyz[idx] = pyz * r0 + py * g_z + pz * g_y + p * h_yz
            idx += 1

    return v0, vx, vy, vz, vxx, vxy, vxz, vyy, vyz, vzz


def evaluate_density(wfn: WavefunctionData, r_bohr: Sequence[float]) -> dict[str, Any]:
    """Evaluate exact real-space ``rho``, ``grad``, ``hessian``, ``laplacian``, ``G_au``, ``V_au``, ``H_au``."""
    v0, vx, vy, vz, vxx, vxy, vxz, vyy, vyz, vzz = _eval_aos_deriv2(wfn, r_bohr)
    rho = 0.0
    gx = gy = gz = 0.0
    hxx = hxy = hxz = hyy = hyz = hzz = 0.0
    g_kin = 0.0

    if wfn.occupied_mos is not None:
        for occ, coeffs in wfn.occupied_mos:
            psi = psix = psiy = psiz = 0.0
            psixx = psixy = psixz = psiyy = psiyz = psizz = 0.0
            for c, a0, ax, ay, az, axx, axy, axz, ayy, ayz, azz in zip(
                coeffs, v0, vx, vy, vz, vxx, vxy, vxz, vyy, vyz, vzz
            ):
                if c == 0.0:
                    continue
                psi += c * a0
                psix += c * ax
                psiy += c * ay
                psiz += c * az
                psixx += c * axx
                psixy += c * axy
                psixz += c * axz
                psiyy += c * ayy
                psiyz += c * ayz
                psizz += c * azz
            rho += occ * psi * psi
            two_occ = 2.0 * occ
            gx += two_occ * psi * psix
            gy += two_occ * psi * psiy
            gz += two_occ * psi * psiz
            hxx += two_occ * (psix * psix + psi * psixx)
            hxy += two_occ * (psix * psiy + psi * psixy)
            hxz += two_occ * (psix * psiz + psi * psixz)
            hyy += two_occ * (psiy * psiy + psi * psiyy)
            hyz += two_occ * (psiy * psiz + psi * psiyz)
            hzz += two_occ * (psiz * psiz + psi * psizz)
            g_kin += 0.5 * occ * (psix * psix + psiy * psiy + psiz * psiz)
    else:
        assert wfn.density_matrix is not None
        dm = wfn.density_matrix
        n = wfn.n_ao
        # Project P @ v0, P @ vx, P @ vy, P @ vz
        pv0 = [math.fsum(dm[i][j] * v0[j] for j in range(n)) for i in range(n)]
        pvx = [math.fsum(dm[i][j] * vx[j] for j in range(n)) for i in range(n)]
        pvy = [math.fsum(dm[i][j] * vy[j] for j in range(n)) for i in range(n)]
        pvz = [math.fsum(dm[i][j] * vz[j] for j in range(n)) for i in range(n)]
        rho = math.fsum(v0[i] * pv0[i] for i in range(n))
        gx = 2.0 * math.fsum(vx[i] * pv0[i] for i in range(n))
        gy = 2.0 * math.fsum(vy[i] * pv0[i] for i in range(n))
        gz = 2.0 * math.fsum(vz[i] * pv0[i] for i in range(n))
        hxx = 2.0 * (math.fsum(vx[i] * pvx[i] for i in range(n)) + math.fsum(vxx[i] * pv0[i] for i in range(n)))
        hxy = 2.0 * (math.fsum(vx[i] * pvy[i] for i in range(n)) + math.fsum(vxy[i] * pv0[i] for i in range(n)))
        hxz = 2.0 * (math.fsum(vx[i] * pvz[i] for i in range(n)) + math.fsum(vxz[i] * pv0[i] for i in range(n)))
        hyy = 2.0 * (math.fsum(vy[i] * pvy[i] for i in range(n)) + math.fsum(vyy[i] * pv0[i] for i in range(n)))
        hyz = 2.0 * (math.fsum(vy[i] * pvz[i] for i in range(n)) + math.fsum(vyz[i] * pv0[i] for i in range(n)))
        hzz = 2.0 * (math.fsum(vz[i] * pvz[i] for i in range(n)) + math.fsum(vzz[i] * pv0[i] for i in range(n)))
        g_kin = 0.5 * (
            math.fsum(vx[i] * pvx[i] for i in range(n))
            + math.fsum(vy[i] * pvy[i] for i in range(n))
            + math.fsum(vz[i] * pvz[i] for i in range(n))
        )

    hess = [[hxx, hxy, hxz], [hxy, hyy, hyz], [hxz, hyz, hzz]]
    lap = hxx + hyy + hzz
    v_pot = 0.25 * lap - 2.0 * g_kin
    h_tot = g_kin + v_pot
    return {
        "rho": rho,
        "gradient": [gx, gy, gz],
        "gradient_norm": math.sqrt(gx * gx + gy * gy + gz * gz),
        "hessian": hess,
        "laplacian": lap,
        "G_au": g_kin,
        "K_au": -h_tot,
        "V_au": v_pot,
        "H_au": h_tot,
    }


# --------------------------------------------------------------------------- #
# 3x3 linear solver & Jacobi eigensolver (pure stdlib)
# --------------------------------------------------------------------------- #
def _solve_3x3(mat: Sequence[Sequence[float]], rhs: Sequence[float]) -> list[float] | None:
    """Gaussian elimination with partial pivoting for a 3x3 system."""
    a = [list(mat[i]) + [float(rhs[i])] for i in range(3)]
    for col in range(3):
        piv = max(range(col, 3), key=lambda r: abs(a[r][col]))
        if abs(a[piv][col]) < 1e-18:
            return None
        if piv != col:
            a[col], a[piv] = a[piv], a[col]
        diag = a[col][col]
        for r in range(col + 1, 3):
            fac = a[r][col] / diag
            for c in range(col, 4):
                a[r][c] -= fac * a[col][c]
    x = [0.0, 0.0, 0.0]
    for r in range(2, -1, -1):
        s = a[r][3] - sum(a[r][c] * x[c] for c in range(r + 1, 3))
        x[r] = s / a[r][r]
    return x


def _eigh_3x3(mat: Sequence[Sequence[float]]) -> tuple[list[float], list[list[float]]]:
    """Symmetric 3x3 Jacobi eigensolver returning sorted eigenvalues & column eigenvectors."""
    a = [list(row) for row in mat]
    v = [[1.0 if i == j else 0.0 for j in range(3)] for i in range(3)]
    for _ in range(80):
        p, q = max(((0, 1), (0, 2), (1, 2)), key=lambda ij: abs(a[ij[0]][ij[1]]))
        scale = max(1e-30, max(abs(a[k][k]) for k in range(3)))
        if abs(a[p][q]) <= 1e-15 * scale:
            break
        theta = 0.5 * math.atan2(2.0 * a[p][q], a[q][q] - a[p][p])
        c, s = math.cos(theta), math.sin(theta)
        for m in (a, v):
            for row in m:
                rp, rq = row[p], row[q]
                row[p] = c * rp - s * rq
                row[q] = s * rp + c * rq
        for i in range(3):
            ap, aq = a[p][i], a[q][i]
            a[p][i] = c * ap - s * aq
            a[q][i] = s * ap + c * aq
        a[p][q] = a[q][p] = 0.0
    order = sorted(range(3), key=lambda k: a[k][k])
    evals = [a[k][k] for k in order]
    evecs = [[v[r][k] for k in order] for r in range(3)]
    return evals, evecs


# --------------------------------------------------------------------------- #
# Newton-Raphson BCP refinement & RK4 gradient-path endpoint tracing
# --------------------------------------------------------------------------- #
def refine_bcp(
    wfn: WavefunctionData,
    initial_bohr: Sequence[float],
    *,
    grad_tol: float = 1e-10,
    max_iter: int = 60,
    max_step_bohr: float = 0.25,
) -> dict[str, Any]:
    """Refine a ``(3,-1)`` bond critical point via trust-region Newton-Raphson."""
    r = [float(initial_bohr[0]), float(initial_bohr[1]), float(initial_bohr[2])]
    converged = False
    ev: dict[str, Any] = {}
    for it in range(1, max_iter + 1):
        ev = evaluate_density(wfn, r)
        if ev["gradient_norm"] <= grad_tol:
            converged = True
            break
        step = _solve_3x3(ev["hessian"], [-g for g in ev["gradient"]])
        if step is None:
            break
        step_norm = math.sqrt(step[0] ** 2 + step[1] ** 2 + step[2] ** 2)
        if step_norm > max_step_bohr:
            scale = max_step_bohr / step_norm
            step = [s * scale for s in step]
        r = [r[k] + step[k] for k in range(3)]
    ev = evaluate_density(wfn, r)
    if ev["gradient_norm"] <= grad_tol:
        converged = True
    evals, evecs = _eigh_3x3(ev["hessian"])
    is_bcp = converged and evals[0] < -1e-7 and evals[1] < -1e-7 and evals[2] > 1e-7
    return {
        "converged": converged,
        "is_bcp": is_bcp,
        "xyz_bohr": r,
        "rho": ev["rho"],
        "laplacian": ev["laplacian"],
        "G_au": ev["G_au"],
        "K_au": ev["K_au"],
        "V_au": ev["V_au"],
        "H_au": ev["H_au"],
        "gradient_norm": ev["gradient_norm"],
        "eigenvalues": evals,
        "eigenvectors": evecs,
    }


def trace_bond_path(
    wfn: WavefunctionData,
    bcp_bohr: Sequence[float],
    eigvec_pos: Sequence[float],
    *,
    step_bohr: float = 0.02,
    max_steps: int = 800,
    capture_radius_bohr: float = 0.15,
    initial_offset_bohr: float = 1e-3,
) -> dict[str, Any]:
    """Trace both uphill gradient paths from a ``(3,-1)`` BCP using classical RK4."""
    v3 = [float(eigvec_pos[0]), float(eigvec_pos[1]), float(eigvec_pos[2])]
    vn = math.sqrt(v3[0] ** 2 + v3[1] ** 2 + v3[2] ** 2)
    if vn < 1e-15:
        raise ValueError("positive-curvature eigenvector is zero")
    v3 = [c / vn for c in v3]

    def _unit_grad(pt: list[float]) -> tuple[list[float], float]:
        g = evaluate_density(wfn, pt)["gradient"]
        gn = math.sqrt(g[0] ** 2 + g[1] ** 2 + g[2] ** 2)
        if gn < 1e-14:
            return [0.0, 0.0, 0.0], gn
        return [g[0] / gn, g[1] / gn, g[2] / gn], gn

    def _nearest_nucleus(pt: Sequence[float]) -> tuple[int, float]:
        best_idx = 0
        best_d = float("inf")
        for idx, nuc in enumerate(wfn.coords_bohr):
            d = math.dist(pt, nuc)
            if d < best_d:
                best_d = d
                best_idx = idx
        return best_idx + 1, best_d  # 1-based atom index

    endpoints: list[int | None] = []
    branch_lengths: list[float] = []
    branch_terminated: list[str] = []
    branch_terminal_coords: list[list[float]] = []

    for sign in (-1.0, 1.0):
        pt = [float(bcp_bohr[k]) + sign * initial_offset_bohr * v3[k] for k in range(3)]
        arc = initial_offset_bohr
        hit_atom: int | None = None
        term = "max_steps"
        for _ in range(max_steps):
            atom_1, dist_nuc = _nearest_nucleus(pt)
            if dist_nuc <= capture_radius_bohr:
                hit_atom = atom_1
                arc += dist_nuc
                term = "nucleus"
                break
            h = min(step_bohr, max(0.005, 0.5 * dist_nuc))
            k1, g1 = _unit_grad(pt)
            if g1 < 1e-11:
                term = "stationary_non_nuclear"
                break
            p2 = [pt[i] + 0.5 * h * k1[i] for i in range(3)]
            k2, _ = _unit_grad(p2)
            p3 = [pt[i] + 0.5 * h * k2[i] for i in range(3)]
            k3, _ = _unit_grad(p3)
            p4 = [pt[i] + h * k3[i] for i in range(3)]
            k4, _ = _unit_grad(p4)
            nxt = [
                pt[i] + (h / 6.0) * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i])
                for i in range(3)
            ]
            arc += math.dist(pt, nxt)
            pt = nxt
        endpoints.append(hit_atom)
        branch_lengths.append(arc)
        branch_terminated.append(term)
        branch_terminal_coords.append(list(pt))

    valid_ends = [e for e in endpoints if e is not None]
    total_len = sum(branch_lengths)
    straight = None
    curvature = None
    if len(valid_ends) == 2:
        c1 = wfn.coords_bohr[valid_ends[0] - 1]
        c2 = wfn.coords_bohr[valid_ends[1] - 1]
        straight = math.dist(c1, c2)
        curvature = (total_len - straight) / straight if straight > 1e-12 else 0.0

    return {
        "endpoints": sorted(valid_ends) if len(valid_ends) == 2 else None,
        "branch_endpoints": endpoints,
        "branch_termination": branch_terminated,
        "branch_terminal_coords_bohr": branch_terminal_coords,
        "path_length_bohr": total_len,
        "straight_distance_bohr": straight,
        "curvature": curvature,
    }


def find_bcp_between(
    wfn: WavefunctionData,
    atom_i: int,
    atom_j: int,
) -> dict[str, Any]:
    """Locate, refine, and trace the ``(3,-1)`` BCP between 1-based atoms ``(atom_i, atom_j)``."""
    ci = wfn.coords_bohr[atom_i - 1]
    cj = wfn.coords_bohr[atom_j - 1]
    mid = [0.5 * (ci[k] + cj[k]) for k in range(3)]
    ref = refine_bcp(wfn, mid)
    if not ref["is_bcp"]:
        return {**ref, "endpoints": None, "ok": False}
    v3 = [ref["eigenvectors"][r][2] for r in range(3)]
    path = trace_bond_path(wfn, ref["xyz_bohr"], v3)
    return {
        **ref,
        "endpoints": path["endpoints"],
        "path_length_bohr": path["path_length_bohr"],
        "straight_distance_bohr": path["straight_distance_bohr"],
        "curvature": path["curvature"],
        "ok": path["endpoints"] == sorted([atom_i, atom_j]),
    }


# --------------------------------------------------------------------------- #
# Dual-Engine Cross-Audit against Multiwfn AIM manifests
# --------------------------------------------------------------------------- #
def cross_verify_aim_manifest(
    manifest_path: str | Path,
    *,
    wavefunction_path: str | Path | None = None,
    pos_tol_bohr: float = 1e-4,
    rho_tol: float = 1e-6,
    lap_tol: float = 1e-5,
    eig_tol: float = 1e-5,
    g_tol: float = 1e-6,
    require_endpoints: bool = False,
) -> dict[str, Any]:
    """Independently cross-verify every ``(3,-1)`` BCP in a Multiwfn AIM manifest.

    Uses the pure-stdlib AO density engine to refine each Multiwfn-reported BCP
    position and trace its RK4 gradient-path endpoints without calling Multiwfn.
    """
    mpath = Path(manifest_path).expanduser().resolve()
    manifest = json.loads(mpath.read_text(encoding="utf-8"))
    if (manifest.get("task") or {}).get("analysis") != "aim":
        raise ValueError("cross-verify requires an AIM manifest")
    wfn_file = Path(wavefunction_path or manifest["input"]["path"]).expanduser().resolve()
    if wfn_file.suffix.lower() == ".json":
        wfn = load_json_wavefunction(wfn_file)
    else:
        wfn = load_molden_wavefunction(wfn_file)

    cps = ((manifest.get("result") or {}).get("summary") or {}).get("critical_points") or []
    bcps = [cp for cp in cps if cp.get("type") == "(3,-1)"]
    if not bcps:
        raise ValueError("AIM manifest contains no (3,-1) bond critical points to cross-verify")

    comparisons: list[dict[str, Any]] = []
    for cp in bcps:
        pos = cp.get("coordinates_bohr")
        if not pos or len(pos) != 3:
            comparisons.append({"cp_index": cp.get("index"), "ok": False, "error": "missing coordinates_bohr"})
            continue
        ref = refine_bcp(wfn, pos)
        v3 = [ref["eigenvectors"][r][2] for r in range(3)]
        path = trace_bond_path(wfn, ref["xyz_bohr"], v3) if ref["is_bcp"] else {"endpoints": None}

        pos_delta = math.dist(pos, ref["xyz_bohr"])
        rho_delta = abs(float(cp["rho"]) - ref["rho"]) if cp.get("rho") is not None else None
        lap_delta = abs(float(cp["laplacian"]) - ref["laplacian"]) if cp.get("laplacian") is not None else None
        g_delta = abs(float(cp["G_au"]) - ref["G_au"]) if cp.get("G_au") is not None else None
        eig_delta = None
        if cp.get("hessian_eigenvalues_au"):
            mw_eigs = sorted(float(x) for x in cp["hessian_eigenvalues_au"])
            eig_delta = max(abs(a - b) for a, b in zip(mw_eigs, ref["eigenvalues"]))

        mw_pair = sorted(cp["atom_pair"]) if cp.get("atom_pair") else None
        if mw_pair is None:
            endpoint_status = "missing_reference"
        elif path["endpoints"] is None:
            endpoint_status = "unresolved_trace"
        elif path["endpoints"] == mw_pair:
            endpoint_status = "matched"
        else:
            endpoint_status = "mismatch"
        endpoints_ok = endpoint_status == "matched" or (
            endpoint_status == "missing_reference" and not require_endpoints
        )

        checks = {
            "converged_bcp": ref["is_bcp"],
            "position_ok": pos_delta <= pos_tol_bohr,
            "rho_ok": rho_delta is not None and rho_delta <= max(rho_tol, 1e-5 * abs(ref["rho"])),
            "laplacian_ok": lap_delta is not None and lap_delta <= max(lap_tol, 1e-5 * abs(ref["laplacian"])),
            "eigenvalues_ok": eig_delta is None or eig_delta <= max(eig_tol, 1e-5 * max(abs(e) for e in ref["eigenvalues"])),
            "G_au_ok": g_delta is None or g_delta <= max(g_tol, 1e-5 * abs(ref["G_au"])),
            "endpoints_ok": endpoints_ok,
        }
        comparisons.append({
            "cp_index": cp.get("index"),
            "ok": all(checks.values()),
            "checks": checks,
            "endpoint_status": endpoint_status,
            "multiwfn_atom_pair": mw_pair,
            "independent_endpoints": path["endpoints"],
            "deltas": {
                "position_bohr": pos_delta,
                "rho": rho_delta,
                "laplacian": lap_delta,
                "max_eigenvalue": eig_delta,
                "G_au": g_delta,
            },
            "independent_values": {
                "xyz_bohr": ref["xyz_bohr"],
                "rho": ref["rho"],
                "laplacian": ref["laplacian"],
                "eigenvalues": ref["eigenvalues"],
                "G_au": ref["G_au"],
                "gradient_norm": ref["gradient_norm"],
            },
        })

    nna_comparisons: list[dict[str, Any]] = []
    for cp in cps:
        if cp.get("type") != "(3,-3)":
            continue
        pos = cp.get("coordinates_bohr")
        if not pos or len(pos) != 3:
            continue
        min_nuc_dist = min((math.dist(pos, nuc) for nuc in wfn.coords_bohr), default=float("inf"))
        is_nna_candidate = bool(cp.get("is_non_nuclear_attractor")) or (
            cp.get("corresponding_nucleus") is None and min_nuc_dist > 0.25
        )
        if not is_nna_candidate:
            continue
        ref = refine_bcp(wfn, pos)
        is_attractor = bool(ref["converged"] and all(e < -1e-7 for e in ref["eigenvalues"]))
        pos_delta = math.dist(pos, ref["xyz_bohr"])
        rho_delta = abs(float(cp["rho"]) - ref["rho"]) if cp.get("rho") is not None else None
        lap_delta = abs(float(cp["laplacian"]) - ref["laplacian"]) if cp.get("laplacian") is not None else None
        g_delta = abs(float(cp["G_au"]) - ref["G_au"]) if cp.get("G_au") is not None else None
        eig_delta = None
        if cp.get("hessian_eigenvalues_au"):
            mw_eigs = sorted(float(x) for x in cp["hessian_eigenvalues_au"])
            eig_delta = max(abs(a - b) for a, b in zip(mw_eigs, ref["eigenvalues"]))
        nna_checks = {
            "converged_attractor": is_attractor,
            "position_ok": pos_delta <= pos_tol_bohr,
            "rho_ok": rho_delta is not None and rho_delta <= max(rho_tol, 1e-5 * abs(ref["rho"])),
            "laplacian_ok": lap_delta is not None and lap_delta <= max(lap_tol, 1e-5 * abs(ref["laplacian"])),
            "eigenvalues_ok": eig_delta is None or eig_delta <= max(eig_tol, 1e-5 * max(abs(e) for e in ref["eigenvalues"])),
            "G_au_ok": g_delta is None or g_delta <= max(g_tol, 1e-5 * abs(ref["G_au"])),
        }
        nna_comparisons.append({
            "cp_index": cp.get("index"),
            "ok": all(nna_checks.values()),
            "checks": nna_checks,
            "nearest_nucleus_distance_bohr": min_nuc_dist,
            "deltas": {
                "position_bohr": pos_delta,
                "rho": rho_delta,
                "laplacian": lap_delta,
                "max_eigenvalue": eig_delta,
                "G_au": g_delta,
            },
            "independent_values": {
                "xyz_bohr": ref["xyz_bohr"],
                "rho": ref["rho"],
                "laplacian": ref["laplacian"],
                "eigenvalues": ref["eigenvalues"],
                "G_au": ref["G_au"],
                "gradient_norm": ref["gradient_norm"],
            },
        })

    return {
        "ok": all(c["ok"] for c in comparisons) and all(c["ok"] for c in nna_comparisons),
        "manifest_path": str(mpath),
        "wavefunction_path": str(wfn_file),
        "molden_flavor": wfn.molden_flavor,
        "bcp_count": len(comparisons),
        "passed_count": sum(1 for c in comparisons if c["ok"]),
        "nna_count": len(nna_comparisons),
        "nna_passed_count": sum(1 for c in nna_comparisons if c["ok"]),
        "engine": "waveledger.density_engine (pure-stdlib Gaussian AO + NR + RK4)",
        "bcps": comparisons,
        "nnas": nna_comparisons,
    }
