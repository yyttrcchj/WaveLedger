"""Dual-mode symmetry- and chirality-aware atom correspondence solver.

Pure Python standard library implementation (zero third-party dependencies).

Mode A (:func:`solve_global_correspondence`):
    Global atom-index alignment between two molecular structures A and B via
    covalent-graph 1-WL color refinement, principal-axis & 3-atom anchor
    proper-rotation initialization, iterative Horn unit-quaternion SO(3)
    alignment (strictly ``det(R) = +1``, rejecting mirror reflections), and
    exact O(N^3) Hungarian linear assignment.

Symmetry Orbit Analysis (:func:`enumerate_symmetry_orbits`):
    Enumerates proper-rotation point-group automorphisms ``Aut_SO3(A)`` within
    a configurable RMSD threshold, computes atom equivalence orbits, and flags
    symmetry degeneracy for tracked atom pairs or fragments.

Mode B (:func:`track_path_correspondence`):
    Incremental frame-to-frame SO(3)-Hungarian tracking along ordered reaction,
    IRC, scan, or torsion paths (robust to bond formation/breaking where the
    covalent graph changes), with a Murty/2-opt runner-up uniqueness confidence
    margin ``Delta_margin = RMSD(pi^(2)) - RMSD(pi*)`` and optional fail-closed
    gating.
"""
from __future__ import annotations

import itertools
import math
from collections import Counter, defaultdict
from typing import Any, Mapping, Sequence

# Cordero et al. (Dalton Trans. 2008, 2832) covalent radii in Angstrom.
COVALENT_RADII_ANGSTROM: dict[str, float] = {
    "H": 0.31, "He": 0.28, "Li": 1.28, "Be": 0.96, "B": 0.84, "C": 0.76,
    "N": 0.71, "O": 0.66, "F": 0.57, "Ne": 0.58, "Na": 1.66, "Mg": 1.41,
    "Al": 1.21, "Si": 1.11, "P": 1.07, "S": 1.05, "Cl": 1.02, "Ar": 1.06,
    "K": 2.03, "Ca": 1.76, "Sc": 1.70, "Ti": 1.60, "V": 1.53, "Cr": 1.39,
    "Mn": 1.39, "Fe": 1.32, "Co": 1.26, "Ni": 1.24, "Cu": 1.32, "Zn": 1.22,
    "Ga": 1.22, "Ge": 1.20, "As": 1.19, "Se": 1.20, "Br": 1.20, "Kr": 1.16,
    "Rb": 2.20, "Sr": 1.95, "Y": 1.90, "Zr": 1.75, "Nb": 1.64, "Mo": 1.54,
    "Tc": 1.47, "Ru": 1.46, "Rh": 1.42, "Pd": 1.39, "Ag": 1.45, "Cd": 1.44,
    "In": 1.42, "Sn": 1.39, "Sb": 1.39, "Te": 1.38, "I": 1.39, "Xe": 1.40,
    "Cs": 2.44, "Ba": 2.15, "Pt": 1.36, "Au": 1.36, "Hg": 1.32, "Pb": 1.46,
}

_INF_COST = 1.0e18
_IDENTITY_3 = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]


# --------------------------------------------------------------------------- #
# Linear algebra & geometry primitives (pure stdlib)
# --------------------------------------------------------------------------- #
def _normalize_coords(
    elements: Sequence[str],
    coords: Sequence[Any],
) -> tuple[list[str], list[list[float]]]:
    elems = [str(e).strip().capitalize() for e in elements]
    n = len(elems)
    if n == 0:
        raise ValueError("molecular structure must contain at least one atom")
    if isinstance(coords, Sequence) and coords and isinstance(coords[0], (list, tuple)):
        if len(coords) != n:
            raise ValueError(f"coordinate row count {len(coords)} != atom count {n}")
        pts: list[list[float]] = []
        for row in coords:
            if len(row) != 3:
                raise ValueError("each coordinate row must have 3 values")
            vals = [float(v) for v in row]
            if not all(math.isfinite(v) for v in vals):
                raise ValueError("non-finite atomic coordinate")
            pts.append(vals)
        return elems, pts
    flat = [float(v) for v in coords]
    if len(flat) != 3 * n or not all(math.isfinite(v) for v in flat):
        raise ValueError(f"expected {3 * n} finite coordinate values, got {len(flat)}")
    return elems, [flat[3 * i : 3 * i + 3] for i in range(n)]


def _centroid(pts: Sequence[Sequence[float]]) -> list[float]:
    n = len(pts)
    return [math.fsum(p[k] for p in pts) / n for k in range(3)]


def _center(pts: Sequence[Sequence[float]]) -> tuple[list[list[float]], list[float]]:
    c = _centroid(pts)
    return [[p[k] - c[k] for k in range(3)] for p in pts], c


def _matvec3(mat: Sequence[Sequence[float]], v: Sequence[float]) -> list[float]:
    return [
        math.fsum(mat[i][j] * v[j] for j in range(3))
        for i in range(3)
    ]


def _matmul3(a: Sequence[Sequence[float]], b: Sequence[Sequence[float]]) -> list[list[float]]:
    return [
        [math.fsum(a[i][k] * b[k][j] for k in range(3)) for j in range(3)]
        for i in range(3)
    ]


def _transpose3(a: Sequence[Sequence[float]]) -> list[list[float]]:
    return [[a[j][i] for j in range(3)] for i in range(3)]


def _det3(m: Sequence[Sequence[float]]) -> float:
    return (
        m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
        - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
        + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])
    )


def _cross(u: Sequence[float], v: Sequence[float]) -> list[float]:
    return [
        u[1] * v[2] - u[2] * v[1],
        u[2] * v[0] - u[0] * v[2],
        u[0] * v[1] - u[1] * v[0],
    ]


def _dot(u: Sequence[float], v: Sequence[float]) -> float:
    return math.fsum(a * b for a, b in zip(u, v))


def _norm(u: Sequence[float]) -> float:
    return math.sqrt(_dot(u, u))


def _jacobi_symmetric(mat: list[list[float]], max_sweeps: int = 120) -> tuple[list[float], list[list[float]]]:
    """Jacobi eigensolver for small symmetric d x d matrices (d = 3 or 4)."""
    d = len(mat)
    a = [list(row) for row in mat]
    v = [[1.0 if i == j else 0.0 for j in range(d)] for i in range(d)]
    for _ in range(max_sweeps):
        p, q = max(
            ((i, j) for i in range(d) for j in range(i + 1, d)),
            key=lambda ij: abs(a[ij[0]][ij[1]]),
        )
        scale = max(1e-30, max(abs(a[k][k]) for k in range(d)))
        if abs(a[p][q]) <= 1e-15 * scale:
            break
        theta = 0.5 * math.atan2(2.0 * a[p][q], a[q][q] - a[p][p])
        c, s = math.cos(theta), math.sin(theta)
        for m in (a, v):
            for row in m:
                rp, rq = row[p], row[q]
                row[p] = c * rp - s * rq
                row[q] = s * rp + c * rq
        for i in range(d):
            ap, aq = a[p][i], a[q][i]
            a[p][i] = c * ap - s * aq
            a[q][i] = s * ap + c * aq
        a[p][q] = a[q][p] = 0.0
    evals = [a[i][i] for i in range(d)]
    return evals, v


def kabsch_horn_so3(
    coords_a: Sequence[Sequence[float]],
    coords_b: Sequence[Sequence[float]],
) -> dict[str, Any]:
    """Optimal proper rotation ``R in SO(3)`` (``det(R) = +1``) and translation ``t``
    minimizing ``sum_i ||R r_i^(A) + t - r_i^(B)||^2`` via Horn's unit quaternion.

    Strictly enforces proper rotations; mirror reflections (``det(R) = -1``)
    are mathematically impossible in this parameterization.
    """
    n = len(coords_a)
    if n == 0 or len(coords_b) != n:
        raise ValueError("coords_a and coords_b must have the same non-zero length")
    a, mean_a = _center(coords_a)
    b, mean_b = _center(coords_b)
    if n == 1:
        t = [mean_b[k] - mean_a[k] for k in range(3)]
        return {
            "rotation": [list(r) for r in _IDENTITY_3],
            "translation": t,
            "det_rotation": 1.0,
            "rmsd": 0.0,
            "max_deviation": 0.0,
            "residuals": [0.0],
        }

    s_mat = [
        [math.fsum(u[i] * v[j] for u, v in zip(a, b)) for j in range(3)]
        for i in range(3)
    ]
    (xx, xy, xz), (yx, yy, yz), (zx, zy, zz) = s_mat
    if max(abs(val) for row in s_mat for val in row) <= 1e-30:
        r_mat = [list(r) for r in _IDENTITY_3]
    else:
        k_mat = [
            [xx + yy + zz, yz - zy, zx - xz, xy - yx],
            [yz - zy, xx - yy - zz, xy + yx, zx + xz],
            [zx - xz, xy + yx, yy - xx - zz, yz + zy],
            [xy - yx, zx + xz, yz + zy, zz - xx - yy],
        ]
        evals, evecs = _jacobi_symmetric(k_mat)
        best_idx = max(range(4), key=lambda idx: evals[idx])
        q = [evecs[row][best_idx] for row in range(4)]
        qnorm = math.sqrt(math.fsum(c * c for c in q))
        if qnorm <= 1e-30:
            r_mat = [list(r) for r in _IDENTITY_3]
        else:
            w, x, y, z = (c / qnorm for c in q)
            r_mat = [
                [1.0 - 2.0 * (y * y + z * z), 2.0 * (x * y - z * w), 2.0 * (x * z + y * w)],
                [2.0 * (x * y + z * w), 1.0 - 2.0 * (x * x + z * z), 2.0 * (y * z - x * w)],
                [2.0 * (x * z - y * w), 2.0 * (y * z + x * w), 1.0 - 2.0 * (x * x + y * y)],
            ]

    r_mean_a = _matvec3(r_mat, mean_a)
    translation = [mean_b[k] - r_mean_a[k] for k in range(3)]
    residuals = [math.dist(_matvec3(r_mat, u), v) for u, v in zip(a, b)]
    rmsd = math.sqrt(math.fsum(d * d for d in residuals) / n)
    return {
        "rotation": r_mat,
        "translation": translation,
        "det_rotation": _det3(r_mat),
        "rmsd": rmsd,
        "max_deviation": max(residuals),
        "residuals": residuals,
    }


def hungarian_min_assignment(cost_matrix: Sequence[Sequence[float]]) -> tuple[list[int], float]:
    """Exact O(N^3) Kuhn-Munkres / Jonker-Volgenant linear assignment solver.

    Given an N x N cost matrix, returns ``(perm, total_cost)`` where ``perm[i]``
    is the 0-based column assigned to row ``i``.
    """
    n = len(cost_matrix)
    if n == 0:
        return [], 0.0
    if any(len(row) != n for row in cost_matrix):
        raise ValueError("cost_matrix must be square")

    # 1-indexed potentials u, v and matching p[col] = row
    u = [0.0] * (n + 1)
    v = [0.0] * (n + 1)
    p = [0] * (n + 1)
    way = [0] * (n + 1)

    for i in range(1, n + 1):
        p[0] = i
        j0 = 0
        minv = [float("inf")] * (n + 1)
        used = [False] * (n + 1)
        while True:
            used[j0] = True
            i0 = p[j0]
            delta = float("inf")
            j1 = 0
            row_i0 = cost_matrix[i0 - 1]
            for j in range(1, n + 1):
                if not used[j]:
                    cur = row_i0[j - 1] - u[i0] - v[j]
                    if cur < minv[j]:
                        minv[j] = cur
                        way[j] = j0
                    if minv[j] < delta:
                        delta = minv[j]
                        j1 = j
            for j in range(n + 1):
                if used[j]:
                    u[p[j]] += delta
                    v[j] -= delta
                else:
                    minv[j] -= delta
            j0 = j1
            if p[j0] == 0:
                break
        while True:
            j1 = way[j0]
            p[j0] = p[j1]
            j0 = j1
            if j0 == 0:
                break

    perm = [-1] * n
    for j in range(1, n + 1):
        if p[j] > 0:
            perm[p[j] - 1] = j - 1
    total_cost = math.fsum(cost_matrix[i][perm[i]] for i in range(n))
    return perm, total_cost


# --------------------------------------------------------------------------- #
# Covalent graph & Weisfeiler-Lehman (1-WL) color refinement
# --------------------------------------------------------------------------- #
def build_covalent_graph(
    elements: Sequence[str],
    coords_angstrom: Sequence[Sequence[float]],
    *,
    scale: float = 1.25,
) -> list[list[int]]:
    """Build covalent adjacency list using Cordero covalent radii."""
    n = len(elements)
    adj: list[list[int]] = [[] for _ in range(n)]
    radii = [COVALENT_RADII_ANGSTROM.get(el, 0.77) for el in elements]
    for i in range(n):
        for j in range(i + 1, n):
            cutoff = scale * (radii[i] + radii[j])
            if math.dist(coords_angstrom[i], coords_angstrom[j]) <= cutoff:
                adj[i].append(j)
                adj[j].append(i)
    return adj


def wl_color_refinement(
    elements: Sequence[str],
    adj: Sequence[Sequence[int]],
    *,
    max_iter: int | None = None,
) -> list[int]:
    """Deterministic 1-WL iterative color refinement seeded by element & degree."""
    n = len(elements)
    limit = max_iter if max_iter is not None else max(4, n + 2)
    initial_sigs = [(elements[i], len(adj[i])) for i in range(n)]
    palette = {sig: idx for idx, sig in enumerate(sorted(set(initial_sigs)))}
    colors = [palette[sig] for sig in initial_sigs]

    for _ in range(limit):
        sigs = [
            (colors[i], tuple(sorted(colors[nb] for nb in adj[i])))
            for i in range(n)
        ]
        new_palette = {sig: idx for idx, sig in enumerate(sorted(set(sigs)))}
        new_colors = [new_palette[sig] for sig in sigs]
        if new_colors == colors:
            break
        colors = new_colors
    return colors


# --------------------------------------------------------------------------- #
# Proper-rotation candidate generators & SO(3)-Hungarian ICP
# --------------------------------------------------------------------------- #
def _principal_axes_frame(pts_centered: Sequence[Sequence[float]]) -> tuple[list[float], list[list[float]]]:
    """Return sorted eigenvalues and right-handed eigenvector frame (columns)."""
    cov = [
        [math.fsum(p[i] * p[j] for p in pts_centered) for j in range(3)]
        for i in range(3)
    ]
    evals, evecs = _jacobi_symmetric(cov)
    order = sorted(range(3), key=lambda k: evals[k], reverse=True)
    sorted_vals = [evals[k] for k in order]
    cols = [[evecs[r][k] for r in range(3)] for k in order]
    frame = [[cols[c][r] for c in range(3)] for r in range(3)]
    if _det3(frame) < 0:
        for r in range(3):
            frame[r][2] = -frame[r][2]
    return sorted_vals, frame


def _triad_frame(p0: Sequence[float], p1: Sequence[float], p2: Sequence[float]) -> list[list[float]] | None:
    """Right-handed orthonormal column frame from 3 non-collinear points."""
    u = [p1[k] - p0[k] for k in range(3)]
    nu = _norm(u)
    if nu < 1e-8:
        return None
    e1 = [v / nu for v in u]
    w = [p2[k] - p0[k] for k in range(3)]
    proj = _dot(w, e1)
    v_perp = [w[k] - proj * e1[k] for k in range(3)]
    nv = _norm(v_perp)
    if nv < 1e-6:
        return None
    e2 = [v / nv for v in v_perp]
    e3 = _cross(e1, e2)
    return [[e1[r], e2[r], e3[r]] for r in range(3)]


def _vector_align_rotations(v_a: Sequence[float], v_b: Sequence[float]) -> list[list[list[float]]]:
    """Proper rotations mapping unit vector ``v_a`` to ``v_b`` (plus axial twists)."""
    na, nb = _norm(v_a), _norm(v_b)
    if na < 1e-10 or nb < 1e-10:
        return [[list(r) for r in _IDENTITY_3]]
    ua = [x / na for x in v_a]
    ub = [x / nb for x in v_b]
    # Build orthonormal bases around ua and ub
    def _basis(u: list[float]) -> list[list[float]]:
        ref = [1.0, 0.0, 0.0] if abs(u[0]) < 0.9 else [0.0, 1.0, 0.0]
        e2 = _cross(u, ref)
        n2 = _norm(e2)
        e2 = [x / n2 for x in e2]
        e3 = _cross(u, e2)
        return [[u[r], e2[r], e3[r]] for r in range(3)]

    fa = _basis(ua)
    fb = _basis(ub)
    fa_t = _transpose3(fa)
    rotations = []
    for k in range(4):
        ang = k * (math.pi / 2.0)
        c, s = math.cos(ang), math.sin(ang)
        twist = [[1.0, 0.0, 0.0], [0.0, c, -s], [0.0, s, c]]
        rotations.append(_matmul3(_matmul3(fb, twist), fa_t))
    return rotations


def _principal_axis_candidates(
    a_centered: Sequence[Sequence[float]],
    b_centered: Sequence[Sequence[float]],
) -> list[list[list[float]]]:
    """Generate proper SO(3) candidate rotations from principal axes."""
    vals_a, frame_a = _principal_axes_frame(a_centered)
    vals_b, frame_b = _principal_axes_frame(b_centered)
    fa_t = _transpose3(frame_a)
    proper_signs = (
        (1.0, 1.0, 1.0),
        (1.0, -1.0, -1.0),
        (-1.0, 1.0, -1.0),
        (-1.0, -1.0, 1.0),
    )
    # Include axis permutations if eigenvalues are nearly degenerate (symmetric/spherical tops).
    scale = max(1e-12, max(vals_a[0], vals_b[0]))
    degenerate = (
        abs(vals_a[0] - vals_a[1]) / scale < 0.15
        or abs(vals_a[1] - vals_a[2]) / scale < 0.15
        or abs(vals_b[0] - vals_b[1]) / scale < 0.15
        or abs(vals_b[1] - vals_b[2]) / scale < 0.15
    )
    axis_perms = list(itertools.permutations(range(3))) if degenerate else [(0, 1, 2)]
    candidates: list[list[list[float]]] = [[list(r) for r in _IDENTITY_3]]
    for perm in axis_perms:
        perm_frame_b = [[frame_b[r][perm[c]] for c in range(3)] for r in range(3)]
        base_det = _det3(perm_frame_b)
        for sx, sy, sz in proper_signs:
            signs = (sx, sy, sz if base_det > 0 else -sz)
            signed_b = [
                [perm_frame_b[r][c] * signs[c] for c in range(3)]
                for r in range(3)
            ]
            rot = _matmul3(signed_b, fa_t)
            if _det3(rot) > 0.5:
                candidates.append(rot)
    return candidates


def _pick_anchor_triple(
    elements: Sequence[str],
    pts: Sequence[Sequence[float]],
    colors: Sequence[int] | None = None,
) -> tuple[int, int, int] | None:
    """Choose a well-conditioned non-collinear anchor triple from rare color classes."""
    n = len(pts)
    if n < 3:
        return None
    if colors is not None:
        freq = Counter(colors)
        ranked = sorted(range(n), key=lambda i: (freq[colors[i]], colors[i], i))
    else:
        freq = Counter(elements)
        ranked = sorted(range(n), key=lambda i: (freq[elements[i]], elements[i], i))
    pool = ranked[: min(n, 12)]
    best_triple: tuple[int, int, int] | None = None
    best_score = (-1, -1.0)
    for i, j, k in itertools.combinations(pool, 3):
        u = [pts[j][d] - pts[i][d] for d in range(3)]
        v = [pts[k][d] - pts[i][d] for d in range(3)]
        area = _norm(_cross(u, v))
        if area < 1e-4:
            continue
        rarity = (
            -(freq[colors[i]] + freq[colors[j]] + freq[colors[k]])
            if colors is not None
            else -(freq[elements[i]] + freq[elements[j]] + freq[elements[k]])
        )
        score = (rarity, area)
        if score > best_score:
            best_score = score
            best_triple = (i, j, k)
    if best_triple is not None:
        return best_triple
    # Fallback search across all atoms if top-12 happened to be collinear
    best_area = 0.0
    for i in range(n):
        for j in range(i + 1, n):
            u = [pts[j][d] - pts[i][d] for d in range(3)]
            for k in range(j + 1, n):
                v = [pts[k][d] - pts[i][d] for d in range(3)]
                area = _norm(_cross(u, v))
                if area > best_area:
                    best_area = area
                    best_triple = (i, j, k)
    return best_triple if best_area > 1e-6 else None


def _anchor_triad_candidates(
    elements_a: Sequence[str],
    a_centered: Sequence[Sequence[float]],
    elements_b: Sequence[str],
    b_centered: Sequence[Sequence[float]],
    colors_a: Sequence[int] | None = None,
    colors_b: Sequence[int] | None = None,
    *,
    dist_tol: float = 0.5,
    max_candidates: int = 128,
) -> list[list[list[float]]]:
    """Generate proper SO(3) candidate rotations from WL/element anchor triads."""
    n = len(a_centered)
    triple = _pick_anchor_triple(elements_a, a_centered, colors_a)
    if triple is None:
        # Collinear or 2-atom molecule: align farthest pair of atoms
        if n < 2:
            return []
        best_pair = max(
            ((i, j) for i in range(n) for j in range(i + 1, n)),
            key=lambda ij: math.dist(a_centered[ij[0]], a_centered[ij[1]]),
        )
        i0, i1 = best_pair
        d01 = math.dist(a_centered[i0], a_centered[i1])
        v_a = [a_centered[i1][d] - a_centered[i0][d] for d in range(3)]
        rots: list[list[list[float]]] = []
        for j0 in range(n):
            if elements_b[j0] != elements_a[i0]:
                continue
            for j1 in range(n):
                if j1 == j0 or elements_b[j1] != elements_a[i1]:
                    continue
                if abs(math.dist(b_centered[j0], b_centered[j1]) - d01) <= max(dist_tol, 0.25 * d01):
                    v_b = [b_centered[j1][d] - b_centered[j0][d] for d in range(3)]
                    rots.extend(_vector_align_rotations(v_a, v_b))
                    if len(rots) >= max_candidates:
                        return rots[:max_candidates]
        return rots

    i0, i1, i2 = triple
    frame_a = _triad_frame(a_centered[i0], a_centered[i1], a_centered[i2])
    if frame_a is None:
        return []
    fa_t = _transpose3(frame_a)
    d01 = math.dist(a_centered[i0], a_centered[i1])
    d02 = math.dist(a_centered[i0], a_centered[i2])
    d12 = math.dist(a_centered[i1], a_centered[i2])

    # Build candidate index pools in B: first try element + WL color class match,
    # fall back to element-only if graph topology changed.
    def _candidates_for(idx_a: int, use_colors: bool) -> list[int]:
        if use_colors and colors_a is not None and colors_b is not None:
            # Colors are computed independently on A and B; compare sorted degree + element
            return [j for j in range(n) if elements_b[j] == elements_a[idx_a]]
        return [j for j in range(n) if elements_b[j] == elements_a[idx_a]]

    # Pre-group B atoms by element
    by_elem_b: dict[str, list[int]] = defaultdict(list)
    for j, el in enumerate(elements_b):
        by_elem_b[el].append(j)

    tol01 = max(dist_tol, 0.25 * d01)
    tol02 = max(dist_tol, 0.25 * d02)
    tol12 = max(dist_tol, 0.25 * d12)

    matched: list[tuple[float, list[list[float]]]] = []
    for j0 in by_elem_b[elements_a[i0]]:
        for j1 in by_elem_b[elements_a[i1]]:
            if j1 == j0:
                continue
            err01 = abs(math.dist(b_centered[j0], b_centered[j1]) - d01)
            if err01 > tol01:
                continue
            for j2 in by_elem_b[elements_a[i2]]:
                if j2 == j0 or j2 == j1:
                    continue
                err02 = abs(math.dist(b_centered[j0], b_centered[j2]) - d02)
                if err02 > tol02:
                    continue
                err12 = abs(math.dist(b_centered[j1], b_centered[j2]) - d12)
                if err12 > tol12:
                    continue
                frame_b = _triad_frame(b_centered[j0], b_centered[j1], b_centered[j2])
                if frame_b is None:
                    continue
                rot = _matmul3(frame_b, fa_t)
                if _det3(rot) > 0.5:
                    matched.append((err01 + err02 + err12, rot))
                    if len(matched) >= max_candidates * 4:
                        break
            if len(matched) >= max_candidates * 4:
                break
        if len(matched) >= max_candidates * 4:
            break

    matched.sort(key=lambda item: item[0])
    return [rot for _, rot in matched[:max_candidates]]


def _element_cost_matrix(
    elements_a: Sequence[str],
    rot_a: Sequence[Sequence[float]],
    elements_b: Sequence[str],
    b_centered: Sequence[Sequence[float]],
) -> list[list[float]]:
    n = len(elements_a)
    cost = [[_INF_COST] * n for _ in range(n)]
    for i in range(n):
        el_i = elements_a[i]
        pa = rot_a[i]
        row = cost[i]
        for j in range(n):
            if elements_b[j] == el_i:
                pb = b_centered[j]
                dx = pa[0] - pb[0]
                dy = pa[1] - pb[1]
                dz = pa[2] - pb[2]
                row[j] = dx * dx + dy * dy + dz * dz
    return cost


def _icp_so3_hungarian(
    elements_a: Sequence[str],
    coords_a: Sequence[Sequence[float]],
    elements_b: Sequence[str],
    coords_b: Sequence[Sequence[float]],
    r_init: Sequence[Sequence[float]],
    *,
    max_iter: int = 30,
) -> tuple[list[int], dict[str, Any]]:
    """Alternating Hungarian assignment + Horn SO(3) rotation from ``r_init``."""
    a_centered, _ = _center(coords_a)
    b_centered, _ = _center(coords_b)
    r_cur = [list(row) for row in r_init]
    perm: list[int] | None = None
    best_perm: list[int] | None = None
    best_fit: dict[str, Any] | None = None

    for _ in range(max_iter):
        rot_a = [_matvec3(r_cur, p) for p in a_centered]
        cost = _element_cost_matrix(elements_a, rot_a, elements_b, b_centered)
        new_perm, total_cost = hungarian_min_assignment(cost)
        if total_cost >= _INF_COST * 0.5:
            raise ValueError("infeasible element assignment between structures")
        fit = kabsch_horn_so3(coords_a, [coords_b[j] for j in new_perm])
        if best_fit is None or fit["rmsd"] < best_fit["rmsd"] - 1e-12:
            best_fit = fit
            best_perm = list(new_perm)
        if new_perm == perm:
            break
        perm = new_perm
        r_cur = fit["rotation"]

    assert best_perm is not None and best_fit is not None
    return best_perm, best_fit


# --------------------------------------------------------------------------- #
# Symmetry orbit enumeration (SO(3) proper point-group automorphisms)
# --------------------------------------------------------------------------- #
def enumerate_symmetry_orbits(
    elements: Sequence[str],
    coords: Sequence[Any],
    *,
    tol: float = 1e-2,
    max_orbits: int = 120,
) -> dict[str, Any]:
    """Enumerate all proper-rotation (SO(3)) point-group automorphisms of a molecule.

    Strictly rejects improper reflections (``det(R) = -1``), so chiral centers
    never produce spurious mirror automorphisms while true proper point-group
    elements (e.g. H2O C2 -> 2, CH3Cl C3 -> 3, benzene D6 -> 12, CH4 T -> 12,
    malonaldehyde C2 -> 2) are enumerated exactly.
    """
    elems, pts = _normalize_coords(elements, coords)
    n = len(elems)
    if tol <= 0 or not math.isfinite(tol):
        raise ValueError("tol must be a finite positive number")
    pts_centered, _ = _center(pts)
    adj = build_covalent_graph(elems, pts)
    wl_colors = wl_color_refinement(elems, adj)

    found: dict[tuple[int, ...], dict[str, Any]] = {}
    identity = tuple(range(n))
    found[identity] = {
        "permutation_0based": list(identity),
        "permutation_1based": [i + 1 for i in identity],
        "rmsd_angstrom": 0.0,
        "max_deviation_angstrom": 0.0,
        "det_rotation": 1.0,
    }

    def _try_rotation(rot: Sequence[Sequence[float]]) -> None:
        if len(found) >= max_orbits:
            return
        if _det3(rot) < 0.999:
            return
        rot_pts = [_matvec3(rot, p) for p in pts_centered]
        cost = _element_cost_matrix(elems, rot_pts, elems, pts_centered)
        perm, total_cost = hungarian_min_assignment(cost)
        if total_cost >= _INF_COST * 0.5:
            return
        key = tuple(perm)
        if key in found:
            return
        fit = kabsch_horn_so3(pts, [pts[j] for j in perm])
        if fit["rmsd"] <= tol and fit["max_deviation"] <= max(2.5 * tol, tol + 1e-6) and fit["det_rotation"] > 0.999:
            found[key] = {
                "permutation_0based": list(perm),
                "permutation_1based": [j + 1 for j in perm],
                "rmsd_angstrom": fit["rmsd"],
                "max_deviation_angstrom": fit["max_deviation"],
                "det_rotation": fit["det_rotation"],
            }

    # 1. Principal-axis candidates
    for rot in _principal_axis_candidates(pts_centered, pts_centered):
        _try_rotation(rot)

    # 2. Exhaustive anchor-triad / anchor-pair candidates within distance tolerance
    triple = _pick_anchor_triple(elems, pts_centered, wl_colors)
    if triple is not None:
        i0, i1, i2 = triple
        frame_a = _triad_frame(pts_centered[i0], pts_centered[i1], pts_centered[i2])
        if frame_a is not None:
            fa_t = _transpose3(frame_a)
            d01 = math.dist(pts_centered[i0], pts_centered[i1])
            d02 = math.dist(pts_centered[i0], pts_centered[i2])
            d12 = math.dist(pts_centered[i1], pts_centered[i2])
            dtol = max(4.0 * tol, 1e-4)
            by_elem: dict[str, list[int]] = defaultdict(list)
            for idx, el in enumerate(elems):
                by_elem[el].append(idx)
            for j0 in by_elem[elems[i0]]:
                for j1 in by_elem[elems[i1]]:
                    if j1 == j0 or abs(math.dist(pts_centered[j0], pts_centered[j1]) - d01) > dtol:
                        continue
                    for j2 in by_elem[elems[i2]]:
                        if j2 == j0 or j2 == j1:
                            continue
                        if (
                            abs(math.dist(pts_centered[j0], pts_centered[j2]) - d02) > dtol
                            or abs(math.dist(pts_centered[j1], pts_centered[j2]) - d12) > dtol
                        ):
                            continue
                        frame_b = _triad_frame(pts_centered[j0], pts_centered[j1], pts_centered[j2])
                        if frame_b is None:
                            continue
                        _try_rotation(_matmul3(frame_b, fa_t))
                        if len(found) >= max_orbits:
                            break
                    if len(found) >= max_orbits:
                        break
                if len(found) >= max_orbits:
                    break
    elif n >= 2:
        # Linear molecule: align farthest pair in both orientations
        i0, i1 = max(
            ((i, j) for i in range(n) for j in range(i + 1, n)),
            key=lambda ij: math.dist(pts_centered[ij[0]], pts_centered[ij[1]]),
        )
        v_a = [pts_centered[i1][d] - pts_centered[i0][d] for d in range(3)]
        d01 = _norm(v_a)
        dtol = max(4.0 * tol, 1e-4)
        for j0 in range(n):
            if elems[j0] != elems[i0]:
                continue
            for j1 in range(n):
                if j1 == j0 or elems[j1] != elems[i1]:
                    continue
                if abs(math.dist(pts_centered[j0], pts_centered[j1]) - d01) <= dtol:
                    v_b = [pts_centered[j1][d] - pts_centered[j0][d] for d in range(3)]
                    for rot in _vector_align_rotations(v_a, v_b):
                        _try_rotation(rot)

    # Compute exact atom orbits via union-find over all found automorphisms
    parent = list(range(n))

    def _find(x: int) -> int:
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def _union(x: int, y: int) -> None:
        rx, ry = _find(x), _find(y)
        if rx != ry:
            if rx < ry:
                parent[ry] = rx
            else:
                parent[rx] = ry

    for perm in found:
        for i, j in enumerate(perm):
            _union(i, j)

    orbit_map: dict[int, list[int]] = defaultdict(list)
    for i in range(n):
        orbit_map[_find(i)].append(i + 1)
    orbits = sorted(orbit_map.values(), key=lambda g: g[0])
    ambiguous_atoms = sorted(atom for group in orbits if len(group) > 1 for atom in group)

    return {
        "atom_count": n,
        "tolerance_angstrom": tol,
        "orbit_size": len(found),
        "automorphisms": [found[k] for k in sorted(found)],
        "orbits_1based": orbits,
        "ambiguous_atoms": ambiguous_atoms,
        "has_symmetry_degeneracy": len(found) > 1,
    }


def check_tracked_uniqueness(
    symmetry_report: Mapping[str, Any],
    *,
    tracked_pairs: Sequence[Sequence[int]] | None = None,
    tracked_fragments: Sequence[Sequence[int]] | None = None,
) -> dict[str, Any]:
    """Check whether tracked 1-based atom pairs or fragments are unique under ``Aut_SO3``."""
    automorphisms = [item["permutation_1based"] for item in symmetry_report.get("automorphisms", [])]
    degenerate_pairs: list[dict[str, Any]] = []
    for pair in tracked_pairs or []:
        i, j = sorted(int(x) for x in pair)
        images = sorted({tuple(sorted((perm[i - 1], perm[j - 1]))) for perm in automorphisms})
        if len(images) > 1:
            degenerate_pairs.append({"pair": [i, j], "equivalent_pairs": [list(p) for p in images]})

    degenerate_fragments: list[dict[str, Any]] = []
    for frag in tracked_fragments or []:
        canonical = tuple(sorted(int(x) for x in frag))
        images = sorted({tuple(sorted(perm[a - 1] for a in canonical)) for perm in automorphisms})
        if len(images) > 1:
            degenerate_fragments.append({
                "fragment": list(canonical),
                "equivalent_fragments": [list(f) for f in images],
            })

    return {
        "unique": not degenerate_pairs and not degenerate_fragments,
        "degenerate_pairs": degenerate_pairs,
        "degenerate_fragments": degenerate_fragments,
    }


# --------------------------------------------------------------------------- #
# Mode A: Global correspondence solver
# --------------------------------------------------------------------------- #
def solve_global_correspondence(
    elements_a: Sequence[str],
    coords_a: Sequence[Any],
    elements_b: Sequence[str],
    coords_b: Sequence[Any],
    *,
    tol: float = 1e-2,
    max_iter: int = 30,
    enumerate_symmetries: bool = True,
    sym_tol: float | None = None,
    tracked_pairs: Sequence[Sequence[int]] | None = None,
    tracked_fragments: Sequence[Sequence[int]] | None = None,
    fail_on_symmetry_degeneracy: bool = False,
) -> dict[str, Any]:
    """Solve global SO(3) atom correspondence between structures A and B.

    Finds ``pi* = argmin_{pi in S_N^elem} min_{R in SO(3), t} RMSD(R r^(A) + t, r_pi^(B))``.
    Strictly enforces ``det(R) = +1`` so enantiomers (mirror images) are never
    falsely aligned to zero RMSD.
    """
    elems_a, pts_a = _normalize_coords(elements_a, coords_a)
    elems_b, pts_b = _normalize_coords(elements_b, coords_b)
    if len(elems_a) != len(elems_b) or Counter(elems_a) != Counter(elems_b):
        raise ValueError("structures A and B do not have the same elemental composition")
    if tol <= 0 or not math.isfinite(tol):
        raise ValueError("tol must be a finite positive number")

    a_centered, _ = _center(pts_a)
    b_centered, _ = _center(pts_b)
    adj_a = build_covalent_graph(elems_a, pts_a)
    adj_b = build_covalent_graph(elems_b, pts_b)
    wl_a = wl_color_refinement(elems_a, adj_a)
    wl_b = wl_color_refinement(elems_b, adj_b)

    candidates: list[list[list[float]]] = []
    candidates.extend(_principal_axis_candidates(a_centered, b_centered))
    candidates.extend(
        _anchor_triad_candidates(
            elems_a, a_centered, elems_b, b_centered, wl_a, wl_b,
            dist_tol=max(0.5, 5.0 * tol),
        )
    )

    best_perm: list[int] | None = None
    best_fit: dict[str, Any] | None = None
    for rot_init in candidates:
        perm, fit = _icp_so3_hungarian(elems_a, pts_a, elems_b, pts_b, rot_init, max_iter=max_iter)
        if best_fit is None or fit["rmsd"] < best_fit["rmsd"] - 1e-12:
            best_fit = fit
            best_perm = perm
            if fit["rmsd"] <= 1e-10:
                break

    assert best_perm is not None and best_fit is not None

    # Check whether a mirror reflection (improper O(3)) would fit significantly better -> chiral inversion diagnostic!
    chiral_mismatch = False
    mirror_rmsd: float | None = None
    if best_fit["rmsd"] > tol:
        mirrored_b = [[-p[0], p[1], p[2]] for p in pts_b]
        mb_centered, _ = _center(mirrored_b)
        mirror_cands = _principal_axis_candidates(a_centered, mb_centered) + _anchor_triad_candidates(
            elems_a, a_centered, elems_b, mb_centered, wl_a, wl_b, dist_tol=max(0.5, 5.0 * tol), max_candidates=32
        )
        best_mirror = float("inf")
        for rot_init in mirror_cands:
            _, mfit = _icp_so3_hungarian(elems_a, pts_a, elems_b, mirrored_b, rot_init, max_iter=max_iter)
            if mfit["rmsd"] < best_mirror:
                best_mirror = mfit["rmsd"]
                if best_mirror <= 1e-8:
                    break
        mirror_rmsd = best_mirror
        if mirror_rmsd <= tol and best_fit["rmsd"] > max(tol, 5.0 * mirror_rmsd + 1e-6):
            chiral_mismatch = True

    sym_report = None
    uniqueness = None
    if enumerate_symmetries:
        sym_report = enumerate_symmetry_orbits(elems_a, pts_a, tol=sym_tol if sym_tol is not None else tol)
        if tracked_pairs or tracked_fragments:
            uniqueness = check_tracked_uniqueness(
                sym_report,
                tracked_pairs=tracked_pairs,
                tracked_fragments=tracked_fragments,
            )

    rmsd_ok = best_fit["rmsd"] <= tol
    sym_blocked = bool(
        fail_on_symmetry_degeneracy
        and (
            (uniqueness is not None and not uniqueness["unique"])
            or (uniqueness is None and sym_report is not None and sym_report["has_symmetry_degeneracy"])
        )
    )
    if chiral_mismatch:
        status = "chiral_mismatch"
    elif sym_blocked:
        status = "symmetry_ambiguous"
    elif rmsd_ok:
        status = "matched"
    else:
        status = "exceeds_tolerance"

    return {
        "mode": "global_so3_hungarian",
        "ok": status == "matched",
        "status": status,
        "atom_count": len(elems_a),
        "permutation_0based": best_perm,
        "indices_1based": [j + 1 for j in best_perm],
        "rmsd_angstrom": best_fit["rmsd"],
        "max_deviation_angstrom": best_fit["max_deviation"],
        "tolerance_angstrom": tol,
        "det_rotation": best_fit["det_rotation"],
        "rotation": best_fit["rotation"],
        "translation": best_fit["translation"],
        "chiral_mismatch": chiral_mismatch,
        "mirror_rmsd_angstrom": mirror_rmsd,
        "wl_color_classes_a": len(set(wl_a)),
        "wl_color_classes_b": len(set(wl_b)),
        "symmetry": sym_report,
        "tracked_uniqueness": uniqueness,
        "orbit_size": sym_report["orbit_size"] if sym_report else 1,
        "ambiguous_atoms": sym_report["ambiguous_atoms"] if sym_report else [],
    }


# --------------------------------------------------------------------------- #
# Mode B: Incremental path correspondence tracking with runner-up margin
# --------------------------------------------------------------------------- #
def _runner_up_margin(
    elements_a: Sequence[str],
    coords_a: Sequence[Sequence[float]],
    elements_b: Sequence[str],
    coords_b: Sequence[Sequence[float]],
    best_perm: Sequence[int],
    best_fit: Mapping[str, Any],
) -> tuple[float | None, list[int] | None]:
    """Compute runner-up distinct permutation RMSD via Murty single-edge exclusion + 2-opt swaps."""
    n = len(elements_a)
    if n < 2:
        return None, None
    a_centered, _ = _center(coords_a)
    b_centered, _ = _center(coords_b)
    rot_a = [_matvec3(best_fit["rotation"], p) for p in a_centered]
    base_cost = _element_cost_matrix(elements_a, rot_a, elements_b, b_centered)

    best_perm_tuple = tuple(best_perm)
    runner_up_rmsd: float | None = None
    runner_up_perm: list[int] | None = None
    seen_perms: set[tuple[int, ...]] = {best_perm_tuple}

    def _eval_candidate(cand: list[int]) -> None:
        nonlocal runner_up_rmsd, runner_up_perm
        key = tuple(cand)
        if key in seen_perms:
            return
        seen_perms.add(key)
        fit = kabsch_horn_so3(coords_a, [coords_b[j] for j in cand])
        if runner_up_rmsd is None or fit["rmsd"] < runner_up_rmsd:
            runner_up_rmsd = fit["rmsd"]
            runner_up_perm = list(cand)

    # 1. Exact Murty single-edge exclusion: forbid each (i, best_perm[i]) one at a time
    for i in range(n):
        j_forbid = best_perm[i]
        # Skip if element of atom i is unique (cannot be reassigned)
        if sum(1 for el in elements_b if el == elements_a[i]) <= 1:
            continue
        saved = base_cost[i][j_forbid]
        base_cost[i][j_forbid] = _INF_COST
        try:
            cand, total_cost = hungarian_min_assignment(base_cost)
        finally:
            base_cost[i][j_forbid] = saved
        if total_cost < _INF_COST * 0.5:
            _eval_candidate(cand)

    # 2. Direct same-element 2-opt swaps (covers cases where SO(3) re-fit favors a swap)
    by_elem: dict[str, list[int]] = defaultdict(list)
    for i, el in enumerate(elements_a):
        by_elem[el].append(i)
    for idxs in by_elem.values():
        if len(idxs) < 2:
            continue
        # Bound quadratic pairs for huge molecules by focusing on closest spatial pairs
        pairs = list(itertools.combinations(idxs, 2))
        if len(pairs) > 200:
            pairs.sort(key=lambda ij: math.dist(coords_a[ij[0]], coords_a[ij[1]]))
            pairs = pairs[:200]
        for i1, i2 in pairs:
            cand = list(best_perm)
            cand[i1], cand[i2] = cand[i2], cand[i1]
            _eval_candidate(cand)

    return runner_up_rmsd, runner_up_perm


def track_path_correspondence(
    frames: Sequence[Mapping[str, Any]],
    *,
    tau_margin: float = 0.05,
    max_iter: int = 30,
    fail_closed: bool = False,
    audit_multistart: bool = False,
) -> dict[str, Any]:
    """Incremental frame-to-frame SO(3)-Hungarian tracking along an ordered path.

    Each frame is a mapping with ``elements`` and ``coordinates_angstrom`` (or
    ``coordinates``) and optional ``id`` / ``coordinate``. Does not depend on
    bond-graph invariance, so it tracks smoothly across bond breaking/formation.
    With audit_multistart, include distinct fits found at other orientations
    in the margin. This can detect collective permutations missed by a local
    swap test. The margin is conditional on the tested permutations.
    Computes the runner-up uniqueness margin
    ``delta_margin = RMSD(pi^(2)) - RMSD(pi*)`` at every step.
    """
    if not frames:
        raise ValueError("frames must be a non-empty sequence")
    if tau_margin < 0 or not math.isfinite(tau_margin):
        raise ValueError("tau_margin must be finite and non-negative")

    parsed_frames: list[tuple[str, list[str], list[list[float]], Any]] = []
    for idx, frame in enumerate(frames):
        fid = str(frame.get("id", f"frame_{idx}"))
        raw_coords = frame.get("coordinates_angstrom", frame.get("coordinates"))
        if raw_coords is None:
            raise ValueError(f"frame {fid!r} missing coordinates_angstrom/coordinates")
        elems, pts = _normalize_coords(frame["elements"], raw_coords)
        parsed_frames.append((fid, elems, pts, frame.get("coordinate")))

    ref_id, ref_elems, ref_pts, ref_coord = parsed_frames[0]
    n = len(ref_elems)
    ref_comp = Counter(ref_elems)
    for fid, elems, _, _ in parsed_frames[1:]:
        if len(elems) != n or Counter(elems) != ref_comp:
            raise ValueError(f"frame {fid!r} composition differs from reference frame {ref_id!r}")

    # Cumulative mapping: canonical_indices[k][c] = 0-based atom index in frame k for canonical atom c
    cum_perm = list(range(n))
    results: list[dict[str, Any]] = [
        {
            "id": ref_id,
            "frame_index": 0,
            "coordinate": ref_coord,
            "status": "reference",
            "indices_1based": [i + 1 for i in cum_perm],
            "step_rmsd_angstrom": 0.0,
            "runner_up_rmsd_angstrom": None,
            "margin_angstrom": None,
            "det_rotation": 1.0,
        }
    ]
    prev_elems = ref_elems
    prev_pts = ref_pts
    ambiguous_steps: list[int] = []

    for step_idx in range(1, len(parsed_frames)):
        fid, cur_elems, cur_pts, cur_coord = parsed_frames[step_idx]
        # Reorder previous frame in canonical order so step_perm maps canonical c -> cur_frame index!
        prev_canon_elems = [prev_elems[i] for i in cum_perm]
        prev_canon_pts = [prev_pts[i] for i in cum_perm]

        p_centered, _ = _center(prev_canon_pts)
        c_centered, _ = _center(cur_pts)
        candidates = _principal_axis_candidates(p_centered, c_centered)
        # Also include anchor triads in case principal axes swap near an avoided crossing
        candidates.extend(
            _anchor_triad_candidates(
                prev_canon_elems, p_centered, cur_elems, c_centered,
                dist_tol=1.0, max_candidates=24,
            )
        )

        best_perm: list[int] | None = None
        best_fit: dict[str, Any] | None = None
        start_fits: dict[tuple[int, ...], float] = {}
        for rot_init in candidates:
            perm, fit = _icp_so3_hungarian(
                prev_canon_elems, prev_canon_pts, cur_elems, cur_pts, rot_init, max_iter=max_iter
            )
            if audit_multistart:
                key = tuple(perm)
                start_fits[key] = min(start_fits.get(key, math.inf), fit["rmsd"])
            if best_fit is None or fit["rmsd"] < best_fit["rmsd"] - 1e-12:
                best_fit = fit
                best_perm = perm

        assert best_perm is not None and best_fit is not None
        runner_rmsd, runner_perm = _runner_up_margin(
            prev_canon_elems, prev_canon_pts, cur_elems, cur_pts, best_perm, best_fit
        )
        local_runner = runner_rmsd
        for candidate, rmsd in start_fits.items():
            if candidate != tuple(best_perm) and (runner_rmsd is None or rmsd < runner_rmsd):
                runner_rmsd, runner_perm = rmsd, list(candidate)
        margin = (runner_rmsd - best_fit["rmsd"]) if runner_rmsd is not None else float("inf")
        is_ambiguous = runner_rmsd is not None and margin < tau_margin
        if is_ambiguous:
            ambiguous_steps.append(step_idx)

        cum_perm = best_perm
        prev_elems = cur_elems
        prev_pts = cur_pts

        step_record = {
            "id": fid,
            "frame_index": step_idx,
            "coordinate": cur_coord,
            "status": "ambiguous" if is_ambiguous else "matched",
            "indices_1based": [j + 1 for j in cum_perm],
            "step_rmsd_angstrom": best_fit["rmsd"],
            "step_max_deviation_angstrom": best_fit["max_deviation"],
            "runner_up_rmsd_angstrom": runner_rmsd,
            "margin_angstrom": margin if math.isfinite(margin) else None,
            "det_rotation": best_fit["det_rotation"],
        }
        if audit_multistart:
            step_record.update(
                start_permutations=len(start_fits),
                local_runner_rmsd_angstrom=local_runner,
                runner_indices_1based=None if runner_perm is None else [j + 1 for j in runner_perm],
            )
        results.append(step_record)
        if fail_closed and is_ambiguous:
            return {
                "mode": "incremental_path_so3_hungarian",
                "ok": False,
                "status": "ambiguous",
                "tau_margin_angstrom": tau_margin,
                "failed_at_frame": step_idx,
                "ambiguous_steps": ambiguous_steps,
                "frames": results,
            }

    ok = not ambiguous_steps
    return {
        "mode": "incremental_path_so3_hungarian",
        "ok": ok,
        "status": "matched" if ok else "ambiguous",
        "tau_margin_angstrom": tau_margin,
        "atom_count": n,
        "frame_count": len(results),
        "min_margin_angstrom": min(
            (r["margin_angstrom"] for r in results[1:] if r["margin_angstrom"] is not None),
            default=None,
        ),
        "ambiguous_steps": ambiguous_steps,
        "frames": results,
    }
