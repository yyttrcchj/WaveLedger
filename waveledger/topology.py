"""QTAIM physical stationarity, topological completeness, and catastrophe tracker.

Pure Python standard library implementation with three verification layers:

Layer 1 (:func:`audit_cp_stationarity`):
    Verifies gradient stationarity ``|grad rho| <= tau_g``, Hessian eigenvalue
    signature consistency with CP rank/signature, trace identity
    ``sum(lambda_k) == laplacian``, determinant identity
    ``prod(lambda_k) == det(H)``, and local QTAIM algebraic identities
    (``2G + V - (1/4) laplacian == 0``, ``H - (G + V) == 0``, ``H + K == 0``).

Layer 2 (:func:`audit_topology_completeness`):
    Computes the Poincare-Hopf invariant
    ``chi_obs = n(3,-3) - n(3,-1) + n(3,+1) - n(3,+3)``, matches ``(3,-3)``
    attractors to nuclear coordinates, distinguishes genuine Non-Nuclear
    Attractors (NNAs) from missing critical points, and classifies every BCP
    under the Cremer-Kraka scheme.

Layer 3 (:func:`track_topology_series`):
    Tracks QTAIM molecular graphs ``G(q_k) = (V, E(q_k))`` along any ordered
    coordinate (distance, angle, dihedral, or IRC ``s``), detecting BCP/RCP/CCP
    birth/annihilation, localizing Fold and Conflict catastrophe intervals
    ``[q_k, q_{k+1}]``, monitoring catastrophe precursors (``lambda_2 -> 0-``
    softening, ellipticity spikes, bond-path curvature), and identifying
    Cremer-Kraka bonding regime transitions.
"""
from __future__ import annotations

import math
from pathlib import Path
from typing import Any, Mapping, Sequence

BOHR_TO_ANGSTROM = 0.529177210903
ANGSTROM_TO_BOHR = 1.0 / BOHR_TO_ANGSTROM

_EXPECTED_SIGNATURES: dict[str, tuple[int, int]] = {
    "(3,-3)": (3, 0),  # (n_negative, n_positive)
    "(3,-1)": (2, 1),
    "(3,+1)": (1, 2),
    "(3,+3)": (0, 3),
}


def _finite(val: Any) -> bool:
    return isinstance(val, (int, float)) and not isinstance(val, bool) and math.isfinite(val)


def classify_cremer_kraka(laplacian: float | None, h_au: float | None) -> str:
    """Classify a (3,-1) bond critical point in the Cremer-Kraka scheme."""
    if not (_finite(laplacian) and _finite(h_au)):
        return "unknown"
    assert laplacian is not None and h_au is not None
    if laplacian < 0.0 and h_au < 0.0:
        return "shared_covalent"
    if laplacian > 0.0 and h_au < 0.0:
        return "intermediate_partially_covalent"
    if laplacian > 0.0 and h_au >= 0.0:
        return "closed_shell_noncovalent"
    return "anomalous"


# --------------------------------------------------------------------------- #
# Layer 1: Per-CP physical stationarity & curvature audit
# --------------------------------------------------------------------------- #
def audit_cp_stationarity(
    cp: Mapping[str, Any],
    *,
    grad_tol: float = 1e-4,
    trace_tol: float = 1e-4,
    det_tol: float = 1e-4,
    virial_tol: float = 1e-4,
    energy_tol: float = 1e-4,
    rel_tol: float = 1e-3,
    is_nuclear_cusp: bool = False,
) -> dict[str, Any]:
    """Audit stationarity, Hessian signature, trace/det, and QTAIM identities for one CP."""
    cp_type = cp.get("type")
    checks: dict[str, dict[str, Any]] = {}
    failures: list[str] = []

    def _record(name: str, ok: bool, detail: str, residual: float | None = None) -> None:
        entry: dict[str, Any] = {"ok": bool(ok), "detail": detail}
        if residual is not None:
            entry["residual"] = residual
        checks[name] = entry
        if not ok:
            failures.append(f"{name}: {detail}")

    # 1. Gradient stationarity |grad rho| <= grad_tol
    grad = cp.get("norm_of_gradient")
    if _finite(grad):
        # Nuclear cusps in finite Gaussian bases can have slightly larger numerical |grad rho|
        # than smooth saddle points; still record exact value and check strictly for non-nuclear CPs.
        effective_grad_tol = max(grad_tol, 1e-2) if (is_nuclear_cusp or cp_type == "(3,-3)") else grad_tol
        ok_g = abs(float(grad)) <= effective_grad_tol
        _record(
            "gradient_stationarity",
            ok_g,
            f"|grad rho|={float(grad):.3e} (tol={effective_grad_tol:.1e})",
            residual=abs(float(grad)),
        )
    else:
        checks["gradient_stationarity"] = {"ok": True, "skipped": True, "detail": "norm_of_gradient not present"}

    # 2. Hessian eigenvalue signature, trace, and determinant
    evals = cp.get("hessian_eigenvalues_au")
    if isinstance(evals, Sequence) and len(evals) == 3 and all(_finite(x) for x in evals):
        lam = sorted(float(x) for x in evals)
        neg = sum(1 for x in lam if x < 0.0)
        pos = sum(1 for x in lam if x > 0.0)
        expected_sig = _EXPECTED_SIGNATURES.get(str(cp_type))
        if expected_sig is not None:
            sig_ok = (neg, pos) == expected_sig
            _record(
                "hessian_signature",
                sig_ok,
                f"type={cp_type} observed (neg={neg}, pos={pos}) vs expected {expected_sig}",
            )
        lap = cp.get("laplacian")
        if _finite(lap):
            lap_f = float(lap)
            tr_res = abs(math.fsum(lam) - lap_f)
            tol_tr = max(trace_tol, rel_tol * abs(lap_f))
            _record(
                "hessian_trace",
                tr_res <= tol_tr,
                f"|sum(lambda) - laplacian|={tr_res:.3e} (tol={tol_tr:.3e})",
                residual=tr_res,
            )
        det_h = cp.get("det_hessian")
        if _finite(det_h):
            det_f = float(det_h)
            prod_lam = lam[0] * lam[1] * lam[2]
            det_res = abs(prod_lam - det_f)
            tol_det = max(det_tol, rel_tol * max(abs(det_f), abs(prod_lam)))
            _record(
                "hessian_determinant",
                det_res <= tol_det,
                f"|prod(lambda) - det(H)|={det_res:.3e} (tol={tol_det:.3e})",
                residual=det_res,
            )
    else:
        checks["hessian_signature"] = {"ok": True, "skipped": True, "detail": "hessian_eigenvalues_au not present"}

    # 3. Local virial theorem: 2*G + V - (1/4)*laplacian == 0
    g_val, v_val, h_val, k_val, lap = (
        cp.get("G_au"), cp.get("V_au"), cp.get("H_au"), cp.get("k_r"), cp.get("laplacian")
    )
    if _finite(g_val) and _finite(v_val) and _finite(lap):
        gf, vf, lf = float(g_val), float(v_val), float(lap)
        virial_res = abs(2.0 * gf + vf - 0.25 * lf)
        scale_v = max(abs(2.0 * gf), abs(vf), abs(0.25 * lf))
        tol_v = max(virial_tol, rel_tol * scale_v)
        _record(
            "local_virial",
            virial_res <= tol_v,
            f"|2G + V - laplacian/4|={virial_res:.3e} (tol={tol_v:.3e})",
            residual=virial_res,
        )

    # 4. Total energy density identity: H == G + V
    if _finite(g_val) and _finite(v_val) and _finite(h_val):
        gf, vf, hf = float(g_val), float(v_val), float(h_val)
        en_res = abs(hf - (gf + vf))
        scale_e = max(abs(gf), abs(vf), abs(hf))
        tol_e = max(energy_tol, rel_tol * scale_e)
        _record(
            "energy_density_identity",
            en_res <= tol_e,
            f"|H - (G + V)|={en_res:.3e} (tol={tol_e:.3e})",
            residual=en_res,
        )

    # 5. Kinetic energy duality identity: H + K == 0 (since Multiwfn defines H = -K)
    if _finite(h_val) and _finite(k_val):
        hf, kf = float(h_val), float(k_val)
        hk_res = abs(hf + kf)
        tol_hk = max(energy_tol, rel_tol * max(abs(hf), abs(kf)))
        _record(
            "kinetic_duality",
            hk_res <= tol_hk,
            f"|H + K|={hk_res:.3e} (tol={tol_hk:.3e})",
            residual=hk_res,
        )

    return {
        "cp_index": cp.get("index"),
        "type": cp_type,
        "ok": not failures,
        "failures": failures,
        "checks": checks,
    }


# --------------------------------------------------------------------------- #
# Layer 2: Global topological completeness, NNA recognition & Cremer-Kraka
# --------------------------------------------------------------------------- #
def _extract_atoms_bohr(
    atoms: Sequence[Mapping[str, Any]] | Mapping[str, Any] | None,
) -> list[dict[str, Any]]:
    """Normalize nuclear coordinates to a 1-based list of ``{index, element, xyz_bohr}``."""
    if atoms is None:
        return []
    if isinstance(atoms, Mapping):
        # Accept guardrails metadata dict directly
        elements = atoms.get("elements") or []
        coords = atoms.get("coordinates") or []
        unit = str(atoms.get("coordinates_unit", "bohr")).lower()
        factor = ANGSTROM_TO_BOHR if unit == "angstrom" else 1.0
        if len(coords) == 3 * len(elements):
            return [
                {
                    "index": i + 1,
                    "element": elements[i],
                    "xyz_bohr": [float(coords[3 * i + k]) * factor for k in range(3)],
                }
                for i in range(len(elements))
            ]
        return []
    out: list[dict[str, Any]] = []
    for idx, atom in enumerate(atoms, 1):
        if "xyz_bohr" in atom:
            xyz = [float(v) for v in atom["xyz_bohr"]]
        elif "coordinates_bohr" in atom:
            xyz = [float(v) for v in atom["coordinates_bohr"]]
        elif "xyz_angstrom" in atom:
            xyz = [float(v) * ANGSTROM_TO_BOHR for v in atom["xyz_angstrom"]]
        elif all(k in atom for k in ("x", "y", "z")):
            factor = ANGSTROM_TO_BOHR if str(atom.get("unit", "bohr")).lower() == "angstrom" else 1.0
            xyz = [float(atom["x"]) * factor, float(atom["y"]) * factor, float(atom["z"]) * factor]
        else:
            continue
        out.append({
            "index": int(atom.get("index", idx)),
            "element": str(atom.get("element", "X")),
            "xyz_bohr": xyz,
        })
    return out


def audit_topology_completeness(
    aim_summary: Mapping[str, Any],
    *,
    atoms: Sequence[Mapping[str, Any]] | Mapping[str, Any] | None = None,
    expected_chi: int | None = 1,
    nna_threshold_bohr: float = 0.1,
    bpcp: Mapping[str, Any] | None = None,
    grad_tol: float = 1e-4,
    trace_tol: float = 1e-4,
    det_tol: float = 1e-4,
    virial_tol: float = 1e-4,
    energy_tol: float = 1e-4,
) -> dict[str, Any]:
    """Run Layer 1 + Layer 2 QTAIM audit on a parsed AIM summary.

    Automatically distinguishes genuine Non-Nuclear Attractors (NNAs) from
    missing critical points by matching ``(3,-3)`` attractors to nuclear
    coordinates while verifying the Poincare-Hopf invariant.
    """
    cps = list(aim_summary.get("critical_points") or [])
    counts = {
        "(3,-3)": sum(1 for cp in cps if cp.get("type") == "(3,-3)"),
        "(3,-1)": sum(1 for cp in cps if cp.get("type") == "(3,-1)"),
        "(3,+1)": sum(1 for cp in cps if cp.get("type") == "(3,+1)"),
        "(3,+3)": sum(1 for cp in cps if cp.get("type") == "(3,+3)"),
    }
    chi_obs = counts["(3,-3)"] - counts["(3,-1)"] + counts["(3,+1)"] - counts["(3,+3)"]
    poincare_hopf_ok = (expected_chi is None) or (chi_obs == expected_chi)

    atom_list = _extract_atoms_bohr(atoms)
    nuclear_attractors: list[dict[str, Any]] = []
    non_nuclear_attractors: list[dict[str, Any]] = []
    matched_atom_indices: set[int] = set()

    attractors = [cp for cp in cps if cp.get("type") == "(3,-3)"]
    if atom_list:
        for cp in attractors:
            pos = cp.get("coordinates_bohr")
            if isinstance(pos, Sequence) and len(pos) == 3 and all(_finite(v) for v in pos):
                nearest = min(
                    atom_list,
                    key=lambda a: math.dist(pos, a["xyz_bohr"]),
                )
                dist_bohr = math.dist(pos, nearest["xyz_bohr"])
                # In polar bonds (e.g. O-H, N-H, F-H), finite-basis H (3,-3) maxima
                # shift ~0.08-0.18 Bohr toward the electronegative partner; Multiwfn
                # explicitly records `corresponding_nucleus` vs `is_non_nuclear_attractor`.
                corr_nuc = cp.get("corresponding_nucleus")
                explicit_nna = bool(cp.get("is_non_nuclear_attractor"))
                if explicit_nna:
                    is_nuclear = False
                elif corr_nuc is not None and int(corr_nuc) == nearest["index"] and dist_bohr <= max(nna_threshold_bohr, 0.35):
                    is_nuclear = True
                else:
                    eff_tol = max(nna_threshold_bohr, 0.25) if nearest["element"] == "H" else nna_threshold_bohr
                    is_nuclear = dist_bohr <= eff_tol
                if is_nuclear:
                    matched_atom_indices.add(nearest["index"])
                    nuclear_attractors.append({
                        "cp_index": cp.get("index"),
                        "atom_index": nearest["index"],
                        "element": nearest["element"],
                        "distance_bohr": dist_bohr,
                    })
                else:
                    non_nuclear_attractors.append({
                        "cp_index": cp.get("index"),
                        "coordinates_bohr": list(pos),
                        "nearest_atom_index": nearest["index"],
                        "nearest_element": nearest["element"],
                        "distance_to_nearest_nucleus_bohr": dist_bohr,
                        "rho": cp.get("rho"),
                    })
            elif cp.get("is_non_nuclear_attractor"):
                non_nuclear_attractors.append({
                    "cp_index": cp.get("index"),
                    "coordinates_bohr": pos,
                    "rho": cp.get("rho"),
                })
    else:
        for cp in attractors:
            if cp.get("is_non_nuclear_attractor"):
                non_nuclear_attractors.append({
                    "cp_index": cp.get("index"),
                    "coordinates_bohr": cp.get("coordinates_bohr"),
                    "rho": cp.get("rho"),
                })
            elif cp.get("corresponding_nucleus") is not None:
                matched_atom_indices.add(int(cp["corresponding_nucleus"]))
                nuclear_attractors.append({
                    "cp_index": cp.get("index"),
                    "atom_index": int(cp["corresponding_nucleus"]),
                    "element": cp.get("corresponding_element"),
                })

    missing_nuclei = (
        [a["index"] for a in atom_list if a["index"] not in matched_atom_indices]
        if atom_list
        else []
    )

    # Layer 1 stationarity & curvature audit for every CP
    nna_cp_indices = {item["cp_index"] for item in non_nuclear_attractors}
    cp_audits = [
        audit_cp_stationarity(
            cp,
            grad_tol=grad_tol,
            trace_tol=trace_tol,
            det_tol=det_tol,
            virial_tol=virial_tol,
            energy_tol=energy_tol,
            is_nuclear_cusp=(cp.get("type") == "(3,-3)" and cp.get("index") not in nna_cp_indices),
        )
        for cp in cps
    ]
    stationarity_ok = all(item["ok"] for item in cp_audits)
    failed_cps = [item for item in cp_audits if not item["ok"]]

    # Bond-path enrichment from bpcp.txt if provided or embedded in summary
    bp_by_cp: dict[int, Mapping[str, Any]] = {}
    bp_source = bpcp.get("bond_paths") if isinstance(bpcp, Mapping) else aim_summary.get("bond_paths")
    if isinstance(bp_source, Sequence):
        for bp in bp_source:
            if isinstance(bp, Mapping) and bp.get("cp_index") is not None:
                bp_by_cp[int(bp["cp_index"])] = bp

    # Classify every (3,-1) BCP with Cremer-Kraka + ellipticity/curvature metadata
    bcp_classifications: list[dict[str, Any]] = []
    for cp in cps:
        if cp.get("type") != "(3,-1)":
            continue
        evals = cp.get("hessian_eigenvalues_au")
        lam_sorted = sorted(float(v) for v in evals) if (isinstance(evals, Sequence) and len(evals) == 3 and all(_finite(v) for v in evals)) else None
        ellipticity = cp.get("ellipticity")
        if ellipticity is None and lam_sorted is not None and abs(lam_sorted[1]) > 1e-15:
            ellipticity = lam_sorted[0] / lam_sorted[1] - 1.0
        bp_rec = bp_by_cp.get(int(cp["index"])) if cp.get("index") is not None else None
        bcp_classifications.append({
            "cp_index": cp.get("index"),
            "atom_pair": sorted(cp["atom_pair"]) if cp.get("atom_pair") else None,
            "rho": cp.get("rho"),
            "laplacian": cp.get("laplacian"),
            "G_au": cp.get("G_au"),
            "V_au": cp.get("V_au"),
            "H_au": cp.get("H_au"),
            "cremer_kraka": classify_cremer_kraka(cp.get("laplacian"), cp.get("H_au")),
            "lambda1_au": lam_sorted[0] if lam_sorted else None,
            "lambda2_au": lam_sorted[1] if lam_sorted else None,
            "lambda3_au": lam_sorted[2] if lam_sorted else None,
            "ellipticity": ellipticity,
            "eta_index": cp.get("eta_index"),
            "bond_path_length_bohr": bp_rec.get("path_length_bohr") if bp_rec else None,
            "straight_distance_bohr": bp_rec.get("straight_distance_bohr") if bp_rec else None,
            "bond_path_curvature": bp_rec.get("curvature") if bp_rec else None,
        })

    # Determine overall topological status
    has_nna = bool(non_nuclear_attractors)
    if not cps:
        status = "empty"
    elif not poincare_hopf_ok or missing_nuclei:
        status = "incomplete"
    elif not stationarity_ok:
        status = "stationarity_failed"
    elif has_nna:
        status = "complete_with_nna"
    else:
        status = "complete"

    return {
        "ok": status in {"complete", "complete_with_nna"},
        "status": status,
        "type_counts": counts,
        "poincare_hopf": {
            "chi_observed": chi_obs,
            "chi_expected": expected_chi,
            "ok": poincare_hopf_ok,
        },
        "atom_count": len(atom_list) if atom_list else None,
        "nuclear_attractors": nuclear_attractors,
        "non_nuclear_attractors": non_nuclear_attractors,
        "nna_count": len(non_nuclear_attractors),
        "missing_nuclei": missing_nuclei,
        "stationarity": {
            "ok": stationarity_ok,
            "total_cps": len(cp_audits),
            "passed_cps": len(cp_audits) - len(failed_cps),
            "failed_cps": failed_cps,
            "per_cp": cp_audits,
        },
        "bcps": bcp_classifications,
    }


# --------------------------------------------------------------------------- #
# Layer 3: Cross-coordinate molecular graph persistence & catastrophe tracker
# --------------------------------------------------------------------------- #
def _canonical_edge(
    atom_pair: Sequence[int],
    indices_1based: Sequence[int] | None,
) -> tuple[int, int]:
    """Map frame-local 1-based atom indices into canonical 1-based indices."""
    i, j = int(atom_pair[0]), int(atom_pair[1])
    if indices_1based is None:
        return (min(i, j), max(i, j))
    # indices_1based[canonical_0based] = frame_local_1based -> invert it
    inv = {local_idx: canon_idx for canon_idx, local_idx in enumerate(indices_1based, 1)}
    if i not in inv or j not in inv:
        raise ValueError(f"unmapped local endpoint in pair {(i, j)}")
    ci, cj = inv[i], inv[j]
    return (min(ci, cj), max(ci, cj))


def track_topology_series(
    frames: Sequence[Mapping[str, Any]],
    *,
    expected_chi: int | None = 1,
    ellipticity_spike_threshold: float = 1.0,
    lambda2_softening_threshold: float = -0.02,
    curvature_spike_threshold: float = 0.05,
) -> dict[str, Any]:
    """Track QTAIM molecular graphs, Cremer-Kraka regimes, and catastrophes along a coordinate.

    Each element of ``frames`` is a mapping with:
    - ``id`` (optional string)
    - ``coordinate`` (float: distance, angle, dihedral, or IRC ``s``)
    - ``aim_summary`` (parsed AIM summary dict with ``critical_points``)
    - ``atoms`` (optional nuclear coordinates / guardrails metadata)
    - ``indices_1based`` (optional correspondence permutation from :mod:`waveledger.correspondence`)
    - ``bpcp`` (optional parsed ``bpcp.txt`` dict)
    """
    if not frames:
        raise ValueError("frames must be non-empty")

    frame_graphs: list[dict[str, Any]] = []
    edge_trajectories: dict[tuple[int, int], list[dict[str, Any]]] = {}

    for idx, frame in enumerate(frames):
        fid = str(frame.get("id", f"frame_{idx}"))
        coord = frame.get("coordinate", float(idx))
        if not _finite(coord):
            raise ValueError(f"frame {fid!r} has non-finite coordinate")
        coord_f = float(coord)
        aim_summary = frame.get("aim_summary")
        if not isinstance(aim_summary, Mapping):
            raise ValueError(f"frame {fid!r} missing aim_summary")
        mapping = frame.get("indices_1based")
        if mapping is not None and (
            not isinstance(mapping, (list, tuple)) or not mapping
            or any(type(x) is not int for x in mapping)
            or set(mapping) != set(range(1, len(mapping) + 1))
            or (frame.get("atoms") is not None and len(mapping) != len(frame["atoms"]))
        ):
            raise ValueError(f"frame {fid!r}: indices_1based must be a complete 1-based permutation")
        audit = audit_topology_completeness(
            aim_summary,
            atoms=frame.get("atoms"),
            expected_chi=expected_chi,
            bpcp=frame.get("bpcp"),
        )
        edges: dict[tuple[int, int], dict[str, Any]] = {}
        unassigned_bcps: list[dict[str, Any]] = []
        for bcp in audit["bcps"]:
            pair = bcp.get("atom_pair")
            if not pair or len(pair) != 2:
                unassigned_bcps.append({
                    "cp_index": bcp.get("cp_index"),
                    "rho": bcp.get("rho"),
                    "laplacian": bcp.get("laplacian"),
                    "lambda2_au": bcp.get("lambda2_au"),
                    "ellipticity": bcp.get("ellipticity"),
                })
                continue
            edge = _canonical_edge(pair, mapping)
            if edge in edges:
                raise ValueError(
                    f"frame {fid!r}: multiple BCPs for canonical pair {edge}; "
                    "endpoint-only tracking cannot distinguish these paths"
                )
            edges[edge] = dict(bcp, canonical_pair=list(edge))
            edge_trajectories.setdefault(edge, []).append({
                "frame_index": idx,
                "id": fid,
                "coordinate": coord_f,
                "rho": bcp["rho"],
                "laplacian": bcp["laplacian"],
                "H_au": bcp["H_au"],
                "cremer_kraka": bcp["cremer_kraka"],
                "lambda2_au": bcp["lambda2_au"],
                "ellipticity": bcp["ellipticity"],
                "bond_path_curvature": bcp["bond_path_curvature"],
            })

        frame_graphs.append({
            "frame_index": idx,
            "id": fid,
            "coordinate": coord_f,
            "ok": audit["ok"],
            "status": audit["status"],
            "type_counts": audit["type_counts"],
            "chi_observed": audit["poincare_hopf"]["chi_observed"],
            "nna_count": audit["nna_count"],
            "unassigned_bcp_count": len(unassigned_bcps),
            "unassigned_bcps": unassigned_bcps,
            "edges": [list(e) for e in sorted(edges)],
            "_edge_map": edges,
        })

    catastrophes: list[dict[str, Any]] = []
    unassigned_bcp_events: list[dict[str, Any]] = []
    regime_transitions: list[dict[str, Any]] = []
    precursors: list[dict[str, Any]] = []

    for k in range(len(frame_graphs) - 1):
        prev = frame_graphs[k]
        curr = frame_graphs[k + 1]
        prev_edges = set(prev["_edge_map"])
        curr_edges = set(curr["_edge_map"])
        born = sorted(curr_edges - prev_edges)
        annihilated = sorted(prev_edges - curr_edges)

        d_bcp = curr["type_counts"]["(3,-1)"] - prev["type_counts"]["(3,-1)"]
        d_rcp = curr["type_counts"]["(3,+1)"] - prev["type_counts"]["(3,+1)"]
        d_ccp = curr["type_counts"]["(3,+3)"] - prev["type_counts"]["(3,+3)"]
        d_chi = curr["chi_observed"] - prev["chi_observed"]
        d_unassigned = curr["unassigned_bcp_count"] - prev["unassigned_bcp_count"]

        if born or annihilated or d_rcp != 0 or d_ccp != 0:
            # If total CP counts did not change (d_bcp == d_rcp == d_ccp == d_chi == 0)
            # and the edge-set change is accounted for solely by unassigned BCP endpoints
            # (upstream bond-path tracer dropped a near-catastrophe BCP), record an
            # explicit endpoint-assignment diagnostic instead of a spurious catastrophe.
            if (
                d_bcp == 0
                and d_rcp == 0
                and d_ccp == 0
                and d_chi == 0
                and d_unassigned != 0
                and (len(born) - len(annihilated)) == -d_unassigned
            ):
                unassigned_bcp_events.append({
                    "interval_frames": [k, k + 1],
                    "interval_ids": [prev["id"], curr["id"]],
                    "coordinate_interval": [prev["coordinate"], curr["coordinate"]],
                    "unassigned_counts": [prev["unassigned_bcp_count"], curr["unassigned_bcp_count"]],
                    "missing_assigned_pairs": [list(e) for e in annihilated],
                    "reappeared_assigned_pairs": [list(e) for e in born],
                })
            else:
                if d_chi != 0:
                    mechanism = "poincare_hopf_violation"
                elif (
                    (d_bcp == d_rcp and d_bcp != 0 and d_ccp == 0)
                    or (d_rcp == d_ccp and d_rcp != 0 and d_bcp == 0)
                ):
                    mechanism = "fold_catastrophe"
                elif born and annihilated and d_bcp == 0 and d_rcp == 0:
                    # Check if born and annihilated edges share an atom (classic Conflict switch)
                    born_atoms = {a for e in born for a in e}
                    ann_atoms = {a for e in annihilated for a in e}
                    mechanism = "conflict_catastrophe" if (born_atoms & ann_atoms) else "topological_rearrangement"
                else:
                    mechanism = "topological_transition"

                catastrophes.append({
                    "interval_frames": [k, k + 1],
                    "interval_ids": [prev["id"], curr["id"]],
                    "coordinate_interval": [prev["coordinate"], curr["coordinate"]],
                    "mechanism": mechanism,
                    "bcp_born": [list(e) for e in born],
                    "bcp_annihilated": [list(e) for e in annihilated],
                    "delta_counts": {
                        "(3,-1)": d_bcp,
                        "(3,+1)": d_rcp,
                        "(3,+3)": d_ccp,
                    },
                    "delta_chi": d_chi,
                })

        # Cremer-Kraka bonding regime transitions on persistent edges
        for edge in sorted(prev_edges & curr_edges):
            r_prev = prev["_edge_map"][edge]["cremer_kraka"]
            r_curr = curr["_edge_map"][edge]["cremer_kraka"]
            if r_prev != r_curr and "unknown" not in (r_prev, r_curr):
                regime_transitions.append({
                    "pair": list(edge),
                    "interval_frames": [k, k + 1],
                    "interval_ids": [prev["id"], curr["id"]],
                    "coordinate_interval": [prev["coordinate"], curr["coordinate"]],
                    "from_regime": r_prev,
                    "to_regime": r_curr,
                })

    # Precursor detection across edge trajectories
    for edge, traj in sorted(edge_trajectories.items()):
        for pt in traj:
            lam2 = pt.get("lambda2_au")
            ell = pt.get("ellipticity")
            curv = pt.get("bond_path_curvature")
            flags: list[str] = []
            if _finite(lam2) and lam2 < 0.0 and lam2 >= lambda2_softening_threshold:
                flags.append("lambda2_softening")
            if _finite(ell) and ell >= ellipticity_spike_threshold:
                flags.append("ellipticity_spike")
            if _finite(curv) and curv >= curvature_spike_threshold:
                flags.append("bond_path_curvature_spike")
            if flags:
                precursors.append({
                    "pair": list(edge),
                    "frame_index": pt["frame_index"],
                    "id": pt["id"],
                    "coordinate": pt["coordinate"],
                    "signals": flags,
                    "lambda2_au": lam2,
                    "ellipticity": ell,
                    "bond_path_curvature": curv,
                })

    # Strip internal _edge_map before returning JSON-safe dict
    public_frames = [{k: v for k, v in fg.items() if k != "_edge_map"} for fg in frame_graphs]
    persistent_edges = sorted(
        set.intersection(*(set(fg["_edge_map"]) for fg in frame_graphs))
    ) if frame_graphs else []

    return {
        "ok": all(fg["ok"] for fg in public_frames),
        "frame_count": len(public_frames),
        "frames": public_frames,
        "persistent_edges": [list(e) for e in persistent_edges],
        "catastrophes": catastrophes,
        "catastrophe_count": len(catastrophes),
        "unassigned_bcp_events": unassigned_bcp_events,
        "cremer_kraka_transitions": regime_transitions,
        "precursors": precursors,
        "edge_trajectories": {
            f"{e[0]}-{e[1]}": traj for e, traj in sorted(edge_trajectories.items())
        },
    }


def audit_manifest_topology(
    manifest_path: str | Path,
    *,
    expected_chi: int | None = 1,
    nna_threshold_bohr: float = 0.1,
) -> dict[str, Any]:
    """Convenience helper: load an AIM manifest (and sibling bpcp.txt if any) and run Layer 1+2 audit."""
    import json
    from .parsers import parse_bpcp

    p = Path(manifest_path).expanduser().resolve()
    manifest = json.loads(p.read_text(encoding="utf-8"))
    if (manifest.get("task") or {}).get("analysis") != "aim":
        raise ValueError("topology audit requires an AIM manifest")
    summary = (manifest.get("result") or {}).get("summary") or {}
    atoms = (manifest.get("input") or {}).get("metadata")
    bpcp = None
    workdir = (manifest.get("raw_output_paths") or {}).get("workdir")
    if workdir:
        bpcp_file = Path(workdir) / "bpcp.txt"
        if bpcp_file.is_file():
            bpcp = parse_bpcp(bpcp_file.read_text(encoding="utf-8", errors="replace"))
    report = audit_topology_completeness(
        summary,
        atoms=atoms,
        expected_chi=expected_chi,
        nna_threshold_bohr=nna_threshold_bohr,
        bpcp=bpcp,
    )
    report["manifest_path"] = str(p)
    return report
