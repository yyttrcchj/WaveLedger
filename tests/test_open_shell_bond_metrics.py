"""Unit tests for open-shell 4-matrix bond_metrics parsing (v0.4.0 bug fix)."""
from __future__ import annotations

import pytest

from waveledger import bond_metrics as bm


def _format_block(n: int, title: str, scale: float) -> str:
    lines = [f" *********** {title} ***********"]
    for start in range(1, n + 1, 5):
        stop = min(n, start + 4)
        lines.append("      " + "".join(f"{j:8d}      " for j in range(start, stop + 1)))
        for i in range(1, n + 1):
            vals = []
            for j in range(start, stop + 1):
                if i == j:
                    row_sum = sum(scale * (i + k) / 100.0 for k in range(1, n + 1) if k != i)
                    vals.append(row_sum)
                else:
                    vals.append(scale * (i + j) / 100.0)
            lines.append(f"{i:6d}" + "".join(f"{v:14.8f}" for v in vals))
    return "\n".join(lines)


def _open_shell_bndmat(n: int) -> str:
    header = " Note: The diagonal elements are the sum of corresponding row elements\n"
    blocks = [
        _format_block(n, "Bond order matrix for alpha electrons", 0.6),
        _format_block(n, "Bond order matrix for beta electrons", 0.4),
        _format_block(n, "Bond order matrix for all electrons", 1.0),
        _format_block(n, "Bond order matrix from mixed density", 1.05),
    ]
    return header + "\n".join(blocks) + "\n"


def test_open_shell_4_matrix_returns_total_never_alpha():
    text = _open_shell_bndmat(7)  # 7 atoms => 2 Gaussian 5-column frames per block!
    total = bm.parse_bond_matrix(text, 7, "Bond order matrix")
    assert len(total) == 21
    # Pair (1, 2): alpha=0.018, beta=0.012, total=0.030, mixed=0.0315
    assert total[(1, 2)] == pytest.approx(0.030, abs=1e-8)
    assert total[(6, 7)] == pytest.approx(0.130, abs=1e-8)

    structured = bm.parse_bond_matrix_structured(text, 7, "Bond order matrix")
    assert structured["is_open_shell"] is True
    assert set(structured["blocks"]) == {"alpha", "beta", "total", "mixed_density"}
    assert structured["blocks"]["alpha"][(1, 2)] == pytest.approx(0.018, abs=1e-8)
    assert structured["blocks"]["beta"][(1, 2)] == pytest.approx(0.012, abs=1e-8)
    assert structured["blocks"]["total"][(1, 2)] == pytest.approx(0.030, abs=1e-8)
    assert structured["blocks"]["mixed_density"][(1, 2)] == pytest.approx(0.0315, abs=1e-8)
    assert structured["total"] == structured["blocks"]["total"]
    # Verify alpha + beta == total everywhere
    for pair in total:
        assert structured["blocks"]["alpha"][pair] + structured["blocks"]["beta"][pair] == pytest.approx(
            structured["blocks"]["total"][pair], abs=1e-7
        )


def test_open_shell_missing_all_electrons_fails_closed():
    # Must NEVER silently return alpha matrix as total!
    broken = "\n".join([
        _format_block(3, "Bond order matrix for alpha electrons", 0.6),
        _format_block(3, "Bond order matrix for beta electrons", 0.4),
    ])
    with pytest.raises(ValueError, match="for all electrons"):
        bm.parse_bond_matrix(broken, 3, "Bond order matrix")


def test_open_shell_missing_beta_fails_closed():
    broken = "\n".join([
        _format_block(3, "Bond order matrix for alpha electrons", 0.6),
        _format_block(3, "Bond order matrix for all electrons", 1.0),
    ])
    with pytest.raises(ValueError, match="alpha or beta"):
        bm.parse_bond_matrix(broken, 3, "Bond order matrix")


def test_closed_shell_and_lbo_single_block_structured():
    closed = _format_block(6, "Bond order matrix", 1.0)
    st_closed = bm.parse_bond_matrix_structured(closed, 6, "Bond order matrix")
    assert st_closed["is_open_shell"] is False
    assert set(st_closed["blocks"]) == {"total"}
    assert st_closed["total"][(1, 6)] == pytest.approx(0.07, abs=1e-8)

    lbo = _format_block(6, "Laplacian bond order matrix", 0.9)
    st_lbo = bm.parse_bond_matrix_structured(lbo, 6, "Laplacian bond order matrix")
    assert st_lbo["is_open_shell"] is False
    assert set(st_lbo["blocks"]) == {"total"}
    assert st_lbo["total"][(1, 6)] == pytest.approx(0.063, abs=1e-8)
