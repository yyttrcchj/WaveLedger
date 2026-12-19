"""Dedicated unit tests for runner._esp_start_plan (v0.4.0 bug fix)."""
from __future__ import annotations

import pytest

from waveledger import runner


def _responses(isovalue: float = 0.001, spacing: float = 0.25,
               export_surface: bool = True, export_pqr: bool = True) -> list[str]:
    plan = runner._esp_start_plan(isovalue, spacing, export_surface, export_pqr)
    return [resp for _, resp in plan]


def test_esp_default_plan_unchanged():
    assert _responses(0.001, 0.25, True, True) == ["12", "0", "1", "2", "8", "-1", "-1", "q"]


def test_esp_nondefault_spacing_only_sends_single_zero_after_setting_spacing():
    plan = runner._esp_start_plan(0.001, 0.15, True, True)
    resp = [r for _, r in plan]
    assert resp == ["12", "3", "0.15", "0", "1", "2", "8", "-1", "-1", "q"]
    assert resp.count("0") == 1
    assert resp.index("0.15") < resp.index("0")


def test_esp_nondefault_isovalue_only_sends_single_zero_after_setting_isovalue():
    plan = runner._esp_start_plan(0.002, 0.25, True, True)
    resp = [r for _, r in plan]
    assert resp == ["12", "1", "1", "0.002", "0", "1", "2", "8", "-1", "-1", "q"]
    assert resp.count("0") == 1
    assert resp.index("0.002") < resp.index("0")


def test_esp_both_nondefault_sets_both_before_single_zero():
    plan = runner._esp_start_plan(0.002, 0.15, True, True)
    resp = [r for _, r in plan]
    assert resp == ["12", "1", "1", "0.002", "3", "0.15", "0", "1", "2", "8", "-1", "-1", "q"]
    assert resp.count("0") == 1
    assert resp.index("0.002") < resp.index("0.15") < resp.index("0")


@pytest.mark.parametrize("export_surface,export_pqr", [
    (True, True),
    (True, False),
    (False, True),
    (False, False),
])
@pytest.mark.parametrize("isovalue,spacing", [
    (0.001, 0.25),
    (0.001, 0.2),
    (0.005, 0.25),
    (0.005, 0.2),
])
def test_esp_all_combinations_launch_exactly_once(isovalue, spacing, export_surface, export_pqr):
    plan = runner._plan("esp", {
        "surface_isovalue": isovalue,
        "grid_spacing_bohr": spacing,
        "export_surface": export_surface,
        "export_pqr": export_pqr,
    })
    resp = [r for _, r in plan]
    assert resp[0] == "12"
    assert resp[-1] == "q"
    assert resp.count("0") == 1
    zero_idx = resp.index("0")
    if isovalue != 0.001:
        assert f"{isovalue:g}" in resp[:zero_idx]
    if spacing != 0.25:
        assert f"{spacing:g}" in resp[:zero_idx]
