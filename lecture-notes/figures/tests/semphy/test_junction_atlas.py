"""Artifact and physical-invariant checks for the junction figure atlas."""

import numpy as np
import pytest

from semphy.junction_atlas import (
    charge_control_recovery,
    graded_junction_profile,
    radial_curvature_breakdown_ratios,
)
from semphy.junctions import EPSILON_0, FIGURE_DIR


ATLAS_FILES = (
    "junction-atlas-formation.pdf",
    "junction-atlas-doping-bias.pdf",
    "junction-atlas-graded.pdf",
    "junction-atlas-capacitance-construction.pdf",
    "junction-atlas-injection.pdf",
    "junction-atlas-diode-characteristics.pdf",
    "junction-atlas-temperature-characteristics.pdf",
    "junction-atlas-small-signal.pdf",
    "junction-atlas-switching.pdf",
    "junction-atlas-breakdown-mechanisms.pdf",
    "junction-atlas-breakdown-design.pdf",
    "junction-atlas-curvature.pdf",
    "junction-atlas-heterojunction.pdf",
)


def test_chapter_three_atlas_contains_every_figure_plate() -> None:
    """Every calculated plate referenced by Chapters 16--20 exists."""
    missing = [name for name in ATLAS_FILES if not (FIGURE_DIR / name).is_file()]
    assert missing == []
    assert all((FIGURE_DIR / name).stat().st_size > 5_000 for name in ATLAS_FILES)


def test_graded_profile_satisfies_charge_poisson_and_voltage_invariants() -> None:
    """The graded-junction plate is neutral and obeys Poisson integration."""
    permittivity = 11.7 * EPSILON_0
    result = graded_junction_profile(1.0e28, 1.0e16, 300.0, permittivity)
    position = np.asarray(result["position_m"])
    charge = np.asarray(result["charge_c_m3"])
    field = np.asarray(result["field_v_m"])
    potential = np.asarray(result["potential_v"])

    charge_scale = np.trapezoid(np.abs(charge), position)
    assert abs(np.trapezoid(charge, position)) / charge_scale < 1.0e-14
    assert charge == pytest.approx(-charge[::-1], rel=1.0e-13, abs=1.0e-12)
    assert field == pytest.approx(field[::-1], rel=1.0e-13, abs=1.0e-8)
    assert field[[0, -1]] == pytest.approx([0.0, 0.0], abs=1.0e-8)
    assert potential[0] == pytest.approx(0.0, abs=1.0e-14)
    assert potential[-1] == pytest.approx(result["built_in_v"], rel=1.0e-13)

    gauss_residual = (
        np.gradient(field, position, edge_order=2) - charge / permittivity
    )
    relative_residual = np.linalg.norm(gauss_residual) / np.linalg.norm(
        charge / permittivity
    )
    assert relative_residual < 1.0e-11


def test_charge_control_recovery_is_continuous_and_reaches_zero_charge() -> None:
    """Stored charge is continuous and vanishes at the analytic storage time."""
    forward_current = 100.0
    reverse_current = 200.0
    lifetime = 2.0e-6
    expected_storage_time = lifetime * np.log1p(forward_current / reverse_current)
    time = np.array(
        [
            -1.0e-6,
            0.0,
            0.5 * expected_storage_time,
            expected_storage_time,
            1.01 * expected_storage_time,
        ]
    )
    result = charge_control_recovery(
        forward_current,
        reverse_current,
        lifetime,
        time,
    )
    charge = np.asarray(result["stored_charge_c_m2"])
    current = np.asarray(result["current_a_m2"])

    assert result["storage_time_s"] == pytest.approx(expected_storage_time)
    assert charge[0] == pytest.approx(result["initial_charge_c_m2"])
    assert charge[1] == pytest.approx(result["initial_charge_c_m2"])
    assert np.all(np.diff(charge) <= 0.0)
    assert charge[-2:] == pytest.approx([0.0, 0.0], abs=1.0e-18)
    assert current == pytest.approx(
        [forward_current, -reverse_current, -reverse_current, -reverse_current, 0.0]
    )

    stronger_reverse = charge_control_recovery(
        forward_current,
        2.0 * reverse_current,
        lifetime,
        time,
    )
    assert stronger_reverse["storage_time_s"] < result["storage_time_s"]


def test_radial_curvature_converges_to_planar_breakdown_limit() -> None:
    """Curvature lowers breakdown and disappears as junction radius grows."""
    radius_ratio = np.logspace(-1.0, 2.0, 40)
    result = radial_curvature_breakdown_ratios(
        radius_ratio,
        1.0e21,
        11.7 * EPSILON_0,
        3.0e7,
    )
    cylindrical = np.asarray(result["cylindrical_ratio"])
    spherical = np.asarray(result["spherical_ratio"])

    assert np.all((0.0 < spherical) & (spherical < cylindrical))
    assert np.all(cylindrical < 1.0)
    assert np.all(np.diff(cylindrical) > 0.0)
    assert np.all(np.diff(spherical) > 0.0)
    assert cylindrical[-1] > 0.99
    assert spherical[-1] > 0.98
