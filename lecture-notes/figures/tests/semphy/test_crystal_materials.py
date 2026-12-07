from __future__ import annotations

from collections.abc import Callable
from pathlib import Path

import numpy as np
import pytest
from semphy import crystal_materials


@pytest.mark.parametrize(
    ("recipe", "filename"),
    [
        (
            crystal_materials.crystal_coordination,
            "foundation-tetrahedral-crystals.pdf",
        ),
        (
            crystal_materials.silicon_gaas_band_edges,
            "dos-real-semiconductor-extrema.pdf",
        ),
    ],
)
def test_recipe_writes_a_nonempty_pdf(
    recipe: Callable[[], None],
    filename: str,
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    monkeypatch.setattr(crystal_materials, "FIGURE_DIR", tmp_path)

    recipe()

    output = tmp_path / filename
    assert output.is_file()
    assert output.stat().st_size > 1_000


def test_tetrahedral_neighbors_have_correct_distance_and_angle() -> None:
    lattice_constant = 0.5431
    neighbors = crystal_materials.tetrahedral_neighbor_vectors(lattice_constant)
    lengths = np.linalg.norm(neighbors, axis=1)

    np.testing.assert_allclose(lengths, np.sqrt(3.0) * lattice_constant / 4.0)
    unit_vectors = neighbors / lengths[:, None]
    pairwise_cosines = unit_vectors @ unit_vectors.T
    off_diagonal = pairwise_cosines[~np.eye(4, dtype=bool)]
    np.testing.assert_allclose(off_diagonal, -1.0 / 3.0)
    np.testing.assert_allclose(neighbors.sum(axis=0), 0.0, atol=1.0e-15)


def test_reciprocal_basis_satisfies_duality() -> None:
    lattice_constant = 0.5431
    direct = 0.5 * lattice_constant * np.array(
        [
            [0.0, 1.0, 1.0],
            [1.0, 0.0, 1.0],
            [1.0, 1.0, 0.0],
        ]
    )

    reciprocal = crystal_materials.reciprocal_basis(direct)

    np.testing.assert_allclose(
        direct @ reciprocal.T,
        2.0 * np.pi * np.eye(3),
        atol=1.0e-14,
    )


def test_local_parabola_has_edge_minimum_and_expected_curvature() -> None:
    minimum = 9.4
    edge = 1.12
    mass_ratio = 0.916
    step = 1.0e-3
    wave_vectors = np.array([minimum - step, minimum, minimum + step])

    energy = crystal_materials.local_parabolic_energy_ev(
        wave_vectors,
        minimum,
        edge,
        mass_ratio,
    )
    second_derivative = (energy[0] - 2.0 * energy[1] + energy[2]) / step**2

    assert energy[1] == pytest.approx(edge)
    assert energy[0] == pytest.approx(energy[2])
    assert second_derivative == pytest.approx(
        2.0 * crystal_materials.HBAR2_OVER_2M0_EV_NM2 / mass_ratio
    )


@pytest.mark.parametrize(
    ("call", "message"),
    [
        (lambda: crystal_materials.tetrahedral_neighbor_vectors(0.0), "positive"),
        (
            lambda: crystal_materials.reciprocal_basis(np.zeros((3, 3))),
            "nonsingular",
        ),
        (
            lambda: crystal_materials.local_parabolic_energy_ev(0.0, 0.0, 0.0, 0.0),
            "positive",
        ),
    ],
)
def test_invalid_inputs_are_rejected(call: Callable[[], object], message: str) -> None:
    with pytest.raises(ValueError, match=message):
        call()
