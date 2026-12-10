from __future__ import annotations

from collections.abc import Callable
from pathlib import Path

import numpy as np
import pytest
from semphy import scattering_transport


def test_monatomic_chain_has_acoustic_and_zone_edge_limits() -> None:
    spacing = 0.5431e-9
    sound_velocity = 8430.0
    small_wave_vector = 1.0e4
    zone_edge = np.pi / spacing

    frequency = scattering_transport.monatomic_chain_frequency(
        np.array([0.0, small_wave_vector, zone_edge]),
        spacing,
        sound_velocity,
    )

    assert frequency[0] == pytest.approx(0.0)
    assert frequency[1] / small_wave_vector == pytest.approx(sound_velocity, rel=1.0e-10)
    assert frequency[2] == pytest.approx(2.0 * sound_velocity / spacing)


def test_bose_factors_obey_absorption_emission_detailed_balance() -> None:
    phonon_energy_ev = 0.060
    temperature = 300.0
    absorption, emission = scattering_transport.phonon_transition_rates(
        phonon_energy_ev,
        temperature,
        4.0e12,
    )
    boltzmann_ratio = np.exp(
        -phonon_energy_ev
        * scattering_transport.Q
        / (scattering_transport.K_B * temperature)
    )

    assert absorption / emission == pytest.approx(boltzmann_ratio)
    assert emission > absorption > 0.0


def test_two_level_collision_operator_annihilates_equilibrium() -> None:
    phonon_energy_ev = 0.060
    temperature = 300.0
    populations = scattering_transport.two_level_boltzmann_populations(
        phonon_energy_ev,
        temperature,
    )
    upward, downward = scattering_transport.phonon_transition_rates(
        phonon_energy_ev,
        temperature,
        2.0e12,
    )

    residual = scattering_transport.two_level_collision_rhs(
        populations,
        upward,
        downward,
    )

    np.testing.assert_allclose(residual, 0.0, atol=1.0e-6)
    assert residual.sum() == pytest.approx(0.0)


@pytest.mark.parametrize("exponent", [-0.5, 0.0, 1.5])
def test_numerical_mobility_matches_power_law_integral(exponent: float) -> None:
    temperature = 300.0
    thermal_time = 0.20e-12
    effective_mass = 0.26 * scattering_transport.M_0
    reduced_energy = np.geomspace(1.0e-6, 40.0, 200_000)
    energy = reduced_energy * scattering_transport.K_B * temperature
    relaxation = scattering_transport.power_law_relaxation_time(
        energy,
        temperature,
        thermal_time,
        exponent,
    )

    numerical = scattering_transport.parabolic_band_mobility(
        energy,
        relaxation,
        effective_mass,
        temperature,
    )
    analytic = scattering_transport.analytic_power_law_mobility(
        thermal_time,
        effective_mass,
        exponent,
    )

    assert numerical == pytest.approx(analytic, rel=2.0e-6)


def test_hall_factors_recover_standard_limits() -> None:
    acoustic = scattering_transport.hall_scattering_factor(-0.5)
    constant_time = scattering_transport.hall_scattering_factor(0.0)
    ionized_impurity = scattering_transport.hall_scattering_factor(1.5)

    assert acoustic == pytest.approx(3.0 * np.pi / 8.0)
    assert constant_time == pytest.approx(1.0)
    assert ionized_impurity == pytest.approx(315.0 * np.pi / 512.0)


def test_figure_recipe_writes_nonempty_pdf(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    monkeypatch.setattr(scattering_transport, "FIGURE_DIR", tmp_path)

    scattering_transport.phonon_scattering_boltzmann_figure()

    output = tmp_path / "transport-phonon-boltzmann-controls.pdf"
    assert output.is_file()
    assert output.stat().st_size > 1_000


@pytest.mark.parametrize(
    ("call", "message"),
    [
        (
            lambda: scattering_transport.monatomic_chain_frequency(0.0, 0.0, 1.0),
            "positive",
        ),
        (lambda: scattering_transport.bose_occupation(0.0, 300.0), "positive"),
        (
            lambda: scattering_transport.two_level_collision_rhs(
                np.array([1.0, -0.1]),
                1.0,
                1.0,
            ),
            "nonnegative",
        ),
        (
            lambda: scattering_transport.hall_scattering_factor(-1.25),
            "exceed",
        ),
    ],
)
def test_invalid_inputs_are_rejected(
    call: Callable[[], object],
    message: str,
) -> None:
    with pytest.raises(ValueError, match=message):
        call()
