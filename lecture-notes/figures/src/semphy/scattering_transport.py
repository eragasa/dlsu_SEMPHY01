"""Reduced phonon, collision, and Boltzmann-transport calculations.

This module provides the equation-driven controls behind the microscopic
scattering extension of Chapter 12.  It deliberately separates a reduced
harmonic-chain phonon model, exact Bose absorption/emission balance, and the
energy averages of an isotropic nondegenerate parabolic band.  It does not
claim a first-principles phonon spectrum or full-band mobility calculation.
"""

from __future__ import annotations

from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
from scipy.special import gamma

FIGURE_DIR = Path(__file__).resolve().parents[2]

Q = 1.602_176_634e-19
K_B = 1.380_649e-23
HBAR = 1.054_571_817e-34
M_0 = 9.109_383_7139e-31

mpl.rcParams.update(
    {
        "font.size": 9,
        "axes.labelsize": 9,
        "axes.titlesize": 10,
        "legend.fontsize": 8,
        "figure.dpi": 140,
        "savefig.bbox": "tight",
        "savefig.pad_inches": 0.04,
        "pdf.fonttype": 42,
    }
)

METADATA = {
    "Creator": "SEMPHY01 deterministic scattering-transport figure generator",
    "Producer": "Matplotlib",
    "CreationDate": None,
    "ModDate": None,
}


def save(figure: plt.Figure, name: str) -> None:
    """Write and close a deterministic PDF under the shared figure directory."""
    figure.savefig(FIGURE_DIR / name, metadata=METADATA)
    plt.close(figure)


def monatomic_chain_frequency(
    wave_vector_m_inverse: np.ndarray | float,
    spacing_m: float,
    sound_velocity_m_s: float,
) -> np.ndarray:
    """Return the harmonic monatomic-chain acoustic angular frequency.

    The nearest-neighbor spring constant is eliminated in favor of the
    long-wavelength sound velocity, giving
    ``omega(q) = 2 v_s / a * abs(sin(q a / 2))``.
    """
    if spacing_m <= 0.0 or sound_velocity_m_s <= 0.0:
        raise ValueError("spacing and sound velocity must be positive")
    wave_vector = np.asarray(wave_vector_m_inverse, dtype=float)
    return (
        2.0
        * sound_velocity_m_s
        / spacing_m
        * np.abs(np.sin(0.5 * wave_vector * spacing_m))
    )


def bose_occupation(phonon_energy_ev: np.ndarray | float, temperature_k: float) -> np.ndarray:
    """Return the Bose--Einstein occupation for positive phonon energy."""
    energy = np.asarray(phonon_energy_ev, dtype=float)
    if np.any(energy <= 0.0) or temperature_k <= 0.0:
        raise ValueError("phonon energy and temperature must be positive")
    exponent = energy * Q / (K_B * temperature_k)
    return 1.0 / np.expm1(exponent)


def phonon_transition_rates(
    phonon_energy_ev: float,
    temperature_k: float,
    base_rate_s_inverse: float,
) -> tuple[float, float]:
    """Return absorption and emission rates for one phonon mode.

    The common matrix-element and density-of-final-states factor is represented
    by ``base_rate_s_inverse``.  Absorption is proportional to ``N`` and
    emission to ``N + 1``.
    """
    if base_rate_s_inverse <= 0.0:
        raise ValueError("base rate must be positive")
    occupation = float(bose_occupation(phonon_energy_ev, temperature_k))
    return base_rate_s_inverse * occupation, base_rate_s_inverse * (occupation + 1.0)


def two_level_boltzmann_populations(
    energy_separation_ev: float,
    temperature_k: float,
) -> np.ndarray:
    """Return normalized nondegenerate populations for levels ``0`` and ``Delta E``."""
    if energy_separation_ev <= 0.0 or temperature_k <= 0.0:
        raise ValueError("energy separation and temperature must be positive")
    ratio = np.exp(-energy_separation_ev * Q / (K_B * temperature_k))
    return np.array([1.0, ratio]) / (1.0 + ratio)


def two_level_collision_rhs(
    populations: np.ndarray,
    upward_rate_s_inverse: float,
    downward_rate_s_inverse: float,
) -> np.ndarray:
    """Evaluate the population-conserving two-level collision operator."""
    population = np.asarray(populations, dtype=float)
    if population.shape != (2,) or np.any(population < 0.0):
        raise ValueError("populations must be a nonnegative length-two array")
    if upward_rate_s_inverse < 0.0 or downward_rate_s_inverse < 0.0:
        raise ValueError("transition rates must be nonnegative")
    transfer = upward_rate_s_inverse * population[0] - downward_rate_s_inverse * population[1]
    return np.array([-transfer, transfer])


def power_law_relaxation_time(
    energy_j: np.ndarray | float,
    temperature_k: float,
    thermal_relaxation_time_s: float,
    exponent: float,
) -> np.ndarray:
    """Return ``tau(E) = tau(k_B T) [E/(k_B T)]**exponent``."""
    energy = np.asarray(energy_j, dtype=float)
    if np.any(energy <= 0.0) or temperature_k <= 0.0:
        raise ValueError("energy and temperature must be positive")
    if thermal_relaxation_time_s <= 0.0:
        raise ValueError("thermal relaxation time must be positive")
    return thermal_relaxation_time_s * (energy / (K_B * temperature_k)) ** exponent


def parabolic_band_mobility(
    energy_j: np.ndarray,
    relaxation_time_s: np.ndarray,
    effective_mass_kg: float,
    temperature_k: float,
) -> float:
    """Numerically evaluate the nondegenerate 3D parabolic-band mobility.

    Density-of-states constants cancel between numerator and carrier density,
    leaving
    ``mu = 2q/(3 m kT) * integral(E^(3/2) tau exp(-E/kT)) /
    integral(E^(1/2) exp(-E/kT))``.
    """
    energy = np.asarray(energy_j, dtype=float)
    relaxation = np.asarray(relaxation_time_s, dtype=float)
    if energy.ndim != 1 or relaxation.shape != energy.shape or energy.size < 3:
        raise ValueError("energy and relaxation time must be equal one-dimensional arrays")
    if np.any(energy <= 0.0) or np.any(np.diff(energy) <= 0.0):
        raise ValueError("energy grid must be positive and strictly increasing")
    if np.any(relaxation <= 0.0) or effective_mass_kg <= 0.0 or temperature_k <= 0.0:
        raise ValueError("relaxation time, mass, and temperature must be positive")
    boltzmann = np.exp(-energy / (K_B * temperature_k))
    numerator = np.trapezoid(energy**1.5 * relaxation * boltzmann, energy)
    denominator = np.trapezoid(energy**0.5 * boltzmann, energy)
    return float(
        2.0
        * Q
        * numerator
        / (3.0 * effective_mass_kg * K_B * temperature_k * denominator)
    )


def analytic_power_law_mobility(
    thermal_relaxation_time_s: float,
    effective_mass_kg: float,
    exponent: float,
) -> float:
    """Return the analytic mobility for ``tau(E) = tau(kT) (E/kT)^r``."""
    if thermal_relaxation_time_s <= 0.0 or effective_mass_kg <= 0.0:
        raise ValueError("relaxation time and mass must be positive")
    if exponent <= -2.5:
        raise ValueError("exponent must exceed -5/2 for a finite mobility")
    factor = 2.0 * gamma(exponent + 2.5) / (3.0 * gamma(1.5))
    return float(Q * thermal_relaxation_time_s * factor / effective_mass_kg)


def hall_scattering_factor(exponent: np.ndarray | float) -> np.ndarray:
    """Return the nondegenerate parabolic-band Hall factor for ``tau propto E^r``."""
    value = np.asarray(exponent, dtype=float)
    if np.any(value <= -1.25):
        raise ValueError("exponent must exceed -5/4 for a finite Hall factor")
    return gamma(2.5) * gamma(2.5 + 2.0 * value) / gamma(2.5 + value) ** 2


def phonon_scattering_boltzmann_figure() -> None:
    """Plot harmonic, detailed-balance, mobility, and Hall-factor controls."""
    silicon_spacing_m = 0.5431e-9
    longitudinal_sound_velocity_m_s = 8430.0
    phonon_energy_ev = 0.060
    reference_temperature_k = 300.0

    fig, axes = plt.subplots(2, 2, figsize=(9.0, 6.5), layout="constrained")

    reduced_wave_vector = np.linspace(0.0, 1.0, 600)
    wave_vector = reduced_wave_vector * np.pi / silicon_spacing_m
    omega = monatomic_chain_frequency(
        wave_vector,
        silicon_spacing_m,
        longitudinal_sound_velocity_m_s,
    )
    energy_mev = HBAR * omega / Q * 1.0e3
    continuum_mev = HBAR * longitudinal_sound_velocity_m_s * wave_vector / Q * 1.0e3
    axes[0, 0].plot(reduced_wave_vector, energy_mev, lw=2.0, label="harmonic chain")
    axes[0, 0].plot(reduced_wave_vector, continuum_mev, ls="--", lw=1.3, label=r"$\hbar v_s q$")
    axes[0, 0].set(
        xlabel=r"reduced wave vector $qa/\pi$",
        ylabel="phonon energy (meV)",
        title=(
            rf"acoustic control: $a={silicon_spacing_m*1e9:.4f}$ nm, "
            rf"$v_s={longitudinal_sound_velocity_m_s/1e3:.2f}$ km/s"
        ),
    )
    axes[0, 0].legend(frameon=False)

    temperature = np.linspace(50.0, 800.0, 500)
    occupation = np.array([bose_occupation(phonon_energy_ev, value) for value in temperature])
    axes[0, 1].semilogy(temperature, occupation, lw=2.0, label=r"absorption factor $N$")
    axes[0, 1].semilogy(temperature, occupation + 1.0, lw=1.7, label=r"emission factor $N+1$")
    axes[0, 1].set(
        xlabel="temperature (K)",
        ylabel="Bose rate factor",
        title=rf"detailed balance for $\hbar\omega={phonon_energy_ev*1e3:.0f}$ meV",
    )
    axes[0, 1].legend(frameon=False)

    mobility_temperature = np.linspace(80.0, 700.0, 500)
    acoustic_ratio = (mobility_temperature / reference_temperature_k) ** (-1.5)
    impurity_ratio = (mobility_temperature / reference_temperature_k) ** 1.5
    axes[1, 0].plot(
        mobility_temperature,
        acoustic_ratio,
        lw=2.0,
        label="acoustic deformation potential",
    )
    axes[1, 0].plot(
        mobility_temperature,
        impurity_ratio,
        lw=2.0,
        label="ionized impurity, fixed $N_I$",
    )
    axes[1, 0].scatter([reference_temperature_k], [1.0], color="black", s=22, zorder=3)
    axes[1, 0].set_xscale("log")
    axes[1, 0].set_yscale("log")
    axes[1, 0].set_xticks([100.0, 300.0, 700.0], labels=["100", "300", "700"])
    axes[1, 0].set_yticks(
        [0.2, 0.5, 1.0, 2.0, 5.0],
        labels=["0.2", "0.5", "1", "2", "5"],
    )
    axes[1, 0].xaxis.set_minor_formatter(mpl.ticker.NullFormatter())
    axes[1, 0].yaxis.set_minor_formatter(mpl.ticker.NullFormatter())
    axes[1, 0].set(
        xlabel="temperature (K)",
        ylabel=r"normalized mobility $\mu(T)/\mu(300\,\mathrm{K})$",
        title="nondegenerate asymptotic mobility limits",
    )
    axes[1, 0].legend(frameon=False)

    exponent = np.linspace(-0.75, 2.0, 500)
    factor = hall_scattering_factor(exponent)
    axes[1, 1].plot(exponent, factor, color="#123B66", lw=2.0)
    for value, label, color, offset in (
        (-0.5, "acoustic", "#2E7D32", (-15, 9)),
        (0.0, "constant $\\tau$", "#555555", (5, 9)),
        (1.5, "ionized impurity", "#A44A17", (-75, 9)),
    ):
        hall_factor = float(hall_scattering_factor(value))
        axes[1, 1].scatter([value], [hall_factor], color=color, zorder=3)
        axes[1, 1].annotate(
            label,
            (value, hall_factor),
            xytext=offset,
            textcoords="offset points",
        )
    axes[1, 1].set(
        xlabel=r"relaxation-time exponent $r$ in $\tau(E)\propto E^r$",
        ylabel=r"Hall factor $r_H$",
        title="transport-moment correction",
    )

    save(fig, "transport-phonon-boltzmann-controls.pdf")
