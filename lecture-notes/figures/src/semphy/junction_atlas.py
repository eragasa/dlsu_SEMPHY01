"""Equation-driven figures and representative diagrams for junction physics.

Every plotted physical trend is generated from a stated analytic or numerical
model with declared material parameters.  Circuit topologies and mechanism
sketches are retained only as explicitly representative diagrams.  The module
covers the physical subjects of Sze and Lee Chapter 3 without reproducing the
textbook artwork.
"""

from __future__ import annotations

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Circle, Rectangle
from scipy.constants import Boltzmann as K_B
from scipy.constants import electron_mass as ELECTRON_MASS
from scipy.constants import elementary_charge as Q
from scipy.constants import epsilon_0 as EPSILON_0
from scipy.constants import hbar as HBAR
from scipy.optimize import brentq

from .junctions import (
    FIGURE_DIR,
    abrupt_depletion_profile,
    anderson_band_offsets,
    avalanche_breakdown_voltage,
    avalanche_integral,
    depletion_capacitance,
    ideal_diffusion_saturation_current_density,
    ideal_diode_current_density,
    minority_diffusion_fd,
    solve_poisson_boltzmann_junction,
)

mpl.rcParams.update(
    {
        "font.size": 8.5,
        "axes.labelsize": 8.5,
        "axes.titlesize": 9.5,
        "legend.fontsize": 7,
        "figure.dpi": 140,
        "savefig.bbox": "tight",
        "pdf.fonttype": 42,
    }
)

BLUE = "#1769aa"
RED = "#b23a48"
GREEN = "#237a57"
ORANGE = "#d97706"
GRAY = "#5f6368"


def _save(figure: plt.Figure, name: str) -> None:
    """Write a deterministic PDF to the manuscript figure directory."""
    figure.savefig(
        FIGURE_DIR / name,
        metadata={
            "Creator": "SEMPHY01 equation-driven junction figure generator",
            "Producer": "Matplotlib",
            "CreationDate": None,
            "ModDate": None,
        },
    )
    plt.close(figure)


def _clean(axis: plt.Axes) -> None:
    """Remove upper and right spines and add a light grid."""
    axis.spines[["top", "right"]].set_visible(False)
    axis.grid(alpha=0.17)


def graded_junction_profile(
    gradient_m4: float,
    intrinsic_m3: float,
    temperature_k: float,
    permittivity_f_m: float,
    *,
    points: int = 501,
) -> dict[str, np.ndarray | float]:
    """Calculate a symmetric linearly graded depletion profile.

    The ionized impurity density is ``N_D-N_A=g*x``.  Charge neutrality fixes
    symmetric depletion edges, Poisson integration gives a parabolic field and
    cubic potential, and the built-in voltage is solved self-consistently from
    the nondegenerate neutral-edge carrier densities.
    """
    if min(gradient_m4, intrinsic_m3, temperature_k, permittivity_f_m) <= 0.0:
        raise ValueError(
            "gradient, intrinsic density, temperature, and permittivity must be positive"
        )
    if type(points) is not int or points < 21:
        raise ValueError("points must be an integer of at least 21")

    thermal_voltage = K_B * temperature_k / Q

    def equilibrium_equation(voltage: float) -> float:
        width = (
            12.0 * permittivity_f_m * voltage / (Q * gradient_m4)
        ) ** (1.0 / 3.0)
        edge_doping = gradient_m4 * width / 2.0
        return voltage - 2.0 * thermal_voltage * np.log(edge_doping / intrinsic_m3)

    candidates = np.logspace(-4.0, 1.0, 200)
    residuals = np.array([equilibrium_equation(value) for value in candidates])
    crossings = np.flatnonzero(residuals[:-1] * residuals[1:] <= 0.0)
    if crossings.size == 0:
        raise ValueError("graded-junction built-in potential could not be bracketed")
    lower = candidates[crossings[-1]]
    upper = candidates[crossings[-1] + 1]
    built_in = brentq(equilibrium_equation, lower, upper)
    width = (
        12.0 * permittivity_f_m * built_in / (Q * gradient_m4)
    ) ** (1.0 / 3.0)
    half_width = width / 2.0
    position = np.linspace(-half_width, half_width, points)
    net_doping = gradient_m4 * position
    charge = Q * net_doping
    field = (
        Q
        * gradient_m4
        * (position**2 - half_width**2)
        / (2.0 * permittivity_f_m)
    )
    potential = Q * gradient_m4 / (2.0 * permittivity_f_m) * (
        half_width**2 * (position + half_width)
        - (position**3 + half_width**3) / 3.0
    )
    return {
        "position_m": position,
        "net_doping_m3": net_doping,
        "charge_c_m3": charge,
        "field_v_m": field,
        "potential_v": potential,
        "built_in_v": built_in,
        "width_m": width,
    }


def charge_control_recovery(
    forward_current_a_m2: float,
    reverse_current_a_m2: float,
    lifetime_s: float,
    time_s: np.ndarray,
) -> dict[str, np.ndarray | float]:
    """Calculate ideal reverse recovery from the lumped charge-control model."""
    if min(forward_current_a_m2, reverse_current_a_m2, lifetime_s) <= 0.0:
        raise ValueError("currents and lifetime must be positive")
    time = np.asarray(time_s, dtype=float)
    if time.ndim != 1 or time.size < 2:
        raise ValueError(
            "time_s must be a one-dimensional array with at least two values"
        )

    initial_charge = lifetime_s * forward_current_a_m2
    storage_time = lifetime_s * np.log1p(
        forward_current_a_m2 / reverse_current_a_m2
    )
    post_switch_charge = (
        initial_charge + reverse_current_a_m2 * lifetime_s
    ) * np.exp(-time / lifetime_s) - reverse_current_a_m2 * lifetime_s
    stored_charge = np.where(time < 0.0, initial_charge, post_switch_charge)
    stored_charge = np.maximum(stored_charge, 0.0)
    current = np.where(
        time < 0.0,
        forward_current_a_m2,
        np.where(time <= storage_time, -reverse_current_a_m2, 0.0),
    )
    return {
        "time_s": time,
        "current_a_m2": current,
        "stored_charge_c_m2": stored_charge,
        "initial_charge_c_m2": initial_charge,
        "storage_time_s": storage_time,
    }


def radial_curvature_breakdown_ratios(
    normalized_radius: np.ndarray,
    donor_m3: float,
    permittivity_f_m: float,
    critical_field_v_m: float,
) -> dict[str, np.ndarray | float]:
    """Calculate cylindrical and spherical breakdown-voltage reductions."""
    radius_ratio = np.asarray(normalized_radius, dtype=float)
    if (
        radius_ratio.ndim != 1
        or radius_ratio.size < 2
        or np.any(radius_ratio <= 0.0)
    ):
        raise ValueError(
            "normalized_radius must be a positive one-dimensional array"
        )
    if min(donor_m3, permittivity_f_m, critical_field_v_m) <= 0.0:
        raise ValueError(
            "donor density, permittivity, and critical field must be positive"
        )

    charge_density = Q * donor_m3
    planar_width = permittivity_f_m * critical_field_v_m / charge_density
    planar_voltage = 0.5 * critical_field_v_m * planar_width
    cylindrical_ratio = []
    spherical_ratio = []
    for value in radius_ratio:
        radius = value * planar_width
        cylindrical_width = brentq(
            lambda width: charge_density / (2.0 * permittivity_f_m)
            * (2.0 * width + width**2 / radius)
            - critical_field_v_m,
            1.0e-15,
            2.0 * planar_width,
        )
        cylindrical_voltage = charge_density / (2.0 * permittivity_f_m) * (
            (radius + cylindrical_width) ** 2
            * np.log((radius + cylindrical_width) / radius)
            - ((radius + cylindrical_width) ** 2 - radius**2) / 2.0
        )
        spherical_width = brentq(
            lambda width: charge_density / (3.0 * permittivity_f_m)
            * (((radius + width) ** 3 / radius**2) - radius)
            - critical_field_v_m,
            1.0e-15,
            2.0 * planar_width,
        )
        spherical_voltage = charge_density / (3.0 * permittivity_f_m) * (
            (radius + spherical_width) ** 3
            * (1.0 / radius - 1.0 / (radius + spherical_width))
            - ((radius + spherical_width) ** 2 - radius**2) / 2.0
        )
        cylindrical_ratio.append(cylindrical_voltage / planar_voltage)
        spherical_ratio.append(spherical_voltage / planar_voltage)
    return {
        "normalized_radius": radius_ratio,
        "cylindrical_ratio": np.asarray(cylindrical_ratio),
        "spherical_ratio": np.asarray(spherical_ratio),
        "planar_width_m": planar_width,
        "planar_voltage_v": planar_voltage,
    }


def junction_formation_atlas() -> None:
    """Generate one parameter-consistent junction-formation calculation.

    Every panel uses the same nondegenerate Si-like abrupt junction.  Isolated
    Fermi levels follow effective-density-of-states statistics, equilibrium
    bands and charge come from the nonlinear Poisson--Boltzmann solution, the
    comparison profile is the analytic depletion approximation, and the I--V
    curve uses the long-base minority-diffusion saturation current.
    """
    acceptor, donor, intrinsic, temperature = 5.0e22, 1.0e22, 1.0e16, 300.0
    permittivity = 11.7 * EPSILON_0
    thermal_voltage = K_B * temperature / Q
    conduction_dos, valence_dos = 2.8e25, 1.04e25
    # Enforce n_i^2=N_C*N_V*exp(-E_g/kT), so the isolated Fermi-level
    # separation and the Poisson--Boltzmann contact potential are identical.
    band_gap_ev = thermal_voltage * np.log(
        conduction_dos * valence_dos / intrinsic**2
    )
    depletion = abrupt_depletion_profile(
        acceptor, donor, intrinsic, temperature, permittivity
    )
    numerical = solve_poisson_boltzmann_junction(
        acceptor,
        donor,
        intrinsic,
        temperature,
        permittivity,
        points=601,
    )

    electron_mobility, hole_mobility = 0.135, 0.048
    electron_lifetime = hole_lifetime = 1.0e-6
    electron_diffusivity = electron_mobility * thermal_voltage
    hole_diffusivity = hole_mobility * thermal_voltage
    saturation_current = ideal_diffusion_saturation_current_density(
        acceptor,
        donor,
        intrinsic,
        electron_diffusivity,
        hole_diffusivity,
        electron_lifetime,
        hole_lifetime,
    )

    figure, axes = plt.subplots(2, 2, figsize=(9.0, 6.2), layout="constrained")
    voltage = np.linspace(-0.20, 0.72, 700)
    current = ideal_diode_current_density(voltage, saturation_current, temperature)
    axes[0, 0].plot(voltage, current, color=BLUE)
    axes[0, 0].axhline(-saturation_current, color=GRAY, linestyle="--", label=r"$-J_s$")
    axes[0, 0].axhline(0, color="black", linewidth=0.7)
    axes[0, 0].axvline(0, color="black", linewidth=0.7)
    axes[0, 0].set_yscale("symlog", linthresh=saturation_current / 10.0)
    axes[0, 0].set(
        xlabel="junction voltage (V)",
        ylabel=r"current density (A m$^{-2}$)",
        title="Diffusion rectification (Chapter 18 preview)",
    )
    axes[0, 0].legend()
    _clean(axes[0, 0])

    p_fermi_ev = thermal_voltage * np.log(valence_dos / acceptor)
    n_fermi_ev = band_gap_ev - thermal_voltage * np.log(conduction_dos / donor)
    left_x = np.linspace(-1.0, -0.03, 150)
    right_x = np.linspace(0.03, 1.0, 150)
    axes[0, 1].plot((-1.0, 1.0), (band_gap_ev, band_gap_ev), color=BLUE, label=r"$E_C$")
    axes[0, 1].plot((-1.0, 1.0), (0.0, 0.0), color=RED, label=r"$E_V$")
    axes[0, 1].plot(left_x, np.full_like(left_x, p_fermi_ev), color=GRAY, linewidth=1.8)
    axes[0, 1].plot(right_x, np.full_like(right_x, n_fermi_ev), color=GRAY, linewidth=1.8, label=r"$E_F$")
    axes[0, 1].axvline(0, color="0.6", linestyle=":")
    axes[0, 1].annotate(
        "",
        xy=(0.34, n_fermi_ev),
        xytext=(0.34, p_fermi_ev),
        arrowprops={"arrowstyle": "<->"},
    )
    axes[0, 1].text(
        0.39,
        0.5 * (p_fermi_ev + n_fermi_ev),
        fr"$qV_{{bi}}={float(depletion['built_in_v']):.3f}\,$eV",
        va="center",
    )
    axes[0, 1].text(-0.80, 0.05, "p", color=RED, fontweight="bold")
    axes[0, 1].text(0.72, 0.05, "n", color=BLUE, fontweight="bold")
    axes[0, 1].set(
        xlabel="isolated samples",
        ylabel="energy (eV)",
        title="Before contact: carrier-statistics levels",
        ylim=(-0.08, band_gap_ev + 0.10),
    )
    axes[0, 1].legend(ncol=3, loc="upper center")
    _clean(axes[0, 1])

    position_um = np.asarray(numerical["position_m"]) * 1.0e6
    potential = np.asarray(numerical["potential_v"])
    conduction_band = thermal_voltage * np.log(conduction_dos / intrinsic) - potential
    valence_band = conduction_band - band_gap_ev
    axes[1, 0].plot(position_um, conduction_band, color=BLUE, label=r"$E_C$")
    axes[1, 0].plot(position_um, valence_band, color=RED, label=r"$E_V$")
    axes[1, 0].axhline(0.0, color=GRAY, linestyle="--", label=r"$E_F$")
    axes[1, 0].axvline(0.0, color="0.65", linestyle=":")
    axes[1, 0].set(
        xlabel="position (µm)",
        ylabel="energy relative to $E_F$ (eV)",
        title="After contact: Poisson--Boltzmann bands",
    )
    axes[1, 0].legend(ncol=3)
    _clean(axes[1, 0])

    position_m = np.asarray(numerical["position_m"])
    depletion_charge = np.zeros_like(position_m)
    p_width = float(depletion["p_width_m"])
    n_width = float(depletion["n_width_m"])
    depletion_charge[(position_m >= -p_width) & (position_m < 0.0)] = -Q * acceptor
    depletion_charge[(position_m >= 0.0) & (position_m <= n_width)] = Q * donor
    axes[1, 1].plot(
        position_um,
        np.asarray(numerical["charge_c_m3"]) / 1.0e3,
        color=GREEN,
        label="Poisson--Boltzmann",
    )
    axes[1, 1].step(
        position_um,
        depletion_charge / 1.0e3,
        where="mid",
        color=ORANGE,
        linestyle="--",
        label="depletion approximation",
    )
    axes[1, 1].axhline(0, color="black", linewidth=0.7)
    axes[1, 1].set(
        xlabel="position (µm)",
        ylabel=r"charge density ($10^3$ C m$^{-3}$)",
        title="Calculated space-charge transition",
    )
    axes[1, 1].legend()
    _clean(axes[1, 1])
    figure.suptitle(
        r"One consistent 300 K junction: "
        r"$N_A=5\times10^{16}$ cm$^{-3}$, "
        r"$N_D=10^{16}$ cm$^{-3}$",
        fontsize=10,
    )
    _save(figure, "junction-atlas-formation.pdf")


def doping_electrostatics_atlas() -> None:
    """Generate built-in-potential, doping-profile, and bias-state panels."""
    figure, axes = plt.subplots(2, 2, figsize=(9.0, 6.2), layout="constrained")
    density_cm3 = np.logspace(14, 19, 300)
    thermal_voltage = K_B * 300.0 / Q
    for intrinsic_cm3, label, style in ((1.0e10, "Si", "-"), (2.0e6, "GaAs", "--")):
        component = thermal_voltage * np.log(density_cm3 / intrinsic_cm3)
        axes[0, 0].semilogx(density_cm3, component, style, label=label)
    axes[0, 0].set(xlabel=r"dopant density (cm$^{-3}$)", ylabel="bulk potential magnitude (V)", title="Neutral-region potential components")
    axes[0, 0].legend()
    _clean(axes[0, 0])

    x = np.linspace(-1.0, 1.0, 401)
    abrupt = np.where(x < 0.0, -1.0, 1.0)
    graded = x
    axes[0, 1].plot(x, abrupt, label="abrupt")
    axes[0, 1].plot(x, graded, label="linearly graded")
    axes[0, 1].axhline(0, color="black", linewidth=0.7)
    axes[0, 1].set(xlabel="position", ylabel=r"$N_D-N_A$ (normalized)", title="Canonical doping profiles")
    axes[0, 1].legend()
    _clean(axes[0, 1])

    acceptor, donor, intrinsic = 5.0e22, 1.0e22, 1.0e16
    permittivity = 11.7 * EPSILON_0
    bias_states = (
        (0.0, "equilibrium", GRAY),
        (0.35, "forward bias", RED),
        (-1.0, "reverse bias", BLUE),
    )
    for applied_voltage, label, color in bias_states:
        profile = abrupt_depletion_profile(
            acceptor,
            donor,
            intrinsic,
            300.0,
            permittivity,
            applied_voltage_v=applied_voltage,
            points=501,
        )
        position_um = np.asarray(profile["position_m"]) * 1.0e6
        # Band-edge shifts in electron-volts are numerically equal to minus
        # the electrostatic-potential change in volts.
        conduction_shift_ev = -np.asarray(profile["potential_v"])
        axes[1, 0].plot(position_um, conduction_shift_ev, color=color, label=label)
        axes[1, 1].plot(
            position_um,
            np.asarray(profile["field_v_m"]) / 1.0e5,
            color=color,
            label=label,
        )
    axes[1, 0].set(
        xlabel="position (µm)",
        ylabel=r"$E_C(x)-E_C(p\ \mathrm{bulk})$ (eV)",
        title="Calculated barrier and depletion width",
    )
    axes[1, 0].legend()
    _clean(axes[1, 0])

    axes[1, 1].set(
        xlabel="position (µm)",
        ylabel=r"field ($10^5$ V m$^{-1}$)",
        title="Calculated bias-dependent field",
    )
    axes[1, 1].legend()
    _clean(axes[1, 1])
    _save(figure, "junction-atlas-doping-bias.pdf")


def graded_junction_atlas() -> None:
    """Generate calculated linearly graded junction electrostatics."""
    figure, axes = plt.subplots(2, 2, figsize=(9.0, 6.2), layout="constrained")
    temperature = 300.0
    intrinsic_m3 = 1.0e16
    permittivity = 11.7 * EPSILON_0
    gradient_cm4 = 1.0e20
    gradient_m4 = gradient_cm4 * 1.0e8
    thermal_voltage = K_B * temperature / Q
    profile = graded_junction_profile(
        gradient_m4,
        intrinsic_m3,
        temperature,
        permittivity,
    )
    position = np.asarray(profile["position_m"])
    net_doping = np.asarray(profile["net_doping_m3"])
    field = np.asarray(profile["field_v_m"])
    potential = np.asarray(profile["potential_v"])
    built_in = float(profile["built_in_v"])
    position_um = position * 1.0e6

    axes[0, 0].plot(position_um, net_doping / 1.0e6, color=GREEN)
    axes[0, 0].axhline(0, color="black", linewidth=0.7)
    axes[0, 0].set(
        xlabel="position (µm)",
        ylabel=r"$N_D-N_A$ (cm$^{-3}$)",
        title="Specified linear impurity gradient",
    )
    axes[0, 1].plot(position_um, field / 1.0e5, color=BLUE)
    axes[0, 1].set(
        xlabel="position (µm)",
        ylabel=r"field ($10^5$ V m$^{-1}$)",
        title="Poisson-derived parabolic field",
    )
    axes[1, 0].plot(position_um, potential, color=ORANGE, label=r"$\psi$")
    axes[1, 0].plot(position_um, -potential, color=BLUE, label=r"$E_C-E_C(-W/2)$")
    axes[1, 0].set(
        xlabel="position (µm)",
        ylabel="potential (V) or band shift (eV)",
        title="Integrated potential and band shift",
    )
    axes[1, 0].legend()

    gradients_cm4 = np.logspace(18, 24, 100)
    for ni_cm3, eps_r, label in ((1e10, 11.7, "Si"), (2e6, 12.9, "GaAs")):
        values = []
        for gradient_cm4 in gradients_cm4:
            gradient_m4 = gradient_cm4 * 1e8
            ni_m3 = ni_cm3 * 1e6
            eps = eps_r * EPSILON_0
            def equation(voltage: float) -> float:
                width = (12.0 * eps * voltage / (Q * gradient_m4)) ** (1.0 / 3.0)
                edge_doping = gradient_m4 * width / 2.0
                return voltage - 2.0 * (K_B * 300.0 / Q) * np.log(edge_doping / ni_m3)
            values.append(brentq(equation, 0.05, 2.5))
        axes[1, 1].semilogx(gradients_cm4, values, label=label)
    axes[1, 1].set(xlabel=r"impurity gradient (cm$^{-4}$)", ylabel=r"$V_{bi}$ (V)", title="Graded-junction built-in potential")
    axes[1, 1].legend()
    for axis in axes.flat:
        _clean(axis)
    _save(figure, "junction-atlas-graded.pdf")


def capacitance_construction_atlas() -> None:
    """Generate calculated incremental charge, field, and varactor curves."""
    figure, axes = plt.subplots(1, 3, figsize=(11.0, 3.4), layout="constrained")
    permittivity = 11.7 * EPSILON_0
    built_in = 0.80
    base_doping = 2.0e21
    length_scale = 2.0e-6
    gradient_factor = 0.8

    def linear_doping(position_m: np.ndarray | float) -> np.ndarray:
        position = np.asarray(position_m)
        return base_doping * (1.0 + gradient_factor * position / length_scale)

    def linear_drop(width_m: float) -> float:
        return Q * base_doping / permittivity * (
            width_m**2 / 2.0
            + gradient_factor * width_m**3 / (3.0 * length_scale)
        )

    reverse_1, reverse_2 = 1.0, 1.5
    width_1 = brentq(lambda width: linear_drop(width) - (built_in + reverse_1), 1e-9, 10e-6)
    width_2 = brentq(lambda width: linear_drop(width) - (built_in + reverse_2), 1e-9, 10e-6)
    position = np.linspace(0.0, width_2 * 1.12, 500)
    doping = linear_doping(position)
    axes[0].plot(position * 1.0e6, doping / 1.0e6, color=GREEN)
    axes[0].fill_between(
        position * 1.0e6,
        0,
        doping / 1.0e6,
        where=(position >= width_1) & (position <= width_2),
        color=ORANGE,
        alpha=0.45,
        label=r"$\mathrm{d}Q/q$",
    )
    axes[0].axvline(width_1 * 1.0e6, color=GRAY, linestyle="--")
    axes[0].axvline(width_2 * 1.0e6, color=GRAY, linestyle="--")
    axes[0].set(
        xlabel="light-side position (µm)",
        ylabel=r"dopant density (cm$^{-3}$)",
        title="Calculated moving depletion edge",
    )
    axes[0].legend()

    def field(position_m: np.ndarray, width_m: float) -> np.ndarray:
        inside = position_m <= width_m
        result = np.zeros_like(position_m)
        x_inside = position_m[inside]
        result[inside] = -Q * base_doping / permittivity * (
            width_m - x_inside
            + gradient_factor * (width_m**2 - x_inside**2) / (2.0 * length_scale)
        )
        return result

    field_1 = field(position, width_1)
    field_2 = field(position, width_2)
    axes[1].plot(position * 1.0e6, field_1 / 1.0e5, label=fr"$V_R={reverse_1:.1f}$ V")
    axes[1].plot(position * 1.0e6, field_2 / 1.0e5, label=fr"$V_R={reverse_2:.1f}$ V")
    axes[1].fill_between(position * 1.0e6, field_1 / 1.0e5, field_2 / 1.0e5, color=ORANGE, alpha=0.35)
    axes[1].set(
        xlabel="position (µm)",
        ylabel=r"electric field ($10^5$ V m$^{-1}$)",
        title="Poisson-integrated incremental field",
    )
    axes[1].legend()

    reverse = np.linspace(0.0, 10.0, 160)
    profiles = {
        "hyperabrupt": lambda x: base_doping * (1.0 + x / length_scale) ** -1.5,
        "abrupt": lambda x: base_doping * np.ones_like(x),
        "linearly graded": lambda x: base_doping * (1.0 + x / length_scale),
    }
    for label, profile in profiles.items():
        widths = []
        for voltage in built_in + reverse:
            def depletion_drop(width_m: float) -> float:
                grid = np.linspace(0.0, width_m, 301)
                return Q / permittivity * np.trapezoid(grid * profile(grid), grid)
            widths.append(brentq(lambda width: depletion_drop(width) - voltage, 1e-9, 12e-6))
        capacitance = permittivity / np.asarray(widths)
        axes[2].plot(reverse, capacitance * 1.0e5, label=label)
    axes[2].set(
        xlabel="reverse bias (V)",
        ylabel=r"$C/A$ (nF cm$^{-2}$)",
        title="Calculated varactor tuning",
    )
    axes[2].legend()
    for axis in axes:
        _clean(axis)
    _save(figure, "junction-atlas-capacitance-construction.pdf")


def injection_transport_atlas() -> None:
    """Generate calculated biased bands, minority injection, and current flow."""
    figure, axes = plt.subplots(2, 2, figsize=(9.0, 6.2), layout="constrained")
    acceptor, donor, intrinsic, temperature = 5.0e22, 1.0e22, 1.0e16, 300.0
    permittivity = 11.7 * EPSILON_0
    band_gap = 1.12
    forward_bias, reverse_bias = 0.35, -1.0

    for axis, applied_voltage, title in (
        (axes[0, 0], forward_bias, "Forward bias: calculated barrier"),
        (axes[0, 1], reverse_bias, "Reverse bias: calculated barrier"),
    ):
        profile = abrupt_depletion_profile(
            acceptor,
            donor,
            intrinsic,
            temperature,
            permittivity,
            applied_voltage_v=applied_voltage,
            points=501,
        )
        position_um = np.asarray(profile["position_m"]) * 1.0e6
        conduction = -np.asarray(profile["potential_v"])
        axis.plot(position_um, conduction, color=BLUE, label=r"$E_C$")
        axis.plot(position_um, conduction - band_gap, color=RED, label=r"$E_V$")
        axis.axvline(0.0, color="0.65", linestyle=":")
        axis.set(xlabel="position (µm)", ylabel="energy shift (eV)", title=title)
        axis.legend()
        _clean(axis)

    thermal_voltage = K_B * temperature / Q
    electron_mobility, hole_mobility = 0.135, 0.048
    electron_diffusivity = electron_mobility * thermal_voltage
    hole_diffusivity = hole_mobility * thermal_voltage
    electron_lifetime = hole_lifetime = 1.0e-6
    electron_length = np.sqrt(electron_diffusivity * electron_lifetime)
    hole_length = np.sqrt(hole_diffusivity * hole_lifetime)
    excess_factor = np.expm1(forward_bias / thermal_voltage)
    excess_electron_edge = intrinsic**2 / acceptor * excess_factor
    excess_hole_edge = intrinsic**2 / donor * excess_factor
    p_distance = np.linspace(-4.0 * electron_length, 0.0, 350)
    n_distance = np.linspace(0.0, 4.0 * hole_length, 350)
    excess_electron = excess_electron_edge * np.exp(p_distance / electron_length)
    excess_hole = excess_hole_edge * np.exp(-n_distance / hole_length)
    axes[1, 0].semilogy(
        p_distance * 1.0e6,
        excess_electron / 1.0e6,
        color=BLUE,
        label=r"$\Delta n_p$",
    )
    axes[1, 0].semilogy(
        n_distance * 1.0e6,
        excess_hole / 1.0e6,
        color=RED,
        label=r"$\Delta p_n$",
    )
    axes[1, 0].axvline(0.0, color="0.65", linestyle=":")
    axes[1, 0].set(
        xlabel="distance from depletion edge (µm)",
        ylabel=r"excess density (cm$^{-3}$)",
        title="Diffusion-equation minority injection",
    )
    axes[1, 0].legend()

    electron_edge_current = Q * electron_diffusivity * excess_electron_edge / electron_length
    hole_edge_current = Q * hole_diffusivity * excess_hole_edge / hole_length
    total_current = electron_edge_current + hole_edge_current
    electron_current_left = electron_edge_current * np.exp(p_distance / electron_length)
    hole_current_left = total_current - electron_current_left
    hole_current_right = hole_edge_current * np.exp(-n_distance / hole_length)
    electron_current_right = total_current - hole_current_right
    current_position = np.concatenate((p_distance, n_distance[1:])) * 1.0e6
    electron_current = np.concatenate((electron_current_left, electron_current_right[1:]))
    hole_current = np.concatenate((hole_current_left, hole_current_right[1:]))
    axes[1, 1].plot(current_position, electron_current, color=BLUE, label=r"$J_n$")
    axes[1, 1].plot(current_position, hole_current, color=RED, label=r"$J_p$")
    axes[1, 1].plot(
        current_position,
        electron_current + hole_current,
        color="black",
        linestyle="--",
        label=r"$J_n+J_p$",
    )
    axes[1, 1].set(
        xlabel="distance from depletion edge (µm)",
        ylabel=r"current density (A m$^{-2}$)",
        title="Continuity-constrained current conversion",
    )
    axes[1, 1].legend()
    for axis in axes[1, :]:
        _clean(axis)
    _save(figure, "junction-atlas-injection.pdf")


def diode_characteristics_atlas() -> None:
    """Generate calculated ideal, nonideal, and temperature-dependent curves."""
    figure, axes = plt.subplots(2, 2, figsize=(9.2, 6.4), layout="constrained")
    temperature = 300.0
    thermal_voltage = K_B * temperature / Q
    acceptor, donor = 5.0e22, 1.0e22

    def saturation_current(
        intrinsic: float,
        electron_mobility: float,
        hole_mobility: float,
        lifetime: float,
    ) -> float:
        return ideal_diffusion_saturation_current_density(
            acceptor,
            donor,
            intrinsic,
            electron_mobility * thermal_voltage,
            hole_mobility * thermal_voltage,
            lifetime,
            lifetime,
        )

    silicon_js = saturation_current(1.0e16, 0.135, 0.048, 1.0e-6)
    voltage = np.linspace(-0.25, 0.72, 500)
    current = ideal_diode_current_density(voltage, silicon_js, temperature)
    axes[0, 0].plot(voltage, current, color=BLUE)
    axes[0, 0].set(
        xlabel="voltage (V)",
        ylabel=r"current density (A m$^{-2}$)",
        title="Calculated ideal Si diode: Cartesian scale",
    )
    axes[0, 0].set_ylim(-2.0 * silicon_js, 1.2 * np.max(current))
    axes[0, 1].semilogy(voltage, np.maximum(np.abs(current), silicon_js * 1.0e-4), color=BLUE)
    axes[0, 1].set(
        xlabel="voltage (V)",
        ylabel=r"$|J|$ (A m$^{-2}$)",
        title="Calculated ideal Si diode: semilog scale",
    )

    materials = (
        {
            "label": "Si",
            "intrinsic": 1.0e16,
            "eps": 11.7 * EPSILON_0,
            "mu_n": 0.135,
            "mu_p": 0.048,
            "tau": 1.0e-6,
            "tau_g": 1.0e-6,
            "rs": 2.0e-5,
            "color": BLUE,
        },
        {
            "label": "GaAs",
            "intrinsic": 2.0e12,
            "eps": 12.9 * EPSILON_0,
            "mu_n": 0.85,
            "mu_p": 0.04,
            "tau": 1.0e-9,
            "tau_g": 1.0e-9,
            "rs": 4.0e-5,
            "color": RED,
        },
    )
    forward = np.linspace(0.0, 1.15, 350)
    for material in materials:
        js = saturation_current(
            material["intrinsic"],
            material["mu_n"],
            material["mu_p"],
            material["tau"],
        )
        depletion = abrupt_depletion_profile(
            acceptor,
            donor,
            material["intrinsic"],
            temperature,
            material["eps"],
        )
        generation_scale = (
            Q
            * material["intrinsic"]
            * float(depletion["width_m"])
            / (2.0 * material["tau_g"])
        )
        curve = []
        for applied_voltage in forward:
            upper = max(applied_voltage / material["rs"], 1.0e-20)
            def residual(current_density: float) -> float:
                junction_voltage = applied_voltage - current_density * material["rs"]
                return current_density - (
                    js * np.expm1(np.clip(junction_voltage / thermal_voltage, -100.0, 80.0))
                    + generation_scale
                    * np.expm1(np.clip(junction_voltage / (2.0 * thermal_voltage), -100.0, 80.0))
                )
            curve.append(0.0 if applied_voltage == 0.0 else brentq(residual, 0.0, upper))
        axes[1, 0].semilogy(
            forward,
            np.maximum(curve, 1.0e-20),
            color=material["color"],
            label=material["label"],
        )
    axes[1, 0].set(
        xlabel="forward voltage (V)",
        ylabel=r"current density (A m$^{-2}$)",
        title="SRH ideality plus implicit series resistance",
    )
    axes[1, 0].legend()

    voltage_t = np.linspace(0.05, 0.72, 350)
    conduction_dos_300, valence_dos_300 = 2.8e25, 1.04e25
    for temp, color in ((250.0, BLUE), (300.0, GREEN), (400.0, ORANGE), (450.0, RED)):
        vt = K_B * temp / Q
        gap = 1.17 - 4.73e-4 * temp**2 / (temp + 636.0)
        nc = conduction_dos_300 * (temp / 300.0) ** 1.5
        nv = valence_dos_300 * (temp / 300.0) ** 1.5
        intrinsic = np.sqrt(nc * nv) * np.exp(-gap / (2.0 * vt))
        mu_n = 0.135 * (temp / 300.0) ** -2.2
        mu_p = 0.048 * (temp / 300.0) ** -2.2
        js = ideal_diffusion_saturation_current_density(
            acceptor,
            donor,
            intrinsic,
            mu_n * vt,
            mu_p * vt,
            1.0e-6,
            1.0e-6,
        )
        curve = ideal_diode_current_density(voltage_t, js, temp)
        axes[1, 1].semilogy(voltage_t, np.maximum(curve, 1.0e-30), color=color, label=f"{temp:.0f} K")
    axes[1, 1].set(
        xlabel="forward voltage (V)",
        ylabel=r"current density (A m$^{-2}$)",
        title="Varshni-gap Si temperature calculation",
    )
    axes[1, 1].legend()
    for axis in axes.flat:
        _clean(axis)
    _save(figure, "junction-atlas-diode-characteristics.pdf")


def temperature_characteristics_atlas() -> None:
    """Generate calculated forward and reverse silicon-diode temperature curves."""
    figure, axes = plt.subplots(1, 2, figsize=(9.2, 3.6), layout="constrained")
    forward_voltage = np.linspace(0.05, 0.72, 350)
    reverse_voltage = np.linspace(0.0, 12.0, 220)
    temperatures = ((250.0, BLUE), (300.0, GREEN), (400.0, ORANGE), (450.0, RED))
    acceptor, donor = 5.0e22, 1.0e22
    permittivity = 11.7 * EPSILON_0
    conduction_dos_300, valence_dos_300 = 2.8e25, 1.04e25
    diffusion_lifetime = 1.0e-6
    generation_lifetime = 2.0e-6

    for temperature, color in temperatures:
        thermal_voltage = K_B * temperature / Q
        gap = 1.17 - 4.73e-4 * temperature**2 / (temperature + 636.0)
        conduction_dos = conduction_dos_300 * (temperature / 300.0) ** 1.5
        valence_dos = valence_dos_300 * (temperature / 300.0) ** 1.5
        intrinsic = np.sqrt(conduction_dos * valence_dos) * np.exp(
            -gap / (2.0 * thermal_voltage)
        )
        electron_mobility = 0.135 * (temperature / 300.0) ** -2.2
        hole_mobility = 0.048 * (temperature / 300.0) ** -2.2
        saturation = ideal_diffusion_saturation_current_density(
            acceptor,
            donor,
            intrinsic,
            electron_mobility * thermal_voltage,
            hole_mobility * thermal_voltage,
            diffusion_lifetime,
            diffusion_lifetime,
        )
        forward = ideal_diode_current_density(forward_voltage, saturation, temperature)
        reverse = []
        for magnitude in reverse_voltage:
            depletion = abrupt_depletion_profile(
                acceptor,
                donor,
                intrinsic,
                temperature,
                permittivity,
                applied_voltage_v=-magnitude,
            )
            generation = (
                Q
                * intrinsic
                * float(depletion["width_m"])
                / (2.0 * generation_lifetime)
            )
            reverse.append(saturation + generation)
        axes[0].semilogy(
            forward_voltage,
            np.maximum(forward, 1.0e-30),
            color=color,
            label=f"{temperature:.0f} K",
        )
        axes[1].semilogy(
            reverse_voltage,
            reverse,
            color=color,
            label=f"{temperature:.0f} K",
        )
    axes[0].set(
        xlabel="forward voltage (V)",
        ylabel=r"current density (A m$^{-2}$)",
        title="Diffusion-current temperature dependence",
    )
    axes[1].set(
        xlabel="reverse-bias magnitude (V)",
        ylabel=r"current density (A m$^{-2}$)",
        title="SRH generation plus diffusion saturation",
    )
    for axis in axes:
        axis.legend()
        _clean(axis)
    _save(figure, "junction-atlas-temperature-characteristics.pdf")


def small_signal_atlas() -> None:
    """Generate a parameterized diode small-signal equivalent circuit."""
    temperature = 300.0
    applied_voltage = 0.60
    acceptor, donor, intrinsic = 5.0e22, 1.0e22, 1.0e16
    permittivity = 11.7 * EPSILON_0
    thermal_voltage = K_B * temperature / Q
    electron_mobility, hole_mobility = 0.135, 0.048
    lifetime = transit_time = 1.0e-6
    saturation = ideal_diffusion_saturation_current_density(
        acceptor,
        donor,
        intrinsic,
        electron_mobility * thermal_voltage,
        hole_mobility * thermal_voltage,
        lifetime,
        lifetime,
    )
    conductance = saturation * np.exp(applied_voltage / thermal_voltage) / thermal_voltage
    depletion = abrupt_depletion_profile(
        acceptor,
        donor,
        intrinsic,
        temperature,
        permittivity,
        applied_voltage_v=applied_voltage,
    )
    depletion_capacitance_value = permittivity / float(depletion["width_m"])
    diffusion_capacitance = transit_time * conductance

    figure, axis = plt.subplots(figsize=(8.4, 3.0), layout="constrained")
    axis.axis("off")
    axis.plot([0.5, 7.8], [2.4, 2.4], color="black")
    axis.plot([0.5, 7.8], [0.4, 0.4], color="black")
    branches = (
        (2.0, fr"$g_d={conductance * 1e-4:.2f}\,$S cm$^{{-2}}$", "resistor"),
        (4.15, fr"$C_j/A={depletion_capacitance_value * 1e5:.1f}\,$nF cm$^{{-2}}$", "capacitor"),
        (6.3, fr"$C_d/A={diffusion_capacitance * 1e2:.2f}\,\mu$F cm$^{{-2}}$", "capacitor"),
    )
    for x, label, kind in branches:
        axis.plot([x, x], [2.4, 1.75], color="black")
        axis.plot([x, x], [1.05, 0.4], color="black")
        if kind == "capacitor":
            axis.plot([x - 0.35, x + 0.35], [1.62, 1.62], color=BLUE, linewidth=2)
            axis.plot([x - 0.35, x + 0.35], [1.18, 1.18], color=BLUE, linewidth=2)
        else:
            zigx = x + np.array([0, -0.25, 0.25, -0.25, 0.25, 0])
            zigy = np.linspace(1.75, 1.05, 6)
            axis.plot(zigx, zigy, color=RED)
        axis.text(x, 0.0, label, ha="center", fontsize=12)
    axis.text(0.35, 2.4, "+", fontsize=15, va="center")
    axis.text(0.35, 0.4, "−", fontsize=15, va="center")
    axis.text(
        4.15,
        2.8,
        fr"linearized p–n-junction at $V={applied_voltage:.2f}$ V and $T={temperature:.0f}$ K",
        ha="center",
        fontweight="bold",
    )
    axis.text(2.0, -0.45, "differential\nconductance", ha="center")
    axis.text(4.15, -0.45, "depletion\ncharge", ha="center")
    axis.text(6.3, -0.45, "stored minority\ncharge", ha="center")
    axis.set(xlim=(0, 8.2), ylim=(-0.7, 3.1))
    _save(figure, "junction-atlas-small-signal.pdf")


def switching_atlas() -> None:
    """Generate a switching topology and charge-control recovery calculation."""
    figure, axes = plt.subplots(1, 3, figsize=(11.0, 3.5), layout="constrained")
    forward_current = 100.0
    reverse_current = 200.0
    lifetime = 2.0e-6
    axes[0].axis("off")
    axes[0].plot([0.2, 1.1], [1.5, 1.5], color="black")
    axes[0].plot([1.1, 1.55], [1.5, 1.8], color="black", linewidth=2)
    axes[0].add_patch(Circle((1.7, 1.9), 0.06, color="black"))
    axes[0].add_patch(Circle((1.7, 1.1), 0.06, color="black"))
    axes[0].plot([1.75, 2.7], [1.9, 1.9], color=RED)
    axes[0].plot([1.75, 2.7], [1.1, 1.1], color=BLUE)
    axes[0].text(2.75, 1.9, r"$+V_F$")
    axes[0].text(2.75, 1.1, r"$-V_R$")
    axes[0].plot([0.2, 0.2], [1.15, 1.85], color="black")
    axes[0].plot([0.05, 0.35], [1.15, 1.15], color="black")
    axes[0].plot([0.05, 0.35], [1.85, 1.85], color="black")
    axes[0].text(0.2, 0.85, "diode", ha="center")
    axes[0].text(1.25, 2.25, "switch", ha="center")
    axes[0].set(xlim=(-0.1, 3.25), ylim=(0.55, 2.5), title="Forward-to-reverse switching circuit")

    time = np.linspace(-1.0e-6, 4.0e-6, 700)
    recovery = charge_control_recovery(
        forward_current,
        reverse_current,
        lifetime,
        time,
    )
    stored_charge = np.asarray(recovery["stored_charge_c_m2"])
    current = np.asarray(recovery["current_a_m2"])
    storage_time = float(recovery["storage_time_s"])
    axes[1].plot(time * 1.0e6, current, color=BLUE, label=r"$J(t)$")
    axes[1].axhline(0, color="black", linewidth=0.7)
    axes[1].axvspan(0, storage_time * 1.0e6, color=ORANGE, alpha=0.18, label="storage")
    axes[1].set(
        xlabel="time (µs)",
        ylabel=r"current density (A m$^{-2}$)",
        title="Charge-control reverse recovery",
    )
    charge_axis = axes[1].twinx()
    charge_axis.plot(time * 1.0e6, stored_charge * 1.0e5, color=GREEN, linestyle="--", label=r"$Q_s$")
    charge_axis.set_ylabel(r"stored charge (nC cm$^{-2}$)", color=GREEN)
    axes[1].legend(loc="lower right")

    ratio = np.logspace(-2, 2, 300)
    reduced_time = np.log1p(ratio)
    axes[2].semilogx(ratio, reduced_time, color=GREEN)
    axes[2].scatter([forward_current / reverse_current], [storage_time / lifetime], color=RED, zorder=3, label="waveform parameters")
    axes[2].set(
        xlabel=r"forward/reverse-current ratio $J_F/J_R$",
        ylabel=r"storage time $t_s/\tau$",
        title=r"$t_s/\tau=\ln(1+J_F/J_R)$",
    )
    axes[2].legend()
    for axis in axes[1:]:
        _clean(axis)
    _save(figure, "junction-atlas-switching.pdf")


def breakdown_mechanisms_atlas() -> None:
    """Generate representative mechanism diagrams and calculated multiplication."""
    figure, axes = plt.subplots(1, 3, figsize=(11.0, 3.5), layout="constrained")
    x = np.linspace(-1, 1, 300)
    conduction = 0.9 - 0.85 * (x + 1)
    valence = conduction - 0.9
    axes[0].plot(x, conduction, color=BLUE, label=r"$E_C$")
    axes[0].plot(x, valence, color=RED, label=r"$E_V$")
    axes[0].annotate("band-to-band\ntunneling", (0.18, -0.12), xytext=(-0.45, 0.35), arrowprops={"arrowstyle": "->", "color": GREEN}, color=GREEN)
    axes[0].set(xlabel="position", ylabel="energy", title="High-field tunneling")
    axes[0].set_yticks([])
    axes[0].legend()

    axes[1].plot(x, conduction, color=BLUE)
    axes[1].plot(x, valence, color=RED)
    starts = (-0.62, -0.15, 0.30)
    for index, start in enumerate(starts, 1):
        axes[1].annotate("", (start + 0.42, np.interp(start + 0.42, x, conduction) + 0.12), (start, np.interp(start, x, conduction) + 0.12), arrowprops={"arrowstyle": "->", "color": ORANGE, "lw": 1.6})
        axes[1].text(start + 0.16, np.interp(start, x, conduction) + 0.22, str(index), color=ORANGE)
    axes[1].annotate("new e–h pair", (0.23, -0.35), xytext=(-0.25, -0.75), arrowprops={"arrowstyle": "->", "color": GREEN}, color=GREEN)
    axes[1].set(xlabel="position", title="Impact-ionization cascade")
    axes[1].set_yticks([])

    donor = 1.0e21
    built_in = 0.80
    permittivity = 11.7 * EPSILON_0
    ionization_prefactor = 7.0e7
    characteristic_field = 1.23e8
    breakdown_voltage = avalanche_breakdown_voltage(
        donor,
        built_in,
        permittivity,
        ionization_prefactor,
        characteristic_field,
    )
    reverse_voltage = np.linspace(0.0, 0.985 * breakdown_voltage, 300)
    ionization_integral = np.array(
        [
            avalanche_integral(
                voltage,
                donor,
                built_in,
                permittivity,
                ionization_prefactor,
                characteristic_field,
            )
            for voltage in reverse_voltage
        ]
    )
    multiplication = 1.0 / (1.0 - ionization_integral)
    axes[2].semilogy(reverse_voltage, multiplication, color=RED)
    axes[2].axvline(breakdown_voltage, color="black", linestyle="--", label=fr"$V_B={breakdown_voltage:.1f}$ V")
    axes[2].set(
        xlabel="reverse bias (V)",
        ylabel=r"multiplication $M=[1-\int\alpha\,dx]^{-1}$",
        title="Calculated avalanche multiplication",
    )
    axes[2].legend()
    for axis in axes:
        _clean(axis)
    _save(figure, "junction-atlas-breakdown-mechanisms.pdf")


def breakdown_design_atlas() -> None:
    """Generate calculated silicon avalanche, tunneling, and punch-through trends."""
    figure, axes = plt.subplots(2, 2, figsize=(9.2, 6.4), layout="constrained")
    doping_cm3 = np.logspace(14, 18.2, 50)
    doping_m3 = doping_cm3 * 1.0e6
    permittivity = 11.7 * EPSILON_0
    built_in = 0.80
    ionization_prefactor = 7.0e7
    characteristic_field = 1.23e8
    breakdown = np.array(
        [
            avalanche_breakdown_voltage(
                density,
                built_in,
                permittivity,
                ionization_prefactor,
                characteristic_field,
                maximum_voltage_v=2.0e5,
            )
            for density in doping_m3
        ]
    )
    field = np.sqrt(2.0 * Q * doping_m3 * (breakdown + built_in) / permittivity)
    reduced_mass = 0.20 * ELECTRON_MASS
    gap_j = 1.12 * Q
    wkb_coefficient = 4.0 * np.sqrt(2.0 * reduced_mass) * gap_j**1.5 / (3.0 * Q * HBAR)
    tunneling_probability = 1.0e-6
    tunneling_field = wkb_coefficient / abs(np.log(tunneling_probability))
    axes[0, 0].loglog(doping_cm3, field / 1.0e2, color=BLUE, label="avalanche criterion")
    axes[0, 0].axhline(
        tunneling_field / 1.0e2,
        color=RED,
        linestyle="--",
        label=fr"WKB $T={tunneling_probability:.0e}$",
    )
    axes[0, 0].set(
        xlabel=r"background doping (cm$^{-3}$)",
        ylabel=r"critical field (V cm$^{-1}$)",
        title="Calculated avalanche and tunneling scales",
    )
    axes[0, 0].legend()

    axes[0, 1].loglog(doping_cm3, breakdown, color=BLUE)
    axes[0, 1].set(
        xlabel=r"one-sided donor density (cm$^{-3}$)",
        ylabel="breakdown voltage (V)",
        title="Avalanche integral equals unity",
    )

    for field_parameter, color in ((1.10e8, GREEN), (1.23e8, BLUE), (1.40e8, RED)):
        voltage_curve = [
            avalanche_breakdown_voltage(
                density,
                built_in,
                permittivity,
                ionization_prefactor,
                field_parameter,
                maximum_voltage_v=2.0e5,
            )
            for density in doping_m3
        ]
        axes[1, 0].loglog(
            doping_cm3,
            voltage_curve,
            color=color,
            label=fr"$B={field_parameter/1e8:.2f}\times10^8$ V m$^{{-1}}$",
        )
    axes[1, 0].set(
        xlabel=r"one-sided donor density (cm$^{-3}$)",
        ylabel="breakdown voltage (V)",
        title="Ionization-parameter sensitivity",
    )
    axes[1, 0].legend()

    doping_low_cm3 = np.logspace(13.5, 17.0, 180)
    doping_low_m3 = doping_low_cm3 * 1.0e6
    avalanche_low = np.array(
        [
            avalanche_breakdown_voltage(
                density,
                built_in,
                permittivity,
                ionization_prefactor,
                characteristic_field,
                maximum_voltage_v=2.0e5,
            )
            for density in doping_low_m3
        ]
    )
    for thickness_um, color in ((10.0, RED), (20.0, GREEN), (50.0, BLUE)):
        thickness = thickness_um * 1.0e-6
        punch_through = Q * doping_low_m3 * thickness**2 / (2.0 * permittivity) - built_in
        supported = np.maximum(np.minimum(avalanche_low, punch_through), 1.0e-3)
        axes[1, 1].loglog(
            doping_low_cm3,
            supported,
            color=color,
            label=fr"layer thickness $={thickness_um:.0f}\,\mu$m",
        )
    axes[1, 1].set(
        xlabel=r"light-layer doping (cm$^{-3}$)",
        ylabel="supported reverse voltage (V)",
        title="Avalanche versus punch-through limit",
    )
    axes[1, 1].legend()
    for axis in axes.flat:
        _clean(axis)
    _save(figure, "junction-atlas-breakdown-design.pdf")


def curvature_atlas() -> None:
    """Generate representative edge geometry and radial-Poisson breakdown ratios."""
    figure, axes = plt.subplots(1, 2, figsize=(9.0, 3.6), layout="constrained")
    axes[0].add_patch(Rectangle((-1.6, 0.25), 3.2, 0.35, color="0.75", label="mask/oxide"))
    axes[0].add_patch(Rectangle((-0.75, 0.24), 1.5, 0.38, color="white"))
    theta = np.linspace(0, np.pi, 200)
    axes[0].plot(0.92 * np.cos(theta), -0.10 - 0.75 * np.sin(theta), color=RED, linewidth=2, label="diffused junction")
    axes[0].plot([-0.92, -0.92], [-0.1, 0.25], color=RED, linewidth=2)
    axes[0].plot([0.92, 0.92], [-0.1, 0.25], color=RED, linewidth=2)
    axes[0].annotate("field crowding", (0.87, -0.14), xytext=(1.15, -0.65), arrowprops={"arrowstyle": "->"})
    axes[0].set(xlim=(-1.8, 1.8), ylim=(-1.05, 0.8), xlabel="lateral coordinate", ylabel="depth", title="Planar diffusion creates curved edges")
    axes[0].legend(loc="lower left")
    axes[0].set_aspect("equal")

    donor = 1.0e21
    permittivity = 11.7 * EPSILON_0
    critical_field = 3.0e7
    normalized_radius = np.logspace(-1, 2, 180)
    curvature = radial_curvature_breakdown_ratios(
        normalized_radius,
        donor,
        permittivity,
        critical_field,
    )
    cylindrical_ratio = np.asarray(curvature["cylindrical_ratio"])
    spherical_ratio = np.asarray(curvature["spherical_ratio"])
    axes[1].semilogx(normalized_radius, np.ones_like(normalized_radius), color="black", label="plane")
    axes[1].semilogx(normalized_radius, cylindrical_ratio, color=BLUE, label="cylindrical")
    axes[1].semilogx(normalized_radius, spherical_ratio, color=RED, label="spherical")
    axes[1].set(
        xlabel=r"junction radius / plane depletion width",
        ylabel=r"$V_B/V_{B,\mathrm{plane}}$",
        title="Radial-Poisson curvature calculation",
    )
    axes[1].legend()
    _clean(axes[1])
    _save(figure, "junction-atlas-curvature.pdf")


def heterojunction_atlas() -> None:
    """Generate a parameterized p-GaAs/n-AlAs Anderson-model junction."""
    figure, axes = plt.subplots(1, 2, figsize=(9.2, 3.8), layout="constrained")
    temperature = 300.0
    thermal_voltage = K_B * temperature / Q
    affinity_gaas, gap_gaas, eps_gaas = 4.07, 1.42, 12.9 * EPSILON_0
    affinity_alas, gap_alas, eps_alas = 3.50, 2.16, 10.1 * EPSILON_0
    acceptor, donor = 5.0e22, 1.0e22
    valence_dos_gaas, conduction_dos_alas = 7.0e24, 2.5e25
    conduction_offset, valence_offset = anderson_band_offsets(
        affinity_gaas,
        gap_gaas,
        affinity_alas,
        gap_alas,
    )

    gaas_ec_vac, gaas_ev_vac = -affinity_gaas, -affinity_gaas - gap_gaas
    alas_ec_vac, alas_ev_vac = -affinity_alas, -affinity_alas - gap_alas
    gaas_fermi_vac = gaas_ev_vac + thermal_voltage * np.log(valence_dos_gaas / acceptor)
    alas_fermi_vac = alas_ec_vac - thermal_voltage * np.log(conduction_dos_alas / donor)
    for axis in axes:
        _clean(axis)
    axes[0].axhline(0.0, color="black", label=r"$E_{\mathrm{vac}}$")
    axes[0].plot([-1.0, -0.1], [gaas_ec_vac, gaas_ec_vac], color=BLUE, label=r"$E_C$")
    axes[0].plot([-1.0, -0.1], [gaas_ev_vac, gaas_ev_vac], color=RED, label=r"$E_V$")
    axes[0].plot([0.1, 1.0], [alas_ec_vac, alas_ec_vac], color=BLUE)
    axes[0].plot([0.1, 1.0], [alas_ev_vac, alas_ev_vac], color=RED)
    axes[0].plot([-1.0, -0.1], [gaas_fermi_vac, gaas_fermi_vac], color=GRAY, linestyle="--", label=r"$E_F$")
    axes[0].plot([0.1, 1.0], [alas_fermi_vac, alas_fermi_vac], color=GRAY, linestyle="--")
    axes[0].text(-0.55, gaas_ev_vac - 0.18, "p-GaAs", ha="center")
    axes[0].text(0.55, alas_ev_vac - 0.18, "n-AlAs", ha="center")
    axes[0].set(
        xlim=(-1.1, 1.1),
        ylim=(-6.0, 0.35),
        xlabel="isolated semiconductors",
        ylabel="energy relative to vacuum (eV)",
        title="Calculated affinity, gap, and Fermi levels",
    )
    axes[0].legend(ncol=2, fontsize=7)

    left_ec_bulk = gap_gaas - thermal_voltage * np.log(valence_dos_gaas / acceptor)
    right_ec_bulk = thermal_voltage * np.log(conduction_dos_alas / donor)
    built_in = left_ec_bulk + conduction_offset - right_ec_bulk
    doping_ratio = acceptor / donor
    p_width = np.sqrt(
        2.0
        * built_in
        / Q
        / (acceptor / eps_gaas + donor * doping_ratio**2 / eps_alas)
    )
    n_width = doping_ratio * p_width
    p_position = np.linspace(-p_width, 0.0, 250, endpoint=False)
    n_position = np.linspace(0.0, n_width, 350)
    p_potential = Q * acceptor * (p_position + p_width) ** 2 / (2.0 * eps_gaas)
    n_potential = built_in - Q * donor * (n_width - n_position) ** 2 / (2.0 * eps_alas)
    p_ec = left_ec_bulk - p_potential
    p_ev = p_ec - gap_gaas
    n_ec = right_ec_bulk + built_in - n_potential
    n_ev = n_ec - gap_alas
    position_um = np.concatenate((p_position, n_position)) * 1.0e6
    ec = np.concatenate((p_ec, n_ec))
    ev = np.concatenate((p_ev, n_ev))
    axes[1].plot(position_um, ec, color=BLUE, label=r"$E_C$")
    axes[1].plot(position_um, ev, color=RED, label=r"$E_V$")
    axes[1].axhline(0.0, color=GRAY, linestyle="--", label=r"$E_F$")
    axes[1].axvline(0.0, color="0.55", linestyle=":")
    axes[1].set(
        xlabel="position (µm)",
        ylabel="energy relative to $E_F$ (eV)",
        title=fr"Depletion solution: $\Delta E_C={conduction_offset:.2f}$ eV, $\Delta E_V={valence_offset:.2f}$ eV",
    )
    axes[1].legend()
    _save(figure, "junction-atlas-heterojunction.pdf")


def generate_all_junction_atlas_figures() -> None:
    """Generate every calculated figure and representative diagram."""
    junction_formation_atlas()
    doping_electrostatics_atlas()
    graded_junction_atlas()
    capacitance_construction_atlas()
    injection_transport_atlas()
    diode_characteristics_atlas()
    temperature_characteristics_atlas()
    small_signal_atlas()
    switching_atlas()
    breakdown_mechanisms_atlas()
    breakdown_design_atlas()
    curvature_atlas()
    heterojunction_atlas()
