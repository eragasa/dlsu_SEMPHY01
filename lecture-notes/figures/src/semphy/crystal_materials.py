"""Crystal geometry and local band-edge models for real semiconductors.

The functions in this module connect the localized-orbital and Bloch-state
construction of Chapters 1--2 to the real diamond and zinc-blende materials
used later in the notes.  Crystal coordinates are generated from lattice
vectors, while the band-edge curves are local effective-mass expansions with
published room-temperature material parameters.  They are not prescribed
whole-zone band sketches.
"""

from __future__ import annotations

from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np

FIGURE_DIR = Path(__file__).resolve().parents[2]

HBAR2_OVER_2M0_EV_NM2 = 0.0380998212

mpl.rcParams.update(
    {
        "font.size": 9,
        "axes.labelsize": 9,
        "axes.titlesize": 10,
        "legend.fontsize": 8,
        "figure.dpi": 120,
        "savefig.bbox": "tight",
        "savefig.pad_inches": 0.03,
        "pdf.fonttype": 42,
    }
)

METADATA = {
    "Creator": "SEMPHY01 deterministic crystal-material figure generator",
    "Producer": "Matplotlib",
    "CreationDate": None,
    "ModDate": None,
}


def save(figure: plt.Figure, name: str) -> None:
    """Write and close a deterministic PDF under the shared figure directory."""
    figure.savefig(FIGURE_DIR / name, metadata=METADATA)
    plt.close(figure)


def tetrahedral_neighbor_vectors(lattice_constant_nm: float) -> np.ndarray:
    """Return the four nearest-neighbor vectors of a tetrahedral cubic crystal.

    Parameters
    ----------
    lattice_constant_nm:
        Conventional cubic lattice constant in nanometers.

    Returns
    -------
    numpy.ndarray
        Array with shape ``(4, 3)``.  Every row has length
        ``sqrt(3) * a / 4`` and every distinct pair subtends the tetrahedral
        angle ``arccos(-1/3)``.
    """
    if lattice_constant_nm <= 0.0:
        raise ValueError("lattice_constant_nm must be positive")
    signs = np.array(
        [
            [1.0, 1.0, 1.0],
            [1.0, -1.0, -1.0],
            [-1.0, 1.0, -1.0],
            [-1.0, -1.0, 1.0],
        ]
    )
    return 0.25 * lattice_constant_nm * signs


def reciprocal_basis(direct_basis_nm: np.ndarray) -> np.ndarray:
    """Return reciprocal vectors satisfying ``a_i dot b_j = 2 pi delta_ij``.

    Direct basis vectors are supplied as rows, and reciprocal vectors are
    returned as rows in inverse nanometers.
    """
    direct = np.asarray(direct_basis_nm, dtype=float)
    if direct.shape != (3, 3):
        raise ValueError("direct_basis_nm must have shape (3, 3)")
    if abs(np.linalg.det(direct)) < 1.0e-15:
        raise ValueError("direct_basis_nm must be nonsingular")
    return 2.0 * np.pi * np.linalg.inv(direct).T


def local_parabolic_energy_ev(
    wave_vector_nm_inverse: np.ndarray | float,
    minimum_nm_inverse: float,
    edge_energy_ev: float,
    effective_mass_ratio: float,
) -> np.ndarray:
    """Evaluate a local parabolic conduction-band expansion.

    ``E(k) = E_edge + hbar^2 (k-k0)^2 / (2 m*)`` with ``m*`` expressed as a
    positive ratio to the free-electron mass.
    """
    if effective_mass_ratio <= 0.0:
        raise ValueError("effective_mass_ratio must be positive")
    wave_vector = np.asarray(wave_vector_nm_inverse, dtype=float)
    delta = wave_vector - minimum_nm_inverse
    return edge_energy_ev + HBAR2_OVER_2M0_EV_NM2 * delta**2 / effective_mass_ratio


def crystal_coordination() -> None:
    """Plot calculated tetrahedral coordination in Si and zinc-blende GaAs."""
    materials = (
        (
            "diamond Si",
            0.5431,
            "Si (central)",
            "Si (neighbors)",
            "#123B66",
            "#4C78A8",
        ),
        ("zinc-blende GaAs", 0.56533, "Ga", "As", "#A44A17", "#2E7D32"),
    )
    fig = plt.figure(figsize=(8.4, 3.8), layout="constrained")

    for panel, material in enumerate(materials, start=1):
        (
            title,
            lattice,
            center_name,
            neighbor_name,
            center_color,
            neighbor_color,
        ) = material
        axis = fig.add_subplot(1, 2, panel, projection="3d")
        neighbors = tetrahedral_neighbor_vectors(lattice)
        axis.scatter(
            [0.0],
            [0.0],
            [0.0],
            s=85,
            color=center_color,
            depthshade=False,
            label=center_name,
        )
        axis.scatter(
            neighbors[:, 0],
            neighbors[:, 1],
            neighbors[:, 2],
            s=55,
            color=neighbor_color,
            depthshade=False,
            label=neighbor_name,
        )
        for vector in neighbors:
            axis.plot(
                [0.0, vector[0]],
                [0.0, vector[1]],
                [0.0, vector[2]],
                color="0.35",
                lw=1.4,
            )
        bond_length = np.linalg.norm(neighbors[0])
        axis.set_title(
            rf"{title}: $a={lattice:.5g}$ nm, $d={bond_length:.4f}$ nm"
        )
        limit = 0.31
        axis.set(xlim=(-limit, limit), ylim=(-limit, limit), zlim=(-limit, limit))
        axis.set_xlabel(r"$x$ (nm)")
        axis.set_ylabel(r"$y$ (nm)")
        axis.set_zlabel(r"$z$ (nm)")
        axis.set_box_aspect((1.0, 1.0, 1.0))
        axis.view_init(elev=20.0, azim=35.0)
        axis.legend(frameon=False, loc="upper right")

    save(fig, "foundation-tetrahedral-crystals.pdf")


def silicon_gaas_band_edges() -> None:
    """Compare calculated local conduction minima in indirect Si and direct GaAs."""
    materials = (
        {
            "name": "Si along [100]",
            "lattice_nm": 0.5431,
            "gap_ev": 1.12,
            "minimum_fraction": 0.85,
            "mass_ratio": 0.916,
            "window_fraction": 0.10,
            "color": "#123B66",
        },
        {
            "name": "GaAs near $\\Gamma$",
            "lattice_nm": 0.56533,
            "gap_ev": 1.424,
            "minimum_fraction": 0.0,
            "mass_ratio": 0.067,
            "window_fraction": 0.10,
            "color": "#A44A17",
        },
    )

    fig, axes = plt.subplots(1, 2, figsize=(8.4, 3.5), layout="constrained")
    for axis, material in zip(axes, materials, strict=True):
        reciprocal_scale = 2.0 * np.pi / material["lattice_nm"]
        center_fraction = material["minimum_fraction"]
        fraction = np.linspace(
            center_fraction - material["window_fraction"],
            center_fraction + material["window_fraction"],
            600,
        )
        wave_vector = fraction * reciprocal_scale
        minimum = center_fraction * reciprocal_scale
        energy = local_parabolic_energy_ev(
            wave_vector,
            minimum,
            material["gap_ev"],
            material["mass_ratio"],
        )
        axis.plot(fraction, energy, color=material["color"], lw=2.0)
        axis.scatter([center_fraction], [material["gap_ev"]], color=material["color"], zorder=3)
        axis.scatter([0.0], [0.0], marker="^", color="#2E7D32", zorder=3)
        axis.text(
            0.04,
            0.05,
            r"$E_V(\Gamma)=0$",
            color="#2E7D32",
            transform=axis.transAxes,
        )
        axis.axhline(0.0, color="0.7", lw=0.7)
        axis.axvline(0.0, color="0.8", lw=0.7, ls="--")
        axis.set_xlabel(r"wave vector $k/(2\pi/a)$")
        axis.set_ylabel(r"energy relative to $E_V$ (eV)")
        axis.set_xticks(
            np.linspace(
                center_fraction - material["window_fraction"],
                center_fraction + material["window_fraction"],
                3,
            )
        )
        axis.set_title(
            rf"{material['name']}: $E_g={material['gap_ev']:.3g}$ eV, "
            rf"$m^*/m_0={material['mass_ratio']:.3g}$"
        )
        axis.set_ylim(-0.08, max(1.75, float(energy.max()) + 0.08))

    save(fig, "dos-real-semiconductor-extrema.pdf")
