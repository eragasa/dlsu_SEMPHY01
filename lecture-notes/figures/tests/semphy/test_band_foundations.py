from __future__ import annotations

from collections.abc import Callable
from pathlib import Path

import numpy as np
import pytest
from semphy import band_foundations


@pytest.mark.parametrize(
    ("recipe", "filename"),
    [
        (band_foundations.piab_spectrum, "foundation-piab-spectrum.pdf"),
        (
            band_foundations.boundary_conditions,
            "foundation-boundary-conditions.pdf",
        ),
        (band_foundations.bloch_wave, "foundation-bloch-wave.pdf"),
        (
            band_foundations.hydrogen_to_molecular_orbitals,
            "foundation-hydrogen-to-h2.pdf",
        ),
        (
            band_foundations.two_site_splitting,
            "foundation-two-site-splitting.pdf",
        ),
        (band_foundations.levels_to_band, "foundation-levels-to-band.pdf"),
        (band_foundations.dimerized_bands, "foundation-dimerized-bands.pdf"),
    ],
)
def test_recipe_writes_a_nonempty_pdf(
    recipe: Callable[[], None],
    filename: str,
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    monkeypatch.setattr(band_foundations, "FIGURE_DIR", tmp_path)

    recipe()

    output = tmp_path / filename
    assert output.is_file()
    assert output.stat().st_size > 1_000


def test_hydrogenic_overlap_has_physical_limits() -> None:
    separations = np.array([0.0, 1.40, 2.0, 5.0, 20.0])
    overlaps = np.array(
        [band_foundations.hydrogenic_1s_overlap(value) for value in separations]
    )

    assert overlaps[0] == pytest.approx(1.0)
    assert overlaps[1] == pytest.approx(0.7529427299)
    assert np.all(np.diff(overlaps) < 0.0)
    assert overlaps[-1] < 1.0e-6


def test_hydrogenic_overlap_rejects_negative_separation() -> None:
    with pytest.raises(ValueError, match="non-negative"):
        band_foundations.hydrogenic_1s_overlap(-0.1)
