# DLSU SEMPHY01

Course repository for DLSU course `SEMPHY01`.

## `dlsu_AY20262026T1`

Long Assessment 1 is consolidated in
[`dlsu_AY20262026T1/LA1/`](dlsu_AY20262026T1/LA1/). Its assessment brief,
notebooks, colocated NumPy/SciPy support modules, tests, data, figures,
dependency list, and report template are all contained under that directory.

Start from the assessment root so notebook imports and relative paths remain
consistent:

```bash
cd dlsu_AY20262026T1/LA1
python3.14 -m pip install -r requirements.txt
pytest
```

With `uv`, launch JupyterLab from the same directory:

```bash
cd dlsu_AY20262026T1/LA1
uv run --python 3.14 --with-requirements requirements.txt jupyter lab
```

See the [LA1 workspace guide](dlsu_AY20262026T1/LA1/README.md) for the complete
layout and build commands.

Long Assessment 2 continues from the submitted LA1 equilibrium state into
transport, recombination, p--n-junction electrostatics, diode current, stored
charge, and switching prediction. Its assessment brief, data templates,
self-contained Si/GaAs example notebooks, local model, tests, and figures are
under [`dlsu_AY20262026T1/LA2/`](dlsu_AY20262026T1/LA2/).

The developing course manuscript is at the repository root in
[`lecture-notes/`](lecture-notes/). Its opening sequence connects the particle
in a box to Bloch states and HOMO--LUMO levels to tight-binding bands before
introducing density of states and equilibrium carrier statistics. It then
opens the transport sequence with Brownian motion, Fick's law, matrix diffusion,
and semiconductor drift--diffusion currents before treating measured mobility,
Hall response, generation--recombination, barrier transport, space charge, and
high-field effects. The device sequence then develops equilibrium p--n
junctions, depletion capacitance, diode current, charge storage, breakdown, and
heterojunctions, followed by an extension to magnetic order, spin--orbit
coupling, and spin textures. Each published figure has a student-facing
reproduction notebook identified by a footnote in its caption; see the
[lecture-note workflow](lecture-notes/README.md).

The lecture-note Python environment is locked for Python 3.14, and manuscript
builds use a frozen TeX Live 2025 package set.  A single command installs the
canonical environments, executes all notebooks, verifies generated figures and
physical invariants, and compiles the manuscript:

```bash
cd lecture-notes
./scripts/verify.sh
```

The same verification runs in GitHub Actions for lecture-note changes.
Validated manuscript releases are published from tags named
`semphy_lecture_notes_vMAJOR.MINOR.PATCH`; see the lecture-note workflow guide
for the release procedure.

## Historical material

Historical source material is preserved without normalization under
[`legacy/`](legacy/).
