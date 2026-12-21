"""
PackLab Percus--Yevick versus the Tsang et al. reference
=========================================================

This validation example compares PackLab's Percus--Yevick (PY) solution for a
binary hard-sphere mixture with manually digitised PY curves from Figure 8.3.4
of Tsang, Kong, Ding, and Ao (2001).  The book uses radii
:math:`a_2 = 2a_1`, partial volume fractions :math:`f_1=0.2` and
:math:`f_2=0.1`, and reduced separation :math:`r/(2a_1)`.

The digitised values originate from a printed figure, rather than the source
numerical data, so this is a visual reference comparison rather than a
high-precision error benchmark.
"""

import os
from pathlib import Path

import plotly.graph_objects as go
import numpy as np

from PackLab import analytical, ureg


# %%
# Load the digitised reference data
# ---------------------------------

if "PACKLAB_DOCS_ROOT" in os.environ:
    docs_root = Path(os.environ["PACKLAB_DOCS_ROOT"])
else:
    docs_root = Path(__file__).resolve().parents[2]
data_path = docs_root / "manuscript" / "softwareX" / "data" / "tsang_2001_figure_8_3_4_digitized.csv"
digitized = np.genfromtxt(data_path, delimiter=",", names=True, dtype=None, encoding="utf-8")


# %%
# Match the mixture and calculate PackLab's PY solution
# ------------------------------------------------------

radii = np.array([1.0, 2.0]) * ureg.micrometer
partial_volume_fractions = np.array([0.2, 0.1])

# The book reports partial *volume* fractions. Convert them to the number
# fractions required by the mixture solver, n_i proportional to f_i/a_i^3.
number_fractions = partial_volume_fractions / radii.to("micrometer").magnitude ** 3
number_fractions /= number_fractions.sum()

domain = analytical.PercusYevickDomain(
    size=100_000 * ureg.micrometer,
    radii=radii,
    volume_fraction=partial_volume_fractions.sum(),
    number_fractions=number_fractions,
)
reduced_separation = np.linspace(0.0, 5.0, 500)
result = analytical.PercusYevickSolver(
    densities=domain.particle_densities_per_radius,
    radii=domain.radii,
    wavenumber="auto",
).compute(reduced_separation * 2.0 * radii[0])


# %%
# Compare all three partial correlations
# --------------------------------------

figure = go.Figure()
curves = (
    (r"$g_{11}$", "g11", (0, 0), "C0", "-.", "^"),
    (r"$g_{12}$", "g12", (0, 1), "C1", "--", "s"),
    (r"$g_{22}$", "g22", (1, 1), "C4", "-", "o"),
)

for label, component_pair, indices, colour, line_style, marker in curves:
    figure.add_scatter(x=reduced_separation, y=result.g[indices], mode="lines", name="PackLab " + label)
    reference = digitized[digitized["component_pair"] == component_pair]
    figure.add_scatter(
        x=reference["reduced_separation"], y=reference["g_ij"], mode="markers", name="Tsang " + label
    )

figure.add_hline(y=1.0)
figure.update_layout(xaxis_range=(0.0, 5.0))
figure.update_layout(yaxis_range=(0.0, 3.5))
figure.update_layout(xaxis_title="reduced separation $r/(2a_1)$")
figure.update_layout(yaxis_title="partial correlation $g_{ij}(r)$")
figure.update_layout(title="PackLab and digitised Tsang et al. PY reference")
figure.show()
