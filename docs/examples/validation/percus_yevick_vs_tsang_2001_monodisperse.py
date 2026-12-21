"""
PackLab monodisperse Percus--Yevick versus Tsang et al.
=======================================================

This example compares PackLab's monodisperse Percus--Yevick (PY) solution with
digitised PY curves from Figure 8.1.3 of Tsang, Kong, Ding, and Ao (2001).
The two reference cases use volume fractions :math:`f=0.2` and :math:`f=0.3`
and the reduced separation :math:`r/b`, where :math:`b` is the sphere diameter.

The digitised curves come from a printed figure, so they support a visual
comparison rather than a high-precision numerical error estimate.
"""

import os
from pathlib import Path

import plotly.graph_objects as go
import numpy as np

from PackLab import analytical, ureg


# %%
# Load the digitised PY curves
# ----------------------------

if "PACKLAB_DOCS_ROOT" in os.environ:
    docs_root = Path(os.environ["PACKLAB_DOCS_ROOT"])
else:
    docs_root = Path(__file__).resolve().parents[2]
data_path = docs_root / "manuscript" / "softwareX" / "data" / "tsang_2001_figure_8_1_3_digitized.csv"
digitized = np.genfromtxt(data_path, delimiter=",", names=True, dtype=None, encoding="utf-8")


# %%
# Evaluate the matching PackLab PY solutions
# ------------------------------------------

radii = np.array([1.0]) * ureg.micrometer
reduced_separation = np.linspace(0.0, 5.0, 500)
cases = ((0.2, "C0", ":", "o"), (0.3, "C1", "-", "s"))

# %%
figure = go.Figure()
for volume_fraction, colour, line_style, marker in cases:
    domain = analytical.PercusYevickDomain(
        size=100_000 * ureg.micrometer,
        radii=radii,
        volume_fraction=volume_fraction,
        number_fractions=np.array([1.0]),
    )
    result = analytical.PercusYevickSolver(
        densities=domain.particle_densities_per_radius,
        radii=domain.radii,
        wavenumber="auto",
    ).compute(reduced_separation * 2.0 * radii[0])
    figure.add_scatter(
        x=reduced_separation, y=result.g[0, 0], mode="lines", name="PackLab " + str(volume_fraction)
    )

    reference = digitized[np.isclose(digitized["volume_fraction"], volume_fraction)]
    figure.add_scatter(
        x=reference["reduced_separation"],
        y=reference["g_r"],
        mode="markers",
        name="Tsang " + str(volume_fraction),
    )

figure.add_hline(y=1.0)
figure.update_layout(xaxis_range=(0.0, 5.0))
figure.update_layout(yaxis_range=(0.0, 3.5))
figure.update_layout(xaxis_title="reduced separation $r/b$")
figure.update_layout(yaxis_title="pair correlation $g(r)$")
figure.update_layout(title="PackLab and digitised Tsang et al. PY reference")
figure.show()
