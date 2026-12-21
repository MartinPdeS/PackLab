"""
Binary-mixture Percus--Yevick pair correlations
================================================

Evaluate the three distinct partial pair correlations of a binary hard-sphere
mixture.  The hard-core cutoffs occur at the corresponding contact distances
:math:`2a_1`, :math:`a_1+a_2`, and :math:`2a_2`.
"""

import plotly.graph_objects as go
import numpy as np
from PackLab import analytical, ureg


# %%
# Define and solve a binary equilibrium reference
# ------------------------------------------------

radii = np.array([75, 140]) * ureg.nanometer
solver = analytical.PercusYevickSolver.from_composition(
    radii=radii,
    volume_fraction=0.25,
    number_fractions=[0.7, 0.3],
)
distances = np.linspace(0.0, 1.5, 300) * ureg.micrometer
result = solver.compute(distances=distances)
pair_correlations = result.pair_correlations


# %%
# Compare like- and unlike-species correlations
# ----------------------------------------------

figure = go.Figure()
for i, j, label in ((0, 0, r"$g_{11}$"), (0, 1, r"$g_{12}$"), (1, 1, r"$g_{22}$")):
    figure.add_scatter(
        x=distances.to("micrometer").magnitude, y=pair_correlations[i, j], mode="lines", name=label
    )

figure.update_layout(xaxis_title="separation $r$ ($\\mu$m)")
figure.update_layout(yaxis_title="partial pair correlation $g_{ij}(r)$")
figure.update_layout(title="Binary Percus--Yevick hard-sphere mixture")
figure.show()
