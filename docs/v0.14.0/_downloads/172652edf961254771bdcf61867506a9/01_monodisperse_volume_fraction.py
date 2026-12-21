"""
Monodisperse Percus--Yevick fluid at several densities
======================================================

This example shows how the radial distribution function of an equilibrium
hard-sphere fluid changes with volume fraction.  At higher density, the first
neighbour shell becomes more pronounced.  Each curve is an independent
Percus--Yevick calculation; it is not an RSA packing trajectory.
"""

import plotly.graph_objects as go
import numpy as np

from PackLab import analytical, ureg


# %%
# Solve a one-radius fluid for several volume fractions
# -----------------------------------------------------

radius = 100 * ureg.nanometer
distances = np.linspace(0.0, 1.2, 240) * ureg.micrometer
volume_fractions = (0.05, 0.20, 0.40)

# %%
figure = go.Figure()
for volume_fraction in volume_fractions:
    domain = analytical.PercusYevickDomain(
        size=50 * ureg.micrometer,
        radii=np.array([radius.magnitude]) * radius.units,
        volume_fraction=volume_fraction,
        number_fractions=np.array([1.0]),
    )
    result = analytical.PercusYevickSolver(
        densities=domain.particle_densities_per_radius,
        radii=domain.radii,
        wavenumber="auto",
    ).compute(distances)
    figure.add_scatter(
        x=distances.to("micrometer").magnitude,
        y=result.g[0, 0],
        mode="lines",
        name=f"$\\phi={volume_fraction:.2f}$",
    )

figure.add_vline(x=2 * radius.to("micrometer").magnitude)
figure.update_layout(xaxis_title="separation $r$ ($\\mu$m)")
figure.update_layout(yaxis_title="pair correlation $g(r)$")
figure.update_layout(title="Monodisperse Percus--Yevick hard-sphere fluid")
figure.show()
