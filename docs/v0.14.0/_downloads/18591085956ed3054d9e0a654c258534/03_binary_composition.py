"""
Binary-mixture composition at fixed volume fraction
===================================================

Vary the number fraction of small spheres while keeping both radii and total
volume fraction fixed. Number fraction is not volume fraction: large spheres
contribute more volume per particle. These curves are equilibrium
Percus--Yevick references, not RSA configurations.
"""

import plotly.graph_objects as go
import numpy as np
from PackLab import analytical, ureg

radii = np.array([0.1, 0.2]) * ureg.micrometer
distances = np.linspace(0, 1.5, 200) * ureg.micrometer

# %%
figure = go.Figure()
for small_fraction in (0.25, 0.5, 0.75):
    domain = analytical.PercusYevickDomain(
        size=100 * ureg.micrometer,
        radii=radii,
        volume_fraction=0.2,
        number_fractions=[small_fraction, 1 - small_fraction],
    )
    result = analytical.PercusYevickSolver(
        densities=domain.particle_densities_per_radius,
        radii=domain.radii,
        wavenumber="auto",
    ).compute(distances)
    figure.add_scatter(
        x=distances.magnitude, y=result.g[0, 1], mode="lines", name=f"small fraction = {small_fraction:.2f}"
    )
figure.update_layout(xaxis_title="separation (µm)")
figure.update_layout(yaxis_title="$g_{12}(r)$")
figure.update_layout(title="Effect of mixture composition")
figure.show()
