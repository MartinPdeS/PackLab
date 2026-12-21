"""
Convergence of the Percus--Yevick reference
===========================================

Before comparing an RSA estimate to an analytical reference, verify that the
numerical inverse transform used by the Percus--Yevick calculation is resolved.
This example compares the beginner-friendly ``wavenumber="auto"`` grid with a
twice-refined grid on the same hard-sphere mixture.

This is a *numerical* convergence check for Percus--Yevick, not a claim that
RSA converges to Percus--Yevick. RSA and Percus--Yevick remain distinct models.
"""

import plotly.graph_objects as go
import numpy as np

from PackLab import analytical, ureg


# %%
# Define one mixture and a real-space support
# --------------------------------------------

radii = np.array([0.75, 1.5]) * ureg.micrometer
number_fractions = np.array([0.5, 0.5])
volume_fraction = 0.15
domain = analytical.PercusYevickDomain(
    size=100_000 * ureg.micrometer,
    radii=radii,
    volume_fraction=volume_fraction,
    number_fractions=number_fractions,
)
distances = np.linspace(0.0, 12.0, 240) * ureg.micrometer

automatic = analytical.PercusYevickSolver(
    densities=domain.particle_densities_per_radius,
    radii=domain.radii,
    wavenumber="auto",
).compute(distances)

refined_grid = analytical.make_wavenumber_grid(
    radial_resolution=domain.radii.min() / 20,
    maximum_distance=distances.max(),
    samples_per_oscillation=24,
)
refined = analytical.PercusYevickSolver(
    densities=domain.particle_densities_per_radius,
    radii=domain.radii,
    wavenumber=refined_grid,
).compute(distances)

print(f"Automatic grid: {len(automatic.wavenumber)} wavenumber points")
print(f"Refined grid:   {len(refined.wavenumber)} wavenumber points")


# %%
# Plot the reference and its refinement error
# -------------------------------------------
# Agreement away from hard-core discontinuities indicates that the default grid
# is sufficiently resolved for this radial range. If it is not, decrease
# ``radial_resolution`` or increase ``samples_per_oscillation``.

curves = go.Figure()
errors = go.Figure()

for i, j in ((0, 0), (0, 1), (1, 1)):
    label = rf"$g_{{{i}{j}}}$"
    curves.add_scatter(
        x=distances.to("micrometer").magnitude, y=automatic.g[i, j], mode="lines", name=f"auto {label}"
    )
    curves.add_scatter(
        x=distances.to("micrometer").magnitude, y=refined.g[i, j], mode="lines", name=None, line_dash="dash"
    )
    errors.add_scatter(
        x=distances.to("micrometer").magnitude,
        y=np.maximum(np.abs(automatic.g[i, j] - refined.g[i, j]), 1e-12),
        mode="lines",
        name=label,
    )
    errors.update_yaxes(type="log")

curves.update_layout(title="Automatic grid (colour) and refined grid (dashed)")
curves.update_layout(xaxis_title="separation $r$ [$\\mu$m]")
curves.update_layout(yaxis_title="$g_{ij}(r)$")

errors.update_layout(title="Absolute change after grid refinement")
errors.update_layout(xaxis_title="separation $r$ [$\\mu$m]")
errors.update_layout(yaxis_title="$|g_{ij}^{auto} - g_{ij}^{refined}|$")
curves.show()
errors.show()
