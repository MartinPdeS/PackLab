"""
Analytical wavenumber-grid cost
===============================

Time a fixed binary mixture on increasingly fine manual grids. Grid spacing
resolves at least 12 samples per longest-distance oscillation; decreasing the
real-space resolution increases the high-wavenumber cutoff. The median of
three runs is a timing measure, not an accuracy assessment. Report machine,
software versions and thread settings when comparing measurements.
"""

from time import perf_counter
import plotly.graph_objects as go
import numpy as np
from PackLab import analytical, ureg

radii = np.array([0.1, 0.2]) * ureg.micrometer
domain = analytical.PercusYevickDomain(
    size=100 * ureg.micrometer, radii=radii, volume_fraction=0.2, number_fractions=[0.5, 0.5]
)
distances = np.linspace(0, 1.5, 150) * ureg.micrometer
counts, timings = [], []
for divisor in (5, 10, 15, 20):
    grid = analytical.make_wavenumber_grid(radii.min() / divisor, distances.max(), 12)
    solver = analytical.PercusYevickSolver(
        densities=domain.particle_densities_per_radius, radii=radii, wavenumber=grid
    )
    runs = []
    for _ in range(3):
        start = perf_counter()
        solver.compute(distances)
        runs.append(perf_counter() - start)
    counts.append(len(grid))
    timings.append(np.median(runs))
    print(f"{len(grid)} wavenumbers: median {timings[-1]:.4f} s")

# %%
figure = go.Figure()
figure.add_scatter(x=counts, y=timings, mode="lines+markers", name=None)
figure.update_layout(xaxis_title="wavenumber points")
figure.update_layout(yaxis_title="median wall time (s)")
figure.update_layout(title="Grid resolution and evaluation cost")
figure.show()
