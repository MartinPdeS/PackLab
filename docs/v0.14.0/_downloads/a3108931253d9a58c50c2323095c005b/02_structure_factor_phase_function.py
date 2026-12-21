"""
Mixture phase function with a structure factor
==============================================

Compare independent scattering with a Percus--Yevick correction for a
binary hard-sphere mixture. Both calculations use the same particle amplitudes
and number densities. The curves show absolute differential scattering
coefficients so the change in scattering strength is visible.
"""

import plotly.graph_objects as go
import numpy as np
from PackLab import analytical, scattering, ureg


# %%
# Calculate the Percus--Yevick mixture structure
# -----------------------------------------------

radii = np.array([75, 125]) * ureg.nanometer
solver = analytical.PercusYevickSolver.from_composition(
    radii=radii,
    volume_fraction=0.12,
    number_fractions=[0.6, 0.4],
)
structure = solver.compute_structure_factors()


# %%
# Evaluate optical amplitudes for the same size classes
# ------------------------------------------------------

dataset = scattering.compute_scattering_amplitudes(
    wavelength=532 * ureg.nanometer,
    diameters=2 * radii,
    material=1.59,
    medium=1.33,
    polar_angles=np.linspace(0, 180, 181) * ureg.degree,
)


# %%
# Compare the azimuth-averaged differential scattering coefficients
# -----------------------------------------------------------------

independent_result = dataset.angular_scattering(
    structure=structure, include_correlations=False, azimuth_samples=120
)
corrected_result = dataset.angular_scattering(structure=structure, azimuth_samples=120)
polar_angles = corrected_result.polar_angles.to("degree").magnitude
independent = independent_result.azimuth_average().to("1/millimeter/steradian").magnitude
corrected = corrected_result.azimuth_average().to("1/millimeter/steradian").magnitude
relative_change = np.divide(
    100 * (corrected - independent),
    independent,
    out=np.full_like(independent, np.nan),
    where=independent > 0,
)

# %%
figure = go.Figure()
figure.add_scatter(x=polar_angles, y=independent, name="Independent", line_dash="dash")
figure.add_scatter(x=polar_angles, y=corrected, name="With correlations", line_color="#00747c")
figure.add_scatter(x=polar_angles, y=relative_change, xaxis="x2", yaxis="y2", name="Change (%)")
figure.update_layout(
    xaxis_title="Polar scattering angle (°)",
    yaxis_title="Differential scattering (mm⁻¹ sr⁻¹)",
    xaxis2=dict(domain=[0.58, 0.96], anchor="y2", title="Angle (°)"),
    yaxis2=dict(domain=[0.34, 0.82], anchor="x2", title="Change (%)"),
)
if __name__ == "__main__":
    figure.show()
