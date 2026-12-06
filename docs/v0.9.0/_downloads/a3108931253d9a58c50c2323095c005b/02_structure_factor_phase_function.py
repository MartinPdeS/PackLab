"""
Mixture phase function with a structure factor
==============================================

Compare independent scattering with a Percus--Yevick correction for a
binary hard-sphere mixture. Both calculations use the same particle amplitudes
and number densities. The curves show absolute differential scattering
coefficients so the change in scattering strength is visible.
"""

import matplotlib.pyplot as plt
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

figure, axis = plt.subplots(figsize=(6.8, 3.7), layout="constrained")
for label, include_correlations, color, line_style in (
    ("Independent scattering", False, "#4b5563", "--"),
    ("With hard-sphere correlations", True, "#00747c", "-"),
):
    result = dataset.angular_scattering(
        structure=structure, include_correlations=include_correlations, azimuth_samples=120
    )
    polar_angles = result.polar_angles.to("degree").magnitude
    azimuth_angles = result.azimuth_angles.to("radian").magnitude
    differential = result.differential_scattering_coefficient.to("1/millimeter/steradian").magnitude
    azimuth_average = np.trapezoid(differential, x=azimuth_angles, axis=1) / (2 * np.pi)
    axis.plot(
        polar_angles, azimuth_average, label=label, color=color, linestyle=line_style, linewidth=2
    )

axis.set(
    xlabel="Polar scattering angle (°)",
    ylabel="Differential scattering coefficient\n" r"($\mathrm{mm}^{-1}\,\mathrm{sr}^{-1}$)",
    xlim=(0, 180),
    ylim=(0, None),
    xticks=(0, 45, 90, 135, 180),
)
axis.grid(alpha=0.2)
axis.legend(loc="upper right")
