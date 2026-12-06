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
domain = analytical.PercusYevickDomain(
    size=100 * ureg.micrometer,
    radii=radii,
    volume_fraction=0.12,
    number_fractions=np.array([0.6, 0.4]),
)
distances = np.linspace(0.0, 2.0, 240) * ureg.micrometer
structure = analytical.PercusYevickSolver(
    densities=domain.particle_densities_per_radius,
    radii=domain.radii,
    wavenumber="auto",
).compute(distances)


# %%
# Evaluate optical amplitudes for the same size classes
# ------------------------------------------------------

dataset = scattering.compute_scattering_amplitudes(
    wavelength=532 * ureg.nanometer,
    diameters=2 * radii,
    material=1.59,
    medium=1.33,
    phi=np.linspace(-90, 90, 181) * ureg.degree,
)


# %%
# Compare the azimuth-averaged differential scattering coefficients
# ----------------------------------------------------------------

figure, axis = plt.subplots(figsize=(6.8, 3.7), layout="constrained")
for label, correlation, color, line_style in (
    ("Independent scattering", np.zeros_like(structure.H), "#4b5563", "--"),
    ("With hard-sphere correlations", structure.H, "#00747c", "-"),
):
    phi, theta, differential = dataset.get_phase_function(
        densities=structure.densities,
        H=correlation,
        wavenumber=structure.wavenumber,
        theta_points=120,
    )
    differential_values = differential.to("1/millimeter").magnitude.real
    azimuth_average = np.trapezoid(differential_values, x=theta, axis=1) / (theta[-1] - theta[0])
    axis.plot(
        np.rad2deg(phi), azimuth_average, label=label, color=color, linestyle=line_style, linewidth=2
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
