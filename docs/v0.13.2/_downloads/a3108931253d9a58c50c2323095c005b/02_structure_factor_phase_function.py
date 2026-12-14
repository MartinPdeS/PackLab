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
figure, axis = plt.subplots(figsize=(7.8, 4.5), layout="constrained")
correlation_color = "#00747c"
axis.fill_between(
    polar_angles, corrected, independent, where=independent >= corrected,
    interpolate=True, color=correlation_color, alpha=0.13,
)
axis.plot(polar_angles, independent, "--", color="#4b5563", linewidth=2, label="Independent")
axis.plot(polar_angles, corrected, color=correlation_color, linewidth=2.3, label="With correlations")
axis.set(
    xlabel="Polar scattering angle (°)",
    ylabel="Differential scattering coefficient\n" r"($\mathrm{mm}^{-1}\,\mathrm{sr}^{-1}$)",
    xlim=(0, 180),
    ylim=(0, None),
    xticks=(0, 45, 90, 135, 180),
)
axis.grid(alpha=0.2)
axis.set_axisbelow(True)
axis.legend(loc="upper right", ncols=2, frameon=False)
axis.annotate(
    f"{-relative_change[0]:.0f}% lower at 0°",
    xy=(0, corrected[0]),
    xytext=(30, 42),
    color=correlation_color,
    weight="semibold",
    arrowprops={"arrowstyle": "->", "color": correlation_color, "shrinkB": 4},
)

inset = axis.inset_axes((0.55, 0.30, 0.40, 0.47))
inset.axhline(0, color="#4b5563", linewidth=0.8, linestyle="--")
inset.plot(polar_angles, relative_change, color=correlation_color, linewidth=2)
inset.set(
    title="Change vs. independent (%)",
    xlim=(0, 180),
    xticks=(0, 90, 180),
    xticklabels=("0°", "90°", "180°"),
    yticks=(-60, -30, 0),
)
inset.grid(axis="y", alpha=0.2)
inset.set_axisbelow(True)
