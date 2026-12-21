"""
Single-particle scattering amplitudes
========================================

Evaluate the far-field amplitudes of a dielectric sphere and inspect its
scattering cross section. This example uses PackLab's optional PyMieSim
integration and does not require a packing configuration.
"""

import plotly.graph_objects as go
import numpy as np

from PackLab import scattering, ureg


# %%
# Evaluate amplitude functions for two sphere diameters
# -----------------------------------------------------

diameters = np.array([150, 300]) * ureg.nanometer
dataset = scattering.compute_scattering_amplitudes(
    wavelength=532 * ureg.nanometer,
    diameters=diameters,
    material=1.59,
    medium=1.33,
    phi=np.linspace(-90, 90, 181) * ureg.degree,
)


# %%
# Plot the polarisation-resolved amplitudes for one diameter
# -----------------------------------------------------------

figure = dataset[0].plot()
figure.update_layout(title="Amplitude functions for a 150 nm sphere")
figure.show()


# %%
# Compare scattering cross sections across the diameter grid
# -----------------------------------------------------------

dataset.process()

# %%
figure = go.Figure()
figure.add_scatter(
    x=diameters.to("nanometer").magnitude,
    y=dataset.Csca.to("nanometer**2").magnitude,
    mode="lines+markers",
    name=None,
)
figure.update_layout(xaxis_title="sphere diameter (nm)")
figure.update_layout(yaxis_title="scattering cross section (nm$^2$)")
figure.update_layout(title="Single-particle scattering cross section")
figure.show()
