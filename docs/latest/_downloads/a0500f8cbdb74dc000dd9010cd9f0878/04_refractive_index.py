"""
Effect of optical contrast
==========================

Change the sphere refractive index at fixed diameter, wavelength, and medium.
The resulting cross sections describe isolated spheres, without structural
correlations between particles.
"""

import plotly.graph_objects as go
import numpy as np
from PackLab import scattering, ureg

indices = [1.36, 1.42, 1.50, 1.59, 1.70]
cross_sections = []
for index in indices:
    dataset = scattering.compute_scattering_amplitudes(
        wavelength=532 * ureg.nanometer,
        diameters=np.array([200]) * ureg.nanometer,
        material=index,
        medium=1.33,
        phi=np.linspace(-90, 90, 181) * ureg.degree,
    )
    dataset.process()
    cross_sections.append(dataset.Csca.to("nanometer**2").magnitude[0])

# %%
figure = go.Figure()
figure.add_scatter(x=indices, y=cross_sections, mode="lines+markers", name=None)
figure.update_layout(xaxis_title="sphere refractive index")
figure.update_layout(yaxis_title="scattering cross section (nm²)")
figure.update_layout(title="Optical contrast in a medium of index 1.33")
figure.show()
