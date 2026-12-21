"""
Check the reciprocal grid and particle mesh
===========================================

For a periodic cube of side L the first nonzero wavenumber is 2π/L.
The particle mesh approximates direct summation on the same lattice.
Compare their errors as the mesh is refined. The plotted interval for
the pair correlation is pointwise across independent RSA replicas.
"""

import numpy as np
from PackLab import Mixture, monte_carlo, ureg

mixture = Mixture(radii=[100, 150] * ureg.nanometer, number_fractions=[0.6, 0.4], volume_fraction=0.1)
template = mixture.rsa(box_size=3 * ureg.micrometer, seed=10)
ensemble = monte_carlo.Ensemble(simulator=template, number_of_realizations=8, workers=2, seed=42).run()
estimate = ensemble.compute_pair_correlations(n_bins=32, maximum_pairs=0)
estimate.plot(pair=(0, 1)).show()

# %%
packing = ensemble.packings[0]
direct = packing.compute_structure_factors(method="direct", max_index=3)
for size in (16, 32, 64):
    mesh = packing.compute_structure_factors(method="fft", mesh_size=size, max_index=3)
    print(size, "cells per edge, largest absolute error", np.max(np.abs(mesh.S - direct.S)))
direct.plot().show()

# %%
# The cross section includes periodic images. The probe map reports occupied
# volume fractions for overlapping spherical windows of radius 400 nm.

packing.geometry.plot_section(z=1 * ureg.micrometer).show()
packing.geometry.plot_windows(radius=400 * ureg.nanometer, samples=400, seed=20).show()
