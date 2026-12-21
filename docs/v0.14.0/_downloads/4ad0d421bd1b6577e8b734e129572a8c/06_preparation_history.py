"""
Does preparation history change predicted scattering?
=====================================================

Compare one RSA deposit and one later Metropolis state in the same periodic
box. The particle count and radii stay fixed. The Percus–Yevick reference
uses the measured density. A short trajectory illustrates the calculation.
Independent chains, box-size checks and a radial resolution study are needed
to distinguish preparation effects from finite sampling. The correction
neglects recurrent scattering and near-field coupling.
"""

import numpy as np
from PackLab import Mixture, analytical, monte_carlo, scattering, ureg

mixture = Mixture(radii=[100] * ureg.nanometer, number_fractions=[1], volume_fraction=0.08)
deposit = mixture.rsa(box_size=3 * ureg.micrometer, seed=13).run()
options = monte_carlo.MetropolisOptions(
    random_seed=14, number_of_sweeps=100, maximum_displacement=50 * ureg.nanometer
)
chain = monte_carlo.MetropolisSimulator.from_packing(packing=deposit, options=options)
later = chain.run()
optics = dict(wavelength=532 * ureg.nanometer, particle_index=1.59, medium_index=1.33)

# %%
# Both empirical transforms include the forward direction. Inspect their
# smallest covariance eigenvalues for signs of truncation artifacts.

structures = {}
for label, packing in (("RSA", deposit), ("Metropolis", later)):
    model = scattering.Model.from_packing(packing=packing, n_bins=100, maximum_pairs=0, **optics)
    structures[label] = model.structure
    diagnostic = model.structure.diagnose_structure_factors()
    print(label, "minimum eigenvalue", np.min(diagnostic.minimum_eigenvalues))

solver = analytical.PercusYevickSolver.from_packing(packing=deposit)
structures["Percus–Yevick"] = solver.compute_structure_factors()
results = scattering.compare(structures=structures, optical_properties=optics)
for label, result in results.items():
    print(label, "transport mean free path", result.transport_mean_free_path.to("micrometer"))
results.plot_phase_functions().show()
