Getting started
===============

Install the base package for radius sampling, RSA simulations, and analytical
structure-factor calculations:

.. code-block:: console

   $ pip install packlab

Scattering calculations additionally require PyMieSim:

.. code-block:: console

   $ pip install "packlab[scattering]"

PackLab uses Pint-compatible quantities. Give all dimensional inputs units;
results retain them as well.

Get particle positions
----------------------

The following creates a small periodic packing of spheres with uniformly
sampled radii. It is deliberately small so it can serve as a first smoke test;
increase the domain size and proposal budget for production work.

.. code-block:: python

   from PackLab import monte_carlo, samplers
   from PackLab.units import ureg

   domain = monte_carlo.PackingDomain(
       length_x=4 * ureg.micrometer,
       length_y=4 * ureg.micrometer,
       length_z=4 * ureg.micrometer,
       use_periodic_boundaries=True,
   )
   sampler = samplers.UniformRadiusSampler(
       minimum_radius=80 * ureg.nanometer,
       maximum_radius=120 * ureg.nanometer,
   )
   options = monte_carlo.RSAOptions(
       random_seed=42,
       maximum_attempts=20_000,
       target_packing_fraction=0.08,
   )
   result = monte_carlo.RSASimulator(domain=domain, radius_sampler=sampler, options=options).run()
   print(result.positions.shape, result.stop_reason)
   assert result.target_reached
   assert 0.08 <= result.achieved_volume_fraction < 0.081

The position array has one row per sphere and three columns, with length units.
``target_reached`` distinguishes an achieved target from a run that ended on
an attempt or rejection limit. The sampler draws continuous radii and groups
them into one class for correlations. See :doc:`monte_carlo` for sampling,
statistics, and plots.

Compute a structure factor
--------------------------

Use Percus--Yevick for the bulk equilibrium structure of a hard-sphere mixture.
The output contains one reciprocal-space curve for each pair of species.

.. code-block:: python

   import numpy as np
   from PackLab import analytical, ureg

   solver = analytical.PercusYevickSolver.from_composition(
       radii=[75, 125] * ureg.nanometer,
       number_fractions=[0.6, 0.4],
       volume_fraction=0.12,
   )
   structure = solver.compute_structure_factors()
   print(structure.wavenumber.shape, structure.structure_factors.shape)

   # The cutoff for a pair of 75 nm spheres is 150 nm.
   check = solver.compute(distances=[50, 100, 200] * ureg.nanometer)
   np.testing.assert_array_equal(check.pair_correlations[0, 0, :2], [0, 0])

Use ``compute_structure_factors()`` when you only need reciprocal space.
Use ``compute(distances=...)`` when you also need real-space correlations.
See :doc:`analytical` for grid controls and model assumptions.

Predict scattering
------------------

With the scattering extra installed, combine equilibrium structure with
single-particle optical amplitudes. The default polar grid covers the full sphere.

.. code-block:: python

   import numpy as np
   from PackLab import analytical, scattering, ureg

   radii = [75, 125] * ureg.nanometer
   solver = analytical.PercusYevickSolver.from_composition(
       radii=radii,
       number_fractions=[0.6, 0.4],
       volume_fraction=0.12,
   )
   structure = solver.compute_structure_factors()
   dataset = scattering.compute_scattering_amplitudes(
       wavelength=532 * ureg.nanometer,
       diameters=2 * radii,
       material=1.59,
       medium=1.33,
   )
   angular = dataset.angular_scattering(structure=structure)
   total = dataset.scattering_coefficient(structure=structure)
   np.testing.assert_allclose(
       angular.integrate_solid_angle().to("1/meter").magnitude,
       total.to("1/meter").magnitude,
       rtol=1e-4,
   )

The total integrates over all directions. The angular integral approaches it
as the sampling grid is refined. See :doc:`scattering` for plotting and what
to do when the structure grid does not cover the optical angles.

Further guides
--------------

See :doc:`outputs` for a map of result objects, :doc:`assumptions` for the
physical and numerical limitations of each workflow, and :doc:`installation`
for Conda installation and reproducibility guidance.

.. toctree::
   :hidden:

   outputs
   installation
