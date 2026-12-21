Understanding results
=====================

PackLab keeps physical inputs, generated configurations, and derived
correlations separate. This page maps the result objects returned by each
public workflow.

RSA and Metropolis results
--------------------------

``RSASimulator.run()`` and ``MetropolisSimulator.run()`` return a
``PackingResult`` representing one explicit sphere configuration:

.. code-block:: python

   result = monte_carlo.RSASimulator(domain, sampler, options).run()
   positions = result.positions       # shape: (number_of_spheres, 3)
   radii = result.radii               # shape: (number_of_spheres,)
   statistics = result.statistics
   centers, g_ij = result.compute_partial_pair_correlations(n_bins=80)

``positions`` and ``radii`` identify the actual packing. ``statistics``
contains summary quantities such as sphere count and geometric packing
fraction. ``centers`` carries length units and ``g_ij`` has shape
``(number_of_classes, number_of_classes, number_of_bins)``.

All plotting helpers return interactive Plotly figures. Save a figure as HTML
to retain rotation and zoom. Pass a Plotly figure to the sampler with
``plot_histogram(figure=figure, marker_color="blue")``.

.. code-block:: python

   figure = result.plot_packing(show=False)
   figure.write_html("packing.html")

Percus--Yevick results
----------------------

``PercusYevickSolver.compute(...)`` returns the analytical result evaluated on
the requested distance and wavenumber grids:

.. code-block:: python

   py_result = solver.compute(distances)
   distances = py_result.distances
   wavenumber = py_result.wavenumber
   partial_g = py_result.pair_correlations
   partial_structure_factors = py_result.structure_factors

For a mixture with :math:`K` size classes, both arrays start with the species
pair axes. The final axis selects distance for pair correlations and wavenumber
for structure factors. Match
the class ordering to the radii and number fractions supplied to the domain.
The result is an analytical equilibrium reference, not a generated sphere
configuration.

Scattering results
------------------

``compute_scattering_amplitudes`` returns a ``ScatteringDataset`` containing
one item per requested diameter. Use a structure result to compute the
angle-resolved scattering coefficient:

.. code-block:: python

   angular = dataset.angular_scattering(structure=py_result)
   polar_angles = angular.polar_angles
   azimuth_angles = angular.azimuth_angles
   coefficient = angular.differential_scattering_coefficient

The coefficient has units of inverse length per steradian and shape
``(n_polar_angles, n_azimuth_angles)``. Its interpretation follows the optical
inputs and the model that produced the supplied structure.
