Scattering calculations
=======================

Scattering support is an optional integration with PyMieSim. Install it with:

.. code-block:: console

   $ pip install "packlab[scattering]"

``compute_scattering_amplitudes`` returns the single-particle amplitudes for
each diameter. Pass an analytical or empirical structure result to
``scattering_coefficient`` or ``angular_scattering`` to apply the mixture
correction. The diameters must match the structure radii in species order.

.. code-block:: python

   from PackLab import analytical, scattering, ureg

   radii = [50, 100] * ureg.nanometer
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
   coefficient = dataset.scattering_coefficient(structure=structure)
   angular = dataset.angular_scattering(structure=structure)
   independent = dataset.angular_scattering(structure=structure, include_correlations=False)

The default polar grid spans 0° (forward) to 180° (backward). Pass
``polar_angles`` to set the resolution or restrict the angular distribution
to an interval. A total coefficient with correlations requires both endpoints.
``angular.polar_angles`` and ``angular.azimuth_angles`` are unit-bearing
coordinates for ``angular.differential_scattering_coefficient``.

Use ``angular.azimuth_average()`` to plot one value per polar angle, and
``angular.integrate_solid_angle()`` to integrate over the sampled angle grid.
On a partial polar grid, the integral covers that interval.

Choosing a wavenumber grid
--------------------------

The correlation grid must cover the momentum transfer
:math:`q=2k\sin(\phi/2)` for the angles used, with :math:`k` the optical
wavenumber in the medium. Read the bounds in inverse meters from
``dataset.required_wavenumber_range``. An insufficient grid raises an error
with both available and required bounds.

For Percus--Yevick, use an explicit grid that covers those bounds:

.. code-block:: python

   import numpy as np

   lower, upper = dataset.required_wavenumber_range.to("1/meter").magnitude
   wavenumber = np.linspace(lower, upper, 501) / ureg.meter
   solver = analytical.PercusYevickSolver.from_composition(
       radii=radii,
       number_fractions=[0.6, 0.4],
       volume_fraction=0.12,
       wavenumber=wavenumber,
   )
   structure = solver.compute_structure_factors()

Refine the grid to check that the scattering prediction has converged.
For an empirical structure, the radial bin width sets the automatic grid's
upper bound, and the sampled correlation range sets its reciprocal spacing.
Finer radial bins can extend the grid. Check the effect of binning and box
size on the predicted scattering before using the extended range.

The low-level array methods also accept density, correlation, and wavenumber
arrays directly. The legacy ``phi`` input for the amplitude calculation
measures angles from the transverse plane.

Examples
--------

* :ref:`sphx_glr_gallery_scattering_01_single_particle_amplitudes.py`
  evaluates amplitudes and cross sections for individual sphere diameters.
* :ref:`sphx_glr_gallery_scattering_02_structure_factor_phase_function.py`
  shows how a binary Percus--Yevick mixture changes the angular distribution
  relative to independent scattering.
