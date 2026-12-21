Analytical structure factors
============================

The analytical namespace implements a Percus--Yevick hard-sphere model. It is
useful when you want a fast structure-factor calculation without generating an
explicit packing configuration.

.. code-block:: python

   import numpy as np

   from PackLab import analytical
   from PackLab.units import ureg

   radii = [100, 150] * ureg.nanometer
   number_fractions = [0.7, 0.3]
   solver = analytical.PercusYevickSolver.from_composition(
       radii=radii,
       volume_fraction=0.15,
       number_fractions=number_fractions,
   )
   distances = np.linspace(0.2, 1.5, 300) * ureg.micrometer
   result = solver.compute(distances=distances)
   partial_pair_correlations = result.pair_correlations
   partial_structure_factors = result.structure_factors
   print(partial_pair_correlations.shape)

The pair correlations have shape ``(2, 2, 300)``: the first two axes select
the pair of species and the last axis selects distance. The partial structure
factors use the same species axes and ``result.wavenumber`` for the last axis.
The convention is :math:`S_{ij}(k) = \delta_{ij} + H_{ij}(k)`.
See :doc:`percus_yevick_mathematics` for the normalization.

For reciprocal-space calculations such as optical scattering, call
``solver.compute_structure_factors()``. This skips the real-space transform
and returns empty distance and pair-correlation axes. Supply an explicit
``wavenumber`` grid when another calculation needs a particular range.

``from_composition`` uses continuous bulk densities. Use
``PercusYevickDomain`` and the direct solver constructor when you need
densities based on integer particle counts in a specified box.

With ``wavenumber="auto"``, PackLab uses zero as the minimum,
one twentieth of the smallest particle radius as the real-space resolution, and
12 samples per sinc-kernel oscillation at the largest requested distance. Pass
``radial_resolution=...`` or ``samples_per_oscillation=...`` to tune that
selection. ``make_wavenumber_grid`` remains available when you need to provide
the grid explicitly. The solver emits a ``RuntimeWarning`` when an explicit
grid has fewer than eight samples per sinc-kernel oscillation.

The model assumes an idealised hard-sphere fluid. It is therefore a useful
reference for Monte-Carlo results, rather than a replacement for an RSA
configuration with finite size, boundaries, and a chosen radius sampler.

Examples
--------

The analytical gallery starts with the two common equilibrium cases:

* :ref:`sphx_glr_gallery_analytical_01_monodisperse_volume_fraction.py`
  shows how density changes the monodisperse pair correlation.
* :ref:`sphx_glr_gallery_analytical_02_binary_mixture_pair_correlations.py`
  resolves like- and unlike-species correlations in a binary mixture.
* :ref:`sphx_glr_gallery_analytical_analytical_poly_disperse.py` converts a
  continuous size distribution to a multi-class mixture.

Use :doc:`scattering` when the Percus--Yevick correlation tensor is to be
combined with optical single-particle amplitudes.

Mathematical guide
------------------

See :doc:`percus_yevick_mathematics` for the closure, matrix normalization,
Fourier transforms, and numerical convergence requirements.
