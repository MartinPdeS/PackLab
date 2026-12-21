From a mixture to a measured structure
======================================

Start with a requested number composition and measure what the box contains
after deposition. Larger spheres can be rejected more frequently. Use the
measured densities to separate this effect from differences between models.

.. code-block:: python

   from PackLab import Mixture, analytical, monte_carlo, ureg

   mixture = Mixture(
       radii=[75, 125] * ureg.nanometer,
       number_fractions=[0.6, 0.4],
       volume_fraction=0.12,
   )
   template = monte_carlo.RSASimulator.from_mixture(
       mixture=mixture, box_size=3 * ureg.micrometer, seed=42
   )
   deposit = template.run()
   print(deposit.stop_reason, deposit.composition.number_fractions)
   requested = analytical.PercusYevickSolver.from_mixture(mixture=mixture)
   matched = analytical.PercusYevickSolver.from_packing(packing=deposit)

The matched solver omits absent classes and rejects a class containing several
different radii. Use discrete species for exact matching. The RSA deposit
retains its deposition history. The Percus–Yevick approximation describes an
equilibrium reference.

Uncertainty across packings
---------------------------

.. code-block:: python

   ensemble = monte_carlo.Ensemble(
       simulator=template, number_of_realizations=16, seed=84, workers=4
   ).run()
   curves = ensemble.compute_pair_correlations(n_bins=48, maximum_pairs=0)
   curves.plot(pair=(0, 1)).write_html("pair.html")
   print(curves.seeds, curves.standard_error[0, 1])

Each replica owns a separate configuration and random stream. The template is
unchanged. All final configurations are retained. The intervals are pointwise
Student intervals over replicas. The covariance matrix uses flattened species
and radial axes and can be large. For continuous samplers, a shared class
describes a range of radii. Check its population across replicas.

Metropolis replicas start from the same current configuration. Check multiple
initial states and the running means before interpreting an equilibrium average.
For a single chain use blocked observations, for example

.. code-block:: python

   options = monte_carlo.MetropolisOptions(
       random_seed=43, maximum_displacement=25 * ureg.nanometer
   )
   chain = monte_carlo.MetropolisSimulator.from_packing(packing=deposit, options=options)
   estimate = monte_carlo.sample_chain(
       simulator=chain, burn_in=100, adapt=True, samples=80, interval=5, block_size=10,
       observable=lambda state: state.compute_structure_factors(max_index=1).S,
   )
   print(estimate.mean, estimate.standard_error, estimate.effective_sample_size)

These short settings illustrate the API. Increase the burn-in and block length
and inspect stationarity, the estimated correlation time and the number of
independent blocks. The adjustment of proposal width stops before sampling.
A constant observable gives no information about effective sample size.

Choosing a structure estimator
------------------------------

* ``deposit.compute_structure_factors(method="direct", max_index=4)`` evaluates
  normalized density amplitudes for integer reciprocal lattice indices.
  Inspect individual directions with ``.plot()``. The shell matrix averages the
  real cross products of amplitudes divided by square roots of population counts.
  The two-phase spectral density includes the sphere form factors and has
  volume units. It assumes disjoint spheres.
* ``method="fft"`` uses a cubic cloud-in-cell mesh per species. Only discrete
  species are supported. Double ``mesh_size`` and compare against direct sums.
  The reciprocal zero mode is excluded in both estimators. Even in a very
  fine mesh the first accessible mode is limited by the box length.
* ``method="radial"`` uses the truncated pair correlation. The inferred forward
  value is sensitive to box size and the truncation. Check negative modes with
  ``diagnose_structure_factors()`` before using this estimate in scattering.

Spatial measurements and interactive plots
-------------------------------------------

.. code-block:: python

   gap = 20 * ureg.nanometer
   geometry = deposit.geometry
   print(geometry.nearest_neighbors(), geometry.coordination(gap=gap))
   print(geometry.bond_order(gap=gap, degree=6))
   print(geometry.number_variance(radius=400 * ureg.nanometer, seed=9))
   print(geometry.pore_radii(samples=1000, seed=10))
   figure = deposit.plot_packing(
       color_by="coordination", contact_gap=gap, periodic_images=True, show=False
   )
   figure.write_html("contacts.html")
   snapshots = [chain.run_sweeps(5) for _ in range(10)]
   monte_carlo.plot_trajectory(snapshots=snapshots).write_html("trajectory.html")

Contacts count distinct neighbors within the surface gap. Select a physically
meaningful threshold and test its sensitivity. A nearest-image contact can
cross a box face. Random window counts and pore probes describe one box.
Use independent boxes for uncertainties. Ordinary Voronoi cells ignore radii,
and the periodic construction creates 27 copies. Use small snapshots for
``geometry.voronoi(plot=True)`` and large point clouds with ``plot_centers``.

Optical moments
---------------

The gallery example on preparation history uses ``scattering.compare`` with a
mapping of named structures and matched optical properties. It also computes
the independent baseline. The phase function integrates to one over solid
angle. The reduced scattering coefficient is the scattering coefficient
times one minus the cosine moment. Its reciprocal is the transport mean free
path. The model omits recurrent scattering and near-field coupling. Repeat
with finer angular grids, more pairs and larger boxes before using a result.
