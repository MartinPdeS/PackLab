"""
A full workflow example with PackLab
====================================

This example shows the complete workflow of using PackLab to perform a
Random Sequential Addition (RSA) simulation in three dimensions.

It demonstrates the following steps:

1. Create a simulation domain
2. Define a radius sampler for particle sizes
3. Configure simulation options
4. Construct and run the RSA simulator
5. Access the simulation statistics
6. Visualize the resulting configuration and pair correlation function

This is the recommended starting point when learning how to use PackLab.
"""
from PackLab import monte_carlo, samplers
from PackLab import ureg


# %%
# Simulation domain
# -----------------
# The domain defines the physical volume of the simulation.
# Here we use periodic boundary conditions on a cubic box.

domain = monte_carlo.PackingDomain(
    length_x=6.0 * ureg.millimeter,
    length_y=6.0 * ureg.millimeter,
    length_z=6.0 * ureg.millimeter,
    use_periodic_boundaries=True
)

radius_sampler = samplers.DiscreteRadiusSampler.from_number_fractions(
    radii=[0.1, 0.2] * ureg.millimeter,
    number_fractions=[0.5, 0.5],
)

options = monte_carlo.RSAOptions(
    random_seed=123,
    maximum_attempts=150_000,
    maximum_consecutive_rejections=20_000,
    target_packing_fraction=0.15,
    minimum_center_separation_addition=0.0,
)

rsa_simulator = monte_carlo.RSASimulator(
    domain=domain,
    radius_sampler=radius_sampler,
    options=options
)

result = rsa_simulator.run()

composition = result.composition
print("Requested number fractions:", composition.requested_number_fractions)
print("Accepted number fractions:", composition.number_fractions)

# %%
# Visualise the full packing
# --------------------------

_ = result.plot_packing_3d()

# %%
# Plot the pair correlation
# -------------------------

_ = result.plot_pair_correlation(
    n_bins=150,
    maximum_pairs=200_000
)
