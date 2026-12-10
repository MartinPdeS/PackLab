"""
Equilibrating an RSA configuration with Metropolis moves
=========================================================

Random sequential addition (RSA) creates a valid hard-sphere packing, but it
is irreversible and does not sample the equilibrium hard-sphere ensemble.
This example uses that RSA configuration only as an initial state for
single-particle Metropolis moves. The Metropolis sampler keeps every radius,
class label, and the particle count fixed; it only changes sphere centres.

For a production equilibrium calculation, check that observables have reached
stationarity and estimate their uncertainty from independent samples. The
acceptance rate printed below helps tune the proposal displacement.
"""

from PackLab import monte_carlo, samplers
from PackLab.units import ureg

# %%
# Create a convenient non-overlapping initial state with RSA
# -----------------------------------------------------------

domain = monte_carlo.PackingDomain(
    5 * ureg.micrometer,
    5 * ureg.micrometer,
    5 * ureg.micrometer,
    use_periodic_boundaries=True,
)
radius_sampler = samplers.ConstantRadiusSampler(150 * ureg.nanometer, bins=1)

rsa_options = monte_carlo.RSAOptions(
    random_seed=12,
    maximum_attempts=50_000,
    target_packing_fraction=0.08,
)
initial_result = monte_carlo.RSASimulator(domain, radius_sampler, rsa_options).run()


# %%
# Equilibrate with fixed-volume Metropolis sampling
# -------------------------------------------------

metropolis_options = monte_carlo.MetropolisOptions(
    random_seed=34,
    number_of_sweeps=500,
    maximum_displacement=50 * ureg.nanometer,
)

simulator = monte_carlo.MetropolisSimulator.from_packing(
    packing=initial_result,
    options=metropolis_options,
)
equilibrated_result = simulator.run()

statistics = simulator.statistics
print(f"Metropolis acceptance rate: {statistics.acceptance_rate:.3f}")
print(f"Completed sweeps: {statistics.completed_sweeps}")
print(f"Packing fraction: {equilibrated_result.achieved_volume_fraction:.3f}")

# %%
figure = equilibrated_result.plot_packing_3d(show=False)
figure.update_layout(title="Hard-sphere configuration after Metropolis equilibration")
figure.show()
