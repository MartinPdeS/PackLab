from PackLab import monte_carlo, samplers
from TypedUnit.units import ureg
import plotly.graph_objects as go

domain = monte_carlo.PackingDomain(
    length_x=6.0 * ureg.millimeter,
    length_y=6.0 * ureg.millimeter,
    length_z=6.0 * ureg.millimeter,
    use_periodic_boundaries=True,
)

domain.scale(10)

radius_sampler = samplers.DiscreteRadiusSampler(
    radii=[1, 2] * ureg.millimeter,
    weights=[0.5, 0.5],
)

options = monte_carlo.RSAOptions()
options.random_seed = 123
options.maximum_attempts = 2_500_000
options.maximum_consecutive_rejections = 500_000
options.target_packing_fraction = 0.3
options.minimum_center_separation_addition = 0.0
options.enforce_radii_distribution = True


estimator = monte_carlo.PackingEstimator(
    domain=domain, radius_sampler=radius_sampler, options=options, number_of_bins=200
)

estimate_result = estimator.estimate(number_of_samples=10, maximum_pairs=10_000_000)

mean_g_array = estimate_result.mean_g
std_g_array = estimate_result.std_g

figure = go.Figure()
x = estimate_result.centers.to("millimeter").magnitude
for i in range(2):
    for j in range(2):
        mean_g = mean_g_array[i, j, :]
        std_g = std_g_array[i, j, :]

        figure.add_scatter(x=x, y=mean_g - std_g, line_width=0, showlegend=False)
        figure.add_scatter(x=x, y=mean_g + std_g, fill="tonexty", line_width=0, showlegend=False)
        figure.add_scatter(x=x, y=mean_g, name=f"g_{i + 1}{j + 1}(r) ± SD")
figure.update_layout(xaxis_title="Separation (mm)", yaxis_title="Pair correlation")
figure.show()
