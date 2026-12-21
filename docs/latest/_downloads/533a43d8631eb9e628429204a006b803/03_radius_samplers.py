"""
Comparing radius samplers
=========================

Radius samplers are explicit physical inputs to an RSA simulation. Their
``to_bins`` method converts a continuous distribution into radius classes and
number fractions for use by the analytical Percus--Yevick model.
"""

from PackLab import samplers
from PackLab.units import ureg


uniform = samplers.UniformRadiusSampler(
    minimum_radius=80 * ureg.nanometer,
    maximum_radius=160 * ureg.nanometer,
    bins=8,
)
log_normal = samplers.LogNormalRadiusSampler(
    median_radius=110 * ureg.nanometer,
    geometric_standard_deviation=1.25,
    maximum_radius_clip=250 * ureg.nanometer,
    bins=8,
)

# %%
for sampler, label in zip((uniform, log_normal), ("Uniform", "Log-normal")):
    figure = sampler.plot_histogram(width=7)
    figure.update_layout(title=label)
    figure.show()
