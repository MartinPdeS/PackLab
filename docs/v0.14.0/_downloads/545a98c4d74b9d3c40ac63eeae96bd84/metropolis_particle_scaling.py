"""
Metropolis cost as the box grows
=================================

Hold the radius, target volume fraction and displacement fixed. The median
of three ten-sweep runs excludes sampler construction and includes one
snapshot per run. Set PACKLAB_LARGE_BENCHMARK=1 to include a box with
about 100,000 spheres. Timings depend on the machine and compiler.
"""
import os
from time import perf_counter
import numpy as np
import plotly.graph_objects as go
from PackLab import Mixture, monte_carlo, ureg

mixture = Mixture(radii=[150] * ureg.nanometer, number_fractions=[1], volume_fraction=0.1)
options = monte_carlo.MetropolisOptions(random_seed=43, maximum_displacement=50 * ureg.nanometer)
lengths = [3, 4, 5, 6]
if os.environ.get("PACKLAB_LARGE_BENCHMARK") == "1":
    lengths.append(24.2)

counts, medians = [], []
for length in lengths:
    initial = mixture.rsa(box_size=length * ureg.micrometer, seed=42).run()
    counts.append(len(initial.radii))
    timings = []
    for repeat in range(3):
        simulator = monte_carlo.MetropolisSimulator.from_packing(packing=initial, options=options)
        start = perf_counter()
        simulator.run_sweeps(10)
        timings.append((perf_counter() - start) * 1000 / 10)
    medians.append(np.median(timings))
    print(counts[-1], "spheres", medians[-1], "ms/sweep")

# %%
figure = go.Figure(go.Scatter(x=counts, y=medians, mode="lines+markers"))
figure.update_layout(xaxis_title="Particle count", yaxis_title="Median wall time (ms/sweep)")
figure.show()
