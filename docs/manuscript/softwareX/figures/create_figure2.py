"""Create the reproducible RSA example used as manuscript Figure 2.

The figure is generated from a fixed-seed PackLab simulation. Set
``INCLUDE_COMPOSITION_PANEL`` to ``False`` for a compact two-panel version.
"""

from pathlib import Path

from plotly.subplots import make_subplots
import plotly.graph_objects as go
import numpy as np

from PackLab import monte_carlo, samplers, ureg
from manuscript_style import add_band, export, finish


OUTPUT_DIRECTORY = Path(__file__).parent

# --- Simulation parameters -------------------------------------------------
SEED = 20260828
BOX_LENGTH = 10.0 * ureg.micrometer
RADII = np.array([100.0, 200.0]) * ureg.nanometer
NUMBER_FRACTIONS = np.array([0.65, 0.35])
TARGET_PACKING_FRACTION = 0.20

# --- Figure parameters -----------------------------------------------------
INCLUDE_COMPOSITION_PANEL = False
PAIR_CORRELATION_BINS = 500
PAIR_CORRELATION_MAXIMUM_RADIUS = 2.0  # micrometres
ESTIMATOR_SAMPLES = 64
COLOURS = np.array(["#1677b8", "#d97706"])
DEFAULT_TITLE = "Periodic random sequential adsorption of a polydisperse hard-sphere mixture"
DEFAULT_TITLE = ""


def run_simulation():
    """Run the fixed-seed, periodic, two-radius RSA simulation."""
    domain = monte_carlo.PackingDomain(
        length_x=BOX_LENGTH,
        length_y=BOX_LENGTH,
        length_z=BOX_LENGTH,
        use_periodic_boundaries=True,
    )
    sampler = samplers.DiscreteRadiusSampler(radii=RADII, weights=NUMBER_FRACTIONS)
    options = monte_carlo.RSAOptions()
    options.random_seed = SEED
    options.maximum_attempts = 100_000
    options.maximum_consecutive_rejections = 20_000
    options.target_packing_fraction = TARGET_PACKING_FRACTION
    options.enforce_radii_distribution = True
    return monte_carlo.RSASimulator(domain, sampler, options).run()


def estimate_pair_correlation():
    """Estimate the small-sphere partial correlation over an RSA ensemble."""
    domain = monte_carlo.PackingDomain(
        length_x=BOX_LENGTH,
        length_y=BOX_LENGTH,
        length_z=BOX_LENGTH,
        use_periodic_boundaries=True,
    )
    sampler = samplers.DiscreteRadiusSampler(radii=RADII, weights=NUMBER_FRACTIONS)
    options = monte_carlo.RSAOptions()
    options.random_seed = SEED
    options.maximum_attempts = 100_000
    options.maximum_consecutive_rejections = 20_000
    options.target_packing_fraction = TARGET_PACKING_FRACTION
    options.enforce_radii_distribution = True
    estimator = monte_carlo.PackingEstimator(
        domain,
        sampler,
        options,
        number_of_bins=PAIR_CORRELATION_BINS,
    )
    estimate = estimator.estimate(number_of_samples=ESTIMATOR_SAMPLES)
    return estimate, estimator.statistics


def plot(
    *,
    show: bool = True,
    figsize: tuple[float, float] | None = None,
    title: str | None = DEFAULT_TITLE,
    include_composition_panel: bool = INCLUDE_COMPOSITION_PANEL,
) -> go.Figure:
    """Create the Figure 2 RSA visualisation.

    Parameters
    ----------
    show : bool, default=True
        Display the figure after it has been created.
    figsize : tuple of float, optional
        Figure width and height in inches. By default, width scales with the
        number of displayed panels.
    title : str or None, default=DEFAULT_TITLE
        Figure-level title. Pass ``None`` to omit it.
    include_composition_panel : bool, default=INCLUDE_COMPOSITION_PANEL
        Include the requested-versus-accepted radius-composition panel.

    Returns
    -------
    go.Figure
        The generated figure.
    """
    result = run_simulation()
    estimate, _ = estimate_pair_correlation()
    panels = 3 if include_composition_panel else 2
    titles = ["(a) RSA"] + (["Composition"] if include_composition_panel else []) + ["(b) Mean ± SD"]
    figure = make_subplots(rows=1, cols=panels, specs=[[{"type": "scene"}] + [{}] * (panels - 1)], subplot_titles=titles)
    for trace in result.plot_packing(show=False).data:
        if trace.type == "mesh3d":
            trace.showscale = False
        figure.add_trace(trace, row=1, col=1)
    figure.update_scenes(aspectmode="data", xaxis_title="x (µm)", yaxis_title="y (µm)", zaxis_title="z (µm)")
    figure.add_annotation(
        text=f"N={len(result.radii)}, φ={result.achieved_volume_fraction:.3f}",
        xref="paper",
        yref="paper",
        x=0,
        y=-0.09,
        showarrow=False,
    )
    if include_composition_panel:
        for label, values in (
            ("Requested", NUMBER_FRACTIONS),
            ("Accepted", result.composition.number_fractions),
        ):
            figure.add_bar(x=RADII.magnitude, y=values, name=label, row=1, col=2)
        figure.update_xaxes(title="Radius (nm)", row=1, col=2)
        figure.update_yaxes(title="Number fraction", row=1, col=2)
    for pair, color in zip(((0, 0), (0, 1), (1, 1)), ("#1677b8", "#d97706", "#7c3aed")):
        add_band(
            figure=figure,
            x=estimate.centers.to("micrometer").magnitude,
            mean=estimate.mean_g[pair],
            spread=estimate.std_g[pair],
            color=color,
            label=f"g{pair}",
            column=panels,
        )
        contact = RADII[list(pair)].sum().to("micrometer").magnitude
        figure.add_shape(
            type="line",
            x0=contact,
            x1=contact,
            y0=0,
            y1=1,
            yref="y domain",
            line_dash="dot",
            line_color=color,
            row=1,
            col=panels,
        )
    figure.update_xaxes(title="Separation (µm)", range=[0, PAIR_CORRELATION_MAXIMUM_RADIUS], row=1, col=panels)
    figure.update_yaxes(title="Pair correlation", row=1, col=panels)
    figsize = figsize or (4.65 * panels, 4.45)
    return finish(figure=figure, figsize=figsize, title=title, show=show)


if __name__ == "__main__":
    export(figure=plot(show=False), name="figure2_rsa_example")
