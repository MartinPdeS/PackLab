"""Create an independent numerical-validation figure for the manuscript."""

from pathlib import Path
import warnings

from plotly.subplots import make_subplots
import plotly.graph_objects as go
import numpy as np

from PackLab import analytical, ureg
from manuscript_style import MANUSCRIPT_WIDTH, add_convergence, export, finish


OUTPUT_DIRECTORY = Path(__file__).parent

# --- Binary hard-sphere mixture -------------------------------------------
PARTICLE_RADII = np.array([150.0, 300.0]) * ureg.nanometer
NUMBER_FRACTIONS = np.array([0.70, 0.30])
VOLUME_FRACTION = 0.20
MAXIMUM_DISTANCE = 3.0 * ureg.micrometer
NUMBER_OF_RADIAL_POINTS = 700

# --- Validation controls ---------------------------------------------------
SAMPLES_PER_OSCILLATION = (4, 6, 8, 10, 12, 16, 24, 36, 48, 64, 96, 128, 192, 256)
REFERENCE_SAMPLES_PER_OSCILLATION = 512
WARNING_THRESHOLD = 8
AUTOMATIC_GRID_DEFAULT = 12
DEFAULT_TITLE = ""

PAIR_LABELS = (r"$g_{00}$", r"$g_{01}$", r"$g_{11}$")
PAIR_INDICES = ((0, 0), (0, 1), (1, 1))
PAIR_COLOURS = ("#1677b8", "#d97706", "#7c3aed")


def make_mixture_domain() -> analytical.PercusYevickDomain:
    """Return the binary mixture used in every validation calculation."""
    return analytical.PercusYevickDomain(
        size=100.0 * ureg.micrometer,
        radii=PARTICLE_RADII,
        volume_fraction=VOLUME_FRACTION,
        number_fractions=NUMBER_FRACTIONS,
    )


def distances():
    """Return the common radial evaluation grid."""
    return np.linspace(0.0, MAXIMUM_DISTANCE.to("micrometer").magnitude, NUMBER_OF_RADIAL_POINTS) * ureg.micrometer


def solve(distances, *, wavenumber="auto"):
    """Evaluate the binary Percus--Yevick solution on a specified grid."""
    mixture = make_mixture_domain()
    return analytical.PercusYevickSolver(
        densities=mixture.particle_densities_per_radius,
        radii=mixture.radii,
        wavenumber=wavenumber,
    ).compute(distances)


def refined_result(radial_distances):
    """Return the unplotted high-resolution reference solution."""
    wavenumber = analytical.make_wavenumber_grid(
        radial_resolution=PARTICLE_RADII.min() / 20,
        maximum_distance=radial_distances.max(),
        samples_per_oscillation=REFERENCE_SAMPLES_PER_OSCILLATION,
    )
    return solve(radial_distances, wavenumber=wavenumber)


def grid_convergence(radial_distances, reference) -> tuple[np.ndarray, np.ndarray]:
    """Return mixture-wide RMS differences from ``reference``."""
    errors = []
    for samples in SAMPLES_PER_OSCILLATION:
        wavenumber = analytical.make_wavenumber_grid(
            radial_resolution=PARTICLE_RADII.min() / 20,
            maximum_distance=radial_distances.max(),
            samples_per_oscillation=samples,
        )
        with warnings.catch_warnings():
            warnings.filterwarnings(
                "ignore",
                message="The wavenumber grid is likely too coarse.*",
                category=RuntimeWarning,
            )
            result = solve(radial_distances, wavenumber=wavenumber)
        errors.append(np.sqrt(np.mean((result.g - reference.g) ** 2)))
    return np.asarray(SAMPLES_PER_OSCILLATION), np.asarray(errors)


def plot(
    *,
    show: bool = True,
    figsize: tuple[float, float] = (MANUSCRIPT_WIDTH, 3.38),
    title: str | None = DEFAULT_TITLE,
) -> go.Figure:
    """Create the complete manuscript validation figure.

    The panels respectively demonstrate binary-mixture output, local agreement
    of the automatic grid with a refined reference, and global grid convergence.
    """
    radial_distances = distances()
    automatic = solve(radial_distances)
    reference = refined_result(radial_distances)

    figure = make_subplots(rows=1, cols=3, subplot_titles=["Partial g", "Local RMS", "PY refinement"])
    x = radial_distances.to("micrometer").magnitude
    for pair, label, color in zip(PAIR_INDICES, PAIR_LABELS, PAIR_COLOURS):
        figure.add_scatter(x=x, y=automatic.g[pair], name=label, line_color=color, row=1, col=1)
        residual = automatic.g[pair] - reference.g[pair]
        rms = np.sqrt(np.mean(residual.reshape(-1, 10) ** 2, axis=1))
        valid = rms > 1e-14
        figure.add_scatter(
            x=x.reshape(-1, 10).mean(axis=1)[valid],
            y=rms[valid],
            line_color=color,
            showlegend=False,
            row=1,
            col=2,
        )
    figure.update_xaxes(title="Separation (µm)")
    figure.update_yaxes(type="log", row=1, col=2)
    samples, errors = grid_convergence(radial_distances, reference)
    add_convergence(
        figure=figure,
        samples=samples,
        errors=errors,
        row=1,
        column=3,
        threshold=WARNING_THRESHOLD,
        default=AUTOMATIC_GRID_DEFAULT,
    )
    return finish(figure=figure, figsize=figsize, title=title, show=show)


if __name__ == "__main__":
    export(figure=plot(show=False), name="validation_figure")
