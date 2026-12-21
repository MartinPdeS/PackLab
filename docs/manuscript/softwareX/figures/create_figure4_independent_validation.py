"""Create the independent Percus--Yevick validation figure.

The upper panels reproduce the monodisperse and binary-mixture PY presentations
in Figures 8.1.3 and 8.3.4 of Tsang et al. (2001) using digitised curves. The
lower panel compares reciprocal-space partial structure factors with mctpy.
"""

from pathlib import Path
import sys

from plotly.subplots import make_subplots
import numpy as np

from PackLab import analytical, ureg

from manuscript_style import MANUSCRIPT_WIDTH, export, finish


OUTPUT_DIRECTORY = Path(__file__).parent
REPOSITORY_ROOT = OUTPUT_DIRECTORY.parents[3]
sys.path.insert(0, str(REPOSITORY_ROOT))

from development.compare_mctpy import MIXTURES, compare_mixture  # noqa: E402


DATA_PATH = OUTPUT_DIRECTORY.parent / "data" / "tsang_2001_figure_8_3_4_digitized.csv"
MONODISPERSE_DATA_PATH = OUTPUT_DIRECTORY.parent / "data" / "tsang_2001_figure_8_1_3_digitized.csv"


def monodisperse_py_solution(separation: np.ndarray, volume_fraction: float):
    """Evaluate the monodisperse PY reference in the book coordinate r/b."""
    radii = np.array([1.0]) * ureg.micrometer
    domain = analytical.PercusYevickDomain(
        size=100_000 * ureg.micrometer,
        radii=radii,
        volume_fraction=volume_fraction,
        number_fractions=np.array([1.0]),
    )
    return analytical.PercusYevickSolver(
        densities=domain.particle_densities_per_radius,
        radii=domain.radii,
        wavenumber="auto",
    ).compute(separation * 2.0 * radii[0])


def binary_mixture_py_solution(separation: np.ndarray):
    """Evaluate PY at the Figure 8.3.4 radii and partial volume fractions."""
    radii = np.array([1.0, 2.0]) * ureg.micrometer
    partial_volume_fractions = np.array([0.2, 0.1])
    number_fractions = partial_volume_fractions / radii.to("micrometer").magnitude ** 3
    number_fractions /= number_fractions.sum()
    domain = analytical.PercusYevickDomain(
        size=100_000 * ureg.micrometer,
        radii=radii,
        volume_fraction=partial_volume_fractions.sum(),
        number_fractions=number_fractions,
    )
    return analytical.PercusYevickSolver(
        densities=domain.particle_densities_per_radius,
        radii=domain.radii,
        wavenumber="auto",
    ).compute(separation * 2.0 * radii[0])


def mctpy_binary_comparison() -> tuple[np.ndarray, np.ndarray, np.ndarray, float]:
    """Return the shared-grid binary structure factors and maximum error."""
    mixture = next(item for item in MIXTURES if item.name == "binary")
    wavenumber, packlab, mctpy, maximum_absolute, _ = compare_mixture(mixture)
    return wavenumber, packlab, mctpy, maximum_absolute


def plot(*, show=True):
    """Display digitized real-space curves and independent reciprocal data."""
    figure = make_subplots(
        rows=2,
        cols=2,
        specs=[[{}, {}], [{"colspan": 2}, None]],
        subplot_titles=["(a) Monodisperse", "(b) Binary mixture", "(c) Partial structure factors"],
        vertical_spacing=0.2,
    )
    separation = np.linspace(0, 5, 600)
    mono = np.genfromtxt(MONODISPERSE_DATA_PATH, delimiter=",", names=True, dtype=None, encoding="utf-8")
    for fraction in (0.2, 0.3):
        data = mono[np.isclose(mono["volume_fraction"], fraction)]
        result = monodisperse_py_solution(separation, fraction)
        figure.add_scatter(x=separation, y=result.g[0, 0], name=f"PY φ={fraction}", row=1, col=1)
        figure.add_scatter(
            x=data["reduced_separation"],
            y=data["g_r"],
            mode="markers",
            name=f"Tsang φ={fraction}",
            row=1,
            col=1,
        )
    binary = np.genfromtxt(DATA_PATH, delimiter=",", names=True, dtype=None, encoding="utf-8")
    result = binary_mixture_py_solution(separation)
    grid, packlab, reference, maximum = mctpy_binary_comparison()
    print(f"Maximum absolute difference from mctpy {maximum:.5e}")
    for pair, label in zip(((0, 0), (0, 1), (1, 1)), ("g11", "g12", "g22")):
        data = binary[binary["component_pair"] == label]
        figure.add_scatter(x=separation, y=result.g[pair], name="PY " + label, row=1, col=2)
        figure.add_scatter(x=data["reduced_separation"], y=data["g_ij"], mode="markers", name="Tsang " + label, row=1, col=2)
        figure.add_scatter(x=grid, y=packlab[pair], name=f"PackLab S{pair}", row=2, col=1)
        figure.add_scatter(x=grid, y=reference[pair], line_dash="dash", name=f"mctpy S{pair}", row=2, col=1)
    figure.update_xaxes(title="Reduced separation", row=1)
    figure.update_yaxes(title="Pair correlation", row=1)
    figure.update_xaxes(title="Wavenumber (µm⁻¹)", row=2, range=[0, 30])
    figure.update_yaxes(title="Partial S", row=2)
    figsize, title = (MANUSCRIPT_WIDTH, 6.35), None
    return finish(figure=figure, figsize=figsize, title=title, show=show)


if __name__ == "__main__":
    export(figure=plot(show=False), name="figure4_independent_validation")
