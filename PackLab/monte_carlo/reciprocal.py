"""Periodic density modes and two-phase spectral density."""

from dataclasses import dataclass
from itertools import product
from typing import Any
import numpy as np
import plotly.graph_objects as go
from scipy.special import spherical_jn
from PackLab.units import ureg
from PackLab.monte_carlo.structure import empirical_structure


@dataclass(frozen=True, kw_only=True)
class ReciprocalModes:
    """Partial structure on nonzero periodic modes and equal-length shells.

    S has shape (species, species, shells). Amplitudes are normalized by
    sqrt(species count). Spectral density has volume units for disjoint spheres.
    """

    vectors: Any
    amplitudes: np.ndarray
    wavenumber: Any
    S: np.ndarray
    multiplicity: np.ndarray
    spectral_density: Any
    classes: np.ndarray
    counts: np.ndarray

    @property
    def structure_factors(self):
        """Return the real shell-averaged partial structure factors."""
        return self.S

    @property
    def H(self):
        """Return S minus the identity, with the shell axis last."""
        return self.S - np.eye(len(self.classes))[:, :, None]

    def plot(self):
        """Display directional number structure factors in inverse micrometres."""
        x, y, z = self.vectors.to("1/micrometer").magnitude.T
        intensity = abs(np.sqrt(self.counts) @ self.amplitudes) ** 2 / self.counts.sum()
        figure = go.Figure(
            go.Scatter3d(
                x=x,
                y=y,
                z=z,
                mode="markers",
                marker=dict(size=4, color=intensity, colorscale="Viridis", colorbar_title="S"),
            )
        )
        return figure.update_scenes(
            aspectmode="data", **{axis + "axis_title": f"q{axis} (µm⁻¹)" for axis in "xyz"}
        )


def compute_structure_factors(*, packing, method="direct", modes=None, max_index=4, mesh_size=64, **radial):
    """Compute partial S from positions or from the radial histogram.

    Parameters
    ----------
    packing : PackingResult
        Periodic packing for direct and FFT methods.
    method : {'direct', 'fft', 'radial'}
        FFT uses cloud-in-cell interpolation with window deconvolution.
        Check convergence with mesh_size because aliasing remains.
    modes : integer array, shape (m, 3), optional
        Reciprocal lattice indices. Default is a ball of radius max_index.
    max_index : int
        Positive cutoff in lattice indices.
    mesh_size : int
        FFT cells along each axis. Stay well below Nyquist.
    **radial
        Controls for empirical_structure. Arbitrary physical grids require radial.

    Returns
    -------
    ReciprocalModes or EmpiricalStructure
        Nonzero shells do not determine the forward scattering limit.
    """
    if method == "radial":
        if modes is not None:
            raise ValueError("Lattice modes apply only to direct and fft.")
        return empirical_structure(packing, **radial)
    grid = radial.pop("wavenumber", "auto")
    if not isinstance(grid, str) or grid != "auto" or radial:
        raise ValueError("Use radial for histogram controls.")
    if method not in ("direct", "fft") or not packing.domain.use_periodic_boundaries:
        raise ValueError("Select direct or fft with periodic boundaries.")
    if modes is None:
        if not isinstance(max_index, int) or max_index < 1:
            raise ValueError("max_index must be a positive integer.")
        modes = np.mgrid[tuple(slice(-max_index, max_index + 1) for _ in range(3))].reshape(3, -1).T
        norm = np.linalg.norm(modes, axis=1)
        modes = modes[(norm > 0) & (norm <= max_index)]
    modes = np.asarray(modes)
    if (
        modes.ndim != 2
        or modes.shape[1] != 3
        or not len(modes)
        or modes.dtype.kind not in "iu"
        or np.any(~modes.any(axis=1))
    ):
        raise ValueError("Expected nonzero integer modes of shape (m, 3).")
    modes = modes.astype(np.int64)
    lengths = np.array([getattr(packing.domain, "length_" + axis).to("meter").magnitude for axis in "xyz"])
    vectors = 2 * np.pi * modes / lengths
    magnitudes = np.linalg.norm(vectors, axis=1)
    _, shells, multiplicity = np.unique(
        np.round(magnitudes / magnitudes.max(), 13), return_inverse=True, return_counts=True
    )
    wavenumber = np.bincount(shells, weights=magnitudes) / multiplicity
    positions = packing.positions.to("meter").magnitude % lengths
    radii = packing.radii.to("meter").magnitude
    classes, labels, counts = np.unique(
        packing.sphere_configuration.classes_index, return_inverse=True, return_counts=True
    )
    if not len(counts):
        raise ValueError("An occupied packing is required.")
    amplitudes = np.zeros((len(classes), len(modes)), complex)
    phase_volume = np.zeros(len(modes), complex)
    if method == "fft":
        if not isinstance(mesh_size, int) or mesh_size <= 2 * np.abs(modes.astype(float)).max():
            raise ValueError("mesh_size must exceed twice the largest absolute index.")
        window = np.prod(np.sinc(modes / mesh_size) ** 2, axis=1)
    for index, count in enumerate(counts):
        points = positions[labels == index]
        sizes = radii[labels == index]
        if method == "fft":
            if np.any(sizes != sizes[0]):
                raise ValueError(
                    "FFT spectral density requires discrete species. Use direct for continuous radii."
                )
            grid = np.zeros((mesh_size,) * 3)
            scaled = points / lengths * mesh_size
            base = np.floor(scaled).astype(int)
            fraction = scaled - base
            for offset in product((0, 1), repeat=3):
                weights = np.prod(np.where(offset, fraction, 1 - fraction), axis=1)
                np.add.at(grid, tuple(((base + offset) % mesh_size).T), weights)
            amplitudes[index] = np.fft.fftn(grid)[tuple(modes.T)] / window
            argument = magnitudes * sizes[0]
            phase_volume += (
                amplitudes[index] * 4 * np.pi * sizes[0] ** 3 * spherical_jn(1, argument) / argument
            )
        else:
            chunk = max(1, 500_000 // count)
            for start in range(0, len(modes), chunk):
                selection = slice(start, start + chunk)
                phases = np.exp(-1j * (points @ vectors[selection].T))
                amplitudes[index, selection] = phases.sum(axis=0)
                argument = sizes[:, None] * magnitudes[selection]
                phase_volume[selection] += (
                    4 * np.pi * sizes[:, None] ** 3 * spherical_jn(1, argument) / argument * phases
                ).sum(axis=0)
        amplitudes[index] /= np.sqrt(count)
    structure = np.empty((len(classes), len(classes), len(multiplicity)))
    for i, j in product(range(len(classes)), repeat=2):
        structure[i, j] = (
            np.bincount(shells, weights=(amplitudes[i] * amplitudes[j].conj()).real) / multiplicity
        )
    spectrum = np.bincount(shells, weights=abs(phase_volume) ** 2) / multiplicity / np.prod(lengths)
    return ReciprocalModes(
        vectors=vectors / ureg.meter,
        amplitudes=amplitudes,
        wavenumber=wavenumber / ureg.meter,
        S=structure,
        multiplicity=multiplicity,
        spectral_density=spectrum * ureg.meter**3,
        classes=classes,
        counts=counts,
    )
