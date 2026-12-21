"""Far-field transport under the structure-factor approximation."""

from dataclasses import dataclass
from typing import Any
import numpy as np
import plotly.graph_objects as go
from PackLab.monte_carlo import empirical_structure
from PackLab.scattering.model import compute_scattering_amplitudes
from PackLab.units import ureg


@dataclass(frozen=True, kw_only=True)
class Transport:
    """Full-angle transport moments and azimuth-averaged phase per steradian."""

    polar_angles: Any
    phase_function: Any
    scattering_coefficient: Any
    anisotropy_factor: float
    reduced_scattering_coefficient: Any
    transport_mean_free_path: Any


@dataclass(frozen=True, kw_only=True)
class Model:
    """Sphere amplitudes weighted by the specified partial structure.

    Parameters
    ----------
    structure : EmpiricalStructure or PercusYevickResult
        Must cover zero to twice the medium wavenumber.
    wavelength : quantity
        Vacuum wavelength.
    particle_index, medium_index : float
        Common particle index and real background refractive index.
    """

    structure: Any
    wavelength: Any
    particle_index: Any
    medium_index: float

    @classmethod
    def from_packing(
        cls, *, packing, wavelength, particle_index, medium_index, n_bins=256, maximum_pairs=1_000_000
    ):
        """Use a truncated radial transform including zero momentum transfer.

        Finite-size ringing can produce negative intensities. Increase the
        box and pair count and check convergence before interpreting moments.
        """
        limit = 4 * np.pi * medium_index / wavelength
        extent = min(packing.domain.length_x, packing.domain.length_y, packing.domain.length_z) / 2
        samples = max(512, int(np.ceil((limit * extent).to("").magnitude * 6 / np.pi)))
        grid = np.linspace(0, 1.000001, samples + 1) * limit
        structure = empirical_structure(packing, n_bins=n_bins, maximum_pairs=maximum_pairs, wavenumber=grid)
        return cls(
            structure=structure,
            wavelength=wavelength,
            particle_index=particle_index,
            medium_index=medium_index,
        )

    def compute(self, *, include_correlations=True, polar_samples=361, azimuth_samples=64):
        """Integrate the full differential coefficient and its cosine moment.

        Returns
        -------
        Transport
            Coefficients in inverse metres and transport length in metres.
            Recurrent scattering and near-field coupling are omitted.
        """
        if polar_samples < 3 or azimuth_samples < 3:
            raise ValueError("Use at least three angular samples on each axis.")
        dataset = compute_scattering_amplitudes(
            wavelength=self.wavelength,
            diameters=2 * self.structure.radii,
            material=self.particle_index,
            medium=self.medium_index,
            polar_angles=np.linspace(0, np.pi, polar_samples) * ureg.radian,
        )
        angular = dataset.angular_scattering(
            structure=self.structure,
            include_correlations=include_correlations,
            azimuth_samples=azimuth_samples,
        )
        differential = angular.azimuth_average().to("1/meter/steradian")
        angle = angular.polar_angles.to("radian").magnitude
        total = angular.integrate_solid_angle().to("1/meter")
        if (
            not np.all(np.isfinite(differential.magnitude))
            or np.any(differential.magnitude < 0)
            or not total.magnitude > 0
        ):
            raise ValueError(
                "Nonphysical angular scattering. Check structure convergence and optical contrast."
            )
        phase = differential / total
        anisotropy = float(2 * np.pi * np.trapezoid(phase.magnitude * np.cos(angle) * np.sin(angle), x=angle))
        reduced = total * (1 - anisotropy)
        return Transport(
            polar_angles=angular.polar_angles,
            phase_function=phase,
            scattering_coefficient=total,
            anisotropy_factor=anisotropy,
            reduced_scattering_coefficient=reduced,
            transport_mean_free_path=1 / reduced,
        )


class Comparison(dict):
    """Named transport results for matched optical inputs."""

    def plot_phase_functions(self):
        """Overlay normalized phase functions on a physical angle grid."""
        figure = go.Figure()
        for label, result in self.items():
            figure.add_scatter(
                x=result.polar_angles.to("degree").magnitude,
                y=result.phase_function.magnitude,
                name=label,
                mode="lines",
            )
        return figure.update_layout(xaxis_title="Polar angle (°)", yaxis_title="Phase function (sr⁻¹)")


def compare(*, structures, optical_properties, **sampling):
    """Compare a mapping of named structures and an independent first baseline.

    The independent curve uses the first structure's composition. Provide
    matching radii and densities for a controlled comparison.
    """
    if not structures or "Independent" in structures:
        raise ValueError("Supply named structures, reserving Independent for the baseline.")
    comparison = Comparison()
    first = next(iter(structures.values()))
    for label, structure in structures.items():
        for key in ("radii", "densities"):
            reference = getattr(first, key)
            values = getattr(structure, key).to(reference.units)
            if values.shape != reference.shape or not np.allclose(
                values.magnitude, reference.magnitude, rtol=1e-8, atol=0
            ):
                raise ValueError("Match species radii and densities before comparing.")
        model = Model(structure=structure, **optical_properties)
        if not comparison:
            comparison["Independent"] = model.compute(include_correlations=False, **sampling)
        comparison[label] = model.compute(**sampling)
    return comparison
