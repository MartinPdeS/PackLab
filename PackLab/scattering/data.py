from dataclasses import dataclass
from typing import Any
import numpy as np
import plotly.graph_objects as go
from numpy.typing import NDArray
from TypedUnit import ureg, validate_quantity
from TypedUnit.units import Angle, Length
from PackLab.analytical import PercusYevickResult
from PackLab.monte_carlo import EmpiricalStructure


class _ScatteringRangeError(ValueError):
    """Report a correlation grid that cannot cover the sampled momentum transfer."""


@dataclass(slots=True)
class ScatteringData:
    """Far-field scattering data for a single particle diameter.

    The quantity-bearing fields intentionally use ``Any`` because TypedUnit/Pint
    quantities are generic at runtime and may wrap scalar or array values.
    """

    S1: Any
    S2: Any
    k: Any
    Csca: Any
    phi: Any
    diameter: Length | None = None

    def plot(self, *, tight_layout: bool = True):
        """Plot the magnitudes of the two scattering amplitudes."""

        phi = self.phi.to("radian").magnitude if hasattr(self.phi, "to") else self.phi
        s1 = np.abs(self.S1.magnitude if hasattr(self.S1, "magnitude") else self.S1)
        s2 = np.abs(self.S2.magnitude if hasattr(self.S2, "magnitude") else self.S2)

        figure = go.Figure()
        figure.add_scatter(x=phi, y=s1, name="|S1|")
        figure.add_scatter(x=phi, y=s2, name="|S2|")
        figure.update_layout(xaxis_title="Polar angle (rad)", yaxis_title="Amplitude")
        if tight_layout:
            figure.update_layout(margin=dict(t=20, b=40, l=50, r=20))
        return figure


@dataclass(frozen=True, slots=True)
class AngularScatteringResult:
    """Differential scattering resolved by physical polar and azimuth angles.

    Attributes
    ----------
    polar_angles : Angle, shape (n_polar,)
        Scattering angles measured from the forward direction.
    azimuth_angles : Angle, shape (n_azimuth,)
        Angles around the incident axis.
    differential_scattering_coefficient : pint.Quantity, shape (n_polar, n_azimuth)
        Scattering coefficient per unit solid angle, in inverse meters per steradian.
    """

    polar_angles: Angle
    azimuth_angles: Angle
    differential_scattering_coefficient: Any

    def _integrate_azimuth(self) -> Any:
        """Integrate over the available azimuth angles in radians."""
        azimuth = self.azimuth_angles.to("radian").magnitude
        differential = self.differential_scattering_coefficient
        values = np.trapezoid(differential.magnitude, x=azimuth, axis=1)
        return values * differential.units

    def azimuth_average(self) -> Any:
        """Average the differential scattering coefficient at each polar angle.

        Returns
        -------
        pint.Quantity, shape (n_polar,)
            Mean over the sampled azimuth interval, in inverse length per steradian.
        """
        azimuth = self.azimuth_angles.to("radian").magnitude
        return self._integrate_azimuth() / (azimuth[-1] - azimuth[0])

    def integrate_solid_angle(self) -> Any:
        """Integrate the differential scattering coefficient over the sampled solid angle.

        The polar integral uses the solid-angle weight ``sin(polar_angle)``.
        A partial polar grid gives the coefficient for that angular interval.

        Returns
        -------
        pint.Quantity
            Integrated scattering coefficient in inverse meters.
        """
        polar = self.polar_angles.to("radian").magnitude
        azimuth_integral = self._integrate_azimuth()
        total = np.trapezoid(azimuth_integral.magnitude * np.sin(polar), x=polar)
        return (total * azimuth_integral.units * ureg.steradian).to("1/meter")


# Convention note:
# In typical scattering convention, the polar scattering angle is in [0, pi]
# and the azimuthal rotation around the incident axis is in [0, 2*pi).
# In this class, `self.phi` is used with sin(self.phi) weights, so it behaves like a polar angle.
class ScatteringDataset(list):
    """
    Container for multi size scattering data and mixture level post processing.

    This class stores :class:`ScatteringData` instances, one for each diameter. It also
    provides mixture formulas for a number density distribution over diameters and an
    inter particle correlation term H(wavenumber).

    Attributes
    ----------
    e_theta, e_phi : NDArray, shape (2,)
        Unit basis vectors for the polarization basis used in `get_F_matrix`.
        This code treats the scattering amplitude as a 2 component vector in a
        (theta, phi) polarization basis.

    k
        Optical wavenumber in the surrounding medium (1/length).
    phi
        Polar scattering angle grid in radians. Expected range is [0, pi].
    S1, S2
        Arrays assembled by `process()` from each per diameter element.
    Csca
        Per diameter scattering cross section assembled by `process()`.

    Notes
    -----
    Derived arrays are refreshed automatically by the mixture methods. Calling
    :meth:`process` explicitly remains useful when inspecting those arrays.
    """

    e_theta = np.array([1.0, 0.0])
    e_phi = np.array([0.0, 1.0])

    @property
    def polar_angles(self) -> Angle:
        """Return the unit-bearing angles measured from the forward direction."""
        return self.phi

    @property
    def required_wavenumber_range(self) -> Any:
        """Return the minimum and maximum momentum transfers on the polar grid.

        Returns
        -------
        pint.Quantity, shape (2,)
            Inclusive reciprocal-space bounds in inverse meters.
        """
        phi = self._validated_phi()
        return self._scattering_wavenumbers(polar_angles=phi[[0, -1]]).to("1/meter")

    def _scattering_wavenumbers(self, *, polar_angles: np.ndarray) -> Any:
        """Return momentum-transfer magnitudes for polar angles in radians."""
        return 2 * self.k * np.sin(polar_angles / 2)

    @staticmethod
    def _structure_range_guidance(*, structure: PercusYevickResult | EmpiricalStructure) -> str:
        """Describe how the structure method sets its usable reciprocal-space grid."""
        if isinstance(structure, EmpiricalStructure):
            return (
                "The empirical grid's upper bound depends on radial bin width, and its reciprocal "
                "resolution depends on the sampled correlation range. Increase n_bins for finer "
                "radial bins and check convergence against bin count and box size before extending "
                "coverage. A custom wavenumber grid must cover the required range."
            )
        return (
            "Recompute Percus–Yevick with an explicit wavenumber grid that spans "
            "dataset.required_wavenumber_range."
        )

    def _validate_structure_species(self, *, structure: PercusYevickResult | EmpiricalStructure) -> None:
        """Check that the optical data matches the structure species in order."""
        if any(not isinstance(data, ScatteringData) or data.diameter is None for data in self):
            raise ValueError("Every scattering item needs its particle diameter to match a structure.")

        radii = np.asarray(structure.radii.to("meter").magnitude)
        optical_diameters = np.array([data.diameter.to("meter").magnitude for data in self])
        if radii.shape != optical_diameters.shape or not np.allclose(
            2 * radii, optical_diameters, rtol=1e-12, atol=0.0
        ):
            raise ValueError("Scattering diameters must match twice the structure radii in species order.")

    def scattering_coefficient(
        self,
        *,
        structure: PercusYevickResult | EmpiricalStructure,
        include_correlations: bool = True,
        azimuth_samples: int = 150,
    ) -> Any:
        """Compute the total scattering coefficient for a structure result.

        Parameters
        ----------
        structure : PercusYevickResult or EmpiricalStructure
            Species radii, number densities, and reciprocal correlations.
        include_correlations : bool, default=True
            Include the correlation correction. The corrected coefficient
            requires a polar grid spanning 0 to pi radians.
        azimuth_samples : int, default=150
            Number of azimuth samples used for the correction.

        Returns
        -------
        pint.Quantity
            Total scattering coefficient in inverse meters.
        """
        self._validate_structure_species(structure=structure)
        if not include_correlations:
            return self.get_mu_independant(densities=structure.densities)

        try:
            coefficient = self.get_mu(
                densities=structure.densities,
                H=structure.H,
                wavenumber=structure.wavenumber,
                theta_points=azimuth_samples,
            ).to("1/meter")
        except _ScatteringRangeError as error:
            guidance = self._structure_range_guidance(structure=structure)
            raise ValueError(f"{error} {guidance}") from error
        return np.real(coefficient.magnitude) * coefficient.units

    def angular_scattering(
        self,
        *,
        structure: PercusYevickResult | EmpiricalStructure,
        include_correlations: bool = True,
        azimuth_samples: int = 150,
    ) -> AngularScatteringResult:
        """Evaluate angle-resolved scattering for a structure result.

        Parameters
        ----------
        structure : PercusYevickResult or EmpiricalStructure
            Species radii, number densities, and reciprocal correlations.
        include_correlations : bool, default=True
            Include the reciprocal-space correction. Independent scattering
            uses the same species densities and optical amplitudes.
        azimuth_samples : int, default=150
            Number of samples around the incident axis.

        Returns
        -------
        AngularScatteringResult
            Physical angle grids and the differential scattering coefficient.
        """
        self._validate_structure_species(structure=structure)
        if include_correlations:
            correlation = structure.H
            wavenumber = structure.wavenumber
        else:
            correlation = np.zeros((len(self), len(self), 2))
            wavenumber = np.array([0.0, 2.0]) * self.k

        try:
            polar, azimuth, differential = self.compute_phase_function(
                densities=structure.densities,
                H=correlation,
                wavenumber=wavenumber,
                theta_points=azimuth_samples,
            )
        except _ScatteringRangeError as error:
            guidance = self._structure_range_guidance(structure=structure)
            raise ValueError(f"{error} {guidance}") from error
        differential = differential.to("1/meter/steradian")
        return AngularScatteringResult(
            polar_angles=polar * ureg.radian,
            azimuth_angles=azimuth * ureg.radian,
            differential_scattering_coefficient=np.real(differential.magnitude) * differential.units,
        )

    def process(self):
        """
        Stack per diameter fields into dense arrays.

        After calling this method, the object provides:

        * `self.S1`: ndarray, shape (N, Pphi)
        * `self.S2`: ndarray, shape (N, Pphi)
        * `self.Csca`: Pint Quantity, shape (N,), units meter**2

        where N is the number of diameters (len(self)) and Pphi is the number of
        angular samples in each per diameter result.

        Returns
        -------
        None
        """
        if not self:
            raise ValueError("ScatteringDataset must contain at least one ScatteringData item.")

        if not hasattr(self, "phi"):
            raise ValueError("ScatteringDataset.phi must be set before processing.")

        phi = self._validated_phi()
        expected_shape = phi.shape
        for index, data in enumerate(self):
            if not isinstance(data, ScatteringData):
                raise TypeError("ScatteringDataset items must be ScatteringData instances.")
            if np.asarray(data.S1.magnitude).shape != expected_shape:
                raise ValueError(
                    f"S1 for species {index} must match the phi grid shape {expected_shape}."
                )
            if np.asarray(data.S2.magnitude).shape != expected_shape:
                raise ValueError(
                    f"S2 for species {index} must match the phi grid shape {expected_shape}."
                )

        self.S1 = np.asarray([d.S1.magnitude for d in self])
        self.S2 = np.asarray([d.S2.magnitude for d in self])

        cross_sections = []
        for data in self:
            validate_quantity(
                data.Csca,
                unit="meter**2",
                name="Csca",
                registry=ureg,
                scalar=True,
                nonnegative=True,
            )
            cross_sections.append(data.Csca.to("meter**2").magnitude)
        self.Csca = np.asarray(cross_sections) * ureg.meter**2

    def _validated_phi(self) -> np.ndarray:
        """Return the polar-angle grid in radians after validating it."""
        validate_quantity(self.phi, unit="radian", name="phi", registry=ureg)
        phi = np.asarray(self.phi.to("radian").magnitude, dtype=float)
        if phi.ndim != 1 or phi.size < 2:
            raise ValueError("phi must be a one-dimensional angle grid with at least two points.")
        if not np.all(np.isfinite(phi)) or np.any(np.diff(phi) <= 0):
            raise ValueError("phi must be finite and strictly increasing.")
        if phi[0] < 0.0 or phi[-1] > np.pi:
            raise ValueError("phi must lie within the polar-angle interval [0, pi].")
        return phi

    def _validate_mixture_inputs(
        self, densities: Any, H: Any, wavenumber: Any
    ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Validate and normalize inputs shared by mixture calculations."""
        self.process()
        if not hasattr(self, "k"):
            raise ValueError("ScatteringDataset.k must be set before mixture calculations.")
        validate_quantity(
            self.k,
            unit="1 / meter",
            name="k",
            registry=ureg,
            scalar=True,
            positive=True,
        )
        validate_quantity(
            densities,
            unit="1 / meter**3",
            name="densities",
            registry=ureg,
            nonnegative=True,
        )
        validate_quantity(
            wavenumber,
            unit="1 / meter",
            name="wavenumber",
            registry=ureg,
        )
        density_values = np.asarray(densities.to("1 / meter**3").magnitude, dtype=float)
        wavenumber_values = np.asarray(wavenumber.to("1 / meter").magnitude, dtype=float)
        if density_values.ndim != 1 or density_values.size != len(self):
            raise ValueError("densities must be one-dimensional with one value per species.")
        if wavenumber_values.ndim != 1 or wavenumber_values.size < 2:
            raise ValueError("wavenumber must be a one-dimensional grid with at least two points.")
        if not np.all(np.isfinite(wavenumber_values)) or np.any(np.diff(wavenumber_values) <= 0):
            raise ValueError("wavenumber must be finite and strictly increasing.")
        H_values = np.asarray(H)
        expected_shape = (len(self), len(self), wavenumber_values.size)
        if H_values.shape != expected_shape:
            raise ValueError(f"H must have shape {expected_shape}; got {H_values.shape}.")
        if not np.all(np.isfinite(H_values)):
            raise ValueError("H must contain only finite values.")
        return density_values, H_values, wavenumber_values

    def get_alpha_beta_factor(self, densities: NDArray) -> tuple[NDArray, NDArray]:
        """
        Build number density factors for mixture sums.

        Parameters
        ----------
        densities : NDArray, shape (N,)
            Species number densities n_alpha. Units should be 1/length**3.
            N must match the number of size classes stored in this object.

        Returns
        -------
        n_alpha : NDArray, shape (N,)
            Same array as input (returned for convenience).
        sqrt_alpha_beta : NDArray, shape (N, N)
            Matrix with entries sqrt(n_alpha * n_beta). This is commonly used in
            symmetric mixture formulations to weight cross correlations.

        Notes
        -----
        This uses the outer product and then takes a square root:

        sqrt_alpha_beta[a, b] = sqrt(n_alpha[a] * n_alpha[b])
        """
        n_alpha = densities
        n_alpha_beta = np.einsum("i,j -> ij", n_alpha, n_alpha)
        sqrt_alpha_beta = np.sqrt(n_alpha_beta)

        return n_alpha, sqrt_alpha_beta

    def get_F_matrix(self, theta_points: int = 100) -> tuple:
        """
        Construct the vector scattering amplitude tensor F for each size, angle, and azimuth.

        This builds a 2 component vector amplitude in the (e_theta, e_phi) basis using
        the convention in your code:

        F(θ_azimuth, φ_polar) = (i / k) * [ e_theta * S2(φ) * cos(θ) - e_phi * S1(φ) * sin(θ) ]

        Parameters
        ----------
        theta_points
            Number of azimuthal sampling points in [0, 2*pi]. This is a rotation
            around the incident axis.

        Returns
        -------
        F : NDArray, complex, shape (2, N, Pphi, Ptheta)
            Vector amplitude tensor.

            Index meaning:
            * first axis (size 2): polarization component (theta, phi)
            * second axis: size class index (N)
            * third axis: polar scattering angle samples (Pphi), from `self.phi`
            * fourth axis: azimuthal angle samples (Ptheta), generated internally

        theta : NDArray, shape (Ptheta,)
            Azimuthal angle grid in radians spanning [0, 2*pi].

        Notes
        -----
        The name `theta` here refers to an azimuthal angle. The polar scattering angle
        is stored in `self.phi`.
        """
        if theta_points < 2:
            raise ValueError("theta_points must be at least 2.")
        self.process()
        theta = np.linspace(0, 2 * np.pi, theta_points)

        _cos = np.cos(theta)
        _sin = np.sin(theta)

        prefactor = 1j / self.k

        term_0 = np.einsum("i, jk, l -> ijkl", self.e_theta, self.S2, _cos)
        term_1 = np.einsum("i, jk, l -> ijkl", self.e_phi, self.S1, _sin)

        F = prefactor * (term_0 - term_1)

        return F, theta

    def get_mu_independant(self, densities: NDArray):
        """
        Compute the independent scattering contribution to the attenuation coefficient.

        Parameters
        ----------
        densities : NDArray, shape (N,)
            Species number densities n_alpha. Units should be 1/length**3.

        Returns
        -------
        mu_independant_scattering
            Scalar attenuation coefficient contribution with units 1/length.

        Notes
        -----
        This implements a standard independent scattering approximation term:

        mu_s,ind = sum_alpha n_alpha * Csca_alpha

        The supplied density vector is validated against the number of species.
        """
        self.process()
        validate_quantity(
            densities,
            unit="1 / meter**3",
            name="densities",
            registry=ureg,
            shape=(len(self),),
            nonnegative=True,
        )
        n_alpha = densities.to("1 / meter**3")
        mu_independant_scattering = np.einsum("i,i -> ", self.Csca, n_alpha).to("1/meter")

        return mu_independant_scattering

    def get_mu_dependant(
        self, densities: NDArray, H: NDArray, wavenumber: NDArray, theta_points: int = 150
    ):
        """
        Compute the dependent scattering contribution using inter particle correlations
        H(wavenumber).

        Parameters
        ----------
        densities : NDArray, shape (N,)
            Species number densities n_alpha. Units should be 1/length**3.
        H : NDArray, shape (N, N, Pp)
            Mixture total correlation function in reciprocal space, evaluated on the
            `wavenumber` grid. This should correspond to the same ordering as size classes.
        wavenumber : NDArray, shape (Pp,)
            Reciprocal space radial grid (1/length). Must cover the range needed to
            evaluate H at wavenumber = 2k sin(φ/2) for φ in [0, pi].
        theta_points
            Number of azimuthal samples for the integral over the rotation angle.

        Returns
        -------
        mu_dependant_scattering
            Scalar attenuation coefficient contribution. Units depend on the exact
            normalization conventions of F and H used in the integrand, but it is
            intended to be in 1/length.

        Notes
        -----
        The core integrand is:

        term[p_index, theta_index] = sum_{a,b} sqrt(n_a n_b)
            F_a(wavenumber,theta) F*_b(wavenumber,theta) H_ab(wavenumber)

        Then integrated over the available polar angles (self.phi) and full
        azimuth (theta). A partial polar grid gives the correction over that
        angular interval.
        """
        self._validate_mixture_inputs(densities, H, wavenumber)
        n_alpha, sqrt_alpha_beta = self.get_alpha_beta_factor(densities=densities)

        F, theta = self.get_F_matrix(theta_points=theta_points)

        phi, interpolated_H = self.get_interpolated_H(H=H, wavenumber=wavenumber)

        term = np.einsum("ab,iapt,ibpt,abp -> pt", sqrt_alpha_beta, F, np.conj(F), interpolated_H)

        val = np.trapezoid(term.T * np.sin(phi), x=phi, axis=1)

        mu_dependant_scattering = np.trapezoid(val, x=theta)

        return mu_dependant_scattering

    def get_mu(
        self, densities: NDArray, H: NDArray, wavenumber: NDArray, theta_points: int = 150
    ) -> NDArray:
        """
        Compute total scattering attenuation coefficient mu_s.

        The polar-angle grid must span 0 to pi radians because the independent
        and correlated contributions both represent full-solid-angle integrals.

        Parameters
        ----------
        densities : NDArray, shape (N,)
            Species number densities.
        H : NDArray, shape (N, N, Pp)
            Correlation function in wavenumber space.
        wavenumber : NDArray, shape (Pp,)
            wavenumber space grid (1/length).
        theta_points
            Azimuthal sampling count.

        Returns
        -------
        mu
            Total scattering attenuation coefficient (intended units 1/length), computed as:

            mu = mu_independant + mu_dependant

        Raises
        ------
        ValueError
            If the polar-angle grid does not span 0 to pi radians.
        """
        mu_independant = self.get_mu_independant(densities=densities)
        phi = self._validated_phi()
        if not np.allclose(phi[[0, -1]], [0.0, np.pi], rtol=0.0, atol=1e-12):
            raise ValueError("get_mu requires a full polar-angle grid from 0 to pi radians.")

        mu_dependant = self.get_mu_dependant(
            densities=densities, H=H, wavenumber=wavenumber, theta_points=theta_points
        )

        return mu_independant + mu_dependant

    def interpolate_last_axis_linear(
        self,
        H: np.ndarray,
        wavenumber: np.ndarray,
        evaluation_wavenumber: np.ndarray,
    ) -> np.ndarray:
        """
        Linear interpolation of H(..., wavenumber) onto evaluation_wavenumber, along the last axis.

        Parameters
        ----------
        H : ndarray, shape (..., Pp)
            Values sampled on grid wavenumber along the last axis.
        wavenumber : ndarray, shape (Pp,)
            Strictly increasing sample points.
        evaluation_wavenumber : ndarray, shape (Pq,)
            Query points.

        Returns
        -------
        ndarray, shape (..., Pq)
            Interpolated values.
        """
        H = np.asarray(H)
        wavenumber = np.asarray(wavenumber, dtype=float)
        evaluation_wavenumber = np.asarray(evaluation_wavenumber, dtype=float)

        if wavenumber.ndim != 1 or wavenumber.size < 2:
            raise ValueError("wavenumber must be a 1D grid with at least two points.")
        if not np.all(np.isfinite(wavenumber)) or np.any(np.diff(wavenumber) <= 0):
            raise ValueError("wavenumber must be finite and strictly increasing.")
        if not np.all(np.isfinite(evaluation_wavenumber)):
            raise ValueError("evaluation_wavenumber must contain only finite values.")
        if (
            evaluation_wavenumber.min() < wavenumber[0]
            or evaluation_wavenumber.max() > wavenumber[-1]
        ):
            raise ValueError("wavenumber does not cover the scattering wavevector range.")
        if H.shape[-1] != wavenumber.size:
            raise ValueError(
                f"H last axis ({H.shape[-1]}) must match wavenumber size ({wavenumber.size})."
            )

        H_2d = H.reshape(-1, wavenumber.size)  # (M, Pp)
        out_2d = np.empty((H_2d.shape[0], evaluation_wavenumber.size), dtype=H_2d.dtype)

        for row in range(H_2d.shape[0]):
            out_2d[row] = np.interp(evaluation_wavenumber, wavenumber, H_2d[row])

        return out_2d.reshape(H.shape[:-1] + (evaluation_wavenumber.size,))

    def get_interpolated_H(self, H, wavenumber):
        """
        Interpolate H(wavenumber) onto the scattering wavevector magnitude wavenumber = 2k sin(φ/2).

        Parameters
        ----------
        H : array like, shape (N, N, Pp)
            Correlation tensor sampled on the input wavenumber grid.
        wavenumber : array like, shape (Pp,)
            Radial reciprocal space grid (1/length).

        Returns
        -------
        interpolated_H : NDArray, shape (N, N, Pphi)
            H evaluated at the scattering wavenumber for φ in [0, pi], where:

            wavenumber(φ) = 2 k sin(φ/2)

        Notes
        -----
        This method assumes:
        * `self.phi` spans [0, pi] and is the polar scattering angle
        * `wavenumber` is provided in increasing order
        """
        _, correlation, wavenumber_grid = self._validate_mixture_inputs(
            densities=np.ones(len(self)) / ureg.meter**3,
            H=H,
            wavenumber=wavenumber,
        )
        phi_evaluate = self._validated_phi()

        evaluation_wavenumber = self._scattering_wavenumbers(polar_angles=phi_evaluate)
        evaluation_wavenumber_magnitude = evaluation_wavenumber.to("1/meter").magnitude
        available_low, available_high = map(float, wavenumber_grid[[0, -1]])
        required_low, required_high = map(float, evaluation_wavenumber_magnitude[[0, -1]])
        if required_low < available_low or required_high > available_high:
            raise _ScatteringRangeError(
                "Structure wavenumber grid does not cover the scattering wavevector range. "
                f"Available range [{available_low}, {available_high}] 1/m. "
                f"Required range [{required_low}, {required_high}] 1/m."
            )

        interpolated_H = self.interpolate_last_axis_linear(
            correlation,
            wavenumber_grid,
            evaluation_wavenumber_magnitude,
        )
        return phi_evaluate, interpolated_H

    def compute_phase_function(
        self, densities: NDArray, H: NDArray, wavenumber: NDArray, theta_points: int = 150
    ) -> tuple[NDArray, NDArray, NDArray]:
        """
        Compute the mixture phase function including dependent scattering corrections.

        Parameters
        ----------
        densities : NDArray, shape (N,)
            Species number densities n_alpha.
        H : NDArray, shape (N, N, Pp)
            Correlation tensor in reciprocal space on the wavenumber grid.
        wavenumber : NDArray, shape (Pp,)
            wavenumber space grid (1/length).
        theta_points
            Number of azimuthal samples.

        Returns
        -------
        phi : ndarray, shape (Pphi,)
            Polar angle grid in radians.
        theta : ndarray, shape (Ptheta,)
            Azimuthal angle grid in radians.
        phase_function : NDArray, shape (Pphi, Ptheta)
            Phase function indexed first by polar angle, then by azimuth.

        Notes
        -----
        The phase function is assembled as:

        * Independent term: sum of ``n |F|^2`` over species.
        * Dependent term: weighted cross terms involving ``F``, its conjugate,
          and the correlation tensor ``H``.
        """
        self._validate_mixture_inputs(densities, H, wavenumber)
        n_alpha, sqrt_alpha_beta = self.get_alpha_beta_factor(densities=densities)

        phi, interpolated_H = self.get_interpolated_H(H=H, wavenumber=wavenumber)

        F, theta = self.get_F_matrix(theta_points=theta_points)

        phase_function: NDArray = np.einsum(
            "a, jatp, jatp -> tp", n_alpha, F, np.conj(F)
        ) + np.einsum("ab, japt, jbpt, abp -> pt", sqrt_alpha_beta, F, np.conj(F), interpolated_H)

        return phi, theta, phase_function
