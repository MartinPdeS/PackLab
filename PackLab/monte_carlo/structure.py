"""Empirical finite-configuration structure calculations."""


from dataclasses import dataclass
import warnings
from typing import Any, Literal
import numpy as np
from TypedUnit import validate_quantity
from PackLab.analytical.grid import make_wavenumber_grid
from PackLab.units import ureg


@dataclass(frozen=True, slots=True, kw_only=True)
class StructureFactorDiagnostics:
    """Positive-semidefiniteness diagnostic on an empirical wavenumber grid.

    Attributes
    ----------
    wavenumber : pint.Quantity, shape (n_wavenumber,)
        Grid with units of inverse length.
    minimum_eigenvalues : ndarray, shape (n_wavenumber,)
        Smallest dimensionless eigenvalue at each wavenumber.
    negative_mask : ndarray of bool, shape (n_wavenumber,)
        Samples whose minimum eigenvalue is below the negative tolerance.
    """

    wavenumber: Any
    minimum_eigenvalues: np.ndarray
    negative_mask: np.ndarray

    @property
    def flagged_wavenumbers(self) -> Any:
        """Return the unit-bearing wavenumbers with appreciably negative modes."""
        return self.wavenumber[self.negative_mask]

    @property
    def has_negative_modes(self) -> bool:
        """Report whether any sampled wavenumber has an appreciably negative mode."""
        return bool(np.any(self.negative_mask))


@dataclass(frozen=True, slots=True)
class EmpiricalStructure:
    """
    Pair structure estimated from one explicit finite packing configuration.

    This is empirical finite-configuration data, not a Percus--Yevick result.
    ``H`` follows the existing scattering convention
    ``sqrt(n_i n_j) Fourier[g_ij - 1]`` and is dimensionless; it should not be
    interpreted as a PY closure solution.
    """

    source: str
    densities: Any
    radii: Any
    classes: np.ndarray
    distances: Any
    g: np.ndarray
    h: np.ndarray
    wavenumber: Any
    H: np.ndarray
    S: np.ndarray

    @property
    def pair_correlations(self) -> np.ndarray:
        """Return the partial pair correlations indexed by species, species, and distance."""
        return self.g

    @property
    def structure_factors(self) -> np.ndarray:
        """Return the dimensionless partial structure factors indexed by species, species, and wavenumber."""
        return self.S

    def diagnose_structure_factors(
        self, *, absolute_tolerance: float = 1e-10, relative_tolerance: float = 1e-8
    ) -> StructureFactorDiagnostics:
        """Check the empirical structure-factor matrix for negative covariance modes.

        Parameters
        ----------
        absolute_tolerance : float, default=1e-10
            Nonnegative dimensionless floor for the eigenvalue tolerance.
        relative_tolerance : float, default=1e-8
            Nonnegative multiplier of the largest absolute eigenvalue at each
            wavenumber. Added to the absolute tolerance.

        Returns
        -------
        StructureFactorDiagnostics
            Minimum eigenvalues and the wavenumbers that fail the check.

        Notes
        -----
        A physical partial structure-factor matrix is a density covariance
        and must be positive semidefinite. The diagnostic uses the symmetric
        part of each sampled matrix and leaves the estimates intact.
        """
        tolerances = np.array([absolute_tolerance, relative_tolerance])
        if not np.all(np.isfinite(tolerances)) or np.any(tolerances < 0):
            raise ValueError("Eigenvalue tolerances must be finite and nonnegative.")

        matrices = np.moveaxis(self.S, -1, 0)
        symmetric = 0.5 * (matrices + matrices.swapaxes(-1, -2))
        eigenvalues = np.linalg.eigvalsh(symmetric)
        minimum = eigenvalues[:, 0]
        scale = np.max(np.abs(eigenvalues), axis=1)
        return StructureFactorDiagnostics(
            wavenumber=self.wavenumber,
            minimum_eigenvalues=minimum,
            negative_mask=minimum < -(absolute_tolerance + relative_tolerance * scale),
        )

    def scattering_inputs(self) -> tuple[Any, np.ndarray, Any]:
        """
        Return ``(densities, H, wavenumber)`` for ``ScatteringDataset`` methods.

        Returns
        -------
        tuple
            Species densities, dimensionless correlation tensor, and reciprocal
            wavenumber grid in PackLab's existing mixture convention.
        """
        return self.densities, self.H, self.wavenumber


def _validate_wavenumber(wavenumber: Any) -> np.ndarray:
    validate_quantity(
        wavenumber,
        unit="1 / meter",
        name="wavenumber",
        registry=ureg,
    )
    values = np.asarray(wavenumber.to("1 / meter").magnitude, dtype=float)
    if values.ndim != 1 or values.size < 2:
        raise ValueError("wavenumber must be one-dimensional with at least two points.")
    if np.any(values < 0.0) or np.any(np.diff(values) <= 0.0):
        raise ValueError("wavenumber must be non-negative and strictly increasing.")
    return values


def _packing_data(packing: Any, domain: Any | None) -> tuple[Any, Any, np.ndarray, Any]:
    if hasattr(packing, "sphere_configuration") and hasattr(packing, "domain"):
        return (
            packing.sphere_configuration,
            packing.domain,
            np.asarray(packing.sphere_configuration.classes_index),
            packing,
        )
    if domain is None:
        raise ValueError("domain is required for a bare PackingConfiguration.")
    if not hasattr(packing, "classes_index"):
        raise TypeError(
            "packing must be a PackingResult, loaded configuration, or PackingConfiguration."
        )
    return packing, domain, np.asarray(packing.classes_index), packing


def empirical_structure(
    packing: Any,
    *,
    domain: Any | None = None,
    n_bins: int = 64,
    maximum_pairs: int = 1_000_000,
    random_seed: int = 0,
    wavenumber: Any | Literal["auto"] = "auto",
    samples_per_oscillation: int = 12,
) -> EmpiricalStructure:
    """
    Estimate empirical ``g_ij(r)`` and reciprocal correlations from a packing.

    Parameters
    ----------
    packing : PackingResult, LoadedPackingConfiguration, or PackingConfiguration
        Explicit hard-sphere configuration. This workflow is empirical and is
        not a Percus--Yevick calculation.
    domain : PackingDomain, optional
        Required only with a bare native ``PackingConfiguration``.
    n_bins : int, default=64
        Number of radial bins used for partial pair correlations.
    maximum_pairs : int, default=1_000_000
        Maximum number of uniformly sampled unordered pairs without replacement;
        zero requests all available pairs.
    random_seed : int, default=0
        Seed for pair sampling. Zero is deterministic, unlike simulation seeds.
    wavenumber : pint.Quantity or "auto", default="auto"
        Reciprocal grid. Automatic selection uses the radial bin width and
        finite correlation range.
    samples_per_oscillation : int, default=12
        Reciprocal samples per sinc-kernel period for automatic selection.

    Returns
    -------
    EmpiricalStructure
        Finite-configuration densities, class radii, ``g``, ``h=g-1``,
        dimensionless scattering-compatible ``H``, and ``S=I+H``.

    Warns
    -----
    RuntimeWarning
        Pair counting and truncating ``h(r)`` at half the shortest box length
        produce finite-size and reciprocal-resolution artifacts.
    """
    if (
        isinstance(n_bins, bool)
        or not isinstance(n_bins, (int, np.integer))
        or n_bins < 2
    ):
        raise ValueError("n_bins must be an integer of at least 2.")
    if (
        isinstance(maximum_pairs, bool)
        or not isinstance(maximum_pairs, (int, np.integer))
        or maximum_pairs < 0
    ):
        raise ValueError("maximum_pairs must be a non-negative integer.")
    configuration, packing_domain, classes, owner = _packing_data(packing, domain)
    if configuration.count < 2:
        raise ValueError("at least two particles are required for empirical structure estimation.")
    if classes.shape != (configuration.count,) or np.any(classes < 0):
        raise ValueError(
            "configuration class labels must be non-negative and match particle count."
        )

    if hasattr(owner, "sphere_configuration"):
        distances, g = owner.compute_partial_pair_correlations(
            n_bins=n_bins, maximum_pairs=maximum_pairs, random_seed=random_seed
        )
    else:
        distances, g = configuration.compute_partial_pair_correlations(
            packing_domain, n_bins=n_bins, maximum_pairs=maximum_pairs, random_seed=random_seed
        )
        distances = np.asarray(distances) * ureg.meter
    distances_m = np.asarray(distances.to("meter").magnitude, dtype=float)
    g = np.asarray(g, dtype=float)
    if not np.all(np.isfinite(g)):
        raise ValueError("empirical pair correlation contains non-finite values.")
    active_classes = np.unique(classes)
    g = g[active_classes][:, active_classes]
    radial_resolution = float(np.min(np.diff(distances_m)))
    if radial_resolution <= 0.0:
        raise ValueError("pair-correlation distances must be strictly increasing.")
    if isinstance(wavenumber, str) and wavenumber == "auto":
        if samples_per_oscillation < 2:
            raise ValueError("samples_per_oscillation must be at least 2.")
        wavenumber_values = np.asarray(
            make_wavenumber_grid(
                radial_resolution * ureg.meter,
                distances_m[-1] * ureg.meter,
                samples_per_oscillation,
            )
            .to("1 / meter")
            .magnitude
        )
    elif isinstance(wavenumber, str):
        raise ValueError("wavenumber must be a unit-bearing quantity or 'auto'.")
    else:
        wavenumber_values = _validate_wavenumber(wavenumber)
        samples = 2.0 * np.pi / (np.max(np.diff(wavenumber_values)) * distances_m[-1])
        if samples < 8.0:
            warnings.warn(
                "The supplied wavenumber grid is likely too coarse for the "
                "empirical correlation range; finite-size and transform "
                "artifacts may be substantial.",
                RuntimeWarning,
                stacklevel=2,
            )

    radii_values = np.asarray(configuration.radii.to("meter").magnitude)
    number_of_classes = active_classes.size
    counts = np.asarray([(classes == class_index).sum() for class_index in active_classes])
    volume = float(packing_domain.volume)
    densities = counts / volume
    class_radii = np.array(
        [
            radii_values[classes == class_index].mean() for class_index in active_classes
        ]
    )
    h = g - 1.0
    # Trapezoidal quadrature as a contraction avoids a species² × q × r array.
    widths = np.diff(distances_m)
    weights = (np.pad(widths, (1, 0)) + np.pad(widths, (0, 1))) / 2
    weighted = h * (4 * np.pi * distances_m**2 * weights)
    H = np.empty((*h.shape[:2], len(wavenumber_values)))
    chunk = max(1, 1_000_000 // len(distances_m))
    for start in range(0, len(wavenumber_values), chunk):
        section = slice(start, start + chunk)
        kernel = np.sinc(np.outer(wavenumber_values[section], distances_m) / np.pi)
        H[:, :, section] = weighted @ kernel.T
    H *= np.sqrt(densities[:, None] * densities[None, :])[:, :, None]
    S = H + np.eye(number_of_classes)[:, :, None]
    warnings.warn(
        "Empirical finite-configuration correlations are truncated at the sampled box range; "
        "finite-size, binning, and reciprocal-transform artifacts are expected.",
        RuntimeWarning,
        stacklevel=2,
    )
    return EmpiricalStructure(
        source="empirical finite-configuration",
        densities=densities / ureg.meter**3,
        radii=class_radii * ureg.meter,
        classes=active_classes,
        distances=distances_m * ureg.meter,
        g=g,
        h=h,
        wavenumber=wavenumber_values / ureg.meter,
        H=H,
        S=S,
    )
