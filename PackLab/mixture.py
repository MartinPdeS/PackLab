"""Shared physical inputs for discrete hard-sphere mixtures."""

from dataclasses import dataclass
from typing import Any
import numpy as np
from TypedUnit import validate_quantity
from PackLab import analytical, monte_carlo, samplers, ureg


@dataclass(frozen=True, kw_only=True)
class Mixture:
    """Discrete radii (length) and number fractions on one species axis.

    Parameters
    ----------
    radii : length quantity, shape (species,)
        Strictly positive sphere radii.
    number_fractions : array-like, shape (species,)
        Positive number probabilities summing to one.
    volume_fraction : float
        Target for RSA and prescribed volume fraction for PY, between zero and one.
    """

    radii: Any
    number_fractions: Any
    volume_fraction: float

    def __post_init__(self):
        """Validate one positive radius and fraction per occupied species."""
        validate_quantity(self.radii, unit="meter", name="radii", registry=ureg, positive=True)
        if np.iscomplexobj(self.radii.magnitude) or np.iscomplexobj(self.number_fractions):
            raise ValueError("Mixture inputs must be real.")
        radii = np.array(self.radii.to("meter").magnitude, dtype=float, copy=True)
        fractions = np.array(self.number_fractions, dtype=float, copy=True)
        if radii.ndim != 1 or not radii.size or fractions.shape != radii.shape:
            raise ValueError("Expected matching, nonempty radius and fraction vectors.")
        if not np.all(np.isfinite(radii) & (radii > 0)) or not np.all(fractions > 0):
            raise ValueError("Radii and number fractions must be finite and positive.")
        if not np.isclose(fractions.sum(), 1, atol=1e-10, rtol=0):
            raise ValueError("Number fractions must sum to one.")
        if not 0 < self.volume_fraction < 1:
            raise ValueError("Volume fraction must be strictly between zero and one.")
        radii.flags.writeable = fractions.flags.writeable = False
        object.__setattr__(self, "radii", ureg.Quantity(radii, "meter"))
        object.__setattr__(self, "number_fractions", fractions)

    @classmethod
    def from_packing(cls, *, packing):
        """Recover occupied discrete species, rejecting unresolved polydispersity."""
        _, indices, counts = np.unique(
            packing.sphere_configuration.classes_index, return_inverse=True, return_counts=True
        )
        radii = packing.radii.to("meter").magnitude
        if not len(radii):
            raise ValueError("Cannot match an empty packing.")
        means = np.bincount(indices, weights=radii) / counts
        if not np.allclose(means[indices], radii, rtol=1e-10, atol=0):
            raise ValueError("Use discrete radii to match a packing without averaging within classes.")
        return cls(
            radii=means * ureg.meter,
            number_fractions=counts / len(radii),
            volume_fraction=packing.achieved_volume_fraction,
        )

    def percus_yevick(self, **grid):
        """Construct a PY reference using the requested grid controls."""
        return analytical.PercusYevickSolver.from_composition(
            radii=self.radii,
            number_fractions=self.number_fractions,
            volume_fraction=self.volume_fraction,
            **grid,
        )

    def rsa(self, *, box_size, seed=0, periodic=True, maximum_attempts=1_000_000, **controls):
        """Construct RSA in a cubic box with length box_size and proposal fractions."""
        if np.unique(self.radii.magnitude).size != self.radii.size:
            raise ValueError("RSA requires distinct radii for distinct classes.")
        domain = monte_carlo.PackingDomain(box_size, box_size, box_size, periodic)
        sampler = samplers.DiscreteRadiusSampler.from_number_fractions(
            radii=self.radii, number_fractions=self.number_fractions, preserve_species=True
        )
        options = monte_carlo.RSAOptions(
            random_seed=seed,
            maximum_attempts=maximum_attempts,
            target_packing_fraction=self.volume_fraction,
            **controls,
        )
        return monte_carlo.RSASimulator(domain, sampler, options)
