from typing import Any, Literal
from numpy.typing import ArrayLike, NDArray
import numpy as np

class PercusYevickResult:
    radii: Any
    densities: Any
    wavenumber: Any
    distances: Any
    g: Any
    h: Any
    H: NDArray[np.float64]
    @property
    def pair_correlations(self) -> NDArray[np.float64]: ...
    @property
    def structure_factors(self) -> NDArray[np.float64]: ...

class PercusYevickSolver:
    @staticmethod
    def from_packing(*, packing: Any, **grid: Any) -> "PercusYevickSolver": ...
    @staticmethod
    def from_mixture(*, mixture: Any, **options: Any) -> "PercusYevickSolver": ...
    def __init__(
        self,
        densities: Any,
        radii: Any,
        wavenumber: Any | Literal["auto"] = "auto",
        radial_resolution: Any | None = None,
        samples_per_oscillation: int = 12,
    ) -> None: ...
    @staticmethod
    def from_composition(
        *,
        radii: Any,
        number_fractions: ArrayLike,
        volume_fraction: float,
        wavenumber: Any | Literal["auto"] = ...,
        radial_resolution: Any | None = ...,
        samples_per_oscillation: int = ...,
    ) -> "PercusYevickSolver": ...
    def compute_structure_factors(self) -> PercusYevickResult: ...
    def compute(self, distances: Any) -> PercusYevickResult: ...
