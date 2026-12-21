from pathlib import Path
from typing import Any
import plotly.graph_objects as go
import numpy as np
from TypedUnit.units import Length
from PackLab.monte_carlo.geometry import Geometry
from PackLab.monte_carlo.reciprocal import ReciprocalModes
from PackLab.monte_carlo.structure import EmpiricalStructure

class PackingComposition:
    class_indices: np.ndarray
    mean_radii: Length
    counts: np.ndarray
    number_fractions: np.ndarray
    solid_volume_shares: np.ndarray
    volume_fractions: np.ndarray
    requested_number_fractions: np.ndarray | None
    requested_solid_volume_shares: np.ndarray | None
    requested_volume_fractions: np.ndarray | None

class PackingResult:
    binding: Any
    source: str
    run_metadata: dict[str, Any]
    positions: Any
    radii: Any
    statistics: Any
    sphere_configuration: Any
    domain: Any
    partial_volume_fractions: Any
    partial_volumes: Any
    @property
    def composition(self) -> PackingComposition: ...
    @property
    def achieved_volume_fraction(self) -> float: ...
    @property
    def stop_reason(self) -> str | None: ...
    @property
    def target_reached(self) -> bool | None: ...
    def __init__(
        self, binding: Any, source: str | None = ..., run_metadata: dict[str, Any] | None = ...
    ) -> None: ...
    def save(self, path: str | Path, **kwargs: Any) -> None: ...
    def compute_partial_pair_correlations(self, **kwargs: Any) -> tuple[Any, Any]: ...
    def plot_centers(self, maximum_points: int = ..., *, show: bool = ...) -> go.Figure: ...
    @property
    def geometry(self) -> Geometry: ...
    def compute_structure_factors(self, **options: Any) -> ReciprocalModes | EmpiricalStructure: ...
    def plot_packing(self, *, show: bool = ..., periodic_images: bool = ..., color_by: str = ..., contact_gap: Any = ...) -> go.Figure: ...
    def plot_radius_distribution(self, bins: int = ..., density: bool = ..., alpha: float = ..., *, show: bool = ...) -> go.Figure: ...
    def plot_pair_correlation(self, n_bins: int = ..., maximum_pairs: int = ..., random_seed: int = ..., *, show: bool = ...) -> go.Figure: ...
