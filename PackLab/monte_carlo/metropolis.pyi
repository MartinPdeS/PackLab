from typing import Any
from PackLab.monte_carlo.domain import PackingDomain
from PackLab.monte_carlo.results import PackingResult
from PackLab.monte_carlo.simulator import PackingConfiguration


class MetropolisOptions:
    def __init__(
        self, *, random_seed: int = ..., number_of_sweeps: int = ..., maximum_displacement: Any = ...
    ) -> None: ...
    random_seed: int
    number_of_sweeps: int
    maximum_displacement: Any


class MetropolisStatistics:
    attempted_moves: int
    accepted_moves: int
    rejected_moves: int
    completed_sweeps: int
    total_runtime_seconds: float
    acceptance_rate: float


class MetropolisSimulator:
    options: MetropolisOptions
    def __init__(
        self,
        domain: PackingDomain,
        initial_configuration: PackingConfiguration,
        options: MetropolisOptions,
    ) -> None: ...
    @staticmethod
    def from_packing(*, packing: PackingResult, options: MetropolisOptions) -> "MetropolisSimulator": ...
    sphere_configuration: PackingConfiguration
    domain: PackingDomain
    statistics: MetropolisStatistics
    @property
    def cumulative_displacements(self) -> Any: ...
    def reset(self) -> None: ...
    def run(self) -> PackingResult: ...
    def run_sweeps(self, number_of_sweeps: int) -> PackingResult: ...
