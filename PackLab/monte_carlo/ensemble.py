"""Independent replicas and blocked chain statistics."""

from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
from typing import Any
import numpy as np
import plotly.graph_objects as go
from scipy.stats import t
from PackLab.monte_carlo.diagnostics import _autocorrelation_time, _validate_integer
from PackLab.monte_carlo.metropolis import MetropolisSimulator
from PackLab.monte_carlo.simulator import RSASimulator


@dataclass(frozen=True, kw_only=True)
class Estimate:
    """Dimensionless observations with independent realizations or blocks first.

    Covariance is evaluated on demand over flattened observable axes. Intervals
    are pointwise Student intervals assuming independent, approximately normal means.
    """

    samples: np.ndarray
    seeds: tuple
    centers: Any = None
    block_size: int = 1
    effective_sample_size: Any = None
    autocorrelation_time: Any = None

    @property
    def mean(self):
        """Return the sample average on the original observable axes."""
        return self.samples.mean(axis=0)

    @property
    def standard_deviation(self):
        """Return the sample spread across replicas or blocks."""
        return self.samples.std(axis=0, ddof=1)

    @property
    def standard_error(self):
        """Return the estimated standard deviation of the mean."""
        return self.standard_deviation / np.sqrt(len(self.samples))

    @property
    def covariance(self):
        """Return sample covariance across flattened output components."""
        return np.atleast_2d(np.cov(self.samples.reshape(len(self.samples), -1).T))

    @property
    def running_mean(self):
        """Return cumulative means for a convergence check."""
        return self.samples.cumsum(axis=0) / np.arange(1, len(self.samples) + 1).reshape(
            (-1,) + (1,) * (self.samples.ndim - 1)
        )

    def confidence_interval(self, *, confidence_level=0.95):
        """Return the pointwise lower and upper confidence limits."""
        if not 0 < confidence_level < 1:
            raise ValueError("confidence_level must lie between zero and one.")
        delta = t.ppf((1 + confidence_level) / 2, len(self.samples) - 1) * self.standard_error
        return self.mean - delta, self.mean + delta

    def plot(self, *, confidence_level=0.95, pair=(0, 0)):
        """Display a partial pair correlation with its pointwise interval."""
        if self.centers is None:
            raise ValueError("Plot requires a pair correlation estimate.")
        low, high = self.confidence_interval(confidence_level=confidence_level)
        x = self.centers.to("micrometer").magnitude
        figure = go.Figure()
        figure.add_scatter(x=x, y=low[pair], mode="lines", line_width=0, showlegend=False)
        figure.add_scatter(
            x=x, y=high[pair], mode="lines", line_width=0, fill="tonexty", name=f"{confidence_level:.1%} CI"
        )
        figure.add_scatter(x=x, y=self.mean[pair], mode="lines", name=f"Mean g{pair}")
        return figure.update_layout(
            xaxis_title="Separation (µm)",
            yaxis_title="Pair correlation",
            title=f"{len(self.samples)} independent realizations",
        )


@dataclass(frozen=True, kw_only=True)
class EnsembleResult:
    """Ordered independent configurations and reproducible native seeds."""

    packings: tuple
    seeds: tuple

    def estimate(self, *, observable):
        """Estimate a finite dimensionless scalar or fixed-shape array per packing."""
        samples = np.stack([observable(packing) for packing in self.packings])
        if not np.all(np.isfinite(samples)):
            raise ValueError("Observations must be finite.")
        return Estimate(samples=samples, seeds=self.seeds, effective_sample_size=len(samples))

    def compute_pair_correlations(self, *, n_bins=64, maximum_pairs=1_000_000):
        """Estimate partial g on a common radial grid with per-replica pair seeds."""
        curves = []
        for packing, seed in zip(self.packings, self.seeds):
            counts = packing.composition.counts
            if np.any(counts < 2):
                raise ValueError("Every species needs two particles per realization for like pairs.")
            centers, values = packing.compute_partial_pair_correlations(
                n_bins=n_bins, maximum_pairs=maximum_pairs, random_seed=seed
            )
            if curves and values.shape != curves[0].shape:
                raise ValueError("Inconsistent species axes across realizations.")
            curves.append(values)
        return Estimate(
            samples=np.stack(curves), seeds=self.seeds, centers=centers, effective_sample_size=len(curves)
        )


@dataclass(frozen=True, kw_only=True)
class Ensemble:
    """Run independent RSA realizations or Metropolis chains from a shared start.

    Parameters
    ----------
    simulator : RSASimulator or MetropolisSimulator
        Template. Metropolis replicas start at its current state and run the
        configured sweeps. Assess equilibration independently.
    number_of_realizations : int
        At least two. All final configurations are retained.
    seed : int
        Root entropy for deterministic child streams.
    workers : int
        Concurrent native simulations. Do not mutate the template during run.
    """

    simulator: Any
    number_of_realizations: int
    seed: int
    workers: int = 1

    def run(self):
        """Return replicas in seed order regardless of thread scheduling."""
        if not isinstance(self.simulator, (RSASimulator, MetropolisSimulator)):
            raise TypeError("Expected an RSA or Metropolis simulator.")
        count = _validate_integer("number_of_realizations", self.number_of_realizations, 2)
        workers = _validate_integer("workers", self.workers, 1)
        children = np.random.SeedSequence(self.seed).spawn(count)
        seeds = tuple(int(child.generate_state(1, dtype=np.uint64)[0]) or 1 for child in children)
        with ThreadPoolExecutor(max_workers=workers) as pool:
            return EnsembleResult(packings=tuple(pool.map(self.simulator._realization, seeds)), seeds=seeds)


def sample_chain(*, simulator, observable, samples, block_size, interval=1, burn_in=0, adapt=False):
    """Estimate dimensionless arrays from a chain with nonoverlapping blocks.

    samples is the number of post-burn-in observations, interval and burn_in
    are sweeps. Choose block_size well above the correlation time. Adaptation
    targets 35% acceptance during burn-in only and leaves the final scale fixed.
    The integrated autocorrelation time is measured in retained observations
    using the initial positive lags and the half-sum convention. Constant
    components have indeterminate effective sample size (NaN).
    """
    if not isinstance(simulator, MetropolisSimulator) or not callable(observable):
        raise TypeError("Provide a Metropolis simulator and a callable observable.")
    samples = _validate_integer("samples", samples, 2)
    interval = _validate_integer("interval", interval, 1)
    block_size = _validate_integer("block_size", block_size, 1)
    burn_in = _validate_integer("burn_in", burn_in, 0)
    if samples % block_size or samples < 2 * block_size or (adapt and not burn_in):
        raise ValueError("Require at least two complete blocks and burn-in for adaptation.")
    for start in range(0, burn_in, 20):
        before = simulator.statistics.accepted_moves
        attempts = simulator.statistics.attempted_moves
        simulator.run_sweeps(min(20, burn_in - start))
        if adapt:
            rate = (simulator.statistics.accepted_moves - before) / max(
                1, simulator.statistics.attempted_moves - attempts
            )
            simulator.options.maximum_displacement *= np.exp((rate - 0.35) / np.sqrt(1 + start / 20))
    values = np.stack([observable(simulator.run_sweeps(interval)) for _ in range(samples)])
    if not np.all(np.isfinite(values)):
        raise ValueError("Observations must be finite.")
    tau = np.array([_autocorrelation_time(series) or np.nan for series in values.reshape(samples, -1).T])
    blocks = values.reshape((-1, block_size) + values.shape[1:]).mean(axis=1)
    return Estimate(
        samples=blocks,
        seeds=(simulator.options.random_seed,),
        block_size=block_size,
        effective_sample_size=(samples / (2 * tau)).reshape(values.shape[1:]),
        autocorrelation_time=tau.reshape(values.shape[1:]),
    )
