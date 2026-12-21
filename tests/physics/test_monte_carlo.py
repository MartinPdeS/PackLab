"""
PackLab test.
"""

import numpy as np
import pytest
from unittest.mock import patch
from pathlib import Path
import json
from TypedUnit.units import ureg


from PackLab import monte_carlo, samplers


@pytest.fixture
def packing_archive_path(*, tmp_path: Path) -> Path:
    """Give each persistence test its own archive in the pytest temporary directory."""
    return tmp_path / "packing.npz"


# ----------------------------------------------------------
# Utility: minimum image distance to test overlaps
# ----------------------------------------------------------
def _min_distance_periodic(positions, box_lengths):
    """Compute the minimum center-to-center distance with
    minimum-image convention. Used only for testing overlap."""
    if len(positions) < 2:
        return np.inf

    positions = positions
    Lx, Ly, Lz = box_lengths

    dx = positions[:, None, 0] - positions[None, :, 0]
    dy = positions[:, None, 1] - positions[None, :, 1]
    dz = positions[:, None, 2] - positions[None, :, 2]

    dx -= Lx * np.round(dx / Lx)
    dy -= Ly * np.round(dy / Ly)
    dz -= Lz * np.round(dz / Lz)

    distances = np.sqrt(dx**2 + dy**2 + dz**2)

    distances = distances.to("meter").magnitude

    i_upper = np.triu_indices_from(distances, k=1)
    return float(np.min(distances[i_upper])) * ureg.meter


# ==========================================================
#  Basic sanity tests
# ==========================================================
def test_basic_rsa_run():
    domain = monte_carlo.PackingDomain(
        length_x=5.0 * ureg.meter,
        length_y=5.0 * ureg.meter,
        length_z=5.0 * ureg.meter,
        use_periodic_boundaries=True,
    )

    radius_sampler = samplers.UniformRadiusSampler(
        minimum_radius=0.2 * ureg.meter, maximum_radius=0.2 * ureg.meter, bins=10
    )

    options = monte_carlo.RSAOptions()
    options.random_seed = 123
    options.maximum_attempts = 200_000
    options.maximum_consecutive_rejections = 50_000
    options.target_packing_fraction = 0.10

    simulator = monte_carlo.RSASimulator(
        domain=domain, radius_sampler=radius_sampler, options=options
    )
    result = simulator.run()

    positions = result.positions
    radii = result.radii
    stats = result.statistics

    # Shapes
    assert positions.ndim == 2
    assert positions.shape[1] == 3
    assert radii.ndim == 1
    assert radii.shape[0] == positions.shape[0]

    # Statistics exist and are finite
    assert stats.sphere_count == positions.shape[0]
    assert np.isfinite(stats.packing_fraction_simulator or stats.packing_fraction_geometry)
    np.testing.assert_array_equal(result.composition.requested_number_fractions, [1.0] + [0.0] * 9)



# ==========================================================
#  Test NO OVERLAP in periodic mode
# ==========================================================
def test_no_overlap_periodic():
    domain = monte_carlo.PackingDomain(
        length_x=6.0 * ureg.meter,
        length_y=6.0 * ureg.meter,
        length_z=6.0 * ureg.meter,
        use_periodic_boundaries=True,
    )

    radius_sampler = samplers.UniformRadiusSampler(0.15 * ureg.meter, 0.15 * ureg.meter, bins=10)

    options = monte_carlo.RSAOptions()
    options.random_seed = 99
    options.maximum_attempts = 300_000
    options.maximum_consecutive_rejections = 30_000
    options.target_packing_fraction = 0.15

    simulator = monte_carlo.RSASimulator(
        domain=domain, radius_sampler=radius_sampler, options=options
    )
    result = simulator.run()

    positions = result.positions

    radii = result.radii

    if len(positions) < 2:
        pytest.skip("Too few spheres placed to test overlap.")

    min_dist = _min_distance_periodic(
        positions, (domain.length_x, domain.length_y, domain.length_z)
    )
    cutoff = 2.0 * np.min(radii)

    assert min_dist + 1e-12 * min_dist.units >= cutoff


# ==========================================================
#  Test that packing fraction matches geometry
# ==========================================================
def test_packing_fraction_consistency():
    domain = monte_carlo.PackingDomain(
        length_x=6.0 * ureg.meter,
        length_y=6.0 * ureg.meter,
        length_z=6.0 * ureg.meter,
        use_periodic_boundaries=False,
    )

    radius_sampler = samplers.UniformRadiusSampler(0.2 * ureg.meter, 0.2 * ureg.meter, bins=10)

    options = monte_carlo.RSAOptions()
    options.random_seed = 42
    options.maximum_attempts = 200_000
    options.maximum_consecutive_rejections = 50_000
    options.target_packing_fraction = 0.12

    simulator = monte_carlo.RSASimulator(
        domain=domain, radius_sampler=radius_sampler, options=options
    )
    result = simulator.run()

    radii = result.radii
    stats = result.statistics

    if len(radii) == 0:
        pytest.skip("No spheres placed.")

    volume = domain.length_x * domain.length_y * domain.length_z
    sphere_volume = (4.0 / 3.0) * np.pi * np.sum(radii**3)
    pf_geom = sphere_volume / volume

    pf_sim = stats.packing_fraction_simulator or stats.packing_fraction_geometry

    assert abs(pf_geom - pf_sim) < 5e-3


# ==========================================================
#  Test stopping based on maximum spheres
# ==========================================================
def test_stop_by_maximum_spheres():
    domain = monte_carlo.PackingDomain(
        10.0 * ureg.meter, 10.0 * ureg.meter, 10.0 * ureg.meter, use_periodic_boundaries=True
    )

    radius_sampler = samplers.UniformRadiusSampler(0.1 * ureg.meter, 0.1 * ureg.meter, bins=10)

    options = monte_carlo.RSAOptions()
    options.random_seed = 11
    options.maximum_attempts = 1_000_000
    options.maximum_consecutive_rejections = 1_000_000
    options.maximum_spheres = 25

    simulator = monte_carlo.RSASimulator(
        domain=domain, radius_sampler=radius_sampler, options=options
    )
    result = simulator.run()

    assert result.positions.shape[0] <= 25


def test_metropolis_equilibrates_an_rsa_configuration_without_overlap():
    """Metropolis moves preserve the hard-sphere constraints and particle data."""
    domain = monte_carlo.PackingDomain(
        5.0 * ureg.meter,
        5.0 * ureg.meter,
        5.0 * ureg.meter,
        use_periodic_boundaries=True,
    )
    rsa_options = monte_carlo.RSAOptions()
    rsa_options.random_seed = 17
    rsa_options.maximum_spheres = 12
    rsa_options.maximum_attempts = 50_000
    initial_result = monte_carlo.RSASimulator(
        domain,
        samplers.UniformRadiusSampler(0.15 * ureg.meter, 0.15 * ureg.meter, bins=1),
        rsa_options,
    ).run()
    assert initial_result.sphere_configuration.count == 12

    options = monte_carlo.MetropolisOptions()
    options.random_seed = 42
    options.number_of_sweeps = 20
    options.maximum_displacement = 0.05 * ureg.meter
    simulator = monte_carlo.MetropolisSimulator(
        domain, initial_result.sphere_configuration, options
    )
    equilibrated_result = simulator.run()

    statistics = simulator.statistics
    assert statistics.completed_sweeps == 20
    assert statistics.attempted_moves == 20 * initial_result.sphere_configuration.count
    assert statistics.accepted_moves + statistics.rejected_moves == statistics.attempted_moves
    assert 0.0 <= statistics.acceptance_rate <= 1.0
    assert np.array_equal(
        equilibrated_result.radii.to("meter").magnitude,
        initial_result.radii.to("meter").magnitude,
    )
    assert np.array_equal(
        equilibrated_result.sphere_configuration.classes_index,
        initial_result.sphere_configuration.classes_index,
    )

    minimum_distance = _min_distance_periodic(
        equilibrated_result.positions,
        (domain.length_x, domain.length_y, domain.length_z),
    )
    assert minimum_distance + 1e-12 * minimum_distance.units >= 2.0 * np.max(
        equilibrated_result.radii
    )


@pytest.mark.parametrize(
    ("radius", "criteria", "expected_reason", "expected_target"),
    [
        (0.1, {"maximum_attempts": 1, "target_packing_fraction": 0.1}, "maximum_attempts", False),
        (0.1, {"maximum_attempts": 1, "target_packing_fraction": 0.001}, "target_packing_fraction", True),
        (0.1, {"maximum_spheres": 1, "target_packing_fraction": 0.001}, "maximum_spheres", True),
        (0.6, {"maximum_consecutive_rejections": 1}, "maximum_consecutive_rejections", None),
    ],
)
def test_rsa_reports_why_it_stopped(radius, criteria, expected_reason, expected_target):
    """Report the stopping criterion even when it is met on the last attempt."""
    domain = monte_carlo.PackingDomain(
        length_x=1 * ureg.meter,
        length_y=1 * ureg.meter,
        length_z=1 * ureg.meter,
        use_periodic_boundaries=True,
    )
    options = monte_carlo.RSAOptions(random_seed=42, **criteria)
    sampler = samplers.ConstantRadiusSampler(radius=radius * ureg.meter)
    simulator = monte_carlo.RSASimulator(domain=domain, radius_sampler=sampler, options=options)
    packing = simulator.run()
    simulator.reset()

    assert packing.stop_reason == expected_reason
    assert packing.target_reached is expected_target
    assert packing.achieved_volume_fraction == packing.statistics.packing_fraction_geometry
    assert f"stop_reason={expected_reason!r}" in repr(packing)
    if expected_target is not None:
        assert f"target_reached={expected_target}" in repr(packing)


def test_rsa_composition_aligns_discrete_radii_and_preserves_empty_classes():
    """Aggregate requested and accepted radii using the simulator's actual classes."""
    domain = monte_carlo.PackingDomain(
        length_x=5 * ureg.micrometer,
        length_y=5 * ureg.micrometer,
        length_z=5 * ureg.micrometer,
        use_periodic_boundaries=True,
    )
    requested_radii = np.array([100.0, 120.0, 300.0])
    weights = np.array([0.2, 0.3, 0.5])
    sampler = samplers.DiscreteRadiusSampler(radii=requested_radii * ureg.nanometer, weights=weights)
    options = monte_carlo.RSAOptions(random_seed=42, maximum_spheres=6, target_packing_fraction=0.15)
    result = monte_carlo.RSASimulator(domain=domain, radius_sampler=sampler, options=options).run()
    report = result.composition

    weighted_volumes = weights * requested_radii**3
    expected_shares = np.array([weighted_volumes[:2].sum(), 0.0, weighted_volumes[2]]) / weighted_volumes.sum()
    np.testing.assert_array_equal(report.class_indices, [0, 1, 2])
    np.testing.assert_allclose(report.requested_number_fractions, [0.5, 0.0, 0.5])
    np.testing.assert_allclose(report.requested_solid_volume_shares, expected_shares)
    np.testing.assert_allclose(report.requested_volume_fractions, 0.15 * expected_shares)

    accepted = result.radii.to("nanometer").magnitude
    is_small = accepted < 200
    np.testing.assert_array_equal(report.counts, [is_small.sum(), 0, (~is_small).sum()])
    np.testing.assert_allclose(report.number_fractions, report.counts / accepted.size)
    np.testing.assert_allclose(report.volume_fractions, result.partial_volume_fractions)
    assert report.volume_fractions.sum() == pytest.approx(result.achieved_volume_fraction)
    assert report.solid_volume_shares.sum() == pytest.approx(1.0)
    assert np.isnan(report.mean_radii[1].magnitude)


def test_empty_rsa_composition_includes_the_clipped_lognormal_tail():
    """Use proposal probabilities and preserve target fractions even with no insertions."""
    domain = monte_carlo.PackingDomain(
        length_x=5 * ureg.micrometer,
        length_y=5 * ureg.micrometer,
        length_z=5 * ureg.micrometer,
        use_periodic_boundaries=True,
    )
    sampler = samplers.LogNormalRadiusSampler(
        median_radius=100 * ureg.nanometer,
        geometric_standard_deviation=2.0,
        maximum_radius_clip=200 * ureg.nanometer,
        bins=2,
    )
    options = monte_carlo.RSAOptions(maximum_attempts=0)
    result = monte_carlo.RSASimulator(domain=domain, radius_sampler=sampler, options=options).run()
    report = result.composition

    # The median is the first bin edge above zero. The upper half, including
    # every clipped draw, is proposed at the midpoint of the last bin.
    np.testing.assert_allclose(report.requested_number_fractions, [0.5, 0.5])
    np.testing.assert_allclose(report.requested_solid_volume_shares, [1 / 28, 27 / 28])
    np.testing.assert_array_equal(report.counts, [0, 0])
    np.testing.assert_array_equal(report.number_fractions, [0, 0])
    np.testing.assert_array_equal(report.solid_volume_shares, [0, 0])
    assert np.isnan(report.mean_radii.magnitude).all()
    assert report.requested_volume_fractions is None


def test_metropolis_from_packing_preserves_the_snapshot():
    """A packing carries its own box and can seed independent Metropolis moves."""
    domain = monte_carlo.PackingDomain(
        length_x=4 * ureg.micrometer,
        length_y=5 * ureg.micrometer,
        length_z=6 * ureg.micrometer,
        use_periodic_boundaries=True,
    )
    sampler = samplers.ConstantRadiusSampler(radius=150 * ureg.nanometer)
    rsa_options = monte_carlo.RSAOptions(random_seed=42, maximum_attempts=1000, maximum_spheres=20)
    packing = monte_carlo.RSASimulator(domain=domain, radius_sampler=sampler, options=rsa_options).run()
    initial_positions = packing.positions.magnitude.copy()
    options = monte_carlo.MetropolisOptions(
        random_seed=42, number_of_sweeps=2, maximum_displacement=50 * ureg.nanometer
    )
    assert options.maximum_displacement.to("nanometer").magnitude == pytest.approx(50)
    simulator = monte_carlo.MetropolisSimulator.from_packing(packing=packing, options=options)
    equilibrated = simulator.run()

    assert rsa_options.maximum_consecutive_rejections == monte_carlo.RSAOptions().maximum_consecutive_rejections
    assert equilibrated.domain.length_y == packing.domain.length_y
    assert equilibrated.domain.use_periodic_boundaries == packing.domain.use_periodic_boundaries
    assert simulator.statistics.attempted_moves == 2 * len(initial_positions)
    np.testing.assert_array_equal(packing.positions.magnitude, initial_positions)
    np.testing.assert_array_equal(equilibrated.composition.counts, packing.composition.counts)
    np.testing.assert_array_equal(equilibrated.radii.magnitude, packing.radii.magnitude)
    assert equilibrated.composition.requested_number_fractions is None


def test_metropolis_reset_reproduces_a_seeded_trajectory():
    """Reset restores the initial state and seed for reproducible sampling."""
    domain = monte_carlo.PackingDomain(4.0 * ureg.meter, 4.0 * ureg.meter, 4.0 * ureg.meter, True)
    rsa_options = monte_carlo.RSAOptions()
    rsa_options.random_seed = 31
    rsa_options.maximum_spheres = 8
    initial_result = monte_carlo.RSASimulator(
        domain,
        samplers.ConstantRadiusSampler(0.15 * ureg.meter, bins=1),
        rsa_options,
    ).run()

    options = monte_carlo.MetropolisOptions()
    options.random_seed = 73
    options.number_of_sweeps = 12
    options.maximum_displacement = 0.04 * ureg.meter
    simulator = monte_carlo.MetropolisSimulator(
        domain, initial_result.sphere_configuration, options
    )

    first_result = simulator.run()
    first_positions = first_result.positions.to("meter").magnitude.copy()
    simulator.reset()
    second_result = simulator.run()

    assert np.array_equal(second_result.positions.to("meter").magnitude, first_positions)
    assert simulator.statistics.completed_sweeps == options.number_of_sweeps


def test_metropolis_requires_a_positive_unit_bearing_displacement():
    """Proposal lengths are validated at the dimensional Python boundary."""
    options = monte_carlo.MetropolisOptions()

    with pytest.raises(ValueError, match="positive"):
        options.maximum_displacement = 0.0 * ureg.meter

    with pytest.raises(ValueError, match="explicit quantity"):
        options.maximum_displacement = 0.1

    with pytest.raises(ValueError, match="compatible with meter"):
        monte_carlo.PackingDomain(
            1.0 * ureg.second,
            1.0 * ureg.meter,
            1.0 * ureg.meter,
            use_periodic_boundaries=True,
        )


def test_packing_archive_roundtrip_reconstructs_a_metropolis_usable_configuration(
    packing_archive_path,
):
    """Archives preserve SI configuration data and known RSA provenance."""
    domain = monte_carlo.PackingDomain(4 * ureg.meter, 4 * ureg.meter, 4 * ureg.meter, True)
    options = monte_carlo.RSAOptions()
    options.random_seed = 8
    options.maximum_spheres = 6
    result = monte_carlo.RSASimulator(
        domain, samplers.ConstantRadiusSampler(0.15 * ureg.meter, bins=1), options
    ).run()

    monte_carlo.save_packing(result, packing_archive_path, metadata={"description": "round trip"})
    loaded = monte_carlo.load_packing(packing_archive_path)

    assert result.source == "rsa"
    assert loaded.source == "rsa"
    assert loaded.run_metadata["random_seed"] == 8
    assert loaded.run_metadata["stop_reason"] == "maximum_spheres"
    assert loaded.run_metadata["requested_composition"]["number_fractions"] == [1.0]
    assert loaded.metadata["user_metadata"]["description"] == "round trip"
    np.testing.assert_allclose(
        loaded.positions.to("meter").magnitude, result.positions.to("meter").magnitude
    )
    np.testing.assert_allclose(
        loaded.radii.to("meter").magnitude, result.radii.to("meter").magnitude
    )
    assert loaded.domain.use_periodic_boundaries

    metropolis_options = monte_carlo.MetropolisOptions()
    metropolis_options.maximum_displacement = 0.02 * ureg.meter
    simulator = monte_carlo.MetropolisSimulator(
        loaded.domain, loaded.sphere_configuration, metropolis_options
    )
    equilibrated = simulator.run_sweeps(1)
    assert equilibrated.source == "metropolis"
    assert equilibrated.stop_reason is None
    assert equilibrated.target_reached is None


def test_packing_archive_rejects_overlapping_particles(packing_archive_path):
    """Load-time validation rejects physically invalid serialized configurations."""
    metadata = json.dumps(
        {
            "schema": "packlab.monte_carlo.packing",
            "version": 1,
            "source": "unknown",
            "run_metadata": {},
            "user_metadata": {},
            "units": {
                "positions_m": "meter",
                "radii_m": "meter",
                "box_lengths_m": "meter",
            },
        }
    )
    np.savez_compressed(
        packing_archive_path,
        positions_m=np.array([[1.0, 1.0, 1.0], [1.1, 1.0, 1.0]]),
        radii_m=np.array([0.1, 0.1]),
        classes_index=np.array([0, 0], dtype=np.int64),
        box_lengths_m=np.array([3.0, 3.0, 3.0]),
        periodic=np.asarray(True),
        metadata_json=np.asarray(metadata),
    )

    with pytest.raises(ValueError, match="overlapping"):
        monte_carlo.load_packing(packing_archive_path)


def test_metropolis_diagnostics_retain_move_deltas_without_position_snapshots():
    """Sampled chunks retain low-memory observables and advance the simulator."""
    domain = monte_carlo.PackingDomain(5 * ureg.meter, 5 * ureg.meter, 5 * ureg.meter, True)
    rsa_options = monte_carlo.RSAOptions()
    rsa_options.random_seed = 9
    rsa_options.maximum_spheres = 6
    initial = monte_carlo.RSASimulator(
        domain, samplers.ConstantRadiusSampler(0.15 * ureg.meter, bins=1), rsa_options
    ).run()
    options = monte_carlo.MetropolisOptions()
    options.random_seed = 3
    options.maximum_displacement = 0.04 * ureg.meter
    simulator = monte_carlo.MetropolisSimulator(domain, initial.sphere_configuration, options)

    report = monte_carlo.run_metropolis_diagnostics(
        simulator, 12, sample_interval=2, burn_in_sweeps=0
    )

    assert report.sample_sweeps.tolist() == [2, 4, 6, 8, 10, 12]
    assert np.all(report.accepted_move_deltas + report.rejected_move_deltas == 12)
    assert np.all((report.acceptance_rates >= 0.0) & (report.acceptance_rates <= 1.0))
    assert report.mean_squared_displacements.units == ureg.meter**2
    assert report.observable is None
    assert report.autocorrelation_time is None
    assert report.effective_sample_size is None
    assert report.block_means is None
    assert report.standard_error is None
    assert report.confidence_interval is None
    assert report.final_result.source == "metropolis"
    assert not hasattr(report, "positions")


def test_empirical_structure_is_labelled_and_scattering_compatible():
    """Finite configuration correlations keep their empirical source explicit."""
    domain = monte_carlo.PackingDomain(5 * ureg.meter, 5 * ureg.meter, 5 * ureg.meter, True)
    configuration = monte_carlo.PackingConfiguration.from_arrays(
        np.array([[0.5, 0.5, 0.5], [2.0, 2.0, 2.0], [4.0, 4.0, 4.0]]) * ureg.meter,
        np.array([0.1, 0.2, 0.1]) * ureg.meter,
        np.array([0, 1, 0], dtype=np.int64),
    )

    with pytest.warns(RuntimeWarning, match="finite-configuration"):
        structure = monte_carlo.empirical_structure(
            configuration,
            domain=domain,
            n_bins=8,
            wavenumber=np.linspace(0.0, 20.0, 8) / ureg.meter,
        )

    class MockScatteringDataset:
        def get_mu(self, densities, H, wavenumber):
            self.inputs = densities, H, wavenumber

    dataset = MockScatteringDataset()
    dataset.get_mu(*structure.scattering_inputs())
    densities, H, wavenumber = dataset.inputs
    assert structure.source == "empirical finite-configuration"
    assert structure.pair_correlations.shape == (2, 2, 8)
    np.testing.assert_array_equal(structure.structure_factors, H + np.eye(2)[..., None])
    assert H.shape == (2, 2, 8)
    assert np.all(np.isfinite(H))
    assert densities.units == ureg.meter**-3
    assert wavenumber.units == ureg.meter**-1


def test_packing_estimator_progress_and_statistics(capfd):
    """The estimator reports progress and preserves aggregate diagnostics."""
    domain = monte_carlo.PackingDomain(
        3.0 * ureg.meter,
        3.0 * ureg.meter,
        3.0 * ureg.meter,
        use_periodic_boundaries=True,
    )
    options = monte_carlo.RSAOptions()
    options.random_seed = 91
    options.maximum_spheres = 12
    estimator = monte_carlo.PackingEstimator(
        domain,
        samplers.DiscreteRadiusSampler(radii=[0.1 * ureg.meter], weights=[1.0]),
        options,
        number_of_bins=24,
    )

    estimate = estimator.estimate(3, progress=True, progress_interval=2)
    captured = capfd.readouterr().out
    statistics = estimator.statistics

    assert estimate.mean_g.shape == (1, 1, 24)
    assert "PackingEstimator progress" in captured
    assert "acceptance rate" in captured
    assert "1/3" in captured
    assert "2/3" in captured
    assert "3/3" in captured
    assert statistics.requested_samples == 3
    assert statistics.completed_samples == 3
    assert statistics.accepted_insertions == 36
    assert statistics.attempted_insertions >= statistics.accepted_insertions
    assert (
        statistics.rejected_insertions
        == statistics.attempted_insertions - statistics.accepted_insertions
    )
    assert 0.0 < statistics.acceptance_rate <= 1.0
    assert statistics.mean_sphere_count == pytest.approx(12.0)

    estimator.print_statistics()
    assert "completed samples" in capfd.readouterr().out


# ==========================================================
#  Test that plotting functions run without errors
# ==========================================================
def test_plot_packing_runs():
    domain = monte_carlo.PackingDomain(
        4.0 * ureg.meter, 4.0 * ureg.meter, 4.0 * ureg.meter, use_periodic_boundaries=True
    )
    radius_sampler = samplers.UniformRadiusSampler(0.15 * ureg.meter, 0.15 * ureg.meter, bins=10)

    options = monte_carlo.RSAOptions()
    options.random_seed = 2
    options.maximum_attempts = 80_000

    result = monte_carlo.RSASimulator(domain, radius_sampler, options).run()

    figure = result.plot_packing(show=False)
    assert len(figure.data) == 2


@patch("plotly.graph_objects.Figure.show")
def test_plot_pair_correlation_runs(patch):
    domain = monte_carlo.PackingDomain(
        4.0 * ureg.meter, 4.0 * ureg.meter, 4.0 * ureg.meter, use_periodic_boundaries=True
    )
    radius_sampler = samplers.UniformRadiusSampler(0.15 * ureg.meter, 0.15 * ureg.meter, bins=10)

    options = monte_carlo.RSAOptions()
    options.random_seed = 3
    options.maximum_attempts = 80_000

    result = monte_carlo.RSASimulator(domain, radius_sampler, options).run()
    figure = result.plot_pair_correlation(n_bins=16, maximum_pairs=10_000)

    assert len(figure.data) > 0


if __name__ == "__main__":
    pytest.main(["-W error", __file__])
