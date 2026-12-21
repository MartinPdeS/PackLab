"""Independent references and physical invariants for the public workflows."""

from pathlib import Path
import numpy as np
import pytest
from PackLab import Mixture, analytical, monte_carlo, scattering, ureg


@pytest.fixture
def template():
    """Return a periodic RSA template with two nearly coincident species."""
    mixture = Mixture(
        radii=[100, 120, 300] * ureg.nanometer, number_fractions=[0.2, 0.3, 0.5], volume_fraction=0.1
    )
    return monte_carlo.RSASimulator.from_mixture(mixture=mixture, box_size=4 * ureg.micrometer, seed=5)


@pytest.mark.parametrize(
    "name,radii,fractions,volume",
    [
        ("monodisperse", [0.5], [1], 0.2),
        ("binary", [0.35, 0.70], [0.65, 0.35], 0.25),
        ("ternary", [0.30, 0.50, 0.80], [0.50, 0.30, 0.20], 0.30),
    ],
)
def test_reference(name, radii, fractions, volume):
    data = np.genfromtxt(
        Path(__file__).parents[1] / "reference/mctpy.csv",
        delimiter=",",
        names=True,
        dtype=None,
        encoding="utf-8",
    )
    rows = data[data["mixture"] == name]
    grid, index = np.unique(rows["wavenumber_um_inverse"], return_inverse=True)
    for scale, unit in [(1, ureg.micrometer), (1000, ureg.nanometer)]:
        mixture = Mixture(
            radii=np.array(radii) * scale * unit, number_fractions=fractions, volume_fraction=volume
        )
        result = analytical.PercusYevickSolver.from_mixture(
            mixture=mixture, wavenumber=grid / ureg.micrometer
        ).compute_structure_factors()
        np.testing.assert_allclose(
            result.structure_factors[rows["row"], rows["column"], index], rows["S_ij"], atol=2e-8, rtol=0
        )


def test_matching_and_ensembles(template):
    results = []
    for workers in [1, 3]:
        results.append(
            monte_carlo.Ensemble(simulator=template, number_of_realizations=5, workers=workers, seed=23).run()
        )
    assert template.sphere_configuration.count == 0
    for first, second in zip(results[0].packings, results[1].packings):
        np.testing.assert_array_equal(first.positions.magnitude, second.positions.magnitude)
        matched = analytical.PercusYevickSolver.from_packing(packing=first).compute_structure_factors()
        np.testing.assert_allclose(matched.radii.to("nanometer").magnitude, [100, 120, 300])
        np.testing.assert_allclose(
            matched.densities.to("1/meter**3").magnitude * first.domain.volume, first.composition.counts
        )
    curves = results[0].compute_pair_correlations(n_bins=12)
    np.testing.assert_allclose(curves.standard_error.ravel() ** 2, curves.covariance.diagonal() / 5)
    np.testing.assert_allclose(curves.running_mean[-1], curves.mean)
    assert len(curves.plot().data) == 3
    assert results[0].estimate(observable=lambda result: result.achieved_volume_fraction).standard_error > 0


def test_modes_and_radial_transform(template):
    packing = template.run()
    direct = packing.compute_structure_factors(max_index=3)
    assert np.min(np.linalg.eigvalsh(direct.S.transpose(2, 0, 1))) > -1e-12
    errors = []
    for size in (16, 64):
        fft = packing.compute_structure_factors(method="fft", mesh_size=size, max_index=3)
        errors.append(np.max(abs(fft.S - direct.S)))
    assert errors[1] < errors[0] and errors[1] < 0.03
    assert len(direct.plot().data) == 1
    with pytest.warns(RuntimeWarning):
        radial = packing.compute_structure_factors(method="radial", n_bins=40)
    r = radial.distances.to("meter").magnitude
    q = radial.wavenumber.to("1/meter").magnitude
    density = radial.densities.to("1/meter**3").magnitude
    integral = np.trapezoid(radial.h[0, 2] * r**2 * np.sinc(q[:, None] * r / np.pi), x=r)
    np.testing.assert_allclose(
        radial.H[0, 2], 4 * np.pi * np.sqrt(density[0] * density[2]) * integral, atol=1e-12
    )
    with pytest.raises(ValueError):
        packing.compute_structure_factors(modes=[[0, 0, 0]])


def test_periodic_lattice():
    positions = np.indices((3, 3, 3)).reshape(3, -1).T + 0.5
    config = monte_carlo.PackingConfiguration.from_arrays(
        positions * ureg.meter, np.full(27, 0.2) * ureg.meter, np.zeros(27, int)
    )
    domain = monte_carlo.PackingDomain(*([3 * ureg.meter] * 3), True)
    options = monte_carlo.MetropolisOptions(random_seed=17, maximum_displacement=0.01 * ureg.meter)
    packing = monte_carlo.MetropolisSimulator(domain, config, options).run_sweeps(0)
    modes = packing.compute_structure_factors(modes=[[1, 0, 0], [3, 0, 0]])
    np.testing.assert_allclose(modes.S[0, 0], [0, 27], atol=1e-12)
    assert modes.spectral_density.magnitude[0] < 1e-25
    geometry = packing.geometry
    gap = 0.601 * ureg.meter
    np.testing.assert_allclose(geometry.nearest_neighbors().magnitude, 1)
    np.testing.assert_equal(geometry.coordination(gap=gap), np.full(27, 6))
    np.testing.assert_allclose(geometry.bond_order(gap=gap, degree=4), np.sqrt(7 / 12))
    np.testing.assert_allclose(geometry.bond_order(gap=gap), np.sqrt(1 / 8))
    np.testing.assert_allclose(geometry.voronoi().magnitude, 1)
    assert len(geometry.voronoi(plot=True).data) == 27
    windows = dict(radius=0.65 * ureg.meter, samples=2000, seed=17)
    _, counts, fractions = geometry.windows(**windows)
    assert fractions.mean() == pytest.approx(4 * np.pi * 0.2**3 / 3, abs=0.002)
    assert geometry.number_variance(**windows) == pytest.approx(counts.var(ddof=1))
    pores = geometry.pore_radii(seed=11).magnitude
    assert 0 < pores.min() and pores.max() <= np.sqrt(3) / 2 - 0.2
    assert len(geometry.plot_section(z=0.5 * ureg.meter).layout.shapes) == 9
    assert len(geometry.plot_windows(**windows).data) == 1
    assert (
        len(
            packing.plot_packing(
                color_by="coordination", contact_gap=gap, periodic_images=True, show=False
            ).data
        )
        == 3
    )


@pytest.mark.parametrize("step", [1, 180])
def test_dynamic_cells(template, step):
    initial = template.run()
    options = monte_carlo.MetropolisOptions(
        random_seed=111, maximum_displacement=step * ureg.nanometer, number_of_sweeps=10
    )
    chain = monte_carlo.MetropolisSimulator.from_packing(packing=initial, options=options)
    final = chain.run_sweeps(40)
    chain.reset()
    snapshots = [chain.run_sweeps(1) for _ in range(40)]
    np.testing.assert_array_equal(final.positions.magnitude, snapshots[-1].positions.magnitude)
    for sample in snapshots:
        positions = sample.positions.to("micrometer").magnitude
        radii = sample.radii.to("micrometer").magnitude
        i, j = np.triu_indices(len(radii), 1)
        delta = positions[i] - positions[j]
        assert np.all(np.linalg.norm(delta - 4 * np.rint(delta / 4), axis=1) >= radii[i] + radii[j] - 1e-12)
    assert len(monte_carlo.plot_trajectory(snapshots=snapshots[:3]).frames) == 3
    replicas = monte_carlo.Ensemble(simulator=chain, number_of_realizations=3, seed=21, workers=2).run()
    assert len(replicas.packings) == 3
    report = monte_carlo.sample_chain(
        simulator=chain,
        observable=lambda sample: sample.positions.magnitude[0],
        samples=20,
        block_size=5,
        burn_in=20,
        adapt=True,
    )
    assert report.samples.shape == (4, 3)
    assert report.effective_sample_size.shape == (3,)
    np.testing.assert_allclose(2 * report.autocorrelation_time * report.effective_sample_size, 20)
    with pytest.raises(TypeError):
        monte_carlo.sample_chain(simulator=chain, observable=None, samples=10, block_size=5)


def test_transport(template):
    pytest.importorskip("PyMieSim")
    packing = template.run()
    options = dict(wavelength=532 * ureg.nanometer, particle_index=1.59, medium_index=1.33)
    with pytest.warns(RuntimeWarning):
        model = scattering.Model.from_packing(packing=packing, **options)
    reference = analytical.PercusYevickSolver.from_packing(
        packing=packing, wavenumber=model.structure.wavenumber
    ).compute_structure_factors()
    results = scattering.compare(structures={"PY": reference}, optical_properties=options)
    assert len(results.plot_phase_functions().data) == 2
    independent = model.compute(include_correlations=False)
    assert independent.scattering_coefficient.magnitude == pytest.approx(
        results["Independent"].scattering_coefficient.magnitude
    )
    for result in results.values():
        angle = result.polar_angles.magnitude
        assert 2 * np.pi * np.trapezoid(
            result.phase_function.magnitude * np.sin(angle), x=angle
        ) == pytest.approx(1)
        assert -1 < result.anisotropy_factor < 1
        assert (
            result.transport_mean_free_path * result.reduced_scattering_coefficient
        ).magnitude == pytest.approx(1)


def test_matching_modes_across_box_sizes():
    """Compare the same physical modes in 2 and 4 µm boxes in the dilute regime."""
    mixture = Mixture(radii=[100] * ureg.nanometer, number_fractions=[1], volume_fraction=0.02)
    modes = np.indices((7, 7, 7)).reshape(3, -1).T - 3
    modes = modes[np.any(modes, axis=1)]
    means = []
    for length in (2, 4):
        template = mixture.rsa(box_size=length * ureg.micrometer)
        replicas = monte_carlo.Ensemble(simulator=template, number_of_realizations=16, seed=5).run()
        values = []
        for packing in replicas.packings:
            direct = packing.compute_structure_factors(modes=modes * (length // 2))
            with pytest.warns(RuntimeWarning):
                radial = packing.compute_structure_factors(
                    method="radial", wavenumber=direct.wavenumber, n_bins=40 * length, maximum_pairs=0
                )
            values.append(
                [np.average(item.S[0, 0], weights=direct.multiplicity) for item in (direct, radial)]
            )
        means.append(np.mean(values, axis=0))
        # Allow truncation bias in the half-box radial estimator.
        assert abs(means[-1][0] - means[-1][1]) < 0.06
    # Finite-size and independent-ensemble noise at fixed physical wavenumbers.
    np.testing.assert_allclose(means[0], means[1], atol=0.10, rtol=0)


def test_species_splitting_and_dilute_limit():
    """Coincident radii give the same total number fluctuations as one species."""
    grid = np.linspace(0, 20, 121) / ureg.micrometer
    fractions = np.array([0.3, 0.7])
    for fraction in (1e-6, 0.18):
        single = Mixture(radii=[150] * ureg.nanometer, number_fractions=[1], volume_fraction=fraction)
        split = Mixture(
            radii=[150, 150] * ureg.nanometer, number_fractions=fractions, volume_fraction=fraction
        )
        reference = single.percus_yevick(wavenumber=grid).compute_structure_factors().structure_factors[0, 0]
        matrix = split.percus_yevick(wavenumber=grid).compute_structure_factors().structure_factors
        projected = np.einsum("i,ijq,j->q", np.sqrt(fractions), matrix, np.sqrt(fractions))
        np.testing.assert_allclose(projected, reference, atol=1e-10)
        assert reference[0] == pytest.approx((1 - fraction) ** 4 / (1 + 2 * fraction) ** 2, abs=1e-10)
        if fraction < 1e-5:
            np.testing.assert_allclose(reference, 1, atol=9e-6)
        with pytest.raises(ValueError, match="distinct"):
            split.rsa(box_size=3 * ureg.micrometer)


def test_metropolis_reference_at_low_density():
    """Test broad statistical agreement with PY where closure errors are small."""
    mixture = Mixture(radii=[100] * ureg.nanometer, number_fractions=[1], volume_fraction=0.025)
    initial = mixture.rsa(box_size=3 * ureg.micrometer, seed=61).run()
    options = monte_carlo.MetropolisOptions(
        random_seed=11, maximum_displacement=120 * ureg.nanometer, number_of_sweeps=60
    )
    chain = monte_carlo.MetropolisSimulator.from_packing(packing=initial, options=options)
    ensemble = monte_carlo.Ensemble(simulator=chain, number_of_realizations=12, workers=2, seed=52).run()
    estimate = ensemble.compute_pair_correlations(n_bins=30, maximum_pairs=0)
    reference = analytical.PercusYevickSolver.from_packing(packing=initial).compute(estimate.centers)
    # Omit the bin at contact and allow finite-box noise in shell counts.
    rms = np.sqrt(np.mean((estimate.mean[0, 0, 5:] - reference.g[0, 0, 5:]) ** 2))
    assert rms < 0.08
    chain.domain.scale(1.2)
    with pytest.raises(ValueError, match="fixed domain"):
        chain.run_sweeps(1)


def test_reject_invalid_workflows(template):
    with pytest.raises(ValueError):
        Mixture(radii=[1, 2] * ureg.meter, number_fractions=[1], volume_fraction=0.1)
    with pytest.raises(ValueError):
        monte_carlo.Ensemble(simulator=template, number_of_realizations=1, seed=1).run()
    packing = template.run()
    with pytest.raises(ValueError):
        packing.compute_structure_factors(method="fft", mesh_size=8)
    with pytest.raises(ValueError):
        packing.geometry.windows(radius=2 * ureg.micrometer)
    with pytest.raises(ValueError):
        packing.geometry.contacts(gap=-1 * ureg.nanometer)
    with pytest.raises(ValueError):
        packing.compute_structure_factors(wavenumber=np.arange(3) / ureg.meter)
