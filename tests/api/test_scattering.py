"""Tests for the public scattering data model and helper."""

import numpy as np
import pytest
from PackLab import analytical, monte_carlo
from PackLab.scattering import ScatteringData, ScatteringDataset, compute_scattering_amplitudes
from PackLab.scattering import model
from PackLab.units import ureg


class _FakeGaussian:
    def __init__(self, **kwargs):
        self.wavenumber_vacuum = 2.0 / ureg.meter


class _FakeSphere:
    def __init__(self, **kwargs):
        pass


class _FakePolarizationState:
    def __init__(self, **kwargs):
        pass


class _FakeSetup:
    def __init__(self, **kwargs):
        pass

    def get_s1s2(self, *, angles):
        values = np.asarray(angles.to("radian").magnitude)
        return values * ureg.dimensionless, (values + 1) * ureg.dimensionless

    def get(self, name):
        assert name == "Csca"
        return 3.0 * ureg.meter**2


def test_get_s1s2_rejects_empty_diameters():
    with pytest.raises(ValueError, match="at least one"):
        compute_scattering_amplitudes(
            wavelength=500 * ureg.nanometer,
            diameters=[],
            material=1.5,
            medium=1.0,
            phi=np.linspace(0, np.pi, 3) * ureg.radian,
        )


def test_domain_apis_match_documented_namespaces():
    from PackLab import analytical, monte_carlo, samplers

    assert monte_carlo.PackingDomain.__module__ == "PackLab.monte_carlo.domain"
    assert monte_carlo.RSAOptions.__module__ == "PackLab.monte_carlo.simulator"
    assert monte_carlo.RSASimulator.__module__ == "PackLab.monte_carlo.simulator"
    assert samplers.UniformRadiusSampler.__module__ == "PackLab.samplers"
    assert analytical.PercusYevickDomain.__module__ == "PackLab.analytical.domain"


def test_public_binding_classes_have_docstrings_and_representations():
    from PackLab import monte_carlo, samplers

    domain = monte_carlo.PackingDomain(
        1.0 * ureg.meter,
        2.0 * ureg.meter,
        3.0 * ureg.meter,
        use_periodic_boundaries=True,
    )
    options = monte_carlo.RSAOptions()
    sampler = samplers.UniformRadiusSampler(0.1 * ureg.meter, 0.2 * ureg.meter)

    assert "Parameters" in monte_carlo.PackingDomain.__doc__
    assert "Parameters" in monte_carlo.RSASimulator.__doc__
    assert "Parameters" in samplers.UniformRadiusSampler.__doc__
    assert "PackingDomain" in repr(domain)
    assert "RSAOptions" in repr(options)
    assert "UniformRadiusSampler" in repr(sampler)


def test_get_s1s2_returns_typed_data(monkeypatch):
    monkeypatch.setattr(model, "Gaussian", _FakeGaussian)
    monkeypatch.setattr(model, "Sphere", _FakeSphere)
    monkeypatch.setattr(model, "Setup", _FakeSetup)
    monkeypatch.setattr(model, "PolarizationState", _FakePolarizationState)

    phi = np.linspace(0, np.pi, 3) * ureg.radian
    datas = compute_scattering_amplitudes(
        wavelength=500 * ureg.nanometer,
        diameters=[100, 200] * ureg.nanometer,
        material=1.5,
        medium=1.0,
        phi=phi,
    )

    assert len(datas) == 2
    assert all(isinstance(data, ScatteringData) for data in datas)
    assert datas.k == 2.0 / ureg.meter
    np.testing.assert_allclose(datas.phi.to("radian").magnitude, phi.magnitude + np.pi / 2)
    assert np.allclose(datas[0].S1.magnitude, phi.magnitude + np.pi / 2)


def test_scattering_data_plot_returns_figure():
    data = ScatteringData(
        S1=np.array([1.0, 2.0]) * ureg.dimensionless,
        S2=np.array([2.0, 1.0]) * ureg.dimensionless,
        k=1.0 / ureg.meter,
        Csca=1.0 * ureg.meter**2,
        phi=np.array([0.0, np.pi]) * ureg.radian,
    )

    figure = data.plot()
    assert len(figure.axes) == 1


def _dataset(phi):
    dataset = ScatteringDataset()
    dataset.k = 1.0 / ureg.meter
    dataset.phi = phi
    dataset.append(
        ScatteringData(
            S1=np.array([1.0, 2.0, 3.0]) * ureg.dimensionless,
            S2=np.array([3.0, 2.0, 1.0]) * ureg.dimensionless,
            k=dataset.k,
            Csca=2.0 * ureg.meter**2,
            phi=phi,
        )
    )
    return dataset


def test_scattering_dataset_lazily_processes_and_uses_its_angle_grid():
    phi = np.array([0.0, np.pi / 4, np.pi / 2]) * ureg.radian
    dataset = _dataset(phi)
    H = np.array([[[0.0, 0.5, 1.0]]])
    wavenumber = np.array([0.0, 1.0, 2.0]) / ureg.meter

    returned_phi, interpolated_H = dataset.get_interpolated_H(H, wavenumber)

    np.testing.assert_allclose(returned_phi, phi.magnitude)
    np.testing.assert_allclose(
        interpolated_H[0, 0],
        np.sin(phi.magnitude / 2),
    )
    assert dataset.S1.shape == (1, 3)


def test_scattering_dataset_rejects_uncovered_wavenumbers_and_bad_shapes():
    dataset = _dataset(np.array([0.0, np.pi / 2, np.pi]) * ureg.radian)

    with pytest.raises(ValueError, match="does not cover"):
        dataset.get_interpolated_H(
            np.zeros((1, 1, 2)),
            np.array([0.0, 1.0]) / ureg.meter,
        )

    with pytest.raises(ValueError, match="H must have shape"):
        dataset.get_phase_function(
            densities=np.array([1.0]) / ureg.meter**3,
            H=np.zeros((1, 2, 3)),
            wavenumber=np.array([0.0, 1.0, 2.0]) / ureg.meter,
        )


def test_phase_function_matches_independent_scattering_when_H_is_zero():
    phi = np.array([0.0, np.pi /4, np.pi / 2]) * ureg.radian
    dataset = _dataset(phi)
    densities = np.array([2.0]) / ureg.meter**3
    wavenumber = np.array([0.0, 1.0, 2.0]) / ureg.meter

    returned_phi, theta, phase_function = dataset.get_phase_function(
        densities=densities,
        H=np.zeros((1, 1, 3)),
        wavenumber=wavenumber,
        theta_points=7,
    )
    F, _ = dataset.get_F_matrix(theta_points=7)
    expected = np.einsum("a, iatp, iatp -> tp", densities, F, np.conj(F))

    np.testing.assert_allclose(returned_phi, phi.magnitude)
    assert phase_function.shape == (phi.size, theta.size)
    assert phase_function.units == expected.units
    np.testing.assert_allclose(phase_function.magnitude, expected.magnitude)


@pytest.mark.parametrize("polar_angles", [(0, 45, 90), (45, 90, 180)])
def test_total_scattering_requires_full_polar_coverage(polar_angles):
    """Reject total coefficients on partial grids at either endpoint."""
    dataset = _dataset(np.array(polar_angles) * ureg.degree)
    densities = np.array([2.0]) / ureg.meter**3
    wavenumber = np.array([0.0, 1.0, 2.0]) / ureg.meter
    correlation = np.ones((1, 1, 3))

    with pytest.raises(ValueError, match="full polar-angle grid"):
        dataset.get_mu(densities=densities, H=correlation, wavenumber=wavenumber)

    correction = dataset.get_mu_dependant(
        densities=densities, H=correlation, wavenumber=wavenumber
    )
    assert np.isfinite(correction.magnitude)


def test_pymiesim_phase_function_integrates_to_total_scattering():
    """Check full-angle normalization with a nonzero correlation correction."""
    pytest.importorskip("PyMieSim")
    dataset = compute_scattering_amplitudes(
        wavelength=532 * ureg.nanometer,
        diameters=[250] * ureg.nanometer,
        material=1.59,
        medium=1.33,
        phi=np.linspace(-90, 90, 721) * ureg.degree,
    )
    densities = np.array([1e18]) / ureg.meter**3
    wavenumber = np.array([0.0, 2.0]) * dataset.k
    correlation = np.ones((1, 1, 2))

    # For one species, H = 1 doubles the differential scattering coefficient.
    expected = (2 * densities[0] * dataset[0].Csca).to("1/meter").magnitude
    total = dataset.get_mu(densities=densities, H=correlation, wavenumber=wavenumber)
    phi, theta, differential = dataset.get_phase_function(
        densities=densities, H=correlation, wavenumber=wavenumber
    )
    differential_si = differential.to("1/meter").magnitude
    azimuth_integral = np.trapezoid(differential_si, x=theta, axis=1)
    integrated = np.trapezoid(azimuth_integral * np.sin(phi), x=phi)

    # The 0.25 degree polar spacing gives a few parts per million of quadrature error.
    np.testing.assert_allclose(total.to("1/meter").magnitude, expected, rtol=1e-5, atol=0)
    np.testing.assert_allclose(integrated, total.to("1/meter").magnitude, rtol=1e-5, atol=0)


@pytest.mark.parametrize("empirical", [False, True])
def test_scattering_accepts_structure_results_and_checks_species_order(monkeypatch, empirical):
    """Both structure workflows supply named inputs in validated species order."""
    monkeypatch.setattr(model, "Gaussian", _FakeGaussian)
    monkeypatch.setattr(model, "Sphere", _FakeSphere)
    monkeypatch.setattr(model, "Setup", _FakeSetup)
    monkeypatch.setattr(model, "PolarizationState", _FakePolarizationState)
    radii = np.array([80.0, 140.0]) * ureg.nanometer
    structure = analytical.PercusYevickSolver.from_composition(
        radii=radii, number_fractions=[2, 1], volume_fraction=0.12
    ).compute_structure_factors()
    if empirical:
        domain = monte_carlo.PackingDomain(
            length_x=5 * ureg.micrometer,
            length_y=5 * ureg.micrometer,
            length_z=5 * ureg.micrometer,
            use_periodic_boundaries=True,
        )
        configuration = monte_carlo.PackingConfiguration.from_arrays(
            np.array([[0.5, 0.5, 0.5], [2, 2, 2], [4, 4, 4]]) * ureg.micrometer,
            radii[[0, 1, 0]],
            np.array([0, 1, 0]),
        )
        with pytest.warns(RuntimeWarning, match="finite-configuration"):
            structure = monte_carlo.empirical_structure(configuration, domain=domain)

    dataset = compute_scattering_amplitudes(
        wavelength=532 * ureg.nanometer,
        diameters=2 * radii,
        material=1.59,
        medium=1.0,
    )
    result = dataset.angular_scattering(structure=structure, azimuth_samples=9)
    np.testing.assert_allclose(result.polar_angles.to("degree").magnitude[[0, -1]], [0, 180])
    np.testing.assert_allclose(result.azimuth_angles.to("degree").magnitude[[0, -1]], [0, 360])
    assert result.differential_scattering_coefficient.shape == (361, 9)
    expected = dataset.get_mu(structure.densities, structure.H, structure.wavenumber).to("1/meter")
    actual = dataset.scattering_coefficient(structure=structure).to("1/meter")
    np.testing.assert_allclose(actual.magnitude, expected.magnitude.real)
    independent = dataset.angular_scattering(structure=structure, include_correlations=False)
    assert independent.differential_scattering_coefficient.shape == (361, 150)
    assert dataset.scattering_coefficient(
        structure=structure, include_correlations=False
    ) == dataset.get_mu_independant(structure.densities)

    dataset.reverse()
    with pytest.raises(ValueError, match="species order"):
        dataset.scattering_coefficient(structure=structure)


def test_scattering_accepts_explicit_physical_polar_angles(monkeypatch):
    """Pass the polar-angle grid through without the transverse-plane offset."""
    monkeypatch.setattr(model, "Gaussian", _FakeGaussian)
    monkeypatch.setattr(model, "Sphere", _FakeSphere)
    monkeypatch.setattr(model, "Setup", _FakeSetup)
    monkeypatch.setattr(model, "PolarizationState", _FakePolarizationState)
    angles = np.array([0, 30, 180]) * ureg.degree
    dataset = compute_scattering_amplitudes(
        wavelength=532 * ureg.nanometer,
        diameters=[100] * ureg.nanometer,
        material=1.59,
        medium=1.0,
        polar_angles=angles,
    )
    np.testing.assert_array_equal(dataset.polar_angles.to("degree").magnitude, angles.magnitude)
    np.testing.assert_allclose(dataset[0].S1.magnitude, angles.to("radian").magnitude)
