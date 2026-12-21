import numpy as np
from TypedUnit import validate_quantity
from TypedUnit.units import Angle, Length, RefractiveIndex, ureg
from PackLab.scattering.data import ScatteringData, ScatteringDataset

Gaussian = Sphere = Setup = PolarizationState = None


def compute_scattering_amplitudes(
    wavelength: Length,
    diameters: Length,
    material: RefractiveIndex,
    medium: RefractiveIndex,
    phi: Angle | None = None,
    plot: bool = False,
    polarization: Angle = 0 * ureg.degree,
    debug_mode: bool = False,
    *,
    polar_angles: Angle | None = None,
) -> ScatteringDataset:
    """
    Compute far field amplitude scattering functions S1 and S2 for a set of sphere diameters.

    Compute amplitudes and cross sections with PyMieSim. The Simulation
    interface uses a plane wave for intrinsic cross sections. The earlier
    Setup interface uses the Gaussian source supported by that API.

    Parameters
    ----------
    wavelength : Length
        Vacuum wavelength.
    diameters : Length, shape (n_species,)
        Particle diameters, in species order.
    material, medium : RefractiveIndex
        Refractive indices of the particles and surrounding medium.
    phi : Angle, optional
        Legacy grid measured from the transverse plane. PackLab adds pi/2
        to obtain the physical polar angles. Pass only one angle argument.
    plot : bool, default=False
        Plot the scattering amplitudes for each diameter.
    polarization : Angle, default=0 degrees
        Linear polarization angle.
    debug_mode : bool, default=False
        Print the cross section and optical inputs for each diameter.
    polar_angles : Angle, shape (n_angles,), optional
        Strictly increasing scattering angles measured from the forward direction,
        between 0 and pi radians. With neither angle argument, use a uniform
        361-point grid over the full range.

    Returns
    -------
    ScatteringDataset
        Per-species amplitudes and cross sections on the physical polar-angle grid.
    """
    diameters = tuple(diameters)
    if not diameters:
        raise ValueError("diameters must contain at least one diameter")

    validate_quantity(
        wavelength,
        unit="meter",
        name="wavelength",
        registry=ureg,
        scalar=True,
        positive=True,
    )
    if phi is not None and polar_angles is not None:
        raise ValueError("Pass either polar_angles or phi.")
    if phi is not None:
        validate_quantity(phi, unit="radian", name="phi", registry=ureg)
        phi_values = np.asarray(phi.to("radian").magnitude, dtype=float)
        if phi_values.ndim != 1 or phi_values.size < 2:
            raise ValueError("phi must be a one-dimensional angle grid with at least two points.")
        polar_angles = phi + np.pi / 2 * ureg.radian
    else:
        if polar_angles is None:
            polar_angles = np.linspace(0.0, np.pi, 361) * ureg.radian
        validate_quantity(polar_angles, unit="radian", name="polar_angles", registry=ureg)
        angle_values = np.asarray(polar_angles.to("radian").magnitude, dtype=float)
        if angle_values.ndim != 1 or angle_values.size < 2:
            raise ValueError("polar_angles must be a one-dimensional grid with at least two points.")
        if not np.all(np.isfinite(angle_values)) or np.any(np.diff(angle_values) <= 0):
            raise ValueError("polar_angles must be finite and strictly increasing.")
        if angle_values[0] < 0 or angle_values[-1] > np.pi:
            raise ValueError("polar_angles must lie between 0 and pi radians.")
    for diameter in diameters:
        validate_quantity(
            diameter,
            unit="meter",
            name="diameter",
            registry=ureg,
            scalar=True,
            positive=True,
        )
    validate_quantity(
        polarization,
        unit="radian",
        name="polarization",
        registry=ureg,
        scalar=True,
    )

    # Keep importing the data containers lightweight; PyMieSim is only needed when
    # this numerical helper is actually called.
    global Gaussian, Sphere, Setup, PolarizationState
    if Gaussian is None:
        from PyMieSim.single.scatterer import Sphere as _Sphere
        try:
            from PyMieSim.single import Setup as _Setup
            from PyMieSim.single.source import Gaussian as source_type
        except ImportError:
            from PyMieSim.single import Simulation as _Setup
            from PyMieSim.single.source import PlaneWave as source_type
        from PyMieSim.polarization import PolarizationState as _PolarizationState

        Gaussian = source_type
        Sphere = _Sphere
        Setup = _Setup
        PolarizationState = _PolarizationState

    datas = ScatteringDataset()

    for diameter in diameters:
        source = Gaussian(
            wavelength=wavelength,
            polarization=PolarizationState(angle=polarization),
            **(
                dict(amplitude=1 * ureg.volt / ureg.meter)
                if hasattr(Setup, "run")
                else dict(optical_power=1 * ureg.watt, numerical_aperture=0.3)
            ),
        )

        scatterer = Sphere(
            diameter=diameter,
            medium=medium,
            material=material,
        )

        setup = Setup(source=source, scatterer=scatterer)

        s1, s2 = setup.get_s1s2(angles=polar_angles)

        data = ScatteringData(
            S1=s1,
            S2=s2,
            k=source.wavenumber_vacuum * medium,
            Csca=setup.get("Csca") if hasattr(setup, "get") else setup.run("Csca").value,
            phi=polar_angles,
            diameter=diameter,
        )

        if plot:
            data.plot(tight_layout=False).show()

        datas.append(data)

        if debug_mode:
            print(
                "[compute_scattering_amplitudes] "
                f"Diameter: {diameter}, material: {material}, medium: {medium}, Csca: {data.Csca}"
            )

    datas.k = data.k
    datas.phi = polar_angles

    return datas
