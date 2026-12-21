import plotly.graph_objects as go
import numpy as np
from typing import Literal


def _coerce_phase_function_axes(
    phase_function: np.ndarray,
    phi: np.ndarray,
    theta: np.ndarray,
) -> np.ndarray:
    """
    Ensure phase_function has shape (phi.size, theta.size).

    Accepts:
    - (phi, theta)
    - (theta, phi) and transposes
    """
    phase_function = np.asarray(phase_function)

    if phase_function.shape == (phi.size, theta.size):
        return phase_function
    if phase_function.shape == (theta.size, phi.size):
        return phase_function.T

    raise ValueError(
        "phase_function has incompatible shape. "
        f"Got {phase_function.shape}, expected ({phi.size}, {theta.size}) "
        f"or ({theta.size}, {phi.size})."
    )


def plot_phase_function_3d(
    phi: np.ndarray,
    theta: np.ndarray,
    phase_function: np.ndarray,
    *,
    mode: Literal["spherical", "surface"] = "spherical",
    normalize: bool = True,
    use_magnitude: bool = True,
) -> go.Figure:
    """
    Plot a 3D representation of the phase function P(phi, theta).

    Parameters
    ----------
    phi
        Polar scattering angle grid in radians, expected in [0, pi].
    theta
        Azimuthal angle grid in radians, expected in [0, 2*pi].
    phase_function
        Phase function sampled on (phi, theta) or (theta, phi).
    mode
        "spherical": map intensity to radius on a sphere and render a 3D surface.
        "surface": plot a 3D surface with axes (theta, phi, P).
    normalize
        If True, normalize the plotted values by their maximum for visual clarity.
    use_magnitude
        If True, plot abs(P). If False, plot real(P).

    Returns
    -------
    figure
        Plotly figure containing the 3D plot.

    Notes
    -----
    In "spherical" mode, the surface is parameterized as::

        x = r * sin(phi) * cos(theta)
        y = r * sin(phi) * sin(theta)
        z = r * cos(phi)

    where r is the (optionally normalized) phase function.
    """
    phi = np.asarray(phi)
    theta = np.asarray(theta)

    P = _coerce_phase_function_axes(phase_function=phase_function, phi=phi, theta=theta)

    if use_magnitude:
        values = np.abs(P)
    else:
        values = np.real(P)

    values = np.asarray(values, dtype=float)

    if normalize:
        max_value = np.nanmax(values)
        if max_value > 0:
            values = values / max_value

    theta_grid, phi_grid = np.meshgrid(theta, phi, indexing="xy")

    if mode == "surface":
        figure = go.Figure(go.Surface(x=theta_grid, y=phi_grid, z=values))
        return figure.update_scenes(xaxis_title="Theta (rad)", yaxis_title="Phi (rad)", zaxis_title="P")
    if mode == "spherical":
        radius = np.maximum(values, 0)
        figure = go.Figure(
            go.Surface(
                x=radius * np.sin(phi_grid) * np.cos(theta_grid),
                y=radius * np.sin(phi_grid) * np.sin(theta_grid),
                z=radius * np.cos(phi_grid),
                surfacecolor=values,
                colorbar_title="P",
            )
        )
        return figure.update_scenes(aspectmode="data")

    raise ValueError('mode must be "spherical" or "surface".')


def plot_phase_function_2d(
    phi: np.ndarray,
    theta: np.ndarray,
    phase_function: np.ndarray,
    *,
    projection: Literal["azimuth_average", "heatmap"] = "azimuth_average",
    use_magnitude: bool = True,
    normalize: bool = False,
) -> go.Figure:
    """
    Plot a 2D representation of the phase function.

    Parameters
    ----------
    phi
        Polar scattering angle grid in radians, expected in [0, pi].
    theta
        Azimuthal angle grid in radians, expected in [0, 2*pi].
    phase_function
        Phase function sampled on (phi, theta) or (theta, phi).
    projection
        "azimuth_average": plot P_avg(phi) = (1/2pi) * integral P(phi,theta) dtheta.
        "heatmap": plot a 2D image of P(phi,theta) with axes theta and phi.
    use_magnitude
        If True, plot abs(P). If False, plot real(P).
    normalize
        If True, normalize plotted values by their maximum.

    Returns
    -------
    figure
        Plotly figure containing the 2D plot.

    Notes
    -----
    The azimuth averaged projection is the closest analogue to typical S1 and S2
    plots because it reduces the 2D angular dependence into a 1D curve versus phi.
    """
    phi = np.asarray(phi)
    theta = np.asarray(theta)

    P = _coerce_phase_function_axes(phase_function=phase_function, phi=phi, theta=theta)

    if use_magnitude:
        values = np.abs(P)
    else:
        values = np.real(P)

    values = np.asarray(values, dtype=float)

    if normalize:
        max_value = np.nanmax(values)
        if max_value > 0:
            values = values / max_value

    if projection == "heatmap":
        figure = go.Figure(go.Heatmap(x=theta, y=phi, z=values, colorbar_title="P"))
        return figure.update_layout(xaxis_title="Theta (rad)", yaxis_title="Phi (rad)")
    if projection == "azimuth_average":
        average = np.trapezoid(values, x=theta, axis=1) / (theta.max() - theta.min())
        figure = go.Figure(go.Scatter(x=phi, y=average))
        return figure.update_layout(xaxis_title="Phi (rad)", yaxis_title="Azimuth averaged P")
    raise ValueError('projection must be "azimuth_average" or "heatmap".')
