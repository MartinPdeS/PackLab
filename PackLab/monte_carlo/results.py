from dataclasses import dataclass
from itertools import product
from functools import cached_property
from functools import wraps
import numpy as np
import plotly.graph_objects as go
from TypedUnit.units import Length, ureg
from PackLab.monte_carlo.geometry import Geometry
from PackLab.monte_carlo.reciprocal import compute_structure_factors


def display_plot(plot_function):
    """Return a plotting wrapper with the former ``show`` convenience option."""

    @wraps(plot_function)
    def wrapper(*args, show: bool = True, **kwargs):
        figure = plot_function(*args, **kwargs)
        if show:
            figure.show()
        return figure

    return wrapper


@dataclass(frozen=True, slots=True, kw_only=True)
class PackingComposition:
    """Requested and achieved composition on the same radius-class axis.

    Attributes
    ----------
    class_indices : ndarray of int, shape (n_classes,)
        Class labels used by the packing, including empty classes.
    mean_radii : Length, shape (n_classes,)
        Mean accepted radius in each class. Empty classes have NaN radii.
    counts : ndarray of int, shape (n_classes,)
        Number of accepted spheres per class.
    number_fractions : ndarray, shape (n_classes,)
        Fraction of accepted spheres per class.
    solid_volume_shares : ndarray, shape (n_classes,)
        Fraction of occupied volume contributed by each class.
    volume_fractions : ndarray, shape (n_classes,)
        Fraction of the entire box occupied by each class.
    requested_number_fractions, requested_solid_volume_shares : ndarray or None
        Candidate distribution on the same class axis, if recorded.
    requested_volume_fractions : ndarray or None
        Candidate solid-volume shares scaled by the total RSA packing target,
        when both the proposal distribution and target are available.

    Notes
    -----
    An empty packing has zero achieved number fractions and solid-volume
    shares. The requested fractions describe the sampler before geometric
    rejection. The simulator does not set a requested count per class.
    """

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
    """
    Output container for an RSA or Metropolis simulation run.

    Holds arrays plus domain metadata, computed statistics, and plotting helpers.
    """

    def __init__(self, binding, source: str | None = None, run_metadata: dict | None = None):
        """
        Initialize the packing result.

        Parameters
        ----------
        binding : Binding
            The binding object containing simulation data.
        source : {"rsa", "metropolis"} or None, optional
            Workflow that produced this result when known.
        run_metadata : dict or None, optional
            Reproducibility-relevant options retained by the producing workflow.
        """
        self.binding = binding
        self.source = source or "unknown"
        self.run_metadata = dict(run_metadata or {})

    def __repr__(self) -> str:
        """Summarize the configuration and any recorded RSA stopping outcome."""
        summary = (
            f"PackingResult(source={self.source!r}, spheres={self.statistics.sphere_count}, "
            f"achieved_volume_fraction={self.achieved_volume_fraction:.6g}"
        )
        if self.stop_reason is not None:
            summary += f", stop_reason={self.stop_reason!r}"
        if self.target_reached is not None:
            summary += f", target_reached={self.target_reached}"
        return summary + ")"

    @property
    def achieved_volume_fraction(self) -> float:
        """Return the geometric fraction of the box occupied by the spheres."""
        return self.statistics.packing_fraction_geometry

    @property
    def stop_reason(self) -> str | None:
        """Return the RSA stopping criterion, or None when no reason was recorded.

        RSA reports the option name. If several criteria are satisfied, the
        precedence is maximum spheres, target fraction, consecutive rejections,
        then maximum attempts.
        """
        return self.run_metadata.get("stop_reason")

    @property
    def target_reached(self) -> bool | None:
        """Report whether the final packing met its requested RSA volume fraction.

        A result with no active target has no target outcome and returns None.
        """
        target = self.run_metadata.get("target_packing_fraction", 0.0)
        if target <= 0.0:
            return None
        return self.achieved_volume_fraction >= target

    @cached_property
    def composition(self) -> PackingComposition:
        """Compare realized radius-class counts and fractions with any recorded RSA request."""
        requested = self.run_metadata.get("requested_composition")
        box_fractions = self.partial_volume_fractions
        number_of_classes = len(box_fractions)
        if requested is not None:
            number_of_classes = max(number_of_classes, len(requested["number_fractions"]))

        radii_m = np.asarray(self.radii.to("meter").magnitude)
        classes = np.asarray(self.sphere_configuration.classes_index, dtype=np.intp)
        if not classes.size:
            classes = np.zeros(radii_m.size, dtype=np.intp)
        counts = np.bincount(classes, minlength=number_of_classes)
        radius_sums = np.bincount(classes, weights=radii_m, minlength=number_of_classes)
        mean_radii = np.divide(
            radius_sums, counts, out=np.full(number_of_classes, np.nan), where=counts > 0
        )
        volume_fractions = np.zeros(number_of_classes)
        volume_fractions[: len(box_fractions)] = box_fractions
        occupied_fraction = volume_fractions.sum()
        solid_volume_shares = (
            volume_fractions / occupied_fraction if occupied_fraction > 0 else volume_fractions.copy()
        )

        requested_number_fractions = requested_volume_shares = requested_box_fractions = None
        if requested is not None:
            requested_number_fractions = np.zeros(number_of_classes)
            requested_volume_shares = np.zeros(number_of_classes)
            requested_number = requested["number_fractions"]
            requested_volume = requested["solid_volume_shares"]
            requested_number_fractions[: len(requested_number)] = requested_number
            requested_volume_shares[: len(requested_volume)] = requested_volume
            target = self.run_metadata.get("target_packing_fraction", 0.0)
            if target > 0.0:
                requested_box_fractions = target * requested_volume_shares

        return PackingComposition(
            class_indices=np.arange(number_of_classes),
            mean_radii=mean_radii * ureg.meter,
            counts=counts,
            number_fractions=counts / radii_m.size if radii_m.size else np.zeros(number_of_classes),
            solid_volume_shares=solid_volume_shares,
            volume_fractions=volume_fractions,
            requested_number_fractions=requested_number_fractions,
            requested_solid_volume_shares=requested_volume_shares,
            requested_volume_fractions=requested_box_fractions,
        )

    def save(self, path, **kwargs) -> None:
        """
        Save this configuration in PackLab's portable ``.npz`` format.

        Parameters
        ----------
        path : str or pathlib.Path
            Destination archive ending in ``.npz``.
        **kwargs
            Additional metadata accepted by :func:`save_packing`.
        """
        from PackLab.monte_carlo.persistence import save_packing

        save_packing(self, path, **kwargs)

    @cached_property
    def positions(self) -> np.ndarray:
        """
        Get the sphere center positions as a NumPy array of shape (N, 3).

        Returns
        -------
        np.ndarray
            Array of sphere center positions.
        """
        return self.sphere_configuration.positions

    @cached_property
    def radii(self) -> np.ndarray:
        """
        Get the sphere radii as a NumPy array of shape (N,).

        Returns
        -------
        np.ndarray
            Array of sphere radii.
        """
        return self.sphere_configuration.radii

    @cached_property
    def statistics(self):
        """
        Get the simulation statistics.

        Returns
        -------
        Statistics
            The simulation statistics.
        """
        return self.binding.statistics

    @cached_property
    def sphere_configuration(self):
        """
        Get the sphere configuration object.

        Returns
        -------
        SphereConfiguration
            The configuration of spheres in the simulation.
        """
        return self.binding.sphere_configuration

    @cached_property
    def domain(self):
        """
        Get the simulation domain.

        Returns
        -------
        Domain
            The domain (box) dimensions and boundary conditions.
        """
        return self.binding.domain

    def compute_partial_pair_correlations(self, **kwargs) -> tuple:
        """
        Compute the partial pair correlation function g_ij(r).

        Parameters
        ----------
        **kwargs : dict
            ``n_bins``, ``maximum_pairs`` (zero examines all pairs), and
            ``random_seed`` (default zero, deterministic) passed to the binding.
            Capped pairs are sampled uniformly without replacement.

        Returns
        -------
        tuple
            A tuple containing:
            - centers (Quantity): The radial distances with units.
            - g_ij (np.ndarray): The partial pair correlation values.
        """
        centers, g_ij = self.binding.compute_partial_pair_correlations(**kwargs)
        return centers * ureg.meter, g_ij

    @cached_property
    def partial_volume_fractions(self) -> np.ndarray:
        """
        Get the partial volume fractions of each component.

        Returns
        -------
        np.ndarray
            Array of partial volume fractions.
        """
        return np.asarray(self.binding.partial_volume_fractions)

    @cached_property
    def partial_volumes(self) -> np.ndarray:
        """
        Get the partial volumes of each component.

        Returns
        -------
        np.ndarray
            Array of partial volumes.
        """
        return np.asarray(self.binding.partial_volumes)

    def compute_pair_correlation_function(self, **kwargs) -> None:
        """
        Compute the total pair correlation function g(r).

        Parameters
        ----------
        **kwargs : dict
            Keyword arguments passed to the binding method.
        """
        return self.binding.compute_pair_correlation_function(**kwargs)

    @cached_property
    def pair_correlation_centers(self) -> np.ndarray:
        """
        Get the radial centers for the pair correlation function.

        Returns
        -------
        np.ndarray
            Array of radial centers.
        """
        return np.asarray(self.binding.pair_correlation_centers)

    @cached_property
    def pair_correlation_values(self) -> np.ndarray:
        """
        Get the values of the pair correlation function g(r).

        Returns
        -------
        np.ndarray
            Array of pair correlation values.
        """
        return np.asarray(self.binding.pair_correlation_values)

    @display_plot
    def plot_centers(self, maximum_points: int = 10_000) -> go.Figure:
        """
        Plot the sphere centers in a 3D scatter plot.

        Parameters
        ----------
        maximum_points : int
            Maximum number of points to plot (subsampling if necessary).

        Returns
        -------
        go.Figure
            The Plotly Figure object containing the 3D scatter plot.
        """
        n = self.positions.shape[0]
        random_generator = np.random.default_rng(0)

        if n > maximum_points:
            selected = random_generator.choice(n, size=maximum_points, replace=False)
        else:
            selected = np.arange(n)

        positions = self.positions
        if hasattr(positions, "to"):
            positions = positions.to("meter").magnitude

        lengths = (self.domain.length_x, self.domain.length_y, self.domain.length_z)
        lengths = [length.to("meter").magnitude if hasattr(length, "to") else length for length in lengths]

        figure = go.Figure(
            go.Scatter3d(
                x=positions[selected, 0],
                y=positions[selected, 1],
                z=positions[selected, 2],
                mode="markers",
                marker=dict(
                    size=3,
                    color=self.radii.to("meter").magnitude[selected],
                    colorscale="Viridis",
                    colorbar_title="Radius (m)",
                ),
            )
        )
        figure.update_scenes(
            aspectmode="data",
            **{
                f"{axis}axis": dict(title=f"{axis} (m)", range=[0, length])
                for axis, length in zip("xyz", lengths)
            },
        )
        return figure

    @display_plot
    def plot_radius_distribution(
        self, bins: int = 40, density: bool = True, alpha: float = 0.85
    ) -> go.Figure:
        """
        Plot the distribution of sphere radii.

        Parameters
        ----------
        bins : int
            Number of histogram bins.
        density : bool
            Whether to normalize the histogram to form a probability density.
        alpha : float
            Transparency level for the histogram bars.
        """
        values, edges = np.histogram(self.radii.to("meter").magnitude, bins=bins, density=density)
        figure = go.Figure(
            go.Bar(x=(edges[:-1] + edges[1:]) / 2, width=np.diff(edges), y=values, opacity=alpha)
        )
        figure.update_layout(xaxis_title="Radius (m)", yaxis_title="Density (1/m)" if density else "Count")
        return figure

    @cached_property
    def geometry(self):
        """Return periodic spatial observables for this snapshot."""
        return Geometry(packing=self)

    def compute_structure_factors(self, **options):
        """Compute direct, FFT or radial structure factors on this snapshot."""
        return compute_structure_factors(packing=self, **options)

    def plot_packing(
        self, *, show: bool = True, periodic_images=False, color_by="radius", contact_gap=None
    ) -> go.Figure:
        """Show all spheres and the simulation box in an interactive 3D view.

        Parameters
        ----------
        show : bool, default=True
            Open the Plotly figure after constructing it.
        periodic_images : bool, default=False
            Include image spheres intersecting the periodic box.
        color_by : {"radius", "species", "coordination"}
            Choose the value shown on the color scale.
        contact_gap : length, optional
            Draw contacts within this surface separation. Required for coordination.

        Returns
        -------
        plotly.graph_objects.Figure
            A figure in micrometres, with sphere radii represented geometrically.

        Notes
        -----
        Every particle is rendered as a triangulated sphere. Large packings can
        require substantial browser memory and take time to render.
        """
        positions = self.positions
        radii = self.radii
        positions = np.asarray(
            positions.to("micrometer").magnitude if hasattr(positions, "to") else positions * 1e6
        )
        radii = np.asarray(radii.to("micrometer").magnitude if hasattr(radii, "to") else radii * 1e6)
        lengths = np.asarray(
            [
                length.to("micrometer").magnitude if hasattr(length, "to") else length * 1e6
                for length in (self.domain.length_x, self.domain.length_y, self.domain.length_z)
            ]
        )
        if self.domain.use_periodic_boundaries:
            positions = positions % lengths
        if color_by == "radius":
            colors = radii
        elif color_by == "species":
            colors = np.asarray(self.sphere_configuration.classes_index)
        elif color_by == "coordination" and contact_gap is not None:
            colors = self.geometry.coordination(gap=contact_gap)
        else:
            raise ValueError("Choose radius, species, or coordination with contact_gap.")
        figure = go.Figure()
        if contact_gap is not None:
            pairs = self.geometry.contacts(gap=contact_gap)
            delta = positions[pairs[:, 1]] - positions[pairs[:, 0]]
            end = positions[pairs[:, 0]] + delta - lengths * np.rint(delta / lengths)
            edges = np.stack((positions[pairs[:, 0]], end, np.full_like(end, np.nan)), axis=1).reshape(-1, 3)
            figure.add_scatter3d(x=edges[:, 0], y=edges[:, 1], z=edges[:, 2], mode="lines", name="Contacts")
        if periodic_images:
            if not self.domain.use_periodic_boundaries:
                raise ValueError("Periodic images require a periodic domain.")
            copies = []
            for shift in product((-1, 0, 1), repeat=3):
                shifted = positions + lengths * shift
                mask = np.linalg.norm(shifted - np.clip(shifted, 0, lengths), axis=1) <= radii
                copies.append((shifted[mask], radii[mask], colors[mask]))
            positions, radii, colors = (np.concatenate(items) for items in zip(*copies))
        longitude = np.linspace(0, 2 * np.pi, 13)[:-1]
        latitude = np.linspace(0, np.pi, 9)
        theta, phi = np.meshgrid(longitude, latitude)
        unit_vertices = np.column_stack(
            (
                (np.sin(phi) * np.cos(theta)).ravel(),
                (np.sin(phi) * np.sin(theta)).ravel(),
                np.cos(phi).ravel(),
            )
        )
        vertices_per_sphere = len(unit_vertices)
        vertices = (positions[:, None, :] + radii[:, None, None] * unit_vertices).reshape(-1, 3)
        triangles = []
        for row in range(len(latitude) - 1):
            for column in range(len(longitude)):
                first = row * len(longitude) + column
                second = row * len(longitude) + (column + 1) % len(longitude)
                triangles.extend(
                    (
                        (first, second, first + len(longitude)),
                        (second, second + len(longitude), first + len(longitude)),
                    )
                )
        triangles = np.asarray(triangles)
        triangles = (
            triangles[None, :, :] + np.arange(len(radii))[:, None, None] * vertices_per_sphere
        ).reshape(-1, 3)
        if len(radii):
            figure.add_trace(
                go.Mesh3d(
                    x=vertices[:, 0],
                    y=vertices[:, 1],
                    z=vertices[:, 2],
                    i=triangles[:, 0],
                    j=triangles[:, 1],
                    k=triangles[:, 2],
                    intensity=np.repeat(colors, vertices_per_sphere),
                    colorscale="Viridis",
                    colorbar_title="Radius (µm)" if color_by == "radius" else color_by,
                    opacity=1.0 if contact_gap is None else 0.45,
                    flatshading=False,
                    lighting=dict(ambient=0.55, diffuse=0.8, specular=0.25),
                    hoverinfo="skip",
                    name="Particles",
                )
            )
        corners = np.array(
            [[x, y, z] for x in (0, lengths[0]) for y in (0, lengths[1]) for z in (0, lengths[2])]
        )
        edges = [(i, j) for i in range(8) for j in range(i + 1, 8) if bin(i ^ j).count("1") == 1]
        coordinates = [
            [value for i, j in edges for value in (corners[i, axis], corners[j, axis], None)]
            for axis in range(3)
        ]
        figure.add_trace(
            go.Scatter3d(
                x=coordinates[0],
                y=coordinates[1],
                z=coordinates[2],
                mode="lines",
                line=dict(color="#263746", width=4),
                hoverinfo="skip",
                showlegend=False,
            )
        )
        figure.update_layout(
            scene=dict(xaxis_title="x (µm)", yaxis_title="y (µm)", zaxis_title="z (µm)", aspectmode="data"),
            margin=dict(l=0, r=0, t=35, b=0),
            title=f"Packing: {len(radii)} spheres",
        )
        if show:
            figure.show()
        return figure

    @display_plot
    def plot_pair_correlation(
        self, n_bins: int = 80, maximum_pairs: int = 300_000, random_seed: int = 0
    ) -> go.Figure:
        """
        Plot each distinct partial pair correlation g_ij(r) on a common axis.

        Parameters
        ----------
        n_bins : int
            Number of radial distance bins.
        maximum_pairs : int
            Maximum number of unordered pairs sampled uniformly without replacement.
            Zero examines all pairs.
        random_seed : int, default=0
            Seed for pair sampling; zero is deterministic.

        Returns
        -------
        go.Figure
            Figure containing the overlaid plot of all g_ij(r) curves.
        """
        centers, g_matrix = self.binding.compute_partial_pair_correlations(
            n_bins=n_bins,
            maximum_pairs=maximum_pairs,
            random_seed=random_seed,
        )

        g_matrix = np.asarray(g_matrix)  # shape (K, K, bins)
        K = g_matrix.shape[0]

        figure = go.Figure()
        for i in range(K):
            for j in range(i, K):
                figure.add_scatter(x=centers, y=g_matrix[i, j], mode="lines", name=f"g[{i},{j}]")
        figure.update_layout(xaxis_title="Separation (m)", yaxis_title="Partial pair correlation")
        return figure
