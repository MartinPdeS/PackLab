"""Spatial observables for periodic hard-sphere snapshots."""

from itertools import product
import numpy as np
import plotly.graph_objects as go
from scipy.spatial import cKDTree, ConvexHull, Voronoi
from scipy.special import sph_harm_y
from PackLab.units import ureg
from PackLab.monte_carlo.diagnostics import _validate_integer


class Geometry:
    """Periodic geometry with minimum-image distances in a rectangular box.

    Parameters
    ----------
    packing : PackingResult
        Nonempty periodic snapshot of disjoint spheres.
    """

    def __init__(self, *, packing):
        """Index particle centers in the periodic box in metres."""
        if not packing.domain.use_periodic_boundaries or not len(packing.radii):
            raise ValueError("Geometry requires a nonempty periodic packing.")
        self.lengths = np.array(
            [getattr(packing.domain, "length_" + axis).to("meter").magnitude for axis in "xyz"]
        )
        self.points = packing.positions.to("meter").magnitude % self.lengths
        self.radii = packing.radii.to("meter").magnitude
        self.tree = cKDTree(self.points, boxsize=self.lengths)

    def nearest_neighbors(self):
        """Return nearest other center distances (length) for each sphere."""
        if len(self.points) < 2:
            raise ValueError("At least two spheres are required.")
        return self.tree.query(self.points, k=2)[0][:, 1] * ureg.meter

    def contacts(self, *, gap):
        """Return unique index pairs whose surface gap is at most gap (length)."""
        tolerance = gap.to("meter").magnitude
        if not np.isfinite(tolerance) or tolerance < 0:
            raise ValueError("Gap must be finite and nonnegative.")
        pairs = self.tree.query_pairs(2 * self.radii.max() + tolerance, output_type="ndarray")
        delta = self.points[pairs[:, 1]] - self.points[pairs[:, 0]]
        delta -= self.lengths * np.rint(delta / self.lengths)
        return pairs[np.linalg.norm(delta, axis=1) <= self.radii[pairs].sum(axis=1) + tolerance]

    def coordination(self, *, gap):
        """Return the number of distinct contacting neighbors per particle."""
        return np.bincount(self.contacts(gap=gap).ravel(), minlength=len(self.points))

    def bond_order(self, *, gap, degree=6):
        """Return local Steinhardt Q4 or Q6. Isolated particles yield NaN."""
        if degree not in (4, 6):
            raise ValueError("Choose degree 4 or 6.")
        pairs = self.contacts(gap=gap)
        delta = self.points[pairs[:, 1]] - self.points[pairs[:, 0]]
        delta -= self.lengths * np.rint(delta / self.lengths)
        theta = np.arctan2(np.hypot(*delta[:, :2].T), delta[:, 2])
        phi = np.arctan2(delta[:, 1], delta[:, 0])
        harmonics = sph_harm_y(degree, np.arange(-degree, degree + 1), theta[:, None], phi[:, None])
        totals = np.zeros((len(self.points), 2 * degree + 1), complex)
        for indices in pairs.T:
            np.add.at(totals, indices, harmonics)
        counts = np.bincount(pairs.ravel(), minlength=len(self.points))
        return (
            np.sqrt(4 * np.pi / (2 * degree + 1))
            * np.linalg.norm(totals, axis=1)
            / np.where(counts, counts, np.nan)
        )

    def windows(self, *, radius, samples=1000, seed=0):
        """Sample spherical windows, returning centers, counts and exact occupied fractions.

        Both the radius and largest sphere must fit together inside half the
        shortest box edge. Windows may overlap and are not independent packings.
        """
        samples = _validate_integer("samples", samples, 2)
        size = radius.to("meter").magnitude
        if not 0 < size <= self.lengths.min() / 2 - self.radii.max():
            raise ValueError("Require two windows and radius + largest sphere <= half the shortest edge.")
        centers = np.random.default_rng(seed).random((samples, 3)) * self.lengths
        counts = self.tree.query_ball_point(centers, size, return_length=True)
        fractions = np.zeros(samples)
        for i, neighbors in enumerate(self.tree.query_ball_point(centers, size + self.radii.max())):
            delta = self.points[neighbors] - centers[i]
            distances = np.linalg.norm(delta - self.lengths * np.rint(delta / self.lengths), axis=1)
            radii = self.radii[neighbors]
            contained = distances <= np.abs(radii - size)
            fractions[i] = np.sum((np.minimum(radii[contained], size) / size) ** 3)
            partial = ~contained & (distances < radii + size)
            d = distances[partial]
            r = radii[partial]
            fractions[i] += np.sum(
                (r + size - d) ** 2 * (d * d + 2 * d * (r + size) - 3 * (r - size) ** 2) / (16 * d * size**3)
            )
        return centers * ureg.meter, counts, fractions

    def number_variance(self, **windows):
        """Return sample variance of particle-center counts across random windows."""
        return self.windows(**windows)[1].var(ddof=1)

    def pore_radii(self, *, samples=1000, seed=0):
        """Return nearest surface distances for uniform probes landing in void space.

        samples counts attempted probes. The result is a void-weighted distribution.
        """
        samples = _validate_integer("samples", samples, 1)
        probes = np.random.default_rng(seed).random((samples, 3)) * self.lengths
        bounds = self.tree.query(probes)[0] + self.radii.max()
        distances = []
        for point, neighbors in zip(probes, self.tree.query_ball_point(probes, bounds)):
            delta = self.points[neighbors] - point
            gaps = (
                np.linalg.norm(delta - self.lengths * np.rint(delta / self.lengths), axis=1)
                - self.radii[neighbors]
            )
            if gaps.min() > 0:
                distances.append(gaps.min())
        return np.asarray(distances) * ureg.meter

    def voronoi(self, *, plot=False):
        """Return ordinary periodic center-cell volumes or a Plotly mesh.

        Uses 27 tiled copies. Intended for small systems. Full cells extend
        across box faces and are unweighted even for unequal sphere radii.
        """
        shifts = list(product((0, -1, 1), repeat=3))
        tiled = np.concatenate([self.points + self.lengths * shift for shift in map(np.asarray, shifts)])
        diagram = Voronoi(tiled / self.lengths.max())
        volumes = []
        figure = go.Figure()
        for region in diagram.point_region[: len(self.points)]:
            indices = diagram.regions[region]
            if -1 in indices:
                raise ValueError("Unbounded cell detected.")
            vertices = diagram.vertices[indices] * self.lengths.max()
            hull = ConvexHull(vertices / self.lengths.max())
            volumes.append(hull.volume * self.lengths.max() ** 3)
            if plot:
                x, y, z = vertices.T * 1e6
                i, j, k = hull.simplices.T
                figure.add_mesh3d(x=x, y=y, z=z, i=i, j=j, k=k, opacity=0.25)
        if plot:
            return figure.update_scenes(
                aspectmode="data", xaxis_title="x (µm)", yaxis_title="y (µm)", zaxis_title="z (µm)"
            )
        return np.array(volumes) * ureg.meter**3

    def plot_section(self, *, z):
        """Display exact sphere sections in the periodic xy plane at length z."""
        height = z.to("meter").magnitude
        delta = self.points[:, 2] - height
        delta -= self.lengths[2] * np.rint(delta / self.lengths[2])
        figure = go.Figure()
        for offset in product((-1, 0, 1), repeat=2):
            for point, radius in zip(
                self.points[:, :2] + self.lengths[:2] * offset, self.radii**2 - delta**2
            ):
                if (
                    radius > 0
                    and np.all(point >= -np.sqrt(radius))
                    and np.all(point <= self.lengths[:2] + np.sqrt(radius))
                ):
                    x, y = point * 1e6
                    r = np.sqrt(radius) * 1e6
                    figure.add_shape(
                        type="circle",
                        x0=x - r,
                        x1=x + r,
                        y0=y - r,
                        y1=y + r,
                        fillcolor="#2583b8",
                        line_width=0,
                    )
        return figure.update_layout(
            xaxis=dict(range=[0, self.lengths[0] * 1e6], title="x (µm)"),
            yaxis=dict(range=[0, self.lengths[1] * 1e6], title="y (µm)", scaleanchor="x"),
        )

    def plot_windows(self, **windows):
        """Display local occupied fractions at sampled window centers."""
        centers, _, fractions = self.windows(**windows)
        x, y, z = centers.to("micrometer").magnitude.T
        figure = go.Figure(
            go.Scatter3d(
                x=x,
                y=y,
                z=z,
                mode="markers",
                marker=dict(color=fractions, size=4, colorscale="Viridis", colorbar_title="Local fraction"),
            )
        )
        return figure.update_scenes(
            aspectmode="data", xaxis_title="x (µm)", yaxis_title="y (µm)", zaxis_title="z (µm)"
        )


def plot_trajectory(*, snapshots):
    """Animate saved particle centers (µm), preserving the physical aspect ratio."""
    frames = []
    for index, snapshot in enumerate(snapshots):
        x, y, z = snapshot.positions.to("micrometer").magnitude.T
        trace = go.Scatter3d(
            x=x, y=y, z=z, mode="markers", marker=dict(size=4, color=snapshot.radii.to("nanometer").magnitude)
        )
        frames.append(go.Frame(data=[trace], name=str(index)))
    if not frames:
        raise ValueError("Provide at least one snapshot.")
    figure = go.Figure(data=frames[0].data, frames=frames)
    figure.update_scenes(
        aspectmode="data",
        **{
            axis + "axis": dict(
                title=axis + " (µm)",
                range=[0, getattr(snapshot.domain, "length_" + axis).to("micrometer").magnitude],
            )
            for axis in "xyz"
        },
    )
    return figure.update_layout(
        updatemenus=[
            dict(
                type="buttons",
                buttons=[
                    dict(
                        label="Play",
                        method="animate",
                        args=[None, dict(frame=dict(duration=180, redraw=True))],
                    )
                ],
            )
        ]
    )
