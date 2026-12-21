"""Render Plotly figures displayed by a Sphinx-Gallery example."""

from textwrap import indent
import plotly.io as pio
from plotly.io._base_renderers import ExternalRenderer


class GalleryRenderer(ExternalRenderer):
    """Collect calls to Figure.show until Sphinx-Gallery finishes the cell."""

    def __init__(self):
        super().__init__()
        self.figures = []

    def render(self, fig_dict):
        """Keep the displayed figure for the current cell."""
        self.figures.append(fig_dict)

    def scrape(self, block, block_vars, gallery_conf):
        """Embed each displayed figure after the cell that produced it."""
        figures, self.figures = self.figures, []
        sections = []
        for figure in figures:
            html = pio.to_html(figure, full_html=False, include_plotlyjs=False, default_height="525px")
            sections.append("\n.. raw:: html\n\n" + indent(html, "   ") + "\n")
        return "\n".join(sections)


renderer = GalleryRenderer()
pio.renderers["packlab_gallery"] = renderer
pio.renderers.default = "packlab_gallery"
scrape_figures = renderer.scrape
