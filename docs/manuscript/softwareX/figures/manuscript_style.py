"""Shared publication formatting for Plotly manuscript panels."""

from pathlib import Path

MANUSCRIPT_WIDTH = 8.45


def finish(*, figure, figsize, title, show):
    """Apply common dimensions in inches and optionally display the figure."""
    figure.update_layout(
        template="plotly_white",
        width=int(130 * figsize[0]),
        height=int(130 * figsize[1]),
        title=title,
        legend=dict(orientation="h", y=-0.18),
        font=dict(size=14, color="#102a43"),
    )
    if show:
        figure.show()
    return figure


def export(*, figure, name):
    """Export manuscript assets without opening a browser."""
    for extension in ("svg", "png", "pdf"):
        figure.write_image(Path(__file__).parent / f"{name}.{extension}", scale=2 if extension == "png" else 1)


def add_band(*, figure, x, mean, spread, label, color, column):
    """Draw a pointwise uncertainty band, labelled with its statistical meaning."""
    figure.add_scatter(x=x, y=mean - spread, mode="lines", line_width=0, showlegend=False, row=1, col=column)
    figure.add_scatter(
        x=x,
        y=mean + spread,
        mode="lines",
        line_width=0,
        fill="tonexty",
        line_color=color,
        opacity=0.2,
        showlegend=False,
        row=1,
        col=column,
    )
    figure.add_scatter(x=x, y=mean, name=label, line_color=color, mode="lines", row=1, col=column)


def add_convergence(*, figure, samples, errors, row, column, threshold, default):
    """Plot grid convergence with the warning and default sampling levels."""
    figure.add_scatter(x=samples, y=errors, mode="lines+markers", name="RMS", row=row, col=column)
    for value, color, label in ((threshold, "#b91c1c", "Warning"), (default, "#1677b8", "Default")):
        figure.add_vline(x=value, line_color=color, line_dash="dash", annotation_text=label, row=row, col=column)
    figure.update_xaxes(title="Samples per oscillation", row=row, col=column)
    figure.update_yaxes(title="RMS difference", type="log", row=row, col=column)
