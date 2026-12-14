"""Sphinx configuration for PackLab documentation."""

import os
import sys
from pathlib import Path

from martinpdes_docs import configure


package_name = "PackLab"
docs_source = Path(__file__).resolve().parent

sys.path.insert(0, str(docs_source))

# Validation examples use this root to locate manuscript reference data.
os.environ["PACKLAB_DOCS_ROOT"] = str(docs_source.parent)

globals().update(
    configure(
        project=package_name,
        package=package_name,
        version="auto",
        author="Martin Poinsinet de Sivry-Houle",
        repository=f"MartinPdeS/{package_name}",
        logo="../images/logo-light.svg",
        favicon="_static/packlab-favicon.ico",
        prefer_installed_package=True,
        gallery_default_thumb=str(docs_source / "_static" / "gallery-default.png"),
        gallery_options={"capture_repr": (), "image_scrapers": ("matplotlib", "gallery_plotly.scrape_figures")},
        logo_text="",
        logo_alt_text=f"{package_name} — Hard-sphere simulations",
        html_theme_options={"logo": {"image_dark": "../images/logo-dark.svg"}},
        html_css_files=["layout.css"],
        autodoc_default_options={
            "members": True,
            "member-order": "bysource",
        },
    )
)
