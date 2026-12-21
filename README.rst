PackLab
========

.. image:: https://raw.githubusercontent.com/MartinPdeS/PackLab/HEAD/docs/images/logo-light.svg#gh-light-mode-only
   :alt: PackLab logo
   :width: 100%

.. image:: https://raw.githubusercontent.com/MartinPdeS/PackLab/HEAD/docs/images/logo-dark.svg#gh-dark-mode-only
   :alt: PackLab logo
   :width: 100%

PackLab computes correlations and generates particle configurations for three-dimensional hard-sphere mixtures.

|mps-pypi| |mps-downloads| |mps-pypi-release|

|mps-conda| |mps-conda-downloads| |mps-conda-release|

Use the Percus–Yevick approximation to compute pair correlations and structure
factors for an equilibrium hard-sphere mixture. For explicit particle
positions, choose a sampling method that matches the physical process:

* Random sequential adsorption (RSA) deposits spheres without overlap.
  Accepted spheres stay in place, so the packing retains its deposition history.
* Metropolis Monte Carlo moves spheres at fixed volume and composition.
  Check equilibration and autocorrelation before using samples for equilibrium averages.

|mps-docs| |mps-python|

.. figure:: https://raw.githubusercontent.com/MartinPdeS/PackLab/HEAD/docs/images/readme_scattering_comparison.png

   At a vacuum wavelength of 532 nm and a particle volume fraction of 0.12,
   the Percus–Yevick correction lowers forward scattering by about 59%.
   The inset shows the percentage change relative to independent scattering
   at each angle. Both curves use a 60:40 number mixture of 75 nm and 125 nm
   radius spheres (particle index 1.59, medium index 1.33).

Installation
------------

Requires Python ``>=3.10``.

**PyPI**

.. code-block:: bash

   python -m pip install PackLab

**Conda · martinpdes channel**

.. code-block:: bash

   conda install -c martinpdes packlab

Compute pair correlations in a binary mixture
---------------------------------------------

Mix spheres of radius 75 nm and 140 nm in a 70:30 number ratio at a total
volume fraction of 0.25. The example uses an automatic wavenumber grid and
plots the pair correlation for each combination of species.

.. code-block:: python

   import plotly.graph_objects as go
   import numpy as np
   from PackLab import analytical, ureg


   # %%
   # Define and solve a binary equilibrium reference
   # ------------------------------------------------

   radii = np.array([75, 140]) * ureg.nanometer
   solver = analytical.PercusYevickSolver.from_composition(
       radii=radii,
       volume_fraction=0.25,
       number_fractions=[0.7, 0.3],
   )
   distances = np.linspace(0.0, 1.5, 300) * ureg.micrometer
   result = solver.compute(distances=distances)
   pair_correlations = result.pair_correlations


   # %%
   # Compare like- and unlike-species correlations
   # ----------------------------------------------

   figure = go.Figure()
   for i, j, label in ((0, 0, r"$g_{11}$"), (0, 1, r"$g_{12}$"), (1, 1, r"$g_{22}$")):
       figure.add_scatter(
           x=distances.to("micrometer").magnitude, y=pair_correlations[i, j], mode="lines", name=label
       )

   figure.update_layout(xaxis_title="separation $r$ ($\\mu$m)")
   figure.update_layout(yaxis_title="partial pair correlation $g_{ij}(r)$")
   figure.update_layout(title="Binary Percus--Yevick hard-sphere mixture")
   figure.show()

.. figure:: https://raw.githubusercontent.com/MartinPdeS/PackLab/HEAD/docs/images/readme_percus_yevick.png

   The three curves have different contact distances. Two small spheres touch
   at 150 nm, a mixed pair at 215 nm, and two large spheres at 280 nm.

`View the example source <https://github.com/MartinPdeS/PackLab/blob/HEAD/docs/examples/analytical/02_binary_mixture_pair_correlations.py>`__.

Documentation
-------------

Use the `PackLab documentation <https://martinpdes.github.io/PackLab/docs/latest/index.html>`__ to work through
examples and look up the inputs and return values of individual functions.

Optical scattering
------------------

Install the PyMieSim integration with ``python -m pip install "PackLab[scattering]"``
to combine single-particle amplitudes with mixture correlations. The
`scattering examples <https://martinpdes.github.io/PackLab/docs/latest/scattering.html>`_
show how to reproduce the comparison above and compute scattering cross sections.

Citation
--------

|mps-zenodo|

To cite PackLab, use DOI `10.5281/zenodo.20207570 <https://doi.org/10.5281/zenodo.20207570>`__.
Download the BibTeX citation from the linked Zenodo record.

Contributing
------------

|mps-ci| |mps-coverage|

For an editable source installation:

.. code-block:: bash

   git clone https://github.com/MartinPdeS/PackLab.git
   cd PackLab
   python -m pip install -e .

For development setup, tests, and pull requests, see the `contributing guide <https://github.com/MartinPdeS/PackLab/blob/HEAD/CONTRIBUTING.md>`__.

Contact
-------

For questions, contact `Martin Poinsinet de Sivry-Houle <mailto:martin.poinsinet.de.sivry@gmail.com?subject=PackLab>`__.

License
-------

PackLab is licensed under `MIT <https://github.com/MartinPdeS/PackLab/blob/HEAD/LICENSE>`__.

.. |mps-python| image:: https://img.shields.io/pypi/pyversions/packlab.svg?style=flat&labelColor=282D35&logoColor=white&label=Python&logo=python&color=505E70
   :height: 22px
   :alt: Supported Python versions
   :target: https://pypi.org/project/packlab/

.. |mps-pypi| image:: https://img.shields.io/pypi/v/packlab.svg?style=flat&labelColor=282D35&logoColor=white&label=PyPI&logo=pypi&color=23679C
   :width: 110px
   :height: 22px
   :alt: PyPI version
   :target: https://pypi.org/project/packlab/

.. |mps-downloads| image:: https://img.shields.io/badge/dynamic/xml?url=https%3A%2F%2Fpepy.tech%2Fbadge%2Fpacklab&query=%28%2F%2F%2A%5Blocal-name%28%29%3D%27text%27%5D%29%5Blast%28%29%5D%2Ftext%28%29&style=flat&labelColor=282D35&logoColor=white&label=Total+downloads&logo=simpleanalytics&color=23679C
   :width: 165px
   :height: 22px
   :alt: Total PyPI downloads
   :target: https://pepy.tech/projects/packlab

.. |mps-pypi-release| image:: https://img.shields.io/badge/dynamic/xml?url=https%3A%2F%2Fpypi.org%2Frss%2Fproject%2Fpacklab%2Freleases.xml&query=substring%28%2Frss%2Fchannel%2Fitem%5B1%5D%2FpubDate%2C+6%2C+11%29&style=flat&labelColor=282D35&logoColor=white&label=Released&logo=pypi&color=23679C
   :width: 167px
   :height: 22px
   :alt: Latest PyPI release date
   :target: https://pypi.org/project/packlab/#history

.. |mps-docs| image:: https://img.shields.io/github/actions/workflow/status/MartinPdeS/PackLab/deploy_documentation.yml?style=flat&labelColor=282D35&logoColor=white&label=Docs&logo=readthedocs
   :height: 22px
   :alt: Documentation
   :target: https://martinpdes.github.io/PackLab/docs/latest/index.html

.. |mps-ci| image:: https://img.shields.io/github/actions/workflow/status/MartinPdeS/PackLab/tests.yml?style=flat&labelColor=282D35&logoColor=white&label=Tests&logo=githubactions
   :height: 22px
   :alt: Tests
   :target: https://github.com/MartinPdeS/PackLab/actions/workflows/tests.yml

.. |mps-coverage| image:: https://img.shields.io/badge/dynamic/xml?url=https%3A%2F%2Fraw.githubusercontent.com%2FMartinPdeS%2FPackLab%2Fpython-coverage-comment-action-data%2Fbadge.svg&query=%28%2F%2F%2A%5Blocal-name%28%29%3D%27text%27%5D%29%5Blast%28%29%5D%2Ftext%28%29&style=flat&labelColor=282D35&logoColor=white&label=Coverage&logo=codecov&color=505E70
   :height: 22px
   :alt: Test coverage
   :target: https://htmlpreview.github.io/?https://github.com/MartinPdeS/PackLab/blob/python-coverage-comment-action-data/htmlcov/index.html

.. |mps-conda| image:: https://img.shields.io/conda/vn/martinpdes/packlab?style=flat&labelColor=282D35&logoColor=white&label=Conda&logo=anaconda&color=286A50
   :width: 110px
   :height: 22px
   :alt: Conda version
   :target: https://anaconda.org/martinpdes/packlab

.. |mps-conda-downloads| image:: https://img.shields.io/conda/dn/martinpdes/packlab?style=flat&labelColor=282D35&logoColor=white&label=Total+downloads&logo=simpleanalytics&color=286A50
   :width: 165px
   :height: 22px
   :alt: Total Conda downloads
   :target: https://anaconda.org/martinpdes/packlab

.. |mps-conda-release| image:: https://img.shields.io/badge/dynamic/xml?url=https%3A%2F%2Fanaconda.org%2Fmartinpdes%2Fpacklab%2Fbadges%2Flatest_release_date.svg&query=%28%2F%2F%2A%5Blocal-name%28%29%3D%27text%27%5D%29%5Blast%28%29%5D%2Ftext%28%29&style=flat&labelColor=282D35&logoColor=white&label=Released&logo=anaconda&color=286A50
   :width: 167px
   :height: 22px
   :alt: Latest Conda release date
   :target: https://anaconda.org/martinpdes/packlab

.. |mps-zenodo| image:: https://img.shields.io/badge/DOI-10.5281%2Fzenodo.20207570-282D35?style=flat&labelColor=282D35&logoColor=white&label=DOI&logo=zenodo&color=505E70
   :height: 22px
   :alt: Cite PackLab on Zenodo
   :target: https://doi.org/10.5281/zenodo.20207570
