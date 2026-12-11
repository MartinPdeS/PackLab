# Contributing to PackLab

Thank you for helping improve PackLab. Bug reports, documentation corrections,
numerical validation cases, and focused code contributions are welcome.

## Before opening a change

For substantial features or changes to scientific conventions, open an issue
first so the scope and validation strategy can be discussed. Please describe
the physical model, expected behavior, units, and relevant references. Security
issues should not be reported publicly; contact the maintainer through the
email listed in `pyproject.toml`.

PackLab deliberately separates two kinds of workflow:

- `PackLab.monte_carlo` generates explicit RSA configurations and samples
  fixed-volume hard-sphere configurations with Metropolis Monte Carlo.
- `PackLab.analytical` evaluates the Percus--Yevick equilibrium reference.

Contributions must preserve this distinction. Comparisons should use matched
physical inputs and explain expected model differences.

## Development setup

PackLab requires Python 3.10 or newer, CMake, a C++20 compiler, pybind11, and
OpenMP. On macOS, install `libomp` if CMake cannot find OpenMP.

```bash
git clone https://github.com/MartinPdeS/PackLab.git
cd PackLab
make setup
make doctor
```

After pulling changes to the C++ sources or package dependencies, run
`make editable PYTHON=path/to/venv/bin/python` in the environment used for
testing. This rebuilds the native extensions and resolves the runtime dependencies.
Do not edit `PackLab/_version.py`; the shared release helper maintains it alongside explicit project metadata.

## Updating the README

Edit `readme.yml` to change the introduction, example selection, or figure caption.
The generator embeds the selected gallery script and reads package metadata
from `pyproject.toml`. From the repository root, run:

```bash
python -m pip install --upgrade --group readme
make readme PYTHON=python
make readme-check PYTHON=python
git diff -- README.rst
```

Commit the generated `README.rst` with its input changes. Both `make quality`
and CI run the read-only `make readme-check` target.

## Contribution expectations

- Add or update tests for behavior changes. Numerical features need an accuracy
  or convergence test, not only a smoke test.
- Test public Python APIs and use deterministic seeds for stochastic tests.
- Use `TypedUnit` for dimensioned public inputs and `wavenumber` for the public
  Fourier-space variable name.
- Add NumPy-style Python docstrings and useful pybind11 docstrings for native
  APIs. Keep gallery examples small enough to run during a documentation build.
- Update documentation when behavior, assumptions, limitations, or public APIs
  change. Do not commit generated documentation, build products, or caches.
- Keep pull requests focused and avoid unrelated formatting changes.

Run `make help` to see the supported workflows. Run the relevant focused test
first, followed by the full local check when changing native code or public
behavior:

```bash
python -m pytest tests/numerics/test_analytical.py
python -m pytest tests/physics/test_monte_carlo.py
python -m pytest tests/api/test_samplers.py
python -m pytest tests/api/test_scattering.py
make check
```

Documentation and the SoftwareX manuscript can be checked independently with:

```bash
make docs
make manuscript-check
```

`make reproduce-paper` regenerates the quantitative manuscript figures, checks
the stored independent validation data, and rebuilds the article. It is slower
than the normal pre-push workflow and is intended for changes affecting
scientific results or manuscript figures.

## Pull requests

Explain what changed, why it is needed, and how it was verified. Include the
platform and compiler for native-code changes, and report numerical assumptions
or known limitations. By submitting a contribution, you agree that it may be
distributed under PackLab's MIT License.

## Shared release versioning

Versions are explicit in `[project].version`; builds never derive versions from
Git. Install or update the release tool in the interpreter used by Make:

```sh
python -m pip install --upgrade martinpdes-maintenance
make release-check PYTHON=python
```

The `release` extra declares the same tool. The Makefile calls the installed module directly, and
`[tool.mps-maintenance]` declares the package's release files. Use
`python -m martinpdes_maintenance.cli tag vX.Y.Z --dry-run` to preview changes from a clean,
full checkout. The tool aligns configured metadata, commits, and creates an
annotated tag; it never pushes. Existing Makefile publishing shortcuts retain
their push behavior. Fetch remote tags first. With no release tags, `next` uses
the explicit project version as its starting point.
