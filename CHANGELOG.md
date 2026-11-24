# Changelog

All notable changes to this project are documented here.
The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/).

## [Unreleased]

### Added

- `pyproject.toml` (hatchling) as the single packaging source; CI, CONTRIBUTING, CODE_OF_CONDUCT, PR template.

### Changed

- Minimum Python is now 3.12; core dependencies reduced to numpy, scipy, pandas, matplotlib, pydantic.
- Solver/legacy dependencies (deap, ortools, treelib, ...) moved to the `experimental` extra.

### Removed

- `setup.py`, `setup.cfg`, `requirements.txt`.

### Migration notes

- Install with `pip install metku`; use `pip install "metku[experimental]"` for optimization solvers.
