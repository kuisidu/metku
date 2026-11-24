# metku

**metku** is a Python backend library for the analysis, Eurocode design and optimization of
**steel structures** (frames and trusses), with **timber** members as a secondary material.

It has no GUI, web or command-line front end. It is meant to be used from Python scripts and
notebooks.

## Who is it for?

Structural engineers who are comfortable writing Python scripts or Jupyter notebooks and want
transparent, scriptable, reproducible calculations instead of a black box.

## What it will do

- Build and analyse 2D/3D frame and truss models (finite element analysis).
- Check members to the Eurocodes, with explicit code editions (`gen1`, `gen2`) and national annex
  (Finland for 1.0). Checks return traceable calculation records.
- Provide a connection-design toolbox of building-block resistances, plus a few standard-guided joints.
- Optimize structures (sections, geometry) with a generic optimization core.

## Status

!!! warning "Pre-1.0"
    metku is being refactored towards **v1.0.0**. There are no public releases before 1.0.0, the API
    is unstable, and several pages in this documentation are placeholders marked **Planned**.
    See [Migration to 1.0](migration.md) for known breaking changes.

Before using any result, read the [Disclaimer](disclaimer.md).

## Where to go next

- [Concepts](concepts/architecture.md) – architecture, Eurocode editions, units, verification.
- [Tutorials](tutorials/index.md) – planned walkthroughs.
- [API reference](reference/index.md) – generated from docstrings, for modules that exist today.
- Legacy notebooks (Finnish, pre-refactoring, may not run on the new API):
  [`doc/`](https://github.com/kuisidu/metku/tree/master/doc).
