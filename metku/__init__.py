
"""metku - structural analysis, design and optimization.

The package root is lightweight: subpackages are imported lazily on first
attribute access, so ``import metku.units`` does not pull in FEM, Eurocode or
framework code.
"""

import importlib

from metku._version import __version__

__author__ = "Kristo Mela and Jaakko Huusko"

_LAZY_SUBPACKAGES = frozenset({"framefem", "eurocodes", "sections", "structures"})


def __getattr__(name):
    if name in _LAZY_SUBPACKAGES:
        return importlib.import_module(f"metku.{name}")
    raise AttributeError(f"module 'metku' has no attribute {name!r}")


def __dir__():
    return sorted([*globals(), *_LAZY_SUBPACKAGES])