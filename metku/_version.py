"""Single source of the metku version string for foundation modules.

Kept separate from ``metku/__init__.py`` so that foundation modules do not
need to import the (heavy) package root to read the version.
"""

__version__ = "1.0.0.dev0"
