"""Single source of the metku version string for base-layer modules.

Kept separate from ``metku/__init__.py`` so that base-layer modules do not
need to import the (heavy) package root to read the version.
"""

__version__ = "1.0.0.dev0"
