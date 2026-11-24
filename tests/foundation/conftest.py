"""Bootstrap for foundation-layer tests.

The foundation packages have circular imports (materials.steel_data <-> eurocodes.gen1.en1993,
structures.timber.timber_member <-> frame2d), so a submodule imported first in a fresh
interpreter can fail. Importing the packages below in this order is the known-good
sequence. The fresh-interpreter behaviour is pinned separately in test_imports.py.
"""
import os
import sys

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
if ROOT not in sys.path:
    sys.path.insert(0, ROOT)

import metku.eurocodes.gen1.en1993  # noqa: E402,F401
import metku.materials  # noqa: E402,F401
import metku.sections  # noqa: E402,F401
import metku.structures  # noqa: E402,F401
import metku.frame2d  # noqa: E402,F401  (must precede structures.timber.timber_member)
