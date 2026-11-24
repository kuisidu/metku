"""Make the repository checkout win over any installed copy of metku.

The repository root also contains an (empty) ``__init__.py``; importing ``metku``
here first pins the real package, not the checkout directory itself.
"""

import sys

from _helpers import REPO_ROOT

if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

import metku  # noqa: E402

assert metku.__file__.startswith(str(REPO_ROOT / "metku")), metku.__file__
