"""Bootstrap and guard fixtures for the materials/sections/eurocodes tests.

The core domain packages have a known import order (see tests/characterization/conftest.py).
The autouse fixture restores the design-code registry so provider-swap tests cannot leak.
"""

import pytest

import metku.eurocodes.gen1.en1993  # noqa: F401
import metku.materials  # noqa: F401
import metku.sections  # noqa: F401
import metku.structures  # noqa: F401
from metku.sections import design_codes


@pytest.fixture(autouse=True)
def _restore_design_codes():
    saved = dict(design_codes._providers)
    yield
    design_codes._providers.clear()
    design_codes._providers.update(saved)
