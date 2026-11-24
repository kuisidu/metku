"""Second-generation Eurocodes (2022 and later editions) - SKELETON.

The package mirrors the layout of :mod:`metku.eurocodes.gen1`. Modules only
contain docstrings, ``IMPLEMENTED = False`` and stubs raising
``NotImplementedError``; no design rules are implemented yet. See
``metku/eurocodes/README.md`` for how to add a part.
"""

from metku.eurocodes.common.edition import EurocodeGen

EDITION = EurocodeGen.GEN2
