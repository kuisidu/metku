"""``python -m metku.mcp_server`` is the same as the ``metku-mcp`` console script."""

import sys

from metku.mcp_server import main

sys.exit(main())
