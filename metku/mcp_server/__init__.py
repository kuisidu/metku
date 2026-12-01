"""MCP server for metku (optional extra ``metku[mcp]``, console script ``metku-mcp``).

Importing this package does not need the MCP SDK; :func:`create_server` and :func:`main` do and
raise an ``ImportError`` naming the extra when the SDK is missing. The core library never imports
this package (import-linter contract and ``tests/mcp_server``).
"""

from __future__ import annotations

import sys
from collections.abc import Sequence
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from mcp.server.fastmcp import FastMCP

__all__ = ["create_server", "main"]

MISSING_EXTRA_MESSAGE = (
    'The metku MCP server needs the optional MCP SDK. Install it with: pip install "metku[mcp]"'
)


def _require_sdk() -> None:
    try:
        import mcp.server.fastmcp  # noqa: F401
    except ModuleNotFoundError as exc:
        if (exc.name or "").split(".")[0] == "mcp":
            raise ImportError(MISSING_EXTRA_MESSAGE) from exc
        raise


def create_server() -> FastMCP:
    """Build the FastMCP server with all metku tools registered (stateless tools)."""
    _require_sdk()
    from metku.mcp_server.server import build_server

    return build_server()


def main(argv: Sequence[str] | None = None) -> int:
    """Console entry point: ``metku-mcp [--transport stdio|sse|streamable-http]``."""
    import argparse

    parser = argparse.ArgumentParser(
        prog="metku-mcp", description="metku Model Context Protocol server (stdio by default)."
    )
    parser.add_argument(
        "--transport",
        choices=("stdio", "sse", "streamable-http"),
        default="stdio",
        help="MCP transport (default: stdio).",
    )
    parser.add_argument("--host", default="127.0.0.1", help="host for http transports")
    parser.add_argument("--port", type=int, default=8000, help="port for http transports")
    args = parser.parse_args(argv)
    try:
        server = create_server()
    except ImportError as exc:
        print(exc, file=sys.stderr)
        return 2
    server.settings.host = args.host
    server.settings.port = args.port
    server.run(transport=args.transport)
    return 0
