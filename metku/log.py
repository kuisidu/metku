"""Library logging setup.

metku follows library best practice: the ``metku`` logger gets a
``NullHandler`` and never configures handlers on its own. Applications opt in
with :func:`enable_logging`. ``print`` is never used.
"""

from __future__ import annotations

import logging

ROOT_LOGGER_NAME = "metku"

_root = logging.getLogger(ROOT_LOGGER_NAME)
if not any(isinstance(h, logging.NullHandler) for h in _root.handlers):
    _root.addHandler(logging.NullHandler())

DEFAULT_FORMAT = "%(asctime)s %(levelname)s %(name)s: %(message)s"


def get_logger(name: str | None = None) -> logging.Logger:
    """Return the ``metku`` logger or a child, e.g. ``get_logger(__name__)``."""
    if not name or name == ROOT_LOGGER_NAME:
        return _root
    if name.startswith(ROOT_LOGGER_NAME + "."):
        return logging.getLogger(name)
    return logging.getLogger(f"{ROOT_LOGGER_NAME}.{name}")


def enable_logging(
    level: int | str = logging.INFO,
    handler: logging.Handler | None = None,
    fmt: str = DEFAULT_FORMAT,
) -> logging.Handler:
    """Opt in to metku log output (stderr by default).

    Returns the installed handler so that callers can remove it with
    :func:`disable_logging`.
    """
    h = handler if handler is not None else logging.StreamHandler()
    if h.formatter is None:
        h.setFormatter(logging.Formatter(fmt))
    _root.addHandler(h)
    _root.setLevel(level)
    return h


def disable_logging(handler: logging.Handler) -> None:
    """Remove a handler installed by :func:`enable_logging`."""
    _root.removeHandler(handler)
    _root.setLevel(logging.NOTSET)
