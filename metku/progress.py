"""Progress reporting: callback protocol, simple reporter and ETA helper."""

from __future__ import annotations

import time
from collections.abc import Callable
from dataclasses import dataclass
from typing import Protocol

from metku.log import get_logger

logger = get_logger(__name__)


@dataclass(frozen=True, slots=True)
class ProgressEvent:
    """Snapshot of a running task passed to progress callbacks."""

    task: str
    completed: float
    total: float | None
    elapsed: float
    eta: float | None = None
    message: str = ""
    done: bool = False

    @property
    def fraction(self) -> float | None:
        if not self.total:
            return None
        return min(1.0, self.completed / self.total)


class ProgressCallback(Protocol):
    """Anything callable with a :class:`ProgressEvent`."""

    def __call__(self, event: ProgressEvent, /) -> None: ...


def estimate_eta(elapsed: float, completed: float, total: float | None) -> float | None:
    """Linear ETA in seconds, or ``None`` if it cannot be estimated yet."""
    if total is None or completed <= 0 or elapsed < 0:
        return None
    if completed >= total:
        return 0.0
    return elapsed * (total - completed) / completed


def format_duration(seconds: float | None) -> str:
    """Format seconds as ``1h02m03s`` / ``2m05s`` / ``7s``; ``?`` if unknown."""
    if seconds is None:
        return "?"
    s = int(round(seconds))
    h, rem = divmod(s, 3600)
    m, sec = divmod(rem, 60)
    if h:
        return f"{h}h{m:02d}m{sec:02d}s"
    if m:
        return f"{m}m{sec:02d}s"
    return f"{sec}s"


class ProgressReporter:
    """Tracks one task and forwards events to an optional callback and log.

    >>> events = []
    >>> r = ProgressReporter("check", total=2, callback=events.append)
    >>> r.advance(); r.advance(); r.finish()
    >>> events[-1].done
    True
    """

    def __init__(
        self,
        task: str,
        total: float | None = None,
        callback: Callable[[ProgressEvent], None] | None = None,
        clock: Callable[[], float] = time.perf_counter,
    ) -> None:
        self.task = task
        self.total = total
        self.completed = 0.0
        self._callback = callback
        self._clock = clock
        self._start = clock()

    def _emit(self, message: str, done: bool) -> ProgressEvent:
        elapsed = self._clock() - self._start
        event = ProgressEvent(
            task=self.task,
            completed=self.completed,
            total=self.total,
            elapsed=elapsed,
            eta=estimate_eta(elapsed, self.completed, self.total),
            message=message,
            done=done,
        )
        logger.debug(
            "%s: %s/%s %s (eta %s)",
            self.task,
            self.completed,
            self.total,
            message,
            format_duration(event.eta),
        )
        if self._callback is not None:
            self._callback(event)
        return event

    def advance(self, step: float = 1.0, message: str = "") -> ProgressEvent:
        self.completed += step
        return self._emit(message, done=False)

    def finish(self, message: str = "") -> ProgressEvent:
        if self.total is not None:
            self.completed = self.total
        return self._emit(message, done=True)
