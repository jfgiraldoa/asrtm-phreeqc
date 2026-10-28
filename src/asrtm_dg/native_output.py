"""Control noisy native-library output without hiding actual failures.

Provenance: copied unchanged from asrtm-phreeqc-public @ a152b91, src/asrtm_phreeqc/native_output.py.
"""

from __future__ import annotations

import os
import sys
import tempfile
from collections.abc import Callable
from typing import TypeVar

T = TypeVar("T")


def call_quietly_unless_failed(operation: Callable[[], T]) -> T:
    """Capture C/C++ stdout/stderr and replay it only when the call fails.

    PHREEQC may print every internal convergence fallback even when ``RunCells``
    ultimately succeeds.  A negative integer status or a Python exception is
    considered a real failure and preserves the complete captured diagnostic.
    """

    sys.stdout.flush()
    sys.stderr.flush()
    saved_stdout = os.dup(1)
    saved_stderr = os.dup(2)
    result: T
    caught: BaseException | None = None
    with tempfile.TemporaryFile(mode="w+b") as capture:
        try:
            os.dup2(capture.fileno(), 1)
            os.dup2(capture.fileno(), 2)
            try:
                result = operation()
            except BaseException as exc:  # replay before propagating native failures
                caught = exc
        finally:
            os.dup2(saved_stdout, 1)
            os.dup2(saved_stderr, 2)
            os.close(saved_stdout)
            os.close(saved_stderr)
        capture.seek(0)
        diagnostic = capture.read().decode("utf-8", errors="replace")

    failed_status = (
        caught is None
        and isinstance(result, int)
        and not isinstance(result, bool)
        and result < 0
    )
    if caught is not None or failed_status:
        if diagnostic:
            sys.stderr.write(diagnostic)
            sys.stderr.flush()
    if caught is not None:
        raise caught
    return result
