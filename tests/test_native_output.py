from __future__ import annotations

import os

import pytest

from asrtm_dg.native_output import call_quietly_unless_failed


def _native_message(message: bytes, status: int) -> int:
    os.write(2, message)
    return status


def test_successful_native_warning_is_suppressed(capfd) -> None:
    status = call_quietly_unless_failed(lambda: _native_message(b"WARNING recovered\n", 0))
    captured = capfd.readouterr()
    assert status == 0
    assert captured.out == ""
    assert captured.err == ""


def test_failed_native_call_replays_diagnostic(capfd) -> None:
    status = call_quietly_unless_failed(lambda: _native_message(b"ERROR failed\n", -1))
    captured = capfd.readouterr()
    assert status == -1
    assert "ERROR failed" in captured.err


def test_exception_replays_diagnostic(capfd) -> None:
    def fail() -> int:
        os.write(2, b"ERROR exception\n")
        raise RuntimeError("native failure")

    with pytest.raises(RuntimeError, match="native failure"):
        call_quietly_unless_failed(fail)
    assert "ERROR exception" in capfd.readouterr().err
