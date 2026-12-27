"""Check exact contradiction tapes and shifted integer split conventions."""

import struct
import sys

import pytest


@pytest.fixture
def validator(monkeypatch):
    for folder in ("", "r17c", "r25", "r26", "r29", "r31b", "r34", "r34a", "r41a"):
        monkeypatch.syspath_prepend("experiments/" + folder)
    # Several standalone experiments use independent modules named "proof".
    previous = {
        name: sys.modules.pop(name, None) for name in ("proof", "geometry", "prepare", "box")
    }
    try:
        from check41 import validate

        yield validate
    finally:
        for key, value in previous.items():
            sys.modules.pop(key, None)
            if value is not None:
                sys.modules[key] = value


@pytest.mark.parametrize("width", [7, 14])
def test_split_encoding(validator, width):
    # The system forces x=1/2. The left interval violates the second
    # inequality and the right interval violates the first.
    a, b = [[2], [-2]], [1, -1]
    left = struct.pack("<Bii", 255, 0, 1)
    right = struct.pack("<Bii", 255, 1, 0)
    tape = bytes([0, width]) + left + right
    assert validator(tape, a, b, [width]) == 3
    for wrong in [
        tape + b"\0",
        bytes([0, width - 1]) + left + right,
        bytes([0, width]) + right + left,
    ]:
        with pytest.raises(AssertionError):
            validator(wrong, a, b, [width])


def test_invalid_dual(validator):
    for weight in (-1, 0):
        with pytest.raises(AssertionError):
            validator(struct.pack("<Bi", 255, weight), [[0]], [-1], [7])
    assert validator(struct.pack("<Bi", 255, 1), [[1]], [-8], [7]) == 1
    with pytest.raises(AssertionError):
        validator(struct.pack("<Bi", 255, 1), [[1]], [-7], [7])
