"""Replay the one-sided four-terminal-cap geometry at all real centres."""

from fractions import Fraction
from itertools import product
from pathlib import Path
from random import Random
from runpy import run_path


CONTINUANTS = run_path(str(
    Path(__file__).with_name("chen_terminal_word_colour_classification_check.py")
))["continuants"]


def missed_length(core, allowed):
    """Use the exact changes of slope in the translated interval overlaps."""
    pieces = list(product(core, allowed))
    endpoints = {
        x + y
        for (lo, hi), (left, right) in pieces
        for x in (lo, hi)
        for y in (left, right)
    }
    width = sum(hi - lo for lo, hi in core)
    return min(
        width - sum(max(0, min(shift - lo, right) - max(shift - hi, left))
                    for (lo, hi), (left, right) in pieces)
        for shift in endpoints
    )


def witness(prefix):
    caps = tuple(prefix) + (1, 1, 1, 1)
    q, _ = CONTINUANTS(caps)
    t = len(caps) - 1
    scale = q[t]
    u, w, s, v = q[t - 1], q[t - 2], q[t - 3], q[t - 4]
    h = scale - u
    assert h == w and u == w + s and w == s + v
    core = ((0, h), (u, scale - s))
    allowed = (*core, (scale - v, scale))
    lower_width = min(h, u - h, w - s, s - v, h - v)
    assert lower_width > 0
    missed = missed_length(core, allowed)
    assert missed >= Fraction(lower_width, 8), (caps, missed, lower_width)
    return Fraction(missed, scale)


def main():
    random = Random(20261202)
    bounds = []
    for ceiling, length, _ in product((2, 3, 5, 8, 16), (3, 4, 7, 19, 55), range(12)):
        prefix = tuple(random.randrange(1, ceiling + 1) for _ in range(length))
        bounds.append(witness(prefix))
    print(f"{len(bounds)} exact all-centre one-sided strip comparisons.")
    print(f"Least missed horizontal length in the replay: {min(bounds)}.")


if __name__ == "__main__":
    main()
