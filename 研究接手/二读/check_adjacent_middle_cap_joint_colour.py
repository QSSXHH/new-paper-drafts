"""Exact joint-colour law for two adjacent intermediate cap exceptions."""

from collections import defaultdict
from fractions import Fraction as F
from functools import cmp_to_key
from itertools import product
from pathlib import Path
from runpy import run_path


here = Path(__file__).resolve().parent
single = run_path(str(here / "check_single_middle_cap_colour.py"), run_name="single_site")
separated = run_path(str(here / "check_separated_middle_cap_colours.py"), run_name="two_sites")
DefectTiles = single["DefectTiles"]
EventuallyPeriodic = single["EventuallyPeriodic"]
integer, plus, minus = (single[key] for key in ("integer", "plus", "minus"))
multiply, scale, floor = (single[key] for key in ("multiply", "scale", "floor"))
convolution = separated["convolution"]


def translate(rectangle, centre, reflected):
    if reflected:
        return tuple((minus(c, hi), minus(c, lo)) for (lo, hi), c in zip(rectangle, centre))
    return tuple((plus(c, lo), plus(c, hi)) for (lo, hi), c in zip(rectangle, centre))


def clip(first, second, key):
    result = tuple((max(lo1, lo2, key=key), min(hi1, hi2, key=key))
                   for (lo1, hi1), (lo2, hi2) in zip(first, second))
    if all(key(lo) < key(hi) for lo, hi in result):
        return result
    return None


def all_cells(tile, origin, reflected, limit, enclosure, key):
    for t0, t1 in product(range(-limit, limit + 1), repeat=2):
        if reflected:
            centre = tile.inverse_coordinates(minus(origin[0], integer(t0)),
                                              minus(origin[1], integer(t1)))
        else:
            centre = tile.inverse_coordinates(integer(t0), integer(t1))
        for cell in tile.rectangles:
            piece = clip(translate(cell, centre, reflected), enclosure, key)
            if piece is not None:
                yield piece, tile.correction(t0)


def joint_law(first, second, target, sheet_sum):
    assert first.a + 1 == second.a
    g, rad = first.g, first.alpha.rad
    assert second.q == first.alpha.caps[first.a] * first.q + first.qp
    assert second.qp == first.q
    key = cmp_to_key(first.compare)
    origin_first = first.point(target, sheet_sum)
    origin_second = second.point(target, sheet_sum)
    pieces = []
    for t0, t1 in first.translate:
        centre = first.inverse_coordinates(integer(t0), integer(t1))
        for cell in first.rectangles:
            pieces.append((translate(cell, centre, False), first.correction(t0), 0))
    enclosure = tuple(
        (min((piece[0][axis][0] for piece in pieces), key=key),
         max((piece[0][axis][1] for piece in pieces), key=key))
        for axis in (0, 1)
    )
    for tile, origin, reflected, limit in (
        (first, origin_first, True, 3 * g + 8),
        (second, origin_second, False, (first.alpha.caps[first.a] + 1) * (g + 3) + 3),
        (second, origin_second, True, (first.alpha.caps[first.a] + 1) * (g + 3) + g + 3),
    ):
        refined = []
        for cell, colour in all_cells(tile, origin, reflected, limit, enclosure, key):
            for current, a, b in pieces:
                crossed = clip(current, cell, key)
                if crossed is not None:
                    offset = (a, (b + colour) % g) if reflected else ((a + colour) % g, b)
                    refined.append((crossed, *offset))
        pieces = refined
    output = defaultdict(lambda: integer(0))
    for ((x0, x1), (y0, y1)), a, b in pieces:
        area = multiply(minus(x1, x0), minus(y1, y0), rad)
        output[a, b] = plus(output[a, b], scale(area, F(1, g**2)))
    assert sum(x[0] for x in output.values()) == 1
    assert sum(x[1] for x in output.values()) == 0
    return output


def display(correction, law, rad):
    rational, root = law[correction]
    return f"{rational} + ({root}) sqrt({rad})"


def main():
    alpha = EventuallyPeriodic((1, 2, 1, 1), (2,))
    target, g = 26, 2
    first, second = DefectTiles(alpha, 2, g), DefectTiles(alpha, 3, g)
    for first_n in range(1, target, g):
        sheets = tuple(floor(scale(alpha.value, n + 1), alpha.rad) % g
                       for n in (first_n, target - first_n))
        joint = joint_law(first, second, target, sum(sheets))
        independently = convolution(first.exact_colour_law(target, sum(sheets)),
                                    second.exact_colour_law(target, sum(sheets)), g, alpha.rad)
        if any(joint[colour] != independently[colour] for colour in first.translate):
            print(f"alpha=[0;1,2,1,1,overline 2], g={g}, N={target}, n={first_n}, sheets={sheets}")
            for colour in first.translate:
                print(f"{colour}: joint {display(colour, joint, alpha.rad)}")
                print(f"        independent {display(colour, independently, alpha.rad)}")
            print("Both exact distributions sum to one and differ.")
            return
    raise AssertionError("expected an explicit adjacent-defect counterexample")


if __name__ == "__main__":
    main()
