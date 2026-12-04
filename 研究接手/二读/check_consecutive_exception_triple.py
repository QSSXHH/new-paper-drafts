"""Exact shared-torus overlays and lock tests for consecutive exceptional triples."""

from collections import Counter, defaultdict
from fractions import Fraction
from functools import cmp_to_key
from itertools import product
from math import gcd
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
GEOMETRY = run_path(str(HERE / "check_single_middle_cap_colour.py"))
OVERLAY = run_path(str(HERE / "check_adjacent_middle_cap_joint_colour.py"))
DefectTiles = GEOMETRY["DefectTiles"]
EventuallyPeriodic = GEOMETRY["EventuallyPeriodic"]
integer, plus, minus, scale = (GEOMETRY[key] for key in ("integer", "plus", "minus", "scale"))
multiply, floor = GEOMETRY["multiply"], GEOMETRY["floor"]
translate, clip = OVERLAY["translate"], OVERLAY["clip"]


def check_probability(law, tile):
    assert sum(value[0] for value in law.values()) == 1
    assert sum(value[1] for value in law.values()) == 0
    assert all(tile.compare(value, integer(0)) >= 0 for value in law.values())


def affine(tile, x, y):
    return tuple(plus(multiply(error, x, tile.alpha.rad), scale(y, denomin))
                 for error, denomin in ((tile.eq, tile.q), (tile.ep, tile.qp)))


def lattice_ranges(tile, enclosure, origin, reflected):
    key = cmp_to_key(tile.compare)
    corners = [affine(tile, x, y) for x, y in product(*enclosure)]
    if reflected:
        corners = [tuple(minus(a, b) for a, b in zip(origin, point)) for point in corners]
    for axis in (0, 1):
        coordinates = [point[axis] for point in corners]
        lo = floor(min(coordinates, key=key), tile.alpha.rad)
        hi = floor(max(coordinates, key=key), tile.alpha.rad)
        # For either coordinate the zero tile is contained in (-3,3).
        yield range(lo - 3, hi + 4)


def original_overlay(tiles, target, sheet_sum):
    first = tiles[0]
    key = cmp_to_key(first.compare)
    pieces = []
    for sheet in first.translate:
        shift = first.inverse_coordinates(*map(integer, sheet))
        for rectangle in first.rectangles:
            pieces.append((translate(rectangle, shift, False), first.correction(sheet[0]), 0))
    enclosure = tuple(
        (min((rect[i][0] for rect, _, _ in pieces), key=key),
         max((rect[i][1] for rect, _, _ in pieces), key=key)) for i in (0, 1)
    )
    for index, tile in enumerate(tiles):
        origin = tile.point(target, sheet_sum)
        for reflected in ((True,) if index == 0 else (False, True)):
            new_pieces = []
            for sheet in product(*lattice_ranges(tile, enclosure, origin, reflected)):
                if reflected:
                    coords = tuple(minus(o, integer(t)) for o, t in zip(origin, sheet))
                else:
                    coords = tuple(map(integer, sheet))
                shift = tile.inverse_coordinates(*coords)
                for rectangle in tile.rectangles:
                    cell = clip(translate(rectangle, shift, reflected), enclosure, key)
                    if cell is None:
                        continue
                    colour = tile.correction(sheet[0])
                    for current, left, right in pieces:
                        crossed = clip(cell, current, key)
                        if crossed is not None:
                            if reflected:
                                new_pieces.append((crossed, left, (right + colour) % tile.g))
                            else:
                                new_pieces.append((crossed, (left + colour) % tile.g, right))
            pieces = new_pieces
    output = defaultdict(lambda: integer(0))
    for ((x0, x1), (y0, y1)), left, right in pieces:
        area = multiply(minus(x1, x0), minus(y1, y0), first.alpha.rad)
        output[left, right] = plus(output[left, right], scale(area, Fraction(1, first.g**2)))
    check_probability(output, first)
    return output


def digit_rectangles(tile, cap):
    for digit in range(cap + 1):
        lo = digit * tile.qp - Fraction(1, 2)
        hi = min((digit + 1) * tile.qp, tile.q) - Fraction(1, 2)
        yield (integer(lo), integer(hi)), tile.rectangles[int(digit > 0)][1]


def deep_overlay(tile, caps, target, sheet_sum):
    a, b, c = caps
    row = -a - c, b * (a + 1)
    branches = tuple(digit_rectangles(tile, b))
    reflection = tile.point(target, sheet_sum)
    by_sum = {}
    for shift in tile.translate:
        overlaps = defaultdict(lambda: integer(0))
        for i, j in tile.offsets:
            coordinates = tile.inverse_coordinates(
                plus(reflection[0], integer(tile.g * i - shift[0])),
                plus(reflection[1], integer(tile.g * j - shift[1])),
            )
            for (d, first), (e, second) in product(enumerate(branches), repeat=2):
                wx = tile.overlap_width(first[0], second[0], coordinates[0])
                if wx == integer(0):
                    continue
                wy = tile.overlap_width(first[1], second[1], coordinates[1])
                if wy != integer(0):
                    overlaps[d, e] = plus(overlaps[d, e], multiply(wx, wy, tile.alpha.rad))
        by_sum[shift] = overlaps
    output = defaultdict(lambda: integer(0))
    for left, right in product(tile.translate, repeat=2):
        shift_sum = tuple((x + y) % tile.g for x, y in zip(left, right))
        left_offset = tile.det * sum(coef * x for coef, x in zip(row, left))
        right_offset = tile.det * sum(coef * x for coef, x in zip(row, right))
        for (d, e), area in by_sum[shift_sum].items():
            pair = (left_offset - a * d) % tile.g, (right_offset - a * e) % tile.g
            output[pair] = plus(output[pair], scale(area, Fraction(1, tile.g**2)))
    check_probability(output, tile)
    return output


def overlay_case(caps, g, target, n, counts):
    a = 2
    alpha = EventuallyPeriodic((2, 1, *caps, 2), (2,))
    tiles = tuple(DefectTiles(alpha, a + index, g) for index in range(3))
    assert target % 2 == 0 and gcd(n * (target - n), g) == 1
    sheet_sum = sum(floor(scale(alpha.value, x + 1), alpha.rad) % g for x in (n, target - n))
    original = original_overlay(tiles, target, sheet_sum)
    deep = deep_overlay(tiles[-1], caps, target, sheet_sum)
    for colour in tiles[-1].translate:
        assert original[colour] == deep[colour], (caps, g, colour)
        counts["exact_common_torus_law_entries"] += 1
    if g == 2 and caps[1] == 1:
        at_centre = deep_overlay(tiles[-1], caps, -tiles[-1].q - 1, sheet_sum)
        assert at_centre[0, 1] == at_centre[1, 0] == integer(0)
        assert tiles[-1].compare(at_centre[0, 0], integer(Fraction(1, 2))) > 0
        assert tiles[-1].compare(at_centre[1, 1], integer(0)) > 0
    print(f"Exact direct/deep overlay: caps={caps}, g={g}, N={target}, sheet sum={sheet_sum}.")


def strata(cuts):
    ordered = sorted(cuts)
    yield from ((edge, True) for edge in ordered)
    yield from (((lo + hi) / 2, False) for lo, hi in zip(ordered, ordered[1:]))


def all_target_strata(caps, g, preceding_ratio, error_ratio, counts):
    """Decide all compatible characters on every centre stratum of a rational tile."""
    a, b, c = caps
    row = -a - c, b * (a + 1)
    u = 1 / (b + preceding_ratio)
    r = error_ratio / (1 + u * error_ratio)
    d0, d1 = 1 + (1 - u) * r, 1 - u * r
    rectangles = tuple((i * u, min((i + 1) * u, 1), d0 if i == 0 else d1)
                       for i in range(b + 1))
    x_cuts, y_cuts = {Fraction(0), Fraction(1)}, {Fraction(0), d0}
    supports = []
    for i, j in product(range(-7, 8), repeat=2):
        shift_x, shift_y = i * u - j, i * d1 + j * r
        for (d, first), (e, second) in product(enumerate(rectangles), repeat=2):
            x0, x1 = shift_x + first[0] + second[0], shift_x + first[1] + second[1]
            y0, y1 = shift_y, shift_y + first[2] + second[2]
            # Strict support widths. Target representatives lie in [0,1] x [0,d0].
            if x0 < 1 and x1 > 0 and y0 < d0 and y1 > 0:
                colour = -a * d, row[0] * i + row[1] * j - a * e
                supports.append((x0, x1, y0, y1, colour))
                x_cuts.update(x for x in (x0, x1) if 0 < x < 1)
                y_cuts.update(y for y in (y0, y1) if 0 < y < d0)
    characters = tuple((h, k) for h, k in product(range(g), repeat=2)
                       if (h or k) and all((h - k) * coef % g == 0 for coef in row))
    deterministic = 0
    for (x, side_x), (y, side_y) in product(strata(x_cuts), strata(y_cuts)):
        colours = [(left, right) for x0, x1, y0, y1, (left, right) in supports
                   if x0 < x < x1 and y0 < y < y1]
        assert colours, (caps, preceding_ratio, error_ratio, x, y)
        for h, k in characters:
            phases = {(h * left + k * right) % g for left, right in colours}
            if len(phases) == 1:
                assert g == 2 and b == 1 and (h, k) == (1, 1)
                assert phases == {0} and side_x and side_y
                horizontal = r * (x - u) + y - d0
                vertical = u * horizontal - (x - u)
                assert horizontal.denominator == vertical.denominator == 1
                deterministic += 1
            counts["exact_target_character_strata"] += 1
        counts["exact_target_strata"] += 1
    assert (deterministic > 0) == (g == 2 and b == 1)
    counts["exact_rational_tiles"] += 1


def torus_norm(tile, value):
    value = tile.mod(value, 1)
    return value if tile.compare(value, integer(Fraction(1, 2))) <= 0 else minus(integer(1), value)


def synchronize(gap, counts):
    caps = [2] * 24
    positions = []
    continuants = GEOMETRY["geo"]["continuants"]
    for _ in range(3):
        if continuants(caps)[0][-2] % 2 == 0:
            caps.append(2)
        positions.append(len(caps) + 2)
        caps.extend((1, 1, 1))
        caps.extend([2] * gap)
    caps.extend([2] * 24)
    alpha = EventuallyPeriodic(caps, (2,), len(caps) + 2)
    top = len(caps) - 1
    shifts = [alpha.q[b] for b in positions]
    assert all(shift % 2 == 1 for shift in shifts)
    target = 2 * alpha.q[top] - 1 - sum(shifts)
    assert target % 2 == 0 and alpha.q[top] < target < alpha.q[top + 1]
    total_odd = integer(0)
    bound = integer(Fraction(1, 2**(gap - 2)))
    for b in positions:
        tile = DefectTiles(alpha, b, 2)
        for q in (tile.q, tile.qp):
            distance = torus_norm(tile, scale(alpha.value, (target + tile.q + 1) * q))
            assert tile.compare(distance, bound) < 0
        law = deep_overlay(tile, (1, 1, 1), target, 0)
        total_odd = plus(total_odd, plus(law[0, 1], law[1, 0]))
        counts["synchronized_real_triples"] += 1
    assert tile.compare(total_odd, bound) < 0
    print(f"Exact even-target synchronization, gaps >= {gap}: total odd-sum mass < 2^(-{gap - 2}).")


def main():
    counts = Counter()
    overlay_case((1, 1, 1), 2, 26, 1, counts)
    overlay_case((1, 3, 1), 2, 88, 9, counts)
    overlay_case((2, 1, 2), 3, 188, 7, counts)
    overlay_case((2, 3, 1), 4, 234, 31, counts)
    overlay_case((1, 5, 1), 4, 234, 31, counts)
    overlay_case((2, 4, 2), 6, 122, 13, counts)
    for cap, preceding_ratio, error_ratio in product(
        (1, 3, 5), (Fraction(1, 4), Fraction(2, 3)), (Fraction(1, 3), Fraction(3, 4))
    ):
        all_target_strata((1, cap, 1), 2, preceding_ratio, error_ratio, counts)
    for g in (3, 4, 6):
        all_target_strata((1, g + 1, 1), g, Fraction(2, 3), Fraction(3, 4), counts)
    synchronize(8, counts)
    synchronize(12, counts)
    for label, count in sorted(counts.items()):
        print(f"{label} = {count}")


if __name__ == "__main__":
    main()
