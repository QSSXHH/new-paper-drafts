"""Check adjacent-pair collapse, reflection centres and simultaneous near lock."""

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


def affine(tile, x, y):
    product_field = GEOMETRY["multiply"]
    return tuple(plus(product_field(error, x, tile.alpha.rad), scale(y, q))
                 for error, q in ((tile.eq, tile.q), (tile.ep, tile.qp)))


def check_child_partition(first, second, counts):
    cap = first.alpha.caps[first.a]
    for flag, (horizontal, vertical) in enumerate(first.rectangles):
        intervals = []
        for digit in range(cap - flag + 1):
            child = second.rectangles[int(digit > 0)]
            interval = tuple(plus(endpoint, scale(first.eq, digit)) for endpoint in child[1])
            intervals.append(interval)
            for ratio in (Fraction(1, 3), Fraction(2, 3)):
                x = plus(horizontal[0], scale(minus(horizontal[1], horizontal[0]), ratio))
                y = plus(interval[0], scale(minus(interval[1], interval[0]), 1 - ratio))
                x_child = plus(x, integer(digit * first.q))
                y_child = minus(y, scale(first.eq, digit))
                assert first.interior((x, y), (horizontal, vertical))
                assert second.interior((x_child, y_child), child)
                old = affine(first, x, y)
                new = affine(second, x_child, y_child)
                for sheet0, sheet1 in first.translate:
                    z0, z1 = plus(old[0], integer(sheet0)), plus(old[1], integer(sheet1))
                    lifted = (minus(plus(scale(z0, cap), z1), new[0]), minus(z0, new[1]))
                    expected = (cap * sheet0 + sheet1 + first.det * digit, sheet0)
                    assert lifted == tuple(map(integer, expected))
                    counts["continuous_child_sheet_matches"] += 1
        key = cmp_to_key(first.compare)
        intervals.sort(key=lambda interval: key(interval[0]))
        assert intervals[0][0] == vertical[0] and intervals[-1][1] == vertical[1]
        assert all(left[1] == right[0] for left, right in zip(intervals, intervals[1:]))
        counts["exact_parent_vertical_partitions"] += 1


def correction_row(first, second):
    return (second.alpha.caps[second.a] * (-1)**(second.a - 1),
            first.alpha.caps[first.a] * (-1)**(first.a - 1))


def sum_areas(tile, target, sheet_sum):
    areas = {shift: tile.overlap(target, sheet_sum, shift) for shift in tile.translate}
    total = integer(0)
    for area in areas.values():
        assert tile.compare(area, integer(0)) >= 0
        total = plus(total, area)
    assert total == integer(1)
    return areas


def collapsed_law(tile, row, areas):
    colour = {shift: (row[0] * shift[0] + row[1] * shift[1]) % tile.g
              for shift in tile.translate}
    output = defaultdict(lambda: integer(0))
    for first, second in product(tile.translate, repeat=2):
        pair = colour[first], colour[second]
        combined = tuple((x + y) % tile.g for x, y in zip(first, second))
        output[pair] = plus(output[pair], scale(areas[combined], Fraction(1, tile.g**2)))
    return output


def normalized_reflection(tile, target):
    s = tile.det
    error, prev_error = scale(tile.eq, s), scale(tile.ep, -s)
    u = Fraction(tile.qp, tile.q)
    r = scale(error, tile.q)
    shift = (plus(r, scale(error, Fraction(1, 2))),
             minus(scale(r, u), scale(prev_error, Fraction(1, 2))))
    return tuple(plus(scale(x, s), scale(d, 2)) for x, d in zip(tile.point(target, 0), shift))


def check_centres(tile, counts):
    """Use the full overlap table in the real quadratic field for every character."""
    u = Fraction(tile.qp, tile.q)
    r = scale(tile.eq, tile.det * tile.q)
    d0 = plus(integer(1), scale(r, 1 - u))
    shifts = (tile.q, tile.qp, tile.q + tile.qp)
    first_coordinates = (r, plus(d0, r), d0)
    for case, (shift, first_coordinate) in enumerate(zip(shifts, first_coordinates)):
        expected = first_coordinate, scale(first_coordinate, u)
        reflected = normalized_reflection(tile, -shift - 1)
        assert all(tile.mod(minus(x, y), 1) == integer(0) for x, y in zip(reflected, expected))
        areas = sum_areas(tile, -shift - 1, 0)
        positive_sheets = [sheet for sheet, area in areas.items() if area != integer(0)]
        for tau0, tau1 in tile.translate:
            if (tau0, tau1) == (0, 0):
                continue
            residues = {(tau0 * first + tau1 * second) % tile.g for first, second in positive_sheets}
            predicted = (tau1 == 0, tau0 == 0, (tau0 + tau1) % tile.g == 0)[case]
            assert (len(residues) == 1) == predicted, (tile.g, case, tau0, tau1, residues)
            counts["exact_centre_character_tests"] += 1
            counts["deterministic_character_tests"] += predicted


def compare_laws(prefix, a, g, target, n, counts):
    assert target % 2 == 0 and gcd(n * (target - n), g) == 1
    alpha = EventuallyPeriodic(prefix, (2,))
    first, second = DefectTiles(alpha, a, g), DefectTiles(alpha, a + 1, g)
    sheet_sum = sum(GEOMETRY["floor"](scale(alpha.value, value + 1), alpha.rad) % g
                    for value in (n, target - n))
    check_child_partition(first, second, counts)
    check_centres(second, counts)
    row = correction_row(first, second)
    expanded = OVERLAY["joint_law"](first, second, target, sheet_sum)
    areas = sum_areas(second, target, sheet_sum)
    collapsed = collapsed_law(second, row, areas)
    divisor = gcd(g, *row)
    colours = range(0, g, divisor)
    for x, y in second.translate:
        assert expanded[x, y] == collapsed[x, y]
        assert collapsed[x, y] == collapsed[(x + divisor) % g, (y - divisor) % g]
        if x not in colours or y not in colours:
            assert collapsed[x, y] == integer(0)
        counts["exact_shared_haar_entries"] += 1
    for x in colours:
        for leg in (0, 1):
            marginal = integer(0)
            for y in colours:
                marginal = plus(marginal, collapsed[(x, y) if leg == 0 else (y, x)])
            assert marginal == integer(Fraction(divisor, g))
    if prefix == (1, 2, 1, 1):
        assert alpha.rad == 8
        assert collapsed[0, 0] == (Fraction(-37, 46), Fraction(17, 46))
        print("Old g=2 overlay at N=26: beta(0,0)=(-37+34*sqrt(2))/46.")
    print(f"Exact common-torus overlay checked: g={g}, caps={prefix[a:a+2]}, N={target}, sheets sum={sheet_sum}.")


def norm(tile, value):
    value = tile.mod(value, 1)
    return value if tile.compare(value, integer(Fraction(1, 2))) <= 0 else minus(integer(1), value)


def synchronize(gap, counts):
    caps = [2] * 24
    positions = []
    continuants = GEOMETRY["geo"]["continuants"]
    for _ in range(3):
        if continuants(caps)[0][-2] % 2 == 0:
            caps.append(2)
        positions.append(len(caps) + 1)
        caps.extend((1, 1))
        caps.extend([2] * gap)
    caps.extend([2] * 24)
    alpha = EventuallyPeriodic(caps, (2,), len(caps) + 2)
    last = len(caps) - 1
    pair_shifts = [alpha.q[b] + alpha.q[b - 1] for b in positions]
    assert all(shift % 2 == 1 for shift in pair_shifts)
    target = 2 * alpha.q[last] - 1 - sum(pair_shifts)
    assert target % 2 == 0 and alpha.q[last] < target < alpha.q[last + 1]
    max_distance = integer(0)
    total_minority = integer(0)
    for b, shift in zip(positions, pair_shifts):
        first, second = DefectTiles(alpha, b - 1, 2), DefectTiles(alpha, b, 2)
        for q in (second.q, second.qp):
            exact_distance = norm(second, scale(alpha.value, (target + shift + 1) * q))
            if second.compare(exact_distance, max_distance) > 0:
                max_distance = exact_distance
        law = collapsed_law(second, correction_row(first, second), sum_areas(second, target, 0))
        masses = plus(law[0, 0], law[1, 1]), plus(law[0, 1], law[1, 0])
        total_minority = plus(total_minority, min(masses, key=cmp_to_key(second.compare)))
        counts["actual_even_target_pair_checks"] += 1
    bound = integer(Fraction(1, 2**(gap - 2)))
    assert second.compare(max_distance, bound) < 0
    assert second.compare(total_minority, bound) < 0
    print(f"Even target with three odd pairs, gap >= {gap}: both exact errors < 2^(-{gap - 2}).")


def main():
    counts = Counter()
    compare_laws((1, 2, 1, 1), 2, 2, 26, 1, counts)
    compare_laws((1, 3, 3, 2, 1, 3, 3), 3, 3, 188, 7, counts)
    compare_laws((2, 1, 4, 4, 2, 1, 4, 4), 4, 4, 234, 31, counts)
    compare_laws((2, 3, 2, 4, 2, 3), 2, 6, 122, 13, counts)
    synchronize(8, counts)
    synchronize(12, counts)
    for label, count in sorted(counts.items()):
        print(f"{label} = {count}")


if __name__ == "__main__":
    main()
