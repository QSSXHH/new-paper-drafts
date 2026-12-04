"""Exact two-defect colour telescoping, Haar convolution and carrier checks."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import cmp_to_key
from itertools import product
from math import gcd
from pathlib import Path
from runpy import run_path


here = Path(__file__).resolve().parent
tools = run_path(str(here / "check_single_middle_cap_colour.py"), run_name="single_defect")
DefectTiles = tools["DefectTiles"]
EventuallyPeriodic = tools["EventuallyPeriodic"]
adjacent_row, applied, low_label = (tools[key] for key in ("adjacent_row", "applied", "low_label"))
plus, scale, integer = (tools[key] for key in ("plus", "scale", "integer"))
minus, multiply, sign = (tools[key] for key in ("minus", "multiply", "sign"))
floor, depth_for = tools["floor"], tools["depth_for"]


def convolution(first, second, g, rad):
    output = defaultdict(lambda: integer(0))
    for (r1, r2), left in first.items():
        for (t1, t2), right in second.items():
            index = (r1 + t1) % g, (r2 + t2) % g
            output[index] = plus(output[index], multiply(left, right, rad))
    assert (sum(a for a, _ in output.values()), sum(b for _, b in output.values())) == integer(1)
    assert all(sign(value, rad) >= 0 for value in output.values())
    return output


def check_two_tiles(caps, period, j, sites, g, counts):
    alpha = EventuallyPeriodic(caps, period, depth=max(36, len(caps) + 2))
    target = (alpha.q[len(caps)] - 1) // 2 * 2
    k = depth_for(alpha.q, target)
    assert tuple(i for i in range(j, k - 1) if alpha.caps[i] % g) == sites
    tiles = [DefectTiles(alpha, a, g) for a in sites]
    initial_row = adjacent_row(alpha, j - 1, j)
    new_rows = [adjacent_row(alpha, a, a + 1) for a in sites]
    previous_row = initial_row
    for tile, row in zip(tiles, new_rows):
        a = tile.a
        factor = alpha.caps[a] * (-1)**(a - 1)
        witness = factor * alpha.p[a], -factor * alpha.q[a]
        assert tuple((x - y) % g for x, y in zip(previous_row, row)) == tuple(
            x % g for x in witness
        )
        previous_row = row
    stride = max(1, target // 73)
    while gcd(stride, g) > 1:
        stride += 1
    laws = {}
    for n in range(0, target + 1, stride):
        if gcd(n * (target - n), g) > 1:
            continue
        sheets, corrections = [], []
        for number in (n, target - n):
            digits = alpha.digits(number, k)
            sheet = floor(scale(alpha.value, number + 1), alpha.rad) % g
            rest = []
            for tile in tiles:
                first_coordinate, _, real_low = tile.classify(number, sheet)
                assert real_low == integer(low_label(alpha, digits, tile.a)[0])
                rest.append(tile.correction(first_coordinate))
            original_offset = (sum(digits[:j])
                               - applied(initial_row, low_label(alpha, digits, j))
                               + applied(new_rows[-1], (number % g, sheet)))
            assert sum(digits) % g == (original_offset + sum(rest)) % g
            sheets.append(sheet)
            corrections.append(sum(rest) % g)
            counts["exact two-exception one-leg telescoping"] += 1
        index = sum(sheets)
        if index not in laws:
            individual = [tile.exact_colour_law(target, index) for tile in tiles]
            laws[index] = convolution(*individual, g, alpha.rad)
            counts["exact two-exception Haar convolutions"] += 1
        assert sign(laws[index][tuple(corrections)], alpha.rad) > 0
        counts["reflected samples supported by the convolution"] += 1


def check_first_nonzero(counts):
    alpha = EventuallyPeriodic((1,) + (2,) * 70 + (1,) + (2,) * 44 + (1,)
                               + (2,) * 42, (1, 2), depth=168)
    sites, g = (71, 116), 2
    tiles = [DefectTiles(alpha, a, g) for a in sites]
    digit_positions = 51, 94, 136
    for vectors in product(product(range(-2, 3), repeat=2), repeat=2):
        carriers = tuple(h1 * tile.q + h2 * tile.qp
                         for (h1, h2), tile in zip(vectors, tiles))
        if not any(carriers):
            assert vectors == ((0, 0), (0, 0))
            continue
        first = next(i for i, carrier in enumerate(carriers) if carrier)
        tile = tiles[first]
        for factors in product((-1, 0, 1), repeat=3):
            labels = tuple(factor * alpha.q[i] for factor, i in zip(factors, digit_positions))
            lower = sum(label for label, i in zip(labels, digit_positions) if i < tile.a)
            assert 4 * g * abs(lower) < abs(carriers[first])
            near_phase = tile.mod(scale(alpha.value, F(carriers[first], g) + lower), 1)
            distance = min(near_phase, minus(integer(1), near_phase), key=cmp_to_key(tile.compare))
            high_error = integer(0)
            for factor, i in zip(factors, digit_positions):
                if i > tile.a:
                    high_error = plus(high_error, scale(tile.error(i), factor))
            for (h1, h2), higher in zip(vectors[first + 1:], tiles[first + 1:]):
                high_error = plus(high_error, scale(higher.eq, F(h1, g)))
                high_error = plus(high_error, scale(higher.ep, F(h2, g)))
            if sign(high_error, alpha.rad) < 0:
                high_error = scale(high_error, -1)
            assert tile.compare(scale(high_error, 4), distance) < 0
            assert sum(carriers) + g * sum(labels) != 0
            counts[f"first nonzero colour mode at exception {first + 1}"] += 1


def main():
    counts = Counter()
    check_two_tiles((1, 2, 2, 2, 1, 2, 2, 2, 2, 2, 1, 2, 2, 2),
                    (1, 3), 1, (4, 10), 2, counts)
    check_two_tiles((1, 3, 3, 2, 3, 6, 3, 1, 6, 3, 3),
                    (2, 5), 1, (3, 7), 3, counts)
    check_first_nonzero(counts)
    for label, count in counts.items():
        assert count > 0
        print(f"{label}: {count}")
    print("Two-defect exact geometry, Haar convolution, and separated frequencies passed.")


if __name__ == "__main__":
    main()
