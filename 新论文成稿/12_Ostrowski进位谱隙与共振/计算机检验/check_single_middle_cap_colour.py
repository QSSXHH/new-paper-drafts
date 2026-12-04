"""Exact quadratic arithmetic for the one-cap colour polygons and their masses."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import cmp_to_key
from itertools import product
from math import gcd
from pathlib import Path
from runpy import run_path


here = Path(__file__).resolve().parent
geo = run_path(str(here / "check_moving_tail_gcd_far.py"), run_name="word_geometry")
EventuallyPeriodic = geo["EventuallyPeriodic"]
depth_for = geo["depth_for"]
plus = geo["plus"]
scale = geo["scale"]
floor = geo["floor"]
sign = geo["sign"]
multiply = geo["tail_tools"]["multiply"]


def minus(a, b):
    return plus(a, scale(b, -1))


def integer(x):
    return x, 0


def adjacent_row(alpha, i, j):
    qi, pi, qj, pj = alpha.q[i], alpha.p[i], alpha.q[j], alpha.p[j]
    determinant = qi * pj - pi * qj
    assert abs(determinant) == 1
    return determinant * (pj - pi), determinant * (qi - qj)


def applied(row, label):
    return sum(x * y for x, y in zip(row, label))


def low_label(alpha, digits, depth):
    return tuple(sum(x * y for x, y in zip(digits[:depth], column))
                 for column in (alpha.q, alpha.p))


class DefectTiles:
    def __init__(self, alpha, a, modulus):
        self.alpha = alpha
        self.a, self.g = a, modulus
        self.q, self.qp = alpha.q[a], alpha.q[a - 1]
        self.eq, self.ep = self.error(a), self.error(a - 1)
        self.det = (-1)**a
        assert minus(scale(self.eq, self.qp), scale(self.ep, self.q)) == integer(self.det)
        e = scale(self.eq, self.det)
        ep = scale(self.ep, -self.det)
        intervals = []
        key = cmp_to_key(self.compare)
        for positive in (0, 1):
            ends = (scale(e, -self.det), scale(minus(ep, scale(e, positive)), self.det))
            intervals.append(tuple(sorted(ends, key=key)))
        middle = integer(self.qp - F(1, 2))
        self.rectangles = (
            ((integer(F(-1, 2)), middle), intervals[0]),
            ((middle, integer(self.q - F(1, 2))), intervals[1]),
        )
        self.translate = tuple(product(range(modulus), repeat=2))
        self.offsets = tuple(product(range(-4, 5), repeat=2))

    def error(self, i):
        return plus(scale(self.alpha.value, self.alpha.q[i]),
                    integer(-self.alpha.p[i]))

    def compare(self, a, b):
        return sign(minus(a, b), self.alpha.rad)

    def mod(self, a, modulus):
        return plus(a, integer(-modulus * floor(scale(a, F(1, modulus)), self.alpha.rad)))

    def inverse_coordinates(self, z0, z1):
        x = scale(minus(scale(z0, self.qp), scale(z1, self.q)), self.det)
        y = scale(minus(multiply(self.eq, z1, self.alpha.rad),
                        multiply(self.ep, z0, self.alpha.rad)), self.det)
        return x, y

    def point(self, n, sheet):
        rotation = plus(scale(self.alpha.value, n), integer(-sheet))
        return tuple(self.mod(scale(rotation, denominator), self.g)
                     for denominator in (self.q, self.qp))

    def interior(self, real_point, rectangle):
        return all(self.compare(lo, x) < 0 and self.compare(x, hi) < 0
                   for x, (lo, hi) in zip(real_point, rectangle))

    def classify(self, n, sheet):
        z0, z1 = self.point(n, sheet)
        cells = []
        for t0, t1 in product(range(-3, self.g + 4), repeat=2):
            real = self.inverse_coordinates(plus(z0, integer(-t0)), plus(z1, integer(-t1)))
            for rectangle in self.rectangles:
                if self.interior(real, rectangle):
                    cells.append((t0 % self.g, t1 % self.g, real[0]))
        assert len(cells) == 1, (n, sheet, cells)
        return cells[0]

    def overlap_width(self, first, second, centre):
        key = cmp_to_key(self.compare)
        lower = max(first[0], minus(centre, second[1]), key=key)
        upper = min(first[1], minus(centre, second[0]), key=key)
        return minus(upper, lower) if self.compare(upper, lower) > 0 else integer(0)

    def overlap(self, target, sheet_sum, shift):
        target_point = self.point(target, sheet_sum)
        total = integer(0)
        for i, j in self.offsets:
            real = self.inverse_coordinates(
                plus(target_point[0], integer(self.g * i - shift[0])),
                plus(target_point[1], integer(self.g * j - shift[1])),
            )
            for first, second in product(self.rectangles, repeat=2):
                width = self.overlap_width(first[0], second[0], real[0])
                if width == integer(0):
                    continue
                height = self.overlap_width(first[1], second[1], real[1])
                total = plus(total, multiply(width, height, self.alpha.rad))
        return total

    def correction(self, first_coordinate):
        return (self.alpha.caps[self.a] * (-1)**(self.a - 1) * first_coordinate) % self.g

    def exact_colour_law(self, target, sheet_sum):
        overlap = {d: self.overlap(target, sheet_sum, d) for d in self.translate}
        assert sum(x[0] for x in overlap.values()) == 1
        assert sum(x[1] for x in overlap.values()) == 0
        result = defaultdict(lambda: integer(0))
        for shift1, shift2 in product(self.translate, repeat=2):
            combined = tuple((x + y) % self.g for x, y in zip(shift1, shift2))
            colour = self.correction(shift1[0]), self.correction(shift2[0])
            result[colour] = plus(result[colour], scale(overlap[combined], F(1, self.g**2)))
        assert sum(x[0] for x in result.values()) == 1
        assert sum(x[1] for x in result.values()) == 0
        assert all(sign(x, self.alpha.rad) >= 0 for x in result.values())
        d = self.correction(1)
        for x, y in self.translate:
            assert result[x, y] == result[(x + d) % self.g, (y - d) % self.g]
        return result


def check_finite(caps, period, j, a, g, counts):
    alpha = EventuallyPeriodic(caps, period)
    target = (alpha.q[len(caps)] - 1) // 2 * 2
    k = depth_for(alpha.q, target)
    assert j < a < k - 1
    assert [i for i in range(j, k - 1) if alpha.caps[i] % g] == [a]
    tile = DefectTiles(alpha, a, g)
    left = adjacent_row(alpha, j - 1, j)
    right = adjacent_row(alpha, a, a + 1)
    pre_defect = adjacent_row(alpha, a - 1, a)
    defect_row = tuple((-1)**(a - 1) * x for x in (alpha.p[a], -alpha.q[a]))
    assert tuple(x - y for x, y in zip(pre_defect, right)) == tuple(
        alpha.caps[a] * x for x in defect_row
    )
    assert all((x - y) % g == 0 for x, y in zip(left, pre_defect))
    cached_laws = {}
    stride = max(1, target // 85)
    while gcd(stride, g) > 1:
        stride += 1
    for n in range(0, target + 1, stride):
        if gcd(n * (target - n), g) > 1:
            continue
        residuals = []
        sheets = []
        for number in (n, target - n):
            digits = alpha.digits(number, k)
            low = low_label(alpha, digits, j)
            deep = low_label(alpha, digits, a)
            fn = floor(scale(alpha.value, number + 1), alpha.rad)
            assert low_label(alpha, digits, k) == (number, fn)
            sheet = fn % g
            d0, d1, first_coordinate = tile.classify(number, sheet)
            assert first_coordinate == integer(deep[0])
            assert d0 == (tile.q * -deep[1] + alpha.p[a] * deep[0]) % g
            assert d1 == (tile.qp * -deep[1] + alpha.p[a - 1] * deep[0]) % g
            residual = (alpha.caps[a] * applied(defect_row, deep)) % g
            assert tile.correction(d0) == residual
            nominal = (sum(digits[:j]) - applied(left, low)
                       + applied(right, (number % g, sheet))) % g
            assert sum(digits) % g == (nominal + residual) % g
            residuals.append(residual)
            sheets.append(sheet)
            counts["exact one-leg depth-a tile and colour"] += 1
        sheet_sum = sum(sheets)
        if sheet_sum not in cached_laws:
            cached_laws[sheet_sum] = tile.exact_colour_law(target, sheet_sum)
            counts["exact Haar colour laws"] += 1
        law = cached_laws[sheet_sum]
        assert sign(law[tuple(residuals)], alpha.rad) > 0
        counts["reflected samples in positive-area colour"] += 1


def check_separation(counts):
    alpha = EventuallyPeriodic((1,) + (2,) * 70 + (1,) + (2,) * 85, (1, 2), 164)
    a, g = 71, 2
    tile = DefectTiles(alpha, a, g)
    a_low, a_high = a - 20, a + 20
    for h1, h2 in product(range(-3, 4), repeat=2):
        if not (h1 or h2):
            continue
        carrier = h1 * alpha.q[a] + h2 * alpha.q[a - 1]
        assert carrier != 0
        for wl, wh in product(range(-5, 6), repeat=2):
            lower = wl * alpha.q[a_low]
            upper = wh * alpha.q[a_high]
            assert 4 * g * abs(lower) < abs(carrier)
            phase = tile.mod(scale(alpha.value, F(carrier, g) + lower), 1)
            distance = min(phase, minus(integer(1), phase), key=cmp_to_key(tile.compare))
            high_error = scale(tile.error(a_high), wh)
            if sign(high_error, alpha.rad) < 0:
                high_error = scale(high_error, -1)
            assert tile.compare(scale(high_error, 4), distance) < 0
            assert carrier + g * (lower + upper) != 0
            counts["exact carrier separation across the deleted block"] += 1


def main():
    counts = Counter()
    check_finite((1, 1, 2, 4, 2, 1, 2, 4, 2), (3, 1), 2, 5, 2, counts)
    check_finite((1, 3, 3, 6, 2, 3, 3), (2, 5), 1, 4, 3, counts)
    check_finite((2, 1, 4, 4, 2, 4, 4), (1,), 2, 4, 4, counts)
    check_separation(counts)
    for label, count in counts.items():
        assert count > 0
        print(f"{label}: {count}")
    print("Two-row identity, exact Haar polygon law and nonzero carrier checks passed.")


if __name__ == "__main__":
    main()
