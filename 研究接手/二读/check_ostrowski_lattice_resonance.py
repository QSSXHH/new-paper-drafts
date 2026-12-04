"""Exact arithmetic checks for divisible Ostrowski tails and thin branches."""

from bisect import bisect_right
from collections import Counter
from dataclasses import dataclass
from functools import cmp_to_key
from math import gcd, isqrt


def sign(value):
    return (value > 0) - (value < 0)


def add(left, right):
    return left[0] + right[0], left[1] + right[1]


def scale(pair, factor):
    return factor * pair[0], factor * pair[1]


@dataclass(frozen=True)
class Quadratic:
    """The value (a + b sqrt(discriminant)) / denominator."""

    a: int
    b: int
    discriminant: int
    denominator: int

    def compare(self, left, right):
        a, b = add(left, scale(right, -1))
        if a == 0 or b == 0 or sign(a) == sign(b):
            return sign(a) or sign(b)
        return sign(a) * sign(a * a - b * b * self.discriminant)

    def floor_mul(self, n):
        b = n * self.b
        radical = isqrt(b * b * self.discriminant)
        if b < 0:
            radical = -radical - 1
        return (n * self.a + radical) // self.denominator

    def error(self, q, p):
        return q * self.a - p * self.denominator, q * self.b

    def fractional_mul(self, n):
        return self.error(n, self.floor_mul(n))

    def prepend(self, cap):
        shift = cap * self.denominator + self.a
        a = self.denominator * shift
        b = -self.denominator * self.b
        denominator = shift * shift - self.b * self.b * self.discriminant
        if denominator < 0:
            a, b, denominator = -a, -b, -denominator
        common = gcd(gcd(a, b), denominator)
        return Quadratic(a // common, b // common, self.discriminant, denominator // common)


def quadratic_alpha(prefix, period):
    # Product of the matrices for x -> 1/(a+x), from left to right.
    a, b, c, d = 1, 0, 0, 1
    for cap in period:
        a, b, c, d = b, a + cap * b, d, c + cap * d
    discriminant = (d - a) ** 2 + 4 * b * c
    assert isqrt(discriminant) ** 2 != discriminant
    alpha = Quadratic(a - d, 1, discriminant, 2 * c)
    for cap in reversed(prefix):
        alpha = alpha.prepend(cap)
    assert alpha.compare((alpha.a, alpha.b), (0, 0)) > 0
    assert alpha.compare((alpha.a, alpha.b), (alpha.denominator, 0)) < 0
    return alpha


def convergents(prefix, period, depth=26):
    caps = list(prefix)
    caps.extend(period[i % len(period)] for i in range(depth - len(prefix)))
    previous_q, previous_p = 0, 1
    q, p = [1], [0]
    for cap in caps:
        next_q = cap * q[-1] + previous_q
        next_p = cap * p[-1] + previous_p
        previous_q, previous_p = q[-1], p[-1]
        q.append(next_q)
        p.append(next_p)
    return caps, q, p


def digits(n, q, caps):
    assert 0 <= n < q[-1]
    word = [0] * len(caps)
    for j in range(bisect_right(q, n) - 1, -1, -1):
        word[j], n = divmod(n, q[j])
        assert word[j] <= caps[j] - (j == 0)
    assert n == 0
    assert all(word[j] < caps[j] or word[j - 1] == 0 for j in range(1, len(caps)))
    return word


def dual_row(g, depth, q, p):
    determinant = q[depth] * p[depth + 1] - q[depth + 1] * p[depth]
    assert abs(determinant) == 1
    h_q = determinant * (p[depth + 1] - p[depth]) % g
    h_p = determinant * (q[depth] - q[depth + 1]) % g
    assert gcd(gcd(g, h_q), h_p) == 1
    assert all((h_q * q[j] + h_p * p[j]) % g == 1 for j in range(depth, len(q)))
    return h_q, h_p


def cylinder_chart(alpha, depth, caps, q, p, defects, g):
    """Build the true low cylinders in the x={(n+1)alpha} coordinates."""
    if depth == 0:
        return [((0, 0), (alpha.denominator, 0), (), 0)]
    orientation = (-1) ** depth
    e_depth = scale(alpha.error(q[depth], p[depth]), orientation)
    e_previous = scale(alpha.error(q[depth - 1], p[depth - 1]), -orientation)
    chart = []
    for value in range(q[depth]):
        low = tuple(digits(value, q, caps)[:depth])
        integer_part = sum(digit * num for digit, num in zip(low, p))
        center = alpha.error(value + 1, integer_part)
        endpoints = [
            add(center, scale(e_depth, -orientation)),
            add(center, scale(add(e_previous, scale(e_depth, -(low[-1] > 0))), orientation)),
        ]
        left, right = sorted(endpoints, key=cmp_to_key(alpha.compare))
        correction = sum(digit * defect for digit, defect in zip(low, defects)) % g
        chart.append((left, right, low, correction))
    chart.sort(key=cmp_to_key(lambda left, right: alpha.compare(left[0], right[0])))
    assert chart[0][0] == (0, 0) and chart[-1][1] == (alpha.denominator, 0)
    assert all(left[1] == right[0] for left, right in zip(chart, chart[1:]))
    return chart


def verify_tail(g, prefix, period, bound=4095):
    alpha = quadratic_alpha(prefix, period)
    caps, q, p = convergents(prefix, period)
    depth = len(prefix)
    h_q, h_p = dual_row(g, depth, q, p)
    defects = [(1 - h_q * q[j] - h_p * p[j]) % g for j in range(depth)]
    chart = cylinder_chart(alpha, depth, caps, q, p, defects, g)
    records = []
    for n in range(bound + 1):
        word = digits(n, q, caps)
        reduced = sum(word) % g
        floor = alpha.floor_mul(n + 1)
        if not prefix and period == (2,):
            assert floor == isqrt(2 * (n + 1) ** 2) - (n + 1)
        assert sum(digit * num for digit, num in zip(word, p)) == floor
        x = alpha.error(n + 1, floor)
        cells = [(low, correction) for lo, hi, low, correction in chart
                 if alpha.compare(lo, x) < 0 < alpha.compare(hi, x)]
        assert len(cells) == 1
        low, correction = cells[0]
        assert low == tuple(word[:depth])
        assert reduced == (h_q * n + h_p * floor + correction) % g
        records.append((reduced, x, correction))

    for target in (0, 1, 2, 17, 99, 101, 256, 257, 999, 2048, bound):
        floor = alpha.floor_mul(target + 2)
        threshold = alpha.error(target + 2, floor)
        for n in range(target + 1):
            first, x, psi = records[n]
            second, y, psi_reflected = records[target - n]
            comparison = alpha.compare(x, threshold)
            assert comparison != 0
            carry = int(comparison > 0)
            assert y == add(add(threshold, scale(x, -1)), (carry * alpha.denominator, 0))
            assert (first + second) % g == (
                h_q * target + h_p * (floor - carry) + psi + psi_reflected
            ) % g
    return (h_q, h_p), tuple(defects), len(chart)


def predicted_histogram(g, q_j, depth, multiplier):
    """Exact complete histogram at N=multiplier*q_j-2."""
    minimum_digit_residue = 0 if depth % 2 == 0 else -1
    bulk_sum = (multiplier - 3) % g
    expected = Counter()
    for color in range(g):
        if depth % 2 == 0:
            count = multiplier * (q_j - 1) // g
        else:
            removed = sum(color == (b - 1) % g for b in range(multiplier))
            count = multiplier * q_j // g - removed
        if count:
            expected[color, (bulk_sum - color) % g] = count
    for l in range(1, multiplier):
        left = (l - 1 + minimum_digit_residue) % g
        right = (multiplier - l - 1 + minimum_digit_residue) % g
        expected[left, right] += 1
    return expected


def verify_pure_histograms(g, period, max_block=200_000):
    caps, q, _ = convergents((), period)
    pairs = [(j, r) for j in range(1, len(caps)) for r in range(1, caps[j] + 1)
             if r * q[j] <= max_block]
    residues = [sum(digits(n, q, caps)) % g for n in range(max(r * q[j] - 1 for j, r in pairs))]
    for depth, multiplier in pairs:
        target = multiplier * q[depth] - 2
        bulk_sum = (multiplier - 3) % g
        histogram, rare = Counter(), []
        for n in range(target + 1):
            left, right = residues[n], residues[target - n]
            histogram[left, right] += 1
            if (left + right) % g != bulk_sum:
                rare.append(n)
        assert histogram == predicted_histogram(g, q[depth], depth, multiplier)
        assert rare == [l * q[depth] - 1 for l in range(1, multiplier)]
    return len(pairs)


def main():
    cases = [
        (2, (), (2,), (1, 1), ()),
        (3, (), (3,), (1, 1), ()),
        (4, (), (4,), (1, 1), ()),
        (3, (), (3, 6), (1, 1), ()),
        (2, (2, 1, 1), (2, 4), (1, 0), (0, 1, 0)),
        (2, (2, 1, 2), (2,), (0, 1), (1, 0, 0)),
        (4, (1, 4, 2), (8, 4), (1, 2), (0, 2, 0)),
        (6, (1, 1, 2), (6, 12), (2, 3), (5, 2, 0)),
    ]
    for g, prefix, period, expected_row, expected_defects in cases:
        row, defects, cells = verify_tail(g, prefix, period)
        assert (row, defects) == (expected_row, expected_defects)
        print(f"g={g}, prefix={prefix}, period={period}: h={row}, defects={defects}, cells={cells}")
    print(f"Checked {len(cases) * 4096} exact one-leg floor/cylinder identities.")

    for g, period in ((2, (2,)), (3, (3,)), (4, (4,)), (3, (3, 6))):
        count = verify_pure_histograms(g, period)
        print(f"g={g}, period={period}: verified {count} complete target histograms.")

    _, pell, _ = convergents((), (2,))
    expected_cycle = [1, 2, 2, 0, 2, 1, 1, 0]
    assert [q_j % 3 for q_j in pell[:10]] == expected_cycle + expected_cycle[:2]
    for j in (5, 13, 21):
        target, candidate = 2 * pell[j] - 2, pell[j] - 1
        assert target % 2 == 0 and candidate % 2 == 1 and candidate % 3 == 0 and candidate > 3
        print(f"Pell j={j}: N={target}, sole same-parity candidate={candidate}, factor=3.")


if __name__ == "__main__":
    main()
