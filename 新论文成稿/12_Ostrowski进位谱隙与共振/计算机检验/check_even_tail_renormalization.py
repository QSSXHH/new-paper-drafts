"""Exact checks for both end-cylinder orientations in even Ostrowski periods."""

from collections import Counter
from fractions import Fraction
from functools import reduce
from math import gcd, isqrt


def convergents(caps, depth):
    q = [1]
    p = [0]
    q_previous = 0
    p_previous = 1
    for i in range(depth):
        cap = caps[i % len(caps)]
        q.append(cap * q[-1] + q_previous)
        p.append(cap * p[-1] + p_previous)
        q_previous = q[-2]
        p_previous = p[-2]
    return q, p


class Parameter:
    def __init__(self, period, depth=32):
        self.period = period
        self.q, self.p = convergents(period, depth)
        length = len(period)
        self.denominator = 2 * self.q[length - 1]
        self.linear = self.q[length] - self.p[length - 1]
        self.rad = self.linear**2 + 2 * self.denominator * self.p[length]

    def floor_label(self, n):
        y = n + 1
        return (isqrt(self.rad * y * y) - self.linear * y) // self.denominator

    def multiple_fraction(self, n):
        floor = self.floor_label(n)
        y = n + 1
        return (
            Fraction(-self.linear * y, self.denominator) - floor,
            Fraction(y, self.denominator),
        )

    def error(self, j):
        return (
            Fraction(-self.linear * self.q[j], self.denominator) - self.p[j],
            Fraction(self.q[j], self.denominator),
        )

    def digits(self, n, length):
        word = [0] * length
        for i in reversed(range(length)):
            word[i], n = divmod(n, self.q[i])
        assert n == 0
        assert word[0] < self.period[0]
        for i in range(1, length):
            cap = self.period[i % len(self.period)]
            assert word[i] <= cap
            if word[i] == cap:
                assert word[i - 1] == 0
        return word


def sign(value, rad):
    a, b = value
    if b == 0:
        return (a > 0) - (a < 0)
    if a == 0:
        return (b > 0) - (b < 0)
    if a > 0 and b > 0:
        return 1
    if a < 0 and b < 0:
        return -1
    magnitude = a * a - rad * b * b
    return ((magnitude > 0) - (magnitude < 0)) * (1 if a > 0 else -1)


def plus(x, y):
    return x[0] + y[0], x[1] + y[1]


def scale(x, c):
    return c * x[0], c * x[1]


def multiply(x, y, rad):
    return x[0] * y[0] + rad * x[1] * y[1], x[0] * y[1] + x[1] * y[0]


def inverse(value, rad):
    a, b = value
    norm = a * a - rad * b * b
    return a / norm, -b / norm


def rotate(period, j):
    cut = j % len(period)
    return period[cut:] + period[:cut]


def target_geometry(alpha, target, orientation):
    theta = alpha.multiple_fraction(target + 1)
    width = theta if orientation == 0 else plus((1, 0), scale(theta, -1))
    valid = []
    for j in range(2 - orientation, len(alpha.q), 2):
        kappa = scale(alpha.error(j - 1), (-1) ** (j - 1))
        if sign(plus(kappa, scale(width, -1)), alpha.rad) > 0:
            valid.append(j)
        else:
            break
    if not valid:
        return None
    j = valid[-1]
    assert j + 2 < len(alpha.q)
    beta = Parameter(rotate(alpha.period, j), depth=len(alpha.q) - 1)
    assert alpha.rad == beta.rad
    q, p = alpha.q, alpha.p
    adj_floor = alpha.floor_label(target + 1) + orientation
    determinant = (-1) ** j
    reduced = determinant * (p[j - 1] * (target + 2) - q[j - 1] * adj_floor) - 2
    reduced_floor = determinant * (q[j] * adj_floor - p[j] * (target + 2))
    if reduced < 0:
        return None
    assert beta.floor_label(reduced + 1) == reduced_floor
    xi = beta.multiple_fraction(reduced + 1)
    kappa = scale(alpha.error(j - 1), (-1) ** (j - 1))
    assert multiply(kappa, xi, alpha.rad) == width
    assert plus(scale(kappa, target + 2), scale(width, q[j - 1])) == (reduced + 2, 0)
    assert sign(plus(xi, (Fraction(-1, (max(alpha.period) + 1) ** 2), 0)), alpha.rad) >= 0
    low_digits = alpha.digits(q[j] - 1, j)
    assert low_digits[-1] > 0
    assert sum(d * p[i] for i, d in enumerate(low_digits)) == p[j] - orientation
    return j, beta, reduced, reduced_floor, low_digits, kappa


def depth_for(q, upper):
    return next(i for i, value in enumerate(q) if value > upper)


def full_test(alpha, target, orientation, expected_cut=None):
    data = target_geometry(alpha, target, orientation)
    if data is None:
        return None
    j, beta, reduced, reduced_floor, low_digits, kappa = data
    if expected_cut is not None:
        assert j == expected_cut
    g = reduce(gcd, alpha.period)
    shift = sum(low_digits)
    assert shift % g == (-orientation) % g
    target_floor = alpha.floor_label(target + 1)
    depth = depth_for(alpha.q, target)
    red_depth = depth_for(beta.q, reduced)
    compare_depth = max(depth, j + red_depth)
    suffix_length = compare_depth - j
    original = {}
    for n in range(target + 1):
        b = n % g
        if gcd(b * (target - b), g) != 1:
            continue
        own_floor = alpha.floor_label(n)
        other_floor = alpha.floor_label(target - n)
        if own_floor + other_floor != target_floor - orientation:
            continue
        own_digits = alpha.digits(n, compare_depth)
        other_digits = alpha.digits(target - n, compare_depth)
        assert own_digits[:j] == low_digits
        assert other_digits[:j] == low_digits
        original[n] = sum(own_digits), sum(other_digits)
    image = {}
    equal_colour = 0
    for x in range(reduced + 1):
        y = reduced - x
        first = beta.floor_label(x)
        second = beta.floor_label(y)
        if first + second != reduced_floor:
            continue
        n = alpha.q[j] - 1 + alpha.q[j] * x + alpha.q[j - 1] * first
        other = alpha.q[j] - 1 + alpha.q[j] * y + alpha.q[j - 1] * second
        assert n + other == target
        b = n % g
        if gcd(b * (target - b), g) != 1:
            continue
        physical_floor = alpha.floor_label(n)
        c = physical_floor % g
        assert (x % g, first % g) == ((b, c) if orientation == 0 else (c, (b + 1) % g))
        left = alpha.multiple_fraction(n)
        right = multiply(kappa, beta.multiple_fraction(x), alpha.rad)
        if orientation == 1:
            right = plus((1, 0), scale(right, -1))
        assert left == right
        x_word = beta.digits(x, suffix_length)
        y_word = beta.digits(y, suffix_length)
        assert alpha.digits(n, compare_depth) == low_digits + x_word
        assert alpha.digits(other, compare_depth) == low_digits + y_word
        first_sum = shift + sum(x_word)
        second_sum = shift + sum(y_word)
        assert n not in image
        image[n] = first_sum, second_sum
        if first_sum % g == second_sum % g:
            equal_colour += 1
    assert image == original
    return len(image), equal_colour


def high_depth_24():
    alpha = Parameter((2, 4), depth=320)
    assert alpha.rad == 96
    eigenvalue = (Fraction(5), Fraction(1, 2))
    mean_numerator = plus((22, 0), scale(inverse(eigenvalue, alpha.rad), -6))
    mean_denominator = plus(scale(eigenvalue, 2), (-10, 0))
    mean_per_period = multiply(mean_numerator, inverse(mean_denominator, alpha.rad), alpha.rad)
    assert mean_per_period == (3, Fraction(-1, 12))
    for j, k in ((20, 100), (21, 101), (70, 300), (71, 301)):
        n = alpha.q[k] + alpha.q[j] - 2
        data = target_geometry(alpha, n, j % 2)
        cut, beta, reduced, reduced_floor, low_digits, _ = data
        assert cut == j
        assert reduced == beta.q[k - j] - 1
        assert reduced_floor == beta.p[k - j]
        assert sum(low_digits) == (2 * j if j % 2 == 0 else j)


def main():
    totals = Counter()
    for period in ((2, 4), (4, 2), (2, 2, 4), (4, 8), (6,), (2, 6, 4, 4)):
        alpha = Parameter(period)
        for n in range(20, 480, 14):
            for orientation in (0, 1):
                result = full_test(alpha, n, orientation)
                if result is not None:
                    count, equal_count = result
                    totals[f"case-{orientation}"] += 1
                    totals[f"sample-{orientation}"] += count
                    totals[f"equal-colour-{orientation}"] += equal_count
        for j, k in ((2, 4), (3, 5), (4, 6), (5, 7), (6, 8), (7, 9)):
            n = alpha.q[k] + alpha.q[j] - 2
            if n <= 15000:
                result = full_test(alpha, n, j % 2, expected_cut=j)
                count, equal_count = result
                totals[f"case-{j % 2}"] += 1
                totals[f"sample-{j % 2}"] += count
                totals[f"equal-colour-{j % 2}"] += equal_count
    high_depth_24()
    for orientation in (0, 1):
        values = [totals[f"{kind}-{orientation}"] for kind in ("case", "sample", "equal-colour")]
        print(f"orientation {orientation}: cases={values[0]}, samples={values[1]}, equal_colour={values[2]}")
    print("verified four exact large-depth [2,4] targets through depth 301")
    print("verified the exact [2,4] Perron mean per period 3 - 2/sqrt(6)")


if __name__ == "__main__":
    main()
