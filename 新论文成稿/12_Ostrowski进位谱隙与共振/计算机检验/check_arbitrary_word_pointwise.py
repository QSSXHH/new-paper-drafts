"""Check the arbitrary two-word reduction with exact quadratic arithmetic."""

from collections import Counter, defaultdict
from fractions import Fraction
from functools import cmp_to_key, reduce
from math import gcd, isqrt, lcm
from pathlib import Path
from runpy import run_path


geometry = run_path(
    str(Path(__file__).with_name("check_even_tail_renormalization.py")),
    run_name="even_tail_geometry",
)
Parameter = geometry["Parameter"]
depth_for = geometry["depth_for"]
inverse = geometry["inverse"]
multiply = geometry["multiply"]
plus = geometry["plus"]
rotate = geometry["rotate"]
scale = geometry["scale"]
sign = geometry["sign"]


def quadratic_floor(value, rad):
    rational, radical = map(Fraction, value)
    denom = lcm(rational.denominator, radical.denominator)
    whole, coeff = int(rational * denom), int(radical * denom)
    if coeff == 0:
        return whole // denom
    root = isqrt(coeff * coeff * rad)
    if coeff < 0:
        root = -root - 1
    return (whole + root) // denom


class RelaxedTail:
    def __init__(self, alpha, cut):
        self.alpha = alpha
        self.cut = cut
        beta = Parameter(rotate(alpha.period, cut), len(alpha.q) - 1)
        assert beta.rad == alpha.rad
        beta_field = beta.multiple_fraction(0)
        self.gamma = inverse(plus((1, 0), beta_field), alpha.rad)
        self.q = [1] + [a + b for a, b in zip(beta.q, beta.p)]
        self.p = [0] + beta.q
        self.kappa = scale(alpha.error(cut - 1), (-1) ** (cut - 1))
        self.lift_scale = multiply(self.kappa, inverse(self.gamma, alpha.rad), alpha.rad)
        self.g = reduce(gcd, alpha.period)
        assert all(divisor % self.g == 1 for divisor in self.q)
        self.a, self.b = alpha.q[cut - 1], alpha.q[cut] - alpha.q[cut - 1]
        self.c, self.d = alpha.p[cut - 1], alpha.p[cut] - alpha.p[cut - 1]
        self.det = self.a * self.d - self.b * self.c
        assert self.det == (-1) ** (cut + 1)

    def labels(self, n, f):
        return (
            self.det * (self.d * n - self.b * f),
            self.det * (-self.c * n + self.a * f),
        )

    def digit_word(self, m, length):
        digits = [0] * length
        for i in reversed(range(length)):
            digits[i], m = divmod(m, self.q[i])
        assert m == 0 and digits[0] == 0
        for i in range(1, length):
            cap = self.alpha.period[(self.cut + i - 1) % len(self.alpha.period)]
            assert digits[i] <= cap
            if digits[i] == cap:
                assert digits[i - 1] == 0
        return digits

    def floor(self, m):
        return quadratic_floor(scale(self.gamma, m + 1), self.alpha.rad)

    def angle(self, m, f):
        return plus(scale(self.gamma, m + 1), (-f, 0))

    def prefix(self, digits):
        prefix = digits[:self.cut]
        return (
            sum(d * q for d, q in zip(prefix, self.alpha.q)),
            sum(d * p for d, p in zip(prefix, self.alpha.p)),
            sum(prefix),
            prefix[-1] != 0,
        )

    def physical_angle(self, v, p, w):
        base = plus(scale(self.alpha.multiple_fraction(0), v + 1), (-p, 0))
        signed_residual = scale(plus(self.gamma, scale(w, -1)), (-1) ** self.cut)
        return plus(base, multiply(self.lift_scale, signed_residual, self.alpha.rad))

    def regular(self, w):
        return sign(plus(w, plus(self.gamma, (-1, 0))), self.alpha.rad) > 0

    def forward(self, n, f, digits):
        v, p, low_sum, positive = self.prefix(digits)
        m, fm = self.labels(n - v, f - p)
        assert m >= 0 and fm == self.floor(m)
        w = self.angle(m, fm)
        new_word = self.digit_word(m, len(digits) - self.cut + 1)
        assert digits[self.cut:] == new_word[1:]
        assert sum(digits) == low_sum + sum(new_word)
        assert sum(new_word) % self.g == m % self.g
        assert self.regular(w) == (digits[self.cut] < self.alpha.period[self.cut % len(self.alpha.period)])
        assert not positive or self.regular(w)
        assert self.physical_angle(v, p, w) == self.alpha.multiple_fraction(n)
        return m, fm, (v, p, low_sum, positive), w


def interp(left, right, numerator, denominator):
    return plus(scale(left, Fraction(denominator - numerator, denominator)),
                scale(right, Fraction(numerator, denominator)))


def check_arbitrary_subarc(tail, prefix, physical_floor, reduced_floor, source, inverse_image):
    alpha, g = tail.alpha, tail.g
    rad = alpha.rad
    key = cmp_to_key(lambda x, y: sign(plus(x, scale(y, -1)), rad))
    physical_angles = [
        scale(plus((physical_floor, 0), alpha.multiple_fraction(n)), Fraction(1, g))
        for n in source
    ]
    first, last = min(physical_angles, key=key), max(physical_angles, key=key)
    physical_endpoints = [interp(first, last, weight, 3) for weight in (1, 2)]
    v, p = prefix[:2]
    base = plus(scale(alpha.multiple_fraction(0), v + 1), (-p, 0))
    inv_scale = scale(inverse(tail.lift_scale, rad), (-1) ** tail.cut)
    reduced_endpoints = []
    for endpoint in physical_endpoints:
        u = plus(scale(endpoint, g), (-physical_floor, 0))
        w = plus(tail.gamma, multiply(plus(base, scale(u, -1)), inv_scale, rad))
        reduced_endpoints.append(scale(plus((reduced_floor, 0), w), Fraction(1, g)))
    reduced_endpoints.sort(key=key)
    physical_width = plus(physical_endpoints[1], scale(physical_endpoints[0], -1))
    reduced_width = plus(reduced_endpoints[1], scale(reduced_endpoints[0], -1))
    assert multiply(reduced_width, tail.lift_scale, rad) == physical_width

    def inside(angle, endpoints):
        return sign(plus(angle, scale(endpoints[0], -1)), rad) > 0 and \
               sign(plus(endpoints[1], scale(angle, -1)), rad) > 0

    direct = {
        n for n, angle in zip(source, physical_angles) if inside(angle, physical_endpoints)
    }
    reverse = {
        n for n, w in inverse_image.items()
        if inside(scale(plus((reduced_floor, 0), w), Fraction(1, g)), reduced_endpoints)
    }
    assert reverse == direct


def check_target(alpha, target, cuts, totals):
    depth = depth_for(alpha.q, target)
    words = [alpha.digits(n, depth) for n in range(target + 1)]
    floor_values = [alpha.floor_label(n) for n in range(target + 1)]
    for cut in cuts:
        tail = RelaxedTail(alpha, cut)
        g = tail.g
        images = [tail.forward(n, floor_values[n], digits) for n, digits in enumerate(words)]
        groups = defaultdict(dict)
        for n, (m, fm, left, w) in enumerate(images):
            other = target - n
            b = n % g
            if gcd(b * (target - b), g) != 1:
                continue
            right = images[other][2]
            floor_n, floor_other = floor_values[n], floor_values[other]
            key = left, right, floor_n + floor_other, b, floor_n % g, floor_other % g
            groups[key][n] = (m, fm, w)
        for (left, right, fsum, b, floor_left, floor_right), source in groups.items():
            v, p, _, positive_left = left
            vv, pp, _, positive_right = right
            total_m, total_f = tail.labels(target - v - vv, fsum - p - pp)
            assert total_m >= 0
            assert total_f in {tail.floor(total_m + 1), tail.floor(total_m + 1) - 1}
            m_res, f_res = (x % g for x in tail.labels(b - v, floor_left - p))
            right_res = tuple(x % g for x in tail.labels(target - b - vv, floor_right - pp))
            image = {}
            inverse_angles = {}
            for m in range(m_res, total_m + 1, g):
                other_m = total_m - m
                fm, fo = tail.floor(m), tail.floor(other_m)
                if fm % g != f_res or fm + fo != total_f:
                    continue
                assert (other_m % g, fo % g) == right_res
                w, wo = tail.angle(m, fm), tail.angle(other_m, fo)
                if positive_left and not tail.regular(w):
                    continue
                if positive_right and not tail.regular(wo):
                    continue
                n = v + tail.a * m + tail.b * fm
                other_n = vv + tail.a * other_m + tail.b * fo
                assert n + other_n == target and n % g == b
                assert alpha.floor_label(n) == p + tail.c * m + tail.d * fm
                image[n] = (m, fm, w)
                inverse_angles[n] = w
            assert image == source
            if len(source) >= 3:
                check_arbitrary_subarc(tail, left, floor_left, f_res, list(source), inverse_angles)
                totals["proper arcs"] += 1
            totals["groups"] += 1
            totals["samples"] += len(source)
            totals["distinct low words"] += (v != vv)
            totals["mixed terminal states"] += (positive_left != positive_right)
            totals["zero terminal samples"] += sum(
                not positive_left and not tail.regular(value[2]) for value in source.values()
            )


def deep_checks(totals):
    for period in ((2, 4), (4, 8), (2, 2, 4)):
        alpha = Parameter(period, 322)
        for cut, end in ((70, 150), (71, 152), (270, 301), (271, 311)):
            target = alpha.q[end] + alpha.q[cut] - 2
            depth = depth_for(alpha.q, target)
            tail = RelaxedTail(alpha, cut)
            for n in (1, alpha.q[cut] - 1, target // 5, target // 2, target - 1):
                left = tail.forward(n, alpha.floor_label(n), alpha.digits(n, depth))
                right_n = target - n
                right = tail.forward(
                    right_n, alpha.floor_label(right_n), alpha.digits(right_n, depth)
                )
                total_m, total_f = tail.labels(
                    target - left[2][0] - right[2][0],
                    alpha.floor_label(n) + alpha.floor_label(right_n) - left[2][1] - right[2][1],
                )
                assert (total_m, total_f) == (left[0] + right[0], left[1] + right[1])
                assert total_m > 0
                totals["deep pairs"] += 1


def main():
    totals = Counter()
    periods = [(2, 4), (4, 2), (4, 8), (6,), (2, 2, 4), (2, 6, 4, 4), (4, 12, 8)]
    targets = [42, 64, 78, 116, 170, 264, 348, 512]
    for period in periods:
        alpha = Parameter(period)
        for target in targets:
            check_target(alpha, target, range(1, depth_for(alpha.q, target)), totals)
    deep_checks(totals)
    for label, count in totals.items():
        assert count > 0
        print(f"{label}: {count}")
    print("Exact forward/inverse matching, congruences, subarc scales and deep labels passed.")


if __name__ == "__main__":
    main()
