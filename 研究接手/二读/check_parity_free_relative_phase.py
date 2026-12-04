"""Exact certificates for cap-one tails, axial borrowing and odd-gcd CRT slopes."""

from collections import Counter
from fractions import Fraction
from functools import reduce
from itertools import product
from math import comb, gcd, lcm
from pathlib import Path
from runpy import run_path


tools = run_path(
    str(Path(__file__).with_name("check_arbitrary_word_pointwise.py")),
    run_name="tail_geometry",
)
Parameter = tools["Parameter"]
depth_for = tools["depth_for"]
inverse = tools["inverse"]
multiply = tools["multiply"]
plus = tools["plus"]
rotate = tools["rotate"]
scale = tools["scale"]
sign = tools["sign"]
quadratic_floor = tools["quadratic_floor"]

nested_checks = run_path(
    str(Path(__file__).with_name("check_conditioned_nested_high.py")),
    run_name="real_nested_support",
)
combine = nested_checks["combine"]


class ParityFreeTail:
    def __init__(self, alpha, cut):
        self.alpha = alpha
        self.cut = cut
        self.g = reduce(gcd, alpha.period)
        beta = Parameter(rotate(alpha.period, cut), len(alpha.q) - 1)
        assert beta.rad == alpha.rad
        self.gamma = inverse(plus((1, 0), beta.multiple_fraction(0)), alpha.rad)
        self.q = [1] + [q + p for q, p in zip(beta.q, beta.p)]
        self.p = [0] + beta.q
        assert all(q % self.g == 1 % self.g for q in self.q)
        kappa = scale(alpha.error(cut - 1), (-1) ** (cut - 1))
        self.scale_factor = multiply(kappa, inverse(self.gamma, alpha.rad), alpha.rad)
        self.a = alpha.q[cut - 1]
        self.b = alpha.q[cut] - self.a
        self.c = alpha.p[cut - 1]
        self.d = alpha.p[cut] - self.c
        self.det = self.a * self.d - self.b * self.c
        assert self.det == (-1) ** (cut + 1)

    def error_identity(self, length, totals):
        for i in range(-1, length - self.cut):
            gamma_error = plus(scale(self.gamma, self.q[i + 1]), (-self.p[i + 1], 0))
            rhs = multiply(self.scale_factor, gamma_error, self.alpha.rad)
            assert self.alpha.error(self.cut + i) == scale(rhs, (-1) ** (self.cut + 1))
            totals["finite true-cylinder error identities"] += 1

    def tail_word(self, m, length):
        result = [0] * length
        for i in reversed(range(length)):
            result[i], m = divmod(m, self.q[i])
        assert m == 0 and result[0] == 0
        for i in range(1, length):
            cap = self.alpha.period[(self.cut + i - 1) % len(self.alpha.period)]
            assert 0 <= result[i] <= cap
            if result[i] == cap:
                assert result[i - 1] == 0
        return result

    def forward(self, n, length, totals):
        alpha, rad = self.alpha, self.alpha.rad
        word = alpha.digits(n, length)
        f = alpha.floor_label(n)
        assert sum(d * p for d, p in zip(word, alpha.p)) == f
        assert sum(word) % self.g == (n + f) % self.g
        locked = word[:self.cut]
        v = sum(d * q for d, q in zip(locked, alpha.q))
        p = sum(digit * p_i for digit, p_i in zip(locked, alpha.p))
        m = self.det * (self.d * (n - v) - self.b * (f - p))
        fm = self.det * (-self.c * (n - v) + self.a * (f - p))
        assert m >= 0 and fm == quadratic_floor(scale(self.gamma, m + 1), rad)
        assert n == v + self.a * m + self.b * fm
        suffix = self.tail_word(m, length - self.cut + 1)
        assert suffix[1:] == word[self.cut:]
        assert sum(suffix) % self.g == m % self.g
        w = plus(scale(self.gamma, m + 1), (-fm, 0))
        regular = sign(plus(w, plus(self.gamma, (-1, 0))), rad) > 0
        cap = alpha.period[self.cut % len(alpha.period)]
        assert regular == (word[self.cut] < cap)
        assert not locked[-1] or regular
        locked_angle = plus(scale(alpha.multiple_fraction(0), v + 1), (-p, 0))
        normalized_angle = scale(plus(self.gamma, scale(w, -1)), (-1) ** self.cut)
        assert plus(locked_angle, multiply(self.scale_factor, normalized_angle, rad)) == (
            alpha.multiple_fraction(n)
        )
        totals["full affine digit and floor identities"] += 1
        if self.b == 0:
            assert self.cut == 1 and word[0] == 0 and m == n and fm == f
            totals["degenerate initial q0=q1 charts"] += 1
        if cap == 1:
            if locked[-1]:
                assert word[self.cut] == 0
                totals["cap-one forced after positive low terminal"] += 1
            elif not regular:
                totals["cap-one relaxed maxima"] += 1
        return v, p, f, m, fm


def check_tail_maps(period, totals):
    alpha = Parameter(period)
    for target in (80, 191, 504):
        length = depth_for(alpha.q, target)
        for cut in range(1, length):
            reducer = ParityFreeTail(alpha, cut)
            reducer.error_identity(length, totals)
            images = [reducer.forward(n, length, totals) for n in range(target + 1)]
            fixed_sums = {}
            for n, (v, p, f, m, fm) in enumerate(images):
                vv, pp, ff, mm, ffm = images[target - n]
                chart = v, vv, f + ff, f % reducer.g, ff % reducer.g
                target_pair = m + mm, fm + ffm
                if chart not in fixed_sums:
                    fixed_sums[chart] = target_pair
                assert fixed_sums[chart] == target_pair
                assert target - v - vv == reducer.a * (m + mm) + reducer.b * (fm + ffm)
                assert f + ff - p - pp == reducer.c * (m + mm) + reducer.d * (fm + ffm)
                totals["fixed reflected tail targets"] += 1


def check_borrowing(totals):
    ell = 24
    for period in product(range(1, 6), repeat=4):
        alpha = Parameter(period)
        q = alpha.q
        c0, c1, c2, c3 = period
        first = (q[ell], c3 * q[ell + 3] + c1 * q[ell + 1])
        second = (q[ell] + q[ell + 2],
                  (c3 - 1) * q[ell + 3] + c2 * q[ell + 2]
                  + (c0 - 1) * q[ell] + q[ell - 1])
        assert sum(first) == sum(second) == q[ell + 4]
        length = ell + 5
        for number in (*first, *second):
            alpha.digits(number, length)
        d = q[ell - 12]
        for order in (2, 3, 5, 8):
            for exchange in (False, True):
                vp, hp = first[::-1] if exchange else first
                vm, hm = second[::-1] if exchange else second
                difference = [0, 0]
                for k in range(order + 1):
                    y = (order - k) * d
                    plus_words = vp - y + 1, hp + y - 1
                    minus_words = vm - y + 1, hm + y - 1
                    coefficient = (-1) ** k * comb(order, k)
                    for leg in (0, 1):
                        value = sum(alpha.digits(plus_words[leg], length))
                        value -= sum(alpha.digits(minus_words[leg], length))
                        difference[leg] += coefficient * value
                expected = (-c0, 0) if exchange else (0, c0)
                assert tuple(difference) == tuple((-1) ** order * x for x in expected)
                totals["axial zero-branch checks"] += 1
                if 1 in period:
                    totals["axial checks with cap one"] += 1


def check_physical_crt(period, totals):
    alpha = Parameter(period)
    g = reduce(gcd, period)
    theta = scale(alpha.multiple_fraction(0), Fraction(1, g))
    n_target = g * 2**60
    prime_class = 1 % g
    switched_class = (n_target - prime_class) % g
    for o in (7, 11):
        for e1, e2 in ((13 * 17, 13 * 19), (13 * 17, 19 * 23)):
            assert gcd(g, o * e1 * e2) == 1
            source1, source2 = o * e1, o * e2
            physical1, physical2 = g * source1, g * source2
            common = gcd(e1, e2)
            effective_o = g * o * common
            step = effective_o * (e1 // common) * (e2 // common)
            assert lcm(physical1, physical2) == step
            for switched, fixed_class in ((False, prime_class), (True, switched_class)):
                targets = (
                    combine(n_target % source1, source1, fixed_class, g),
                    combine(n_target % source2, source2, fixed_class, g),
                )
                assert (targets[1] - targets[0]) % effective_o == 0
                for m in range(1, 44):
                    for u in (1, 3, 5):
                        mp = m + effective_o * u
                        if gcd(m, physical1) != 1 or gcd(mp, physical2) != 1:
                            continue
                        r1 = targets[0] * pow(m, -1, physical1) % physical1
                        r2 = targets[1] * pow(mp, -1, physical2) % physical2
                        start = combine(r1, physical1, r2, physical2)
                        assert start is not None
                        for short, source in ((m, source1), (mp, source2)):
                            prod = start * short
                            assert prod % source == n_target % source
                            original_n = n_target - prod if switched else prod
                            assert original_n % g == prime_class
                        v1, v2 = step * m, step * mp
                        w = (e1 // common) * (e2 // common) * u
                        assert scale(theta, v2 - v1) == scale(theta, effective_o**2 * w)
                        j = 5
                        e_first, e_second = alpha.error(j), alpha.error(j - 1)
                        left = plus(scale(e_first, 2), scale(e_second, -1))
                        right = plus(scale(e_first, -1), scale(e_second, 3))
                        observed = plus(scale(left, v1), scale(right, v2))
                        observed = plus(observed, scale(theta, 2 * v1 - 3 * v2))
                        first_label = g * (alpha.q[j] + 2 * alpha.q[j - 1]) - 1
                        second_label = g * (-alpha.q[j] + 3 * alpha.q[j - 1]) - 3
                        predicted = scale(theta, v1 * first_label
                                          + effective_o**2 * w * second_label)
                        residual = plus(observed, scale(predicted, -1))
                        assert residual == (quadratic_floor(residual, alpha.rad), 0)
                        totals["coupled physical CRT slopes"] += 1
                        if switched:
                            totals["physically reflected CRT slopes"] += 1
                        if g % 2 and g > 1:
                            totals["odd-gcd physical CRT slopes"] += 1


def main():
    totals = Counter()
    for period in ((1,), (1, 2), (2, 3), (3, 6), (3, 3, 6), (1, 4, 3)):
        check_tail_maps(period, totals)
        check_physical_crt(period, totals)
    check_borrowing(totals)
    for label, count in totals.items():
        assert count > 0
        print(f"{label}: {count}")
    margins = nested_checks["support_margins"]()
    print(f"true Rosser cubic tests retain minimum margin {min(margins.values())}")
    print("Exact parity-free tail, borrowing, phase and CRT checks passed.")


if __name__ == "__main__":
    main()
