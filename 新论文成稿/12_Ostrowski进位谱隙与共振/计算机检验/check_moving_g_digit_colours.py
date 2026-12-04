"""Exact finite-window Ostrowski colour and chart checks."""

from collections import Counter, defaultdict
from fractions import Fraction
from math import gcd
from pathlib import Path
from runpy import run_path


previous = run_path(str(Path(__file__).with_name("check_arbitrary_word_pointwise.py")))
Period = previous["Parameter"]
quadratic_floor = previous["quadratic_floor"]
plus, scale = previous["plus"], previous["scale"]
inverse, multiply = previous["inverse"], previous["multiply"]


class Parameter:
    def __init__(self, caps, value, rad):
        self.caps, self.value, self.rad = caps, value, rad
        self.q, self.p = [1], [0]
        q_prev, p_prev = 0, 1
        for cap in caps:
            self.q.append(cap * self.q[-1] + q_prev)
            self.p.append(cap * self.p[-1] + p_prev)
            q_prev, p_prev = self.q[-2], self.p[-2]

    @classmethod
    def with_prefix(cls, prefix, period):
        tail = Period(period)
        value = tail.multiple_fraction(0)
        for cap in reversed(prefix):
            value = inverse(plus((cap, 0), value), tail.rad)
        return cls(prefix + period * 9, value, tail.rad)

    def floor(self, n):
        return quadratic_floor(scale(self.value, n + 1), self.rad)

    def angle(self, n, g):
        u = scale(self.value, Fraction(n + 1, g))
        return plus(u, (-quadratic_floor(u, self.rad), 0))

    def word(self, n, depth):
        digits = [0] * depth
        for i in reversed(range(depth)):
            digits[i], n = divmod(n, self.q[i])
        assert n == 0 and digits[0] < self.caps[0]
        for i in range(1, depth):
            assert digits[i] <= self.caps[i]
            if digits[i] == self.caps[i]:
                assert digits[i - 1] == 0
        return digits

    def tail(self, j):
        beta = self.value
        for cap in self.caps[:j]:
            beta = plus(inverse(beta, self.rad), (-cap, 0))
        return Parameter((1,) + self.caps[j:], inverse(plus((1, 0), beta), self.rad), self.rad)


def case(parameter, j, k, g, targets, totals, require_divisibility=True):
    gamma = parameter.tail(j)
    a, b = parameter.q[j - 1], parameter.q[j] - parameter.q[j - 1]
    c, d = parameter.p[j - 1], parameter.p[j] - parameter.p[j - 1]
    det = a * d - b * c
    assert det == (-1) ** (j - 1)
    active_caps = parameter.caps[j:k]
    assert all(cap % g == 0 for cap in active_caps) == require_divisibility
    if require_divisibility:
        assert all(q % g == 1 % g for q in gamma.q[: k - j + 1])
    e = plus(scale(parameter.value, a), (-c, 0))
    lam_sigma = multiply(e, inverse(gamma.value, gamma.rad), gamma.rad)
    examples = {}

    for N in targets:
        assert N % 2 == 0 and parameter.q[k - 1] <= N < parameter.q[k]
        words = [parameter.word(n, k) for n in range(N + 1)]
        f = [parameter.floor(n) for n in range(N + 1)]
        lifts = []
        for n, word in enumerate(words):
            low = word[:j]
            V = sum(q * digit for q, digit in zip(parameter.q, low))
            P = sum(p * digit for p, digit in zip(parameter.p, low))
            m = det * (d * (n - V) - b * (f[n] - P))
            h = det * (a * (f[n] - P) - c * (n - V))
            assert h == gamma.floor(m)
            assert gamma.word(m, k - j + 1) == [0] + word[j:]
            lifts.append((V, P, sum(low), m, h))
        pieces = defaultdict(list)
        for n, (V, P, C, m, h) in enumerate(lifts):
            other = N - n
            if gcd(n * other, g) != 1:
                continue
            VV, PP, CC, mm, hh = lifts[other]
            key = V, P, C, VV, PP, CC, f[n] % g, f[other] % g, f[n] + f[other]
            pieces[key].append((n, m, h, mm, hh, (sum(words[n]) % g, sum(words[other]) % g)))

        for key, source in pieces.items():
            V, P, C, VV, PP, CC, sheet, sheet_other, f_total = key
            M = det * (d * (N - V - VV) - b * (f_total - P - PP))
            H = det * (a * (f_total - P - PP) - c * (N - V - VV))
            assert 0 <= M < gamma.q[k - j + 1]
            totals["strict full reduced endpoints"] += 1
            n0, m0, *_ = source[0]
            by_physical_class = defaultdict(set)
            first_by_class = {}
            for n, m, h, mm, hh, colours in source:
                r = det * (d * (n % g - V) - b * (sheet - P)) % g
                s = det * (a * (sheet - P) - c * (n % g - V)) % g
                rr = det * (d * ((N - n) % g - VV) - b * (sheet_other - PP)) % g
                ss = det * (a * (sheet_other - PP) - c * ((N - n) % g - VV)) % g
                assert (m % g, h % g, mm % g, hh % g) == (r, s, rr, ss)
                assert (m + mm, h + hh) == (M, H)
                expected = (C + r) % g, (CC + rr) % g
                if require_divisibility:
                    assert colours == expected
                elif colours != expected:
                    totals["exceptional active cap failures"] += 1
                by_physical_class[n % g].add(colours)
                if gcd(m * mm, g) != 1 and require_divisibility:
                    totals["original units, reduced nonunit cases"] += 1
                if n != n0:
                    lhs = plus(parameter.angle(n, g), scale(parameter.angle(n0, g), -1))
                    rhs = plus(gamma.angle(m, 1), scale(gamma.angle(m0, 1), -1))
                    assert lhs == scale(multiply(lam_sigma, rhs, gamma.rad), Fraction(1, g))
                    totals["exact signed angle dilations"] += 1
                n1, m1 = first_by_class.setdefault(n % g, (n, m))
                if n != n1:
                    lhs = plus(parameter.angle(n, g), scale(parameter.angle(n1, g), -1))
                    rhs = plus(gamma.angle(m, g), scale(gamma.angle(m1, g), -1))
                    assert lhs == multiply(lam_sigma, rhs, gamma.rad)
                    totals["same-class scaled arc dilations"] += 1
                totals["CRT and digit samples"] += 1
            if len(by_physical_class) > 1 and d % g == 0:
                assert require_divisibility and len(set.union(*by_physical_class.values())) == 1
                totals["several physical classes with one colour"] += 1
                examples.setdefault(
                    "collision", (N, j, g, key, M, [(n, m, mm, colour) for n, m, _, mm, _, colour in source[:5]])
                )
            if not require_divisibility and any(len(colours) > 1 for colours in by_physical_class.values()):
                totals["two colours in one physical class after an active exception"] += 1
                for physical in by_physical_class:
                    if len(by_physical_class[physical]) > 1:
                        examples.setdefault(
                            "exception",
                            (N, j, g, key, M, [(n, m, mm, color) for n, m, _, mm, _, color in source if n % g == physical])
                        )
            totals["true pieces"] += 1
    return examples


def sample_targets(parameter, k):
    first = parameter.q[k - 1]
    first += first % 2
    return range(first, min(first + 14, parameter.q[k]), 2)


def main():
    totals = Counter()
    first = Parameter.with_prefix((1, 1), (4,))
    moving = Parameter.with_prefix((1, 1, 2, 4, 2, 3, 6, 3), (1, 2))
    altered = Parameter.with_prefix((1, 1, 2, 1, 2, 2), (2,))
    examples = {}
    for parameter, j, k, g, exact in (
        (first, 2, 5, 4, True),
        (moving, 2, 5, 2, True),
        (moving, 5, 8, 3, True),
        (altered, 2, 6, 2, False),
    ):
        examples.update(case(parameter, j, k, g, sample_targets(parameter, k), totals, exact))
    assert set(examples) == {"collision", "exception"}
    for label, count in totals.items():
        assert count > 0
        print(f"{label}: {count}")
    for label, sample in examples.items():
        print(f"{label} (N,j,g,chart,M,samples): {sample}")


if __name__ == "__main__":
    main()
