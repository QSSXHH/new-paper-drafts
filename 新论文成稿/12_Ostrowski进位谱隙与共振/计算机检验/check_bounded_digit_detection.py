"""Check exact convergent-error window detection and the five scales."""

from dataclasses import dataclass
from fractions import Fraction as F
from itertools import product
from math import sqrt


@dataclass(frozen=True)
class Quadratic:
    rational: F
    radical: F
    field: int

    def __add__(self, other):
        return Quadratic(
            self.rational + other.rational,
            self.radical + other.radical,
            self.field,
        )

    def __sub__(self, other):
        return self + other.scale(-1)

    def __mul__(self, other):
        return Quadratic(
            self.rational * other.rational + self.radical * other.radical * self.field,
            self.rational * other.radical + self.radical * other.rational,
            self.field,
        )

    def scale(self, factor):
        return Quadratic(self.rational * factor, self.radical * factor, self.field)

    def integer(self, value):
        return Quadratic(F(value), F(0), self.field)

    def sign(self):
        a, b = self.rational, self.radical
        if a >= 0 and b >= 0:
            return int(bool(a or b))
        if a <= 0 and b <= 0:
            return -1
        comparison = a * a - self.field * b * b
        return (1 if a > 0 else -1) * (1 if comparison > 0 else -1)

    def floor(self):
        candidate = int(self.rational + self.radical * sqrt(self.field))
        while (self - self.integer(candidate)).sign() < 0:
            candidate -= 1
        while (self - self.integer(candidate + 1)).sign() >= 0:
            candidate += 1
        return candidate

    def frac(self):
        return self - self.integer(self.floor())

    def reciprocal(self):
        norm = self.rational**2 - self.field * self.radical**2
        return Quadratic(self.rational / norm, -self.radical / norm, self.field)


def convergents(alpha, depth):
    complete = alpha
    p, q = [1, 0], [0, 1]
    for _ in range(depth):
        complete = complete.reciprocal()
        a = complete.floor()
        complete -= alpha.integer(a)
        p.append(a * p[-1] + p[-2])
        q.append(a * q[-1] + q[-2])
    return p[1:], q[1:]


def exact_detector(alpha, p, q, b, n):
    qb, prev = q[b], q[b - 1]
    eb = alpha.scale(qb) - alpha.integer(p[b])
    ep = alpha.scale(prev) - alpha.integer(p[b - 1])
    det = prev * -p[b] + qb * p[b - 1]
    assert abs(det) == 1
    s, t = eb.scale(n).frac(), ep.scale(n).frac()

    # Inverting each lift of the unit torus point gives its x,y in the thick strip.
    x0 = (s.scale(prev) - t.scale(qb)).scale(det)
    y0 = (eb * t - ep * s).scale(det)
    assert x0.radical == 0 and x0.rational.denominator == 1
    candidates = []
    for a, c in product(range(-2, 3), repeat=2):
        x = int(x0.rational) + det * (prev * a - qb * c)
        if not 0 <= x < qb:
            continue
        y = y0 + (eb.scale(c) - ep.scale(a)).scale(det)
        lo, hi = eb.scale(-1), ep.scale(-1) - eb.scale(int(x >= prev))
        if (y - lo).sign() * (y - hi).sign() < 0:
            candidates.append(x)
    assert len(candidates) == 1, (n, b, candidates)
    return candidates[0]


def greedy_low_word(n, denominators, b):
    remainder = n
    for index in range(len(denominators) - 1, b - 1, -1):
        remainder %= denominators[index]
    return remainder


def check_words():
    phi_conjugate = Quadratic(F(-1, 2), F(1, 2), 5)
    alternating = Quadratic(F(-1), F(1), 3)
    pell = Quadratic(F(-1), F(1), 2)
    period_three = Quadratic(F(-2, 3), F(1, 3), 10)
    prefix_changed = (period_three + period_three.integer(3)).reciprocal()
    large_caps = phi_conjugate
    for cap in reversed((2, 31, 1, 19, 1, 1, 167, 1)):
        large_caps = (large_caps + large_caps.integer(cap)).reciprocal()
    systems = (
        ("Fibonacci", phi_conjugate),
        ("alternating 1,2", alternating),
        ("Pell", pell),
        ("period 2,1,1", period_three),
        ("finite prefix change", prefix_changed),
        ("large finite caps 31, 19, 167", large_caps),
    )
    for name, alpha in systems:
        p, q = convergents(alpha, 19)
        count = 0
        for b in range(2, 11):
            inputs = range(0, 4 * q[b] + 29, max(1, q[b] // 43))
            for n in inputs:
                predicted = greedy_low_word(n, q, b)
                assert exact_detector(alpha, p, q, b, n) == predicted, (name, b, n)
                count += 1
        print(f"{name}: {count} exact integer memberships")


def check_window_exponents():
    theta, rho_max = F(29, 50), F(277, 200)
    r, v, delta = F(1, 10000), F(1, 10000), F(1, 100000)
    e = F(1, 1000)
    target = (F(1, 4), F(1, 4), F(2, 9) * (1 - e), F(1, 6) * (1 - e), F(1, 2))
    assert theta / ((1 - theta) * (1 - F(1, 10000))) < rho_max
    largest = None
    for rho, zeta in product((F(1, 4), rho_max), (F(0), F(1, 1000000))):
        total = rho + r + zeta - delta
        widths = tuple(x * total / sum(target) for x in target)
        for i, w in enumerate(widths):
            prefactor = delta + w + 2 * zeta
            exponent = delta + zeta + sum(widths[i:])
            if i < 4:
                gaps = (
                    prefactor - rho, prefactor - (1 - v) / 4,
                    prefactor - exponent / 4,
                    prefactor + exponent - rho - (1 - v) / 2,
                )
            else:
                gaps = (prefactor - (1 - v) / 2,)
            assert max(gaps) < 0
            largest = max(gaps) if largest is None else max(largest, *gaps)
    assert delta < r / 2
    print(f"theta=29/50, rho>=1/4: worst detection exponent {float(largest):.10f}")


if __name__ == "__main__":
    check_words()
    check_window_exponents()
