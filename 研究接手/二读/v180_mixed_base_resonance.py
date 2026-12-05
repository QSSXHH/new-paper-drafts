"""Replay the e-average grid, conditional ratio lifts, and the same-N CRT rows."""

from cmath import exp, pi
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations
from math import gcd, isqrt


def phase(h, m):
    return exp(2j * pi * (h % m) / m)


def dirichlet_grid():
    size, length, multiplier = 72, 301, 55
    assert gcd(size, multiplier) == 1 and length > 2 * size
    for omega in (Fraction(0), Fraction(13, 211), Fraction(771, 1601)):
        counts = Counter()
        for k in range(size):
            eta = multiplier * (omega + Fraction(k, size))
            for den in range(1, length + 1):
                num = round(den * eta)
                if abs(den * eta - num) <= Fraction(1, length):
                    divisor = gcd(num, den)
                    counts[den // divisor] += 1
                    break
            else:
                raise RuntimeError("missing Dirichlet approximant")
        assert all(weight <= gcd(den, size) for den, weight in counts.items())
    return 3 * size


def ratio_lifts():
    lift_checks = 0
    for base, depth, r, s in ((2, 6, 5, 2), (3, 4, 7, 3), (6, 4, 5, 2)):
        half_low = base ** ((depth + 1) // 2)
        half_high = base ** (depth // 2)
        low_mod = base * half_low
        modulus = low_mod * half_high
        groups = defaultdict(Counter)
        for a in range(modulus):
            if gcd(a * (a + r * s), base) != 1:
                continue
            rho = ((a + r * s) * pow(a, -1, modulus)) % modulus
            high, low = divmod(rho, low_mod)
            groups[low, a % base][high] += 1
        assert groups
        for counts in groups.values():
            assert len(counts) == half_high and len(set(counts.values())) == 1
            lift_checks += len(counts)
    return lift_checks


def digits(value, base):
    total = 0
    while value:
        value, d = divmod(value, base)
        total += d
    return total


def isprime(value):
    return value > 1 and all(value % p for p in range(2, isqrt(value) + 1))


def fourier(values):
    size = len(values)
    return [sum(f * phase(-h * x, size) for x, f in enumerate(values)) / size
            for h in range(size)]


def physical_rows():
    a, ap, r, ep = 1063, 1097, 17, 41 * 43
    assert isprime(a) and isprime(ap) and ap - a == 2 * r
    q, qt, binary, ternary = 2, 3, 64, 9
    guard, size = q * qt, binary * ternary
    target = 10**16 + 2
    while gcd(target, r * ep) != 1:
        target += 2
    assert target % 2 == 0
    primes = [p for p in range(37, 66) if isprime(p) and gcd(p, ep) == 1]
    es = [p * p2 for p, p2 in combinations(primes, 2)
          if 1800 <= p * p2 < 4100 and gcd(p * p2, target * r * ep * a * ap) == 1]
    assert len(es) >= 4

    def word(m, b):
        z = (target - m * b) // q % binary
        w = (m * b) // qt % ternary
        return (-1) ** digits(z, q) * 1j ** digits(w, qt)

    def F(y):
        b = 1 + guard * y
        return word(a, b) * word(ap, b).conjugate()

    coeffs = fourier([F(y) for y in range(size)])
    omega_num, omega_den = 7, 456
    err = 0
    points = 0
    for e in es:
        step = r * e * ep
        d1, d2 = r * e, r * ep
        y1 = ((target * pow(a, -1, d1) - 1) * pow(guard, -1, d1)) % d1
        y2 = ((target * pow(ap, -1, d2) - 1) * pow(guard, -1, d2)) % d2
        assert (y2 - y1) % r == 0
        y0 = y1 + r * e * (((y2 - y1) // r) * pow(e, -1, ep) % ep)
        start, length = 4, 137
        denominator = size * omega_den
        direct = 0j
        for n in range(start, start + length):
            y = y0 + step * n
            b = 1 + guard * y
            assert gcd(b, guard) == 1 and 0 < ap * b < target
            assert (a * b - target) % d1 == (ap * b - target) % d2 == 0
            direct += F(y) * phase(omega_num * y, omega_den) / length
            points += 1
        expanded = 0j
        for k, coeff in enumerate(coeffs):
            freq = omega_num * size + k * omega_den
            root = phase(freq * step, denominator)
            if freq * step % denominator == 0:
                geom = 1
            else:
                geom = (phase(freq * step * start, denominator)
                        * (1 - phase(freq * step * length, denominator))
                        / ((1 - root) * length))
            expanded += coeff * phase(freq * y0, denominator) * geom
        err = max(err, abs(direct - expanded))
    assert err < 1e-10
    return target, len(es), points, size, err


if __name__ == "__main__":
    print("Dirichlet grid frequencies:", dirichlet_grid())
    print("Conditional unit-ratio lifts:", ratio_lifts())
    target, rows, points, size, err = physical_rows()
    print("Fixed target, true rows, points, period:", target, rows, points, size)
    print("Largest CRT row reconstruction error:", err)
