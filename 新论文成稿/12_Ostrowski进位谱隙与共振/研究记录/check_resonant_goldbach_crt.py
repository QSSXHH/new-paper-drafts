"""Exact checks of the fixed-progression major-arc coefficient."""

from fractions import Fraction
from functools import cache
from itertools import product
from math import gcd, lcm


@cache
def units(modulus):
    return tuple(a for a in range(modulus) if gcd(a, modulus) == 1)


@cache
def moebius(n):
    sign = 1
    p = 2
    while p * p <= n:
        if n % p == 0:
            n //= p
            if n % p == 0:
                return 0
            sign = -sign
        p += 1
    return -sign if n > 1 else sign


@cache
def ramanujan(q, n):
    return sum(d * moebius(q // d) for d in range(1, q + 1) if q % d == n % d == 0)


def major_coefficient(D, q, r, s, target):
    modulus = lcm(q, D)
    left = [a for a in units(modulus) if a % D == r]
    right = [a for a in units(modulus) if a % D == s]
    numerator = sum(ramanujan(q, (a + b - target) % q) for a, b in product(left, right))
    return Fraction(numerator, len(units(modulus))**2)


def factored_coefficient(D, q, r, s, target):
    q1 = q
    while (common := gcd(q1, D)) > 1:
        q1 //= common
    q0 = q // q1
    if D % q0:
        return 0
    numerator = ramanujan(q0, (r + s - target) % q0)
    numerator *= moebius(q1)**2 * ramanujan(q1, target % q1)
    return Fraction(numerator, (len(units(D)) * len(units(q1)))**2)


def main():
    checks = 0
    for D in (2, 4, 6, 8, 10, 12):
        for q in range(1, 19):
            for r, s, target in product(units(D), units(D), range(q)):
                assert major_coefficient(D, q, r, s, target) == factored_coefficient(
                    D, q, r, s, target
                )
                checks += 1
    print(f"{checks} exact CRT major-arc coefficient checks passed.")

    global_choice = (Fraction(".110"), Fraction(".221"), Fraction(".111"))
    band_choice = (Fraction(".076"), Fraction(".2295"), Fraction(".077"))
    for (beta, eta, kappa), required in ((global_choice, 2), (band_choice, 3)):
        assert eta > required * beta and kappa > beta and 4 * eta + kappa < 1
    print("Both the global and thin-band power-arc inequalities passed exactly.")


if __name__ == "__main__":
    main()
