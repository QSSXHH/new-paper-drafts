"""Check the finite CRT and Jacobi identities in the fixed-residue base.

Run with python -I check_goldbach_fixed_residue_power.py.
The coefficient checks use rational arithmetic throughout.
"""

from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import product
from math import gcd, lcm


@cache
def divisors(n):
    return [d for d in range(1, n + 1) if n % d == 0]


@cache
def totient(n):
    return sum(gcd(a, n) == 1 for a in range(n))


@cache
def mobius(n):
    sign = 1
    p = 2
    while p * p <= n:
        if n % p == 0:
            n //= p
            if n % p == 0:
                return 0
            sign = -sign
        p += 1
    return sign if n == 1 else -sign


@cache
def ramanujan(q, x):
    return sum(d * mobius(q // d) for d in divisors(gcd(q, x)))


def legendre(n, p):
    value = n % p
    if value == 0:
        return 0
    return 1 if pow(value, (p - 1) // 2, p) == 1 else -1


def principal(_n):
    return 1


def quadratic_35(n):
    return legendre(n, 5) * legendre(n, 7)


def quadratic_28(n):
    return (1 if n % 4 == 1 else -1) * legendre(n, 7)


def quadratic_40(n):
    return (1 if n % 8 in (1, 7) else -1) * legendre(n, 5)


def quadratic_21(n):
    return legendre(n, 3) * legendre(n, 7)


def coprime_part(q, modulus):
    common = gcd(q, modulus)
    while common > 1:
        q //= common
        common = gcd(q, modulus)
    return q


@cache
def residue_masses(q, modulus, D, residue, character):
    masses = Counter()
    for b in range(residue, modulus, D):
        if gcd(b, modulus) == 1:
            masses[b % q] += character(b)
    return masses


def coefficient(q, D, r, s, N, first, second, padding=1):
    """Compute the reduced-numerator sum by expanding one Ramanujan sum."""
    modulus = lcm(D, q, padding)
    conductor1, character1 = first
    conductor2, character2 = second
    if modulus % conductor1 or modulus % conductor2:
        return Fraction(0)
    left = residue_masses(q, modulus, D, r, character1)
    right = residue_masses(q, modulus, D, s, character2)
    numerator = sum(
        x * y * ramanujan(q, (a + b - N) % q)
        for a, x in left.items()
        for b, y in right.items()
        if x and y
    )
    return Fraction(numerator, totient(modulus) ** 2)


def check_equal(actual, expected, context):
    if actual != expected:
        raise AssertionError(f"{context}\n  got {actual}\n  expected {expected}")


def check_crt():
    cases = (
        (8, 35, quadratic_35, 11, 13),
        (12, 28, quadratic_28, 5, 17),
        (18, 40, quadratic_40, 13, 23),
        (10, 21, quadratic_21, 9, 11),
    )
    completed_checks = 0
    denominator_checks = 0
    for D, conductor, character, test_factor, outside_prime in cases:
        M = lcm(D, conductor)
        r = 1
        s = next(a for a in range(3, D) if gcd(a, D) == 1)
        characters = ((1, principal), (conductor, character))
        denominators = (
            1, 2, 3, 4, 5, 7, 9, 16, 25, 35, 40, M,
            test_factor * D, test_factor ** 2, outside_prime * conductor,
        )
        for N in range(r + s, r + s + 5 * D, D):
            for first, second in product(characters, repeat=2):
                context = (D, conductor, r, s, N, first[0], second[0])
                local_sum = sum(
                    first[1](b) * second[1](N - b)
                    for b in range(r, M, D)
                    if gcd(b * (N - b), M) == 1
                )
                completed = sum(
                    coefficient(q, D, r, s, N, first, second)
                    for q in divisors(M)
                )
                check_equal(
                    completed,
                    Fraction(M * local_sum, totient(M) ** 2),
                    f"Completion {context}",
                )
                completed_checks += 1

                for q in denominators:
                    actual = coefficient(q, D, r, s, N, first, second)
                    padded = coefficient(q, D, r, s, N, first, second, M)
                    check_equal(padded, actual, f"Unit lifts {context}, q={q}")

                    q_out = coprime_part(q, M)
                    q_in = q // q_out
                    outside_factor = Fraction(
                        mobius(q_out) ** 2 * ramanujan(q_out, N % q_out),
                        totient(q_out) ** 2,
                    )
                    split = coefficient(q_in, D, r, s, N, first, second, M)
                    check_equal(
                        split * outside_factor, actual, f"CRT {context}, q={q}"
                    )
                    denominator_checks += 1
    return completed_checks, denominator_checks


def check_jacobi():
    primes = (5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43)
    checks = 0
    for p in primes:
        for N in range(1, p):
            signs = [
                (legendre(b, p), legendre(N - b, p))
                for b in range(p)
                if b not in (0, N)
            ]
            expected_marginal = -legendre(N, p)
            check_equal(sum(x for x, _ in signs), expected_marginal, (p, N, "first"))
            check_equal(sum(y for _, y in signs), expected_marginal, (p, N, "second"))
            check_equal(
                sum(x * y for x, y in signs), -legendre(-1, p), (p, N, "product")
            )
            if p >= 7:
                both_negative = sum(x == y == -1 for x, y in signs)
                if 10 * both_negative < len(signs):
                    raise AssertionError((p, N, "both-negative proportion below 1/10"))
            checks += 1
    return checks


def main():
    completed, denominator_cases = check_crt()
    jacobi_cases = check_jacobi()
    check_equal(
        (completed, denominator_cases, jacobi_cases), (80, 1200, 264), "Counts"
    )
    print("Fixed-residue Goldbach base finite checks")
    print("Command: python -I check_goldbach_fixed_residue_power.py")
    print("Arithmetic: Python standard library, exact integer and rational checks")
    print("Completed divisor-sum identities:", completed)
    print(
        "Denominator cases with exact unit padding and CRT factorization:",
        denominator_cases,
    )
    print("Quadratic Jacobi cases with both marginals and product checked:", jacobi_cases)
    print("Result: PASS")


if __name__ == "__main__":
    main()
