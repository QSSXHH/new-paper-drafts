"""Check the high-arc transfer exponents and induced Gauss factors exactly.

Run with python -I check_chen_high_arc_zero_density.py.
"""

from fractions import Fraction
from functools import cache
from math import gcd


def require(condition, context):
    if not condition:
        raise AssertionError(context)


def parameter_gaps():
    beta = Fraction("0.203")
    p_mid = Fraction("0.3982")
    p_top = Fraction("0.4064")
    kappa = Fraction("0.2033")
    upsilon = nu = Fraction("0.2031")
    tau = Fraction(10001, 10000)
    smoothing = Fraction(1, 1000000)
    tail = Fraction("0.0001")
    zero_gap = Fraction("0.08")
    conductor_gap = Fraction("0.01")
    clean_saving = Fraction("0.004")
    family_budget = Fraction("0.157")
    hit_budget = Fraction("0.184")
    family_exponent = Fraction(12, 5) * zero_gap * (2 * p_top + tail)
    high_repeat = max(0, tau * kappa + (tau + 1) * p_top - 1)
    return {
        "low-level geometric margin": 1 - tau * kappa - (tau + 1) * p_mid,
        "low-level Fourier margin": Fraction(1, 2) - p_mid - beta / 2,
        "clean modulus Fourier margin": p_mid / 2 + clean_saving - beta,
        "fixed-modulus lower-zero margin": (
            zero_gap * (1 - Fraction(7, 3) * (p_top + tail))
            - 2 * smoothing - clean_saving
        ),
        "induced-conductor margin": conductor_gap / 2 - 2 * smoothing - clean_saving,
        "low real part margin": (
            1 - clean_saving - Fraction(11, 20) - p_top - tail - 2 * smoothing
        ),
        "family count margin": family_budget - family_exponent,
        "exceptional harmonic budget": hit_budget - family_budget - conductor_gap - high_repeat,
        "exceptional harmonic Fourier margin": p_mid / 2 - hit_budget,
        "top-level Fourier margin": p_top / 2 - beta,
        "generic prime-sum margin": 1 - beta - Fraction(19, 24),
        "archimedean truncation margin": tail - smoothing,
        "angular smoothing margin": nu - beta,
        "angular cutoff margin": kappa - nu,
        "low arc multiplicity margin": 1 - kappa - 3 * upsilon,
        "low arc penalty margin": 1 - tau * kappa - (tau + 1) * upsilon,
        "low overlap margin": 1 - tau * kappa - (tau + 2) * upsilon,
        "diagonal completion margin": upsilon - beta,
        "integer endpoint margin": smoothing,
        "rotation discrepancy margin": 1 / tau - beta,
        "ordinary Goldbach base margin": 1 / (3 * tau + 1) - beta,
    }


@cache
def mobius(n):
    value = 1
    p = 2
    while p * p <= n:
        if n % p == 0:
            n //= p
            if n % p == 0:
                return 0
            value = -value
        p += 1
    return value if n == 1 else -value


@cache
def divisors(n):
    return [d for d in range(1, n + 1) if n % d == 0]


@cache
def ramanujan(q, x):
    return sum(d * mobius(q // d) for d in divisors(gcd(q, x)))


def legendre(n, prime):
    residue = n % prime
    if residue == 0:
        return 0
    return 1 if pow(residue, (prime - 1) // 2, prime) == 1 else -1


def character_four(n):
    return 0 if n % 2 == 0 else 1 if n % 4 == 1 else -1


def character_eight(n):
    return 0 if n % 2 == 0 else 1 if n % 8 in (1, 7) else -1


def check_gauss_factors():
    characters = (
        (1, lambda _n: 1),
        (4, character_four),
        (5, lambda n: legendre(n, 5)),
        (7, lambda n: legendre(n, 7)),
        (8, character_eight),
        (35, lambda n: legendre(n, 5) * legendre(n, 7)),
    )
    checks = 0
    nonunit_quotients = 0
    for conductor, character in characters:
        for quotient in range(1, 13):
            q = conductor * quotient
            units = [(a, character(a)) for a in range(q) if gcd(a, q) == 1]
            # Averaging |tau|^2 over reduced numerators leaves |tau|^2
            # unchanged. The average numerator is an integer Ramanujan sum.
            averaged_numerator = sum(
                x * y * ramanujan(q, (a - b) % q)
                for a, x in units
                for b, y in units
            )
            expected_square = conductor * mobius(quotient) ** 2 * character(quotient) ** 2
            require(
                averaged_numerator == len(units) * expected_square,
                (q, conductor, quotient, averaged_numerator),
            )
            if gcd(quotient, conductor) > 1:
                require(averaged_numerator == 0, (q, conductor))
                nonunit_quotients += 1
            checks += 1
    return checks, nonunit_quotients


def main():
    print("High-arc zero-density transfer at beta=203/1000")
    print("Command: python -I check_chen_high_arc_zero_density.py")
    gaps = parameter_gaps()
    for label, gap in gaps.items():
        require(gap > Fraction(1, 100000000), (label, gap))
        print(f"{label}: {gap}")
    checks, nonunit = check_gauss_factors()
    print("Exact induced Gauss-factor checks:", checks)
    print("Cases with nonunit conductor quotient:", nonunit)
    print("Result: PASS")


if __name__ == "__main__":
    main()
