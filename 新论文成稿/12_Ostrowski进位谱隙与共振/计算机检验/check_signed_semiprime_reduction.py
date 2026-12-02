from fractions import Fraction as F
from itertools import combinations
from math import gcd, prod


def verify_exponents():
    delta = F(1, 10**7)
    a = F(1, 4) + 3 * delta
    b = F(1, 2) - 6 * delta
    c = F(1, 4) - 10 * delta
    beta = F(1, 4) + delta
    critical = 1 - 2 * beta
    tau = 1 + delta / 100
    harmonic = beta + delta / 4
    p0 = F(1, 4) - delta
    p1 = F(1, 4) + 2 * delta
    gamma = F(1, 20)
    sieve = F(3, 25)

    margins = {
        "large crossing has a single prime": c + b - 2 * a,
        "remaining lower factor has at most two primes": b + 3 * (b - a) - 1,
        "upper weight has exactly two prime factors": 3 * (critical - delta) - 1,
        "prime factors exceed the Selberg level": (
            (1 - delta) * min(c, b - a, critical - delta) - sieve
        ),
        "triangle reciprocal bound": a * (b - a) - F(36, 600),
        "sieve reciprocal sum": 1 - tau * (harmonic + 2 * a + 2 * sieve),
        "sieve endpoint count": 1 - (2 * a + 2 * sieve),
        "Type I term and equal-harmonic first term": p1 - beta,
        "Type II longer factor": a - beta,
        "shifted low-arc multiplicity": 1 - (harmonic + 3 * p0),
        "middle-arc plane second factor": 1 - p1 - tau * (harmonic + p1),
        "two low witnesses force large denominators": 1 - (tau * harmonic + (tau + 2) * p0),
        "localized completion high-arc term": p1 - beta,
        "localized completion two-low term": 1 - (2 * (tau - 1) + harmonic + 2 * p1),
        "middle-arc products": 3 - (2 * (F(7, 8) + 33 * delta / 8) + 1 + 29 * delta / 8),
        "uniqueness on the small rational support": 1 - tau * harmonic - (tau + 1) * (gamma + p1),
        "small-difference longer factor": 1 - beta - (F(1, 2) + 6 * delta),
        "small-difference reciprocal interpolation": (
            1 - beta - (F(1, 2) - beta + 1) * tau / (tau + 1)
        ),
        "boundary-strip finite-type loss": 1 / tau - beta,
    }
    for label, value in margins.items():
        assert value > 0, (label, value)
        print(f"{label}: {value}")

    assert harmonic + 3 * p1 - 1 == 29 * delta / 4
    assert tau * harmonic + (tau + 2) * p0 == 1 - 349 * delta / 200 + delta**2 / 400
    assert F(36, 1) / sieve**2 * 2 == 5000
    assert 4 * 5000 * 2 * 5 == 200000
    assert 4 * 5000 * 2 * (1 + 1 + 6) * 600 == 192000000
    relative_error = 200000 * delta + 192000000 * delta**2
    assert relative_error == F(125012, 6250000)
    print(f"explicit relative comparison at delta=10^-7: {relative_error} = 0.02000192")


def distinct_prime_factors(limit):
    factors = [[] for _ in range(limit + 1)]
    for prime in range(2, limit + 1):
        if factors[prime]:
            continue
        for multiple in range(prime, limit + 1, prime):
            factors[multiple].append(prime)
    return factors


def rough(factors, integer, threshold):
    return integer == 1 or factors[integer][0] >= threshold


def verify_descending_first_crossing():
    limit = 36_000
    factors = distinct_prime_factors(limit)
    total = 0
    for lower, stop, upper in [(5, 19, 115), (7, 31, 244), (11, 43, 530)]:
        assert lower < stop < upper and stop**2 < lower * upper
        assert upper / F(stop) > lower
        upper_crossings = 0
        tie_crossings = 0
        for n in range(2 * stop + 1, limit + 1):
            low = 0
            kept = 0
            excess = 0
            dropped = 0
            for p in factors[n]:
                if not lower <= p < stop:
                    continue
                cofactor = n // p
                low += rough(factors, cofactor, p)
                smaller = [q for q in factors[cofactor] if q < p]
                for q in smaller:
                    if p * q > upper and rough(factors, cofactor // q, q):
                        assert factors[n][0] == q
                        excess += 1
                        tie_crossings += (cofactor // q) % q == 0
                for size in range(len(smaller) + 1):
                    for subset in combinations(smaller, size):
                        trial = p * prod(subset)
                        sign = (-1) ** size
                        if trial <= stop:
                            kept += sign
                        elif trial // min(subset) <= stop:
                            q = min(subset)
                            if not rough(factors, n // trial, q):
                                continue
                            if trial <= upper:
                                kept += sign
                            else:
                                assert size == 1 and lower <= q < p
                                dropped += sign
            assert kept + dropped == low
            assert dropped == -excess
            assert kept == low + excess
            upper_crossings += excess
            total += 1
        assert upper_crossings > 0 and tie_crossings > 0
        print(
            f"integer cutoffs {lower},{stop},{upper}: {upper_crossings} "
            f"negative crossings, {tie_crossings} repeated-minimum cases"
        )
    print(f"integers checked across first-crossing fixtures: {total}")


def verify_roots():
    outer_factors = [1, 43, 47, 43 * 47, 43 * 53, 47 * 53]
    primes = [3, 5, 7, 11, 13, 17, 19, 23, 29, 31]
    cases = 0
    for modulus in [2, 6, 10, 30]:
        for outer in outer_factors:
            for prime in primes:
                if gcd(prime, modulus) != 1:
                    continue
                for target in range(prime):
                    roots = [
                        residue for residue in range(prime)
                        if residue * (target - outer * residue) % prime == 0
                    ]
                    assert set(roots) == {0, target * pow(outer, -1, prime) % prime}
                    assert len(roots) == (1 if target == 0 else 2)
                    for unit in range(modulus):
                        if gcd(unit, modulus) != 1:
                            continue
                        combined = [
                            k for k in roots for k in range(k, modulus * prime, prime)
                            if outer * k % modulus == unit
                        ]
                        assert len(combined) == len(roots)
                        cases += 1
    print(f"exact coalescent-root and CRT-unit cases: {cases}")


if __name__ == "__main__":
    verify_exponents()
    verify_descending_first_crossing()
    verify_roots()

