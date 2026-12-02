from fractions import Fraction as F
from functools import cache
from itertools import combinations, permutations, product
from math import prod


@cache
def distinct_prime_factors(n):
    factors = []
    candidate = 2
    while candidate * candidate <= n:
        if n % candidate == 0:
            factors.append(candidate)
            while n % candidate == 0:
                n //= candidate
        candidate += 1
    if n > 1:
        factors.append(n)
    return tuple(factors)


@cache
def mobius(n):
    primes = distinct_prime_factors(n)
    if any(n % (prime * prime) == 0 for prime in primes):
        return 0
    return (-1) ** len(primes)


@cache
def divisors(n):
    return tuple(d for d in range(1, n + 1) if n % d == 0)


def verify_power_margins():
    delta = F(1, 25000)
    tau = 1 + delta / 100
    beta = F(1, 4) + delta
    a = F(1, 4) + 3 * delta
    b = F(1, 2) - 6 * delta
    c = F(1, 4) - 10 * delta
    u = F(1, 4) + 4 * delta
    v = F(1, 2) - 8 * delta
    ell = v - u
    harmonic = F(1, 4) + 5 * delta / 4
    p0 = F(1, 4) - delta
    p1 = F(1, 4) + 2 * delta
    sieve = F(3, 25)

    margins = {
        "old rough crossing": b - (a + c),
        "true lower-cofactor range": c + b - 2 * a,
        "at most two lower cofactors": b + 3 * (b - a) - 1,
        "true upper semiprime range": 3 * b - 1,
        "fixed least-prime cutoff": 2 * ell - u,
        "tiny product against least prime": ell - 16 * delta / 3,
        "HB Mobius below large slots": ell - (F(1, 6) + 2 * delta),
        "quartic cardinality lower": 1 - (3 * u + 16 * delta),
        "quartic cardinality upper": 5 * ell - 1,
        "normalizer restricted sieve support": (1 - delta) * ell - sieve,
        "prime reciprocal coefficient": 70 - 16 / ell,
        "far single Type I progression": p1 - beta,
        "far Type I shorter product": u - beta,
        "far Type II long leg": a - beta,
        "far Type II short leg with harmonics": 1 - beta - (harmonic + F(1, 2) - 3 * delta),
        "far finite-type term": F(63, 100) - (harmonic + 1) * tau / (tau + 1),
        "low shifted multiplicity": 1 - harmonic - 3 * p0,
        "middle-arc plane second factor": 1 - p1 - tau * (harmonic + p1),
        "two low witnesses": 1 - tau * harmonic - (tau + 2) * p0,
        "middle supremum": 1 - (F(7, 8) + 33 * delta / 8),
        "localized completion: two low": 1 - (2 * (tau - 1) + harmonic + 2 * p1),
        "quartic Selberg reciprocal sum": 1 - tau * (harmonic + 2 * u + 2 * sieve),
        "quartic Selberg endpoint count": 1 - (2 * u + 2 * sieve),
        "prime-power Vaaler reciprocal sum": 1 - tau * (F(3, 4) + 8 * delta),
        "equal-slot Vaaler reciprocal sum": 1 - tau * (F(3, 4) + 10 * delta),
        "prime-power Vaaler constant term": 3 * delta / 4 - 2 * delta**2,
        "narrow boundary finite type": 1 / tau - beta,
    }
    for label, value in margins.items():
        assert value > 0, (label, value)
        print(f"{label}: {value}")
    assert harmonic + 3 * p1 - 1 == 29 * delta / 4
    assert tau * harmonic + (tau + 2) * p0 == 1 - 349 * delta / 200 + delta**2 / 400
    relative = 4 * 2 * 5000 * F(1, 2) * 6 * 70**2 * delta**2
    assert relative == F(588, 625)
    print(f"relative at delta=1/25000: {relative}; positive margin {1 - relative}")


def permitted(z, d, u, v):
    full = prod(d)
    for i in range(4):
        if (full // d[i]) * z[i] >= u:
            return False
    return all(d[i] * d[j] * v < z[i] * z[j] for i, j in combinations(range(4), 2))


def check_pairing(z, u, v):
    n = prod(z)
    p = distinct_prime_factors(n)[0]
    entries = [d for d in product(*(divisors(value) for value in z)) if permitted(z, d, u, v)]
    signed_mass = sum(prod(mobius(k) for k in d) for d in entries)

    if p * u > v:
        assert all(len(distinct_prime_factors(value)) == 1 for value in z)
        assert all(distinct_prime_factors(value) == (value,) for value in z)
        assert entries == [(1, 1, 1, 1)]
        return 0, 0, 0, len(entries)

    first_slot = next(i for i, value in enumerate(z) if value % p == 0)
    boundary_mass = 0
    complement_count = 0
    pair_count = 0
    both_count = 0
    for d in entries:
        assert prod(d)**3 * n < u**4
        if d[first_slot] % p == 0:
            continue
        neighbour = list(d)
        neighbour[first_slot] *= p
        assert all(value % part == 0 for value, part in zip(z, neighbour))
        if permitted(z, neighbour, u, v):
            assert prod(mobius(k) for k in d) == -prod(mobius(k) for k in neighbour)
            continue
        m = [value // part for value, part in zip(z, d)]
        assert m[first_slot] % p == 0
        short_test = []
        for j in range(4):
            if j == first_slot:
                continue
            complement_piece = p * prod(d) * m[j]
            if complement_piece >= u:
                assert u <= complement_piece <= v
                assert n % complement_piece == 0
                short_test.append(1)
            if m[first_slot] * m[j] <= p * v:
                pair_piece = (m[first_slot] // p) * m[j]
                assert u <= pair_piece <= v
                assert n % pair_piece == 0
                short_test.append(2)
        assert short_test
        complement_count += 1 in short_test
        pair_count += 2 in short_test
        both_count += 1 in short_test and 2 in short_test
        boundary_mass += prod(mobius(k) for k in d)
    assert boundary_mass == signed_mass
    return complement_count, pair_count, both_count, len(entries)


def check_permutations(z, high_cutoff, low_floor, low_ceil, pair_cutoff):
    pair_partitions = [((0, 1), (2, 3)), ((0, 2), (1, 3)), ((0, 3), (1, 2))]
    if any(z[a] * z[b] == z[c] * z[d] for (a, b), (c, d) in pair_partitions):
        return False

    def admissible(p, q):
        return low_floor <= max(p, q) < low_ceil and p * q > pair_cutoff

    high_count = sum(
        min(z[a] * z[b], z[c] * z[d]) > high_cutoff
        for (a, b), (c, d) in pair_partitions
    )
    larger = sorted(z)[1:]
    extra_count = sum(admissible(p, q) for p, q in combinations(larger, 2))
    charge = F(0)
    for p, q, r, s in permutations(z):
        if high_cutoff < p * q < r * s:
            charge += F(1, 4)
        if q < p and admissible(p, q):
            charge += F(1, 2)
            if q < r < s:
                charge -= 1
    assert charge == high_count + extra_count
    return True


def verify_exact_pairing():
    cases = [
        (60, 540, [19, 22, 23, 27, 28, 29, 31, 37, 43, 46, 47, 52, 53, 59]),
        (120, 1500, [33, 39, 42, 43, 48, 49, 53, 57, 59, 61, 67, 85, 97, 101, 108, 116]),
    ]
    totals = [0, 0, 0, 0]
    num_tuples = 0
    symmetry_checks = 0
    for upper, pair, values in cases:
        assert F(pair, upper)**2 > upper
        for z in combinations(values, 4):
            if not permitted(z, (1, 1, 1, 1), upper, pair):
                continue
            counts = check_pairing(z, upper, pair)
            totals = [left + right for left, right in zip(totals, counts)]
            num_tuples += 1
            for high in [pair, 2 * pair, 3 * pair]:
                for ceiling in [upper // 2, 3 * upper // 4, upper]:
                    symmetry_checks += check_permutations(
                        z, high, upper // 3, ceiling, pair + pair // 5
                    )
    assert all(frequency > 0 for frequency in totals)
    print(f"exact divisor tuples: {num_tuples} fibres, {totals[3]} allowable predecessor states")
    print(f"complement failures {totals[0]}, pair failures {totals[1]}, both {totals[2]}")
    print(f"ordered h-e coefficient regroupings: {symmetry_checks}")


if __name__ == "__main__":
    verify_power_margins()
    verify_exact_pairing()

