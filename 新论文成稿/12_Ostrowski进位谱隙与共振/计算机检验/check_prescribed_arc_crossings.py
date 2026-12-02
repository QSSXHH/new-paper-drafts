from fractions import Fraction as Q
from itertools import combinations
from math import prod


def check_parameters():
    eps = Q(1, 10000)
    tau = 1 + eps
    for kappa in (Q(129, 500), Q(34, 125)):
        h0 = kappa + eps
        a = kappa + 2 * eps
        b = 1 - 2 * kappa - 4 * eps
        c = b - a - eps
        t0 = 1 - kappa - 3 * eps
        assert tau * (h0 + t0) < 1
        assert 2 * h0 + 1 + b < 2
        assert h0 + 1 + tau - tau * a < 2
        if kappa == Q(129, 500):
            r1, r2 = Q(563, 2500), Q(3, 25)
            assert r1 < c and r2 < b
            assert a + 2 * r1 < t0 and Q(1, 2) + 2 * r2 < t0
            loss = (a - c) / (c * r1) + (Q(1, 2) - b) / (b * r2)
            assert loss == Q(1427785825, 1533542751) < Q(19, 20)
        else:
            lam = b - a
            r = Q(569, 5000)
            assert 2 * lam > a and 3 * lam > 1 - b
            assert b > r and Q(1, 2) + 2 * r < t0
            assert 1 - b < 3 * lam
            t = (Q(1, 2) - b) / b
            loss = (t - t**2 / 2 + t**3 / 3) / r
            loss += Q(17, 10) * (2 * a - b) ** 2 / ((1 - 2 * a) * 4 * a * lam)
            assert loss == Q(1012277682266815500, 1049327125071703807) < Q(39, 40)
        print(f"kappa={kappa}: exact sieve cost upper bound {loss} < 1")


def distinct_factors(n):
    primes = []
    candidate = 2
    while candidate**2 <= n:
        if n % candidate == 0:
            primes.append(candidate)
            while n % candidate == 0:
                n //= candidate
        candidate += 1
    if n > 1:
        primes.append(n)
    return primes


def check_first_crossings():
    checks = 0
    for n in range(1, 1025):
        for sieve_limit in (2, 3, 5, 7, 11, 17, 29, 61):
            eligible = [prime for prime in distinct_factors(n) if prime < sieve_limit]
            for cutoff in (1, 2, 3, 5, 7, 11, 31, 97):
                total = 0
                for size in range(len(eligible) + 1):
                    for factors in combinations(eligible, size):
                        d = prod(factors)
                        if d <= cutoff:
                            total += (-1) ** size
                        elif d // factors[0] <= cutoff:
                            tail = distinct_factors(n // d)
                            if not tail or tail[0] >= factors[0]:
                                total += (-1) ** size
                assert total == (not eligible)
                checks += 1
    return checks


if __name__ == "__main__":
    check_parameters()
    print(f"First-crossing identities including repeated prime factors: {check_first_crossings()}")
