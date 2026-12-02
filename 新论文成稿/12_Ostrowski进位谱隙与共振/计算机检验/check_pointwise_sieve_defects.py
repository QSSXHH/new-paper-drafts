from fractions import Fraction as Q
from itertools import combinations, product
from math import gcd, lcm, prod


def check_parameters():
    for delta in (Q(1, 10**7), Q(1, 10**8), Q(1, 10**9), Q(1, 10**10)):
        beta = Q(1, 4) + delta
        tau = 1 + delta / 100
        a = Q(1, 4) + 3 * delta
        b = Q(1, 2) - 6 * delta
        c = Q(1, 4) - 10 * delta
        h = Q(1, 4) + 5 * delta / 4
        h0 = Q(1, 4) + 2 * delta
        t0 = Q(3, 4) - 4 * delta
        p0 = Q(1, 4) - delta
        p1 = Q(1, 4) + 2 * delta
        cutoff = Q(3, 25)
        assert a + c < b
        assert tau * (h0 + t0) < 1 - delta
        assert 2 * h0 + 1 + b == 2 - 2 * delta
        assert h0 + 1 + tau - tau * a < 2 - delta / 2
        assert (1 - delta) * h0 - beta > delta / 2
        assert h > beta and p1 > beta
        assert h + 3 * p0 < 1 < h + 3 * p1
        assert h + 2 * p1 + 2 * (tau - 1) < 1
        assert tau * h + (tau + 2) * p0 < 1
        assert h + b < 1 - beta and 1 - a < 1 - beta
        assert (1 - delta) * c > cutoff
        spacing = tau * (h + Q(1, 2) + 2 * cutoff)
        assert spacing == Q(99, 100) + Q(12599, 10000) * delta + delta**2 / 80
        assert spacing < 1
        assert (a - c) / c + (Q(1, 2) - b) / b < 65 * delta
        single_leg = 70 * 36 / cutoff**2
        assert single_leg == 175_000
        relative = (single_leg * 2 * 2 * 4) * delta
        assert relative == 2_800_000 * delta <= Q(7, 25)


def squarefree_products(primes):
    products = {}
    for size in range(len(primes) + 1):
        for factors in combinations(primes, size):
            products[prod(factors)] = factors
    return products


def check_sieve_normalization():
    root_checks = 0
    norm_checks = 0
    for fixed_modulus, target in product((2, 6, 10, 42), (54, 72, 84, 96)):
        primes = tuple(p for p in (3, 5, 7, 11, 13) if fixed_modulus % p)
        factorization = squarefree_products(primes)
        g = {p: Q(1 if target % p == 0 else 2, p) for p in primes}
        h = {p: g[p] / (1 - g[p]) for p in primes}
        h_product = {d: prod(h[p] for p in factors) for d, factors in factorization.items()}
        for cutoff in (12, 20, 35):
            active = sorted(d for d in factorization if d <= cutoff)
            normalizer = sum(h_product[d] for d in active)
            coefficients = {}
            for d in active:
                factors = factorization[d]
                cofactor_sum = sum(h_product[k] for k in active if k * d <= cutoff and gcd(d, k) == 1)
                coefficients[d] = (
                    (-1) ** len(factors) * prod(h[p] / g[p] for p in factors)
                    * cofactor_sum / normalizer
                )
            assert coefficients[1] == 1
            assert all(abs(weight) <= 1 for weight in coefficients.values())
            quadratic = sum(
                coefficients[d] * coefficients[e] * prod(g[p] for p in factorization[lcm(d, e)])
                for d, e in product(active, repeat=2)
            )
            assert quadratic == 1 / normalizer
            norm_checks += 1
        for q_modulus in (d for d in factorization if 1 < d <= 143):
            claimed = prod(1 if target % p == 0 else 2 for p in factorization[q_modulus])
            for least_prime in (17, 19, 23):
                roots = sum(
                    q * (target - least_prime * q) % q_modulus == 0
                    for q in range(q_modulus)
                )
                assert roots == claimed
                root_checks += 1
    return root_checks, norm_checks


if __name__ == "__main__":
    check_parameters()
    print("Fixed relative error at delta=10^-7: 7/25")
    print("Aggregated harmonic, least-prime and lcm exponent at most .99+1.2599*delta+.0125*delta^2")
    roots, norms = check_sieve_normalization()
    print(f"Exact fixed-target polynomial root counts: {roots}")
    print(f"Two-dimensional Selberg quadratic normalizations: {norms}")
