
"""Exact finite replays for the folded ordinary-prime argument."""

from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import gcd, isqrt


def divisors(n):
    return [d for d in range(1, n + 1) if n % d == 0]


def mobius(n):
    sign = 1
    for p in range(2, isqrt(n) + 1):
        if n % p == 0:
            n //= p
            if n % p == 0:
                return 0
            sign = -sign
    return -sign if n > 1 else sign


def units(n):
    return [j for j in range(n) if gcd(j, n) == 1]


def ramanujan(n, k):
    return sum(d * mobius(n // d) for d in divisors(gcd(n, k)))


def reduced_samples():
    seen = 0
    for D, L, g in product(range(1, 22), range(5, 31, 3), range(1, 15)):
        fractions = [
            Q(a, d) for d in range(L, 2 * L) if gcd(D, d) == 1
            for a in range(0, d, g) if gcd(a, d) == g
        ]
        rotated = [(D * u) % 1 for u in fractions]
        assert set(rotated) == set(fractions) and len(rotated) == len(set(rotated))
        K = Q(L, g)
        for samples in (fractions, rotated):
            if len(samples) < 2:
                continue
            b = sorted(samples)
            b.append(b[0] + 1)
            assert min(v - u for u, v in zip(b, b[1:])) >= 1 / (4 * K * K)
        seen += len(fractions)
    return seen


def folded_errors():
    seen = 0
    for D, q in product(range(1, 24), range(1, 13)):
        L = D * q
        u = units(L)
        phi = len(u)
        errors = {x: (x * x + 5 * D * x + 2 * q) % 19 - 9 for x in u}
        for b in units(q):
            for j in range(D):
                a = b + j * q
                d = L // gcd(L, a)
                assert Q(ramanujan(L, a), phi) == Q(mobius(d), len(units(d)))
                assert set(x % d for x in u) == set(units(d))
                seen += 1

            # Coefficient vector of correlations in the formal Lth roots.
            # It gives normalized additive Parseval before evaluation of roots.
            direct = Counter()
            row_sum = Counter()
            rows = {r: [x for x in u if x % D == r] for r in range(D)}
            for x, y in product(u, repeat=2):
                if (x - y) % D == 0:
                    direct[b * (x - y) % L] += errors[x] * errors[y]
            for row in rows.values():
                assert len(row) <= q
                for x, y in product(row, repeat=2):
                    row_sum[b * (x - y) % L] += errors[x] * errors[y]
            assert direct == row_sum
    return seen


def split_long_variable():
    seen = 0
    for D, M, q in product(range(2, 13), range(15, 31, 3), (3, 5, 7, 11)):
        s = D * q
        N = 6
        weights = [(r * r + 3 * r) % 9 - 4 for r in range(D)]
        for b in units(q):
            observed = Counter()
            split = Counter()
            for m in range(M, 2 * M):
                for n1, n2 in product(range(N, 2 * N), repeat=2):
                    observed[(b * m * (n2 - n1)) % s] += (
                        weights[m * n1 % D] * weights[m * n2 % D]
                    )
            for r in range(-N + 1, N):
                for m0 in range(D):
                    v_lo = -((m0 - M) // D)
                    v_hi = (2 * M - 1 - m0) // D
                    inner = sum(
                        weights[m0 * n % D] * weights[m0 * (n + r) % D]
                        for n in range(max(N, N - r), min(2 * N, 2 * N - r))
                    )
                    for v in range(v_lo, v_hi + 1):
                        split[(b * m0 * r + D * v * b * r) % s] += inner
            assert observed == split
            seen += 1
    return seen


def singular_product():
    primes = (2, 3, 5, 7, 11)
    ds = [1]
    for p in primes:
        ds.extend([p * d for d in ds])
    for N in range(2, 96, 2):
        sign_sum = sum(Q(ramanujan(d, N), len(units(d)) ** 2) for d in ds)
        pos_sum = sum(Q(abs(ramanujan(d, N)), len(units(d)) ** 2) for d in ds)
        sign_product = pos_product = Q(1)
        for p in primes:
            local = Q(ramanujan(p, N), (p - 1) ** 2)
            sign_product *= 1 + local
            pos_product *= 1 + abs(local)
        assert sign_sum == sign_product > 0 and pos_sum == pos_product
    return 47


if __name__ == "__main__":
    tests = (
        ("Type I sampled reduced points", reduced_samples),
        ("principal unit projections and folded rows", folded_errors),
        ("Type II exact split phase vectors", split_long_variable),
        ("positive singular-series finite products", singular_product),
    )
    for label, check in tests:
        print(label, check())
