"""Exact finite check of the right-prime projections on a genuine Rosser cell."""

from itertools import combinations, product
from math import gcd, isqrt


def prime_table(limit):
    sieve = bytearray(b"\1") * (limit + 1)
    sieve[:2] = b"\0\0"
    for p in range(2, isqrt(limit) + 1):
        if sieve[p]:
            sieve[p*p:limit+1:p] = bytes((limit-p*p)//p + 1)
    return sieve


def primes(sieve, lower, upper):
    return [p for p in range(lower, upper + 1) if sieve[p]]


def fibonacci_weights(limit):
    values = [1, 2]
    while values[-1] <= limit:
        values.append(values[-1] + values[-2])
    return values


def zeckendorf_sign(n, values):
    sign = 1
    for value in reversed(values):
        if value <= n:
            n -= value
            sign = -sign
    assert n == 0
    return sign


def prime_signatures(N, qs, p1, p2, r_values, e_values, ell_values):
    beta_power = N**333
    for q in qs:
        assert N**82 < q**1000 < N**332
        assert beta_power < (q*p1*p2)**1000 < N**499
        assert (q*p1**3)**1000 < N**499  # the sole tested odd position
        assert (q*p1**9)**1000 > beta_power and (q*p1)**1000 > N**310
        assert q**1000 < N**295
    assert p2 < p1 and p1**1000 < N**82 and p2**7500 > N**19
    assert max(e_values)**4 < N < min(r_values + ell_values)**4
    k_min, k_max = min(qs)*p1*p2, max(qs)*p1*p2
    assert min(r_values + ell_values)*min(e_values)*k_min > N
    assert (max(r_values + ell_values)*k_max)**1000 < N**999
    assert max(r_values + ell_values) < k_min
    print("Finite support: genuine + Rosser coefficient and exactly the two + left branches")


def recover_large_part(g, cutoff):
    for p in range(2, cutoff):
        while g % p == 0:
            g //= p
    return g


def run_check():
    N = 10**12 - 2
    p1, p2 = 7, 5
    assert gcd(N, p1*p2) == 1
    sieve = prime_table(35569)
    qs = [p for p in primes(sieve, 2311, 2381) if N % p]
    r_values = primes(sieve, 32143, 33749)
    e_values = primes(sieve, 389, 421)
    ell_values = primes(sieve, 34123, 35569)
    prime_signatures(N, qs, p1, p2, r_values, e_values, ell_values)

    values = fibonacci_weights(N)
    weights = {}
    for r, e, ell in product(r_values, e_values, ell_values):
        n = r*e*ell
        if not N//3 <= n <= N//2 or gcd(n, N) != 1:
            continue
        first, second = zeckendorf_sign(n, values), zeckendorf_sign(N-n, values)
        assert n not in weights  # all three prime bands are disjoint
        weights[n] = (1, first, second, first*second)

    # Use the legal fibre sign with unit magnitude for this finite check.
    # The theorem retains the original logarithmic magnitude by partial summation.
    cutoff = 5
    k_by_q = {q: q*p1*p2 for q in qs}
    variance = [0] * 4
    projected_variance_scaled = [0] * 4
    diagonal = [0] * 4
    large_common = [0] * 4
    small_common = [0] * 4
    hit_count = pair_count = small_count = 0
    cancellation_exists = False
    for q, k in k_by_q.items():
        rows = [(n, row) for n, row in weights.items() if (N-n) % q == 0]
        hits = [(n, row) for n, row in rows if (N-n) % (p1*p2) == 0]
        hit_count += len(hits)
        full = [sum(row[s] for _, row in hits) for s in range(4)]
        hit_1 = [sum(row[s] for n, row in rows if (N-n) % p1 == 0 and n % p2) for s in range(4)]
        hit_2 = [sum(row[s] for n, row in rows if (N-n) % p2 == 0 and n % p1) for s in range(4)]
        both_units = [sum(row[s] for n, row in rows if gcd(n, p1*p2) == 1) for s in range(4)]
        f = (p1-1)*(p2-1)
        for s in range(4):
            direct = sum(
                row[s] * ((p1-1)*int((N-n) % p1 == 0) - int(n % p1 != 0))
                       * ((p2-1)*int((N-n) % p2 == 0) - int(n % p2 != 0))
                for n, row in rows
            )
            assert direct == f*full[s] - (p1-1)*hit_1[s] - (p2-1)*hit_2[s] + both_units[s]
            variance[s] += k*full[s]**2
            projected_variance_scaled[s] += k*direct**2
            diagonal[s] += k*len(hits)
        cancellation_exists |= any(abs(value) < len(hits) for value in full[1:])

        for (n, row), (other, other_row) in combinations(hits, 2):
            pair_count += 1
            common_right = gcd(N-n, N-other)
            assert common_right % k == 0
            if gcd(n, other) < cutoff and common_right // k < cutoff:
                small_count += 1
                assert recover_large_part(common_right, cutoff) == k
                assert [m for m in k_by_q.values() if common_right % m == 0 and common_right // m < cutoff] == [k]
                bucket = small_common
            else:
                bucket = large_common
            for s in range(4):
                bucket[s] += 2*k*row[s]*other_row[s]

    assert pair_count > 0 and small_count > 0 and cancellation_exists
    assert variance == [a+b+c for a, b, c in zip(diagonal, large_common, small_common)]
    print(f"N={N}; {len(weights)} distinct left triples, {len(qs)} right moduli, {hit_count} high hits")
    print(f"{pair_count} unequal pairs in common progressions; {small_count} pass both small-gcd checks")
    print(f"Full energies (zero and three parity phases): {variance}")
    print(f"Double-centered energies times {(p1-1)**2*(p2-1)**2}: {projected_variance_scaled}")
    print(f"Signed small-gcd off-diagonals: {small_common}")
    print("PASS: exact projections, unique right kernel, and finite phase cancellation")


if __name__ == "__main__":
    run_check()
