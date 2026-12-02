from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, product
from math import factorial, isqrt, prod


def verify_parameters():
    beta0 = F(2, 7)
    for delta in [F(0), F(1, 10**20)]:
        beta = beta0 + delta
        eta = F(1, 10**20)
        t = delta + eta
        u = beta + eta
        v = 1 - 2 * beta - eta
        ell = v - u
        h = beta + eta / 4
        p0 = (1 - beta) / 3 - eta
        p1 = beta + eta / 2
        tau = 1 + eta / 100
        assert v > F(2, 5) and ell > F(1, 8) and 3 * u < 1
        assert F(1, 8) + F(1, 2) < 1 - u
        assert max((4 * u - 1) / 3, 3 * u - 2 * v) < F(1, 8)
        assert 3 * u - 2 * v <= 7 * t
        assert 49 * t < F(1, 14)
        assert tau * (h + F(2, 3)) < 1
        assert h + v < 1 - beta and u > p1 > beta
        assert h + 3 * p1 - 1 < p0
        assert tau * h + (tau + 2) * p0 < 1
        assert p1 + tau * (h + p1) < 1
        assert h + 2 * p1 + 2 * (tau - 1) < 1

    t_cap = F(1, 10000)
    assert (1 + F(1, 10**5)) * (
        beta0 + F(1, 1000) + F(3, 7) + 50 * t_cap + F(6, 25)
    ) < 1
    assert beta0 + F(1, 1000) > beta0 + F(1, 10**20)
    assert F(1, 7) - 3 * t_cap > F(3, 25)
    assert 300 / (F(1, 7) - 50 * t_cap) < 3000

    stirling = [[0] * 8 for _ in range(8)]
    stirling[0][0] = 1
    for n in range(1, 8):
        for k in range(1, n + 1):
            stirling[n][k] = k * stirling[n - 1][k] + stirling[n - 1][k - 1]
    total_partitions = sum(factorial(k - 1) * stirling[7][k] for k in range(4, 8))
    assert total_partitions == 8700
    loss = 2 * F(1, 14) * F(49, 12) * F(1, 3)
    quartic = F(1, 4) * F(1, 7)**3 / (6 * F(1, 7)**4)
    ordinary_margin = 2 * (1 - loss) - (1 + quartic)
    assert (loss, quartic, ordinary_margin) == (F(7, 36), F(7, 24), F(23, 72))
    assert 8 * 2 * 5000 * 10**8 * 3000 < 10**17
    assert F(1, 500) < ordinary_margin / 16
    print(f"Endpoint and strict beyond: exact margin {ordinary_margin}/16 before the thin loss 1/500.")
    print(f"Residual partition bound {total_partitions}; thin two-leg error constant < 10^17.")


def prime_sieve(limit):
    marked = bytearray(b"\x01") * (limit + 1)
    marked[:2] = b"\x00\x00"
    for p in range(2, isqrt(limit) + 1):
        if marked[p]:
            start = p * p
            marked[start::p] = b"\x00" * (((limit - start) // p) + 1)
    return marked


def lower_weight(primes, in_j1, in_j2):
    n = prod(primes)
    negatives = sum((in_j1(p) or in_j2(p)) and p * p <= n for p in primes)
    positives = sum(
        in_j1(p) and in_j1(q) and (p * q)**2 < n
        for p, q in combinations(primes, 2)
    )
    return 1 - negatives + positives


def verify_lower_weight():
    shell = 2**21
    prime = prime_sieve((2 * shell) // 11)
    j1 = lambda p: 8 < p < 64
    j2 = lambda p: 512 < p < 4096
    small = [p for p in range(9, 64) if prime[p]]
    middle = [p for p in range(513, 4096) if prime[p]]
    fibres = [0, 0, 0, 0]
    negative = 0
    for p in small:
        for q in range(max(32769, shell // p + 1), (2 * shell) // p + 1):
            if prime[q]:
                assert lower_weight((p, q), j1, j2) == 0
                fibres[0] += 1
    for p, q in combinations(middle, 2):
        if shell < p * q <= 2 * shell:
            assert lower_weight((p, q), j1, j2) == 0
            fibres[1] += 1
    for p, q in combinations(small, 2):
        for r in middle:
            if shell < p * q * r <= 2 * shell:
                expected = -2 if p * q >= r else 0
                assert lower_weight((p, q, r), j1, j2) == expected
                fibres[2] += 1
                negative += expected == -2
    for ns in combinations(small, 4):
        if shell < prod(ns) <= 2 * shell:
            assert lower_weight(ns, j1, j2) == 0
            fibres[3] += 1
    assert all(fibres) and negative
    print(f"Four exact lower-weight shape counts: {fibres}; negative genuine triples {negative}.")


def greedy_chunks(primes, limit):
    rest = list(primes)
    chunks = []
    while rest:
        if rest[0] > limit:
            chunks.append((rest.pop(0),))
            continue
        block = []
        while rest and prod(block) <= limit:
            block.append(rest.pop(0))
        chunks.append(tuple(block))
    return tuple(chunks)


def split_after(primes, cuts):
    chunks = []
    first = 0
    for i in range(1, len(primes)):
        if cuts & (1 << (i - 1)):
            chunks.append(primes[first:i])
            first = i
    chunks.append(primes[first:])
    return tuple(chunks)


def is_valid_chunk(block, final, limit):
    if block[0] > limit:
        return len(block) == 1 and block[0] <= limit**2
    weight = prod(block)
    if weight <= limit:
        return final
    return weight <= limit**2 and weight // block[-1] <= limit


def verify_chunks():
    count = 0
    for limit in [8, 10, 12]:
        for count_in_factor in range(1, 8):
            for entries in combinations_with_replacement([2, 3, 5, 7, 11, 13], count_in_factor):
                primes = tuple(reversed(entries))
                expected = greedy_chunks(primes, limit)
                accepted = []
                for mask in range(1 << (len(primes) - 1)):
                    candidate = split_after(primes, mask)
                    if all(
                        is_valid_chunk(chunk, i + 1 == len(candidate), limit)
                        for i, chunk in enumerate(candidate)
                    ):
                        accepted.append(candidate)
                assert accepted == [expected], (primes, expected, accepted)
                count += 1
    print(f"Unique decreasing greedy chunk decompositions, including repeats: {count}.")


def subset_sums(weights):
    sums = [0]
    for weight in weights:
        sums += [old + weight for old in sums]
    return sums


def verify_lattice_groups():
    scale = 70000
    t = 7
    u = 20000 + t
    v = 30000 - t
    ell = v - u
    count = 0
    for big_count in [0, 1, 2]:
        lattice = [2] * big_count + [1] * (7 - 2 * big_count)
        for offsets in product(range(-2, 3), repeat=len(lattice) - 2):
            exponents = [10000 * label + off for label, off in zip(lattice, offsets)]
            exponents.append(10000 * lattice[-2])
            exponents.append(scale - sum(exponents))
            sums = subset_sums(exponents)
            if min(exponents) <= ell or max(exponents) >= u:
                continue
            if any(u <= weight <= v for weight in sums):
                continue
            if all(p + q > v for p, q in combinations(exponents, 2)):
                continue
            labels = [min([1,2], key=lambda r: abs(10000 * r - p)) for p in exponents]
            assert sum(labels) == 7
            full = (1 << len(exponents)) - 1
            for mask in range(1, full):
                for index in [mask, full ^ mask]:
                    label = sum(j for i,j in enumerate(labels) if index & (1 << i))
                    if label <= 3:
                        assert abs(sums[index] - 10000 * label) <= 50 * t
                        break
                else:
                    raise AssertionError((exponents, labels, mask))
            count += 1
    assert count
    print(f"Exact low-pair exponent cases with a thin original slot after regrouping: {count}.")


if __name__ == "__main__":
    verify_parameters()
    verify_lower_weight()
    verify_chunks()
    verify_lattice_groups()

