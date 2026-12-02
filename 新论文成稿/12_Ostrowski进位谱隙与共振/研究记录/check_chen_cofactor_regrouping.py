"""Integer checks for the cofactor reallocation and the true upper edge."""

from itertools import combinations, product
from math import gcd, isqrt, prod


def is_prime(n):
    if n < 2 or n % 2 == 0:
        return n == 2
    return all(n % p for p in range(3, isqrt(n) + 1, 2))


def squarefree_divisors(factors):
    primes = sorted(set(factors))
    for count in range(len(primes) + 1):
        for selected in combinations(primes, count):
            yield prod(selected), (-1)**count, selected


def choose_prefix(factors, target):
    prefix_product = 1
    cut = 0
    while prefix_product < target:
        prefix_product *= factors[cut]
        cut += 1
    return factors[:cut], factors[cut:]


def check_cell():
    small_cutoff = 7
    small_words = ((2, 2, 2, 2, 3, 3), (2, 2, 5, 7), (2, 3, 5, 5))
    large_words = [(11, p, q, 31, 41)
                   for p, q in product((17, 19, 23), repeat=2) if p <= q]
    chosen = {0, 2, 4}
    witness_small = 16
    witness_large = large_words[0]
    witness = witness_small * prod(witness_large[i] for i in chosen)
    target = witness_small // 2
    repeated_small = repeated_large = pair_count = 0

    for small, large in product(small_words, large_words):
        assert 128 <= prod(small) < 256
        assert all(p.bit_length() == q.bit_length() for p, q in zip(large, witness_large))
        a_small, b_small = choose_prefix(small, target)
        a_large = tuple(p for i, p in enumerate(large) if i in chosen)
        b_large = tuple(p for i, p in enumerate(large) if i not in chosen)
        a_factors, b_factors = a_small + a_large, b_small + b_large
        a, b = prod(a_factors), prod(b_factors)
        assert a*b == prod(small)*prod(large)
        assert prod(a_small) // a_small[-1] < target <= prod(a_small)
        assert not b_small or a_small[-1] <= b_small[0]
        assert target <= prod(a_small) < target*small_cutoff
        assert a * 2**(1+len(chosen)) >= witness
        assert a <= witness * small_cutoff * 2**len(chosen)
        repeated_small += bool(set(a_small) & set(b_small))
        repeated_large += bool(set(a_large) & set(b_large))

        direct = {e: (gcd(e, a), e // gcd(e, a), mu)
                  for e, mu, _ in squarefree_divisors(small + large)}
        separated = {}
        for (ea, mua, _), (eb, mub, eb_factors) in product(
                squarefree_divisors(a_factors), squarefree_divisors(b_factors)):
            max_small_a = max(a_small, default=1)
            min_small_eb = min((p for p in eb_factors if p <= small_cutoff), default=10)
            distinct_large = all(p not in a_large for p in eb_factors if p > small_cutoff)
            allocated = max_small_a < min_small_eb and distinct_large
            assert allocated == (gcd(eb, a) == 1)
            if allocated:
                assert ea*eb not in separated
                separated[ea*eb] = (ea, eb, mua*mub)
        assert direct == separated
        pair_count += len(direct)

    assert repeated_small and repeated_large
    print(f"Dyadic reallocation checked {len(small_words)*len(large_words)} words "
          f"and {pair_count} squarefree cofactor allocations")
    print(f"Repeated-prime boundaries checked {repeated_small} small and {repeated_large} large")


def right_signature(n, target, right):
    q, p1, p2 = right
    k = prod(right)
    assert all(map(is_prime, right)) and p1 > p2
    assert target % 2 == 0 and n % 2 == 1
    assert gcd(n, target) == gcd(k, target) == 1 and (target-n) % k == 0
    assert target**82 < q**1000 < target**332
    assert p1**1000 < target**82
    assert target**333 < k**1000 < target**499
    assert (q*p1**3)**1000 < target**499
    assert p2**7500 > target**19 and p2**38000 > target
    assert q**1000 < target**295
    assert (q*p1**9)**1000 > target**333
    assert (q*p1)**1000 > target**310
    return k


def full_fibre(target, k, r, other_factors):
    # The decision is valid for all 0 < sigma < .001 on these samples.
    kept = {}
    for e, mu, _ in squarefree_divisors(other_factors):
        if e**4 > target:
            continue
        period = r*e*k
        if period > target:
            kept[e] = mu
        else:
            assert period**1000 <= target**999
    return kept


def check_upper_edge(target, factors, should_split):
    p, r, w, *divisor_primes = factors
    d = prod(divisor_primes)
    n = prod(factors)
    assert all(map(is_prime, factors)) and p == min(factors) == 3
    assert len(set(factors)) == len(factors)
    assert (2*d)**4 > target and (4*d)**4 < 81*target
    assert (p*d)**4 > target
    assert n < target and min(r, w)**4 > target
    assert all(prime**4 < target for prime in divisor_primes)

    k = right_signature(n, target, (354813401, 97, 73))
    fibres = [full_fibre(target, k, outer, (p, opposite, *divisor_primes))
              for outer, opposite in ((r, w), (w, r))]
    expected_mu = (-1)**len(divisor_primes)
    assert fibres[1] == {d: expected_mu}
    if should_split:
        d1, d2 = divisor_primes
        assert fibres[0] == {d2: -1, p*d2: 1, d: 1}
        assert max(r, d, p*w, w, p*r) < k
        assert 3*max(r, w) < k
        assert min(r, w)**1000 > target**175
        left, right = r*d1, p*w*d2
        assert left*right == n
        assert min(left, right)**1000 > k**1000 * target**6
        print(f"Composite upper edge N={target} k={k} d={d} split=({left},{right})")
    else:
        assert fibres[0] == {d: -1}
        shortest = max(min(a, n//a) for a, _, _ in squarefree_divisors(factors))
        assert shortest <= 3*max(r, d, w) < k
        print(f"Prime upper edge N={target} k={k} d={d} best_shorter_leg={shortest}")
    assert [-sum(fibre.values()) for fibre in fibres] == [-expected_mu]*2
    print(f"Original left signs for the two complete fibres are both {-expected_mu:+d}")


def main():
    check_cell()
    check_upper_edge(1000000000000000004466127290940,
                     (3, 467735141317, 26292039451, 13, 1459517), True)
    check_upper_edge(1000000000000000003881878859268,
                     (3, 467735141317, 26255656829, 19000013), False)
    print("PASS all integer cofactor, margin and true support checks")


if __name__ == "__main__":
    main()
