"""Exact logarithm fee and fixed-cofactor check on the true prime upper edge."""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations
from math import gcd, isqrt, prod


def log_upper(ratio, terms=6):
    z = (ratio-1)/(ratio+1)
    main = sum(z**(2*j+1)/(2*j+1) for j in range(terms))
    tail = z**(2*terms+1)/((2*terms+1)*(1-z*z))
    return 2*(main+tail)


def check_fee():
    left = (4*log_upper(Fraction(3))/(3*Fraction(".348"))
            * log_upper(Fraction(401, 380)))
    right = prod(log_upper(Fraction(a, b)) for a, b in ((300, 263), (77, 55), (64, 45)))
    fee = Fraction(3, 16)*left*right
    budget = Fraction(".000663")
    assert Fraction(1, 3)/Fraction(".082") > 4
    assert fee < budget
    assert 3*budget == Fraction(".001989")
    assert 15*budget < Fraction(".010")
    print("Rational fee certificate < .000663 per phase")
    print("Centered allowances .001989 for modulus 2 and .009945 for modulus 4")


def is_prime(n):
    if n < 2 or n % 2 == 0:
        return n == 2
    return all(n % p for p in range(3, isqrt(n)+1, 2))


def in_band(value, N, lower, upper):
    return N**lower <= value**1000 < N**upper


def validate_right(N, q, p1, p2):
    assert all(is_prime(p) for p in (q, p1, p2))
    assert in_band(q, N, 263, 300)
    assert in_band(p1, N, 55, 77) and in_band(p2, N, 45, 64)
    k = q*p1*p2
    assert p2 < p1 and in_band(k, N, 410, 432) and gcd(k, N) == 1
    assert (q*p1**3)**1000 < N**499
    assert p2**7500 > N**19 and p2**38000 > N
    assert q**1000 < N**295
    assert (q*p1**9)**1000 > N**333 and (q*p1)**1000 > N**310
    return k


def validate_left(N, k, r, d, w):
    assert all(is_prime(p) for p in (r, d, w))
    assert in_band(r, N, 380, 401) and in_band(w, N, 348, 372)
    assert d**4 <= N < (3*d)**4
    n = 3*r*d*w
    assert n < N and gcd(n, N) == 1 and (N-n) % k == 0
    assert 3*max(r, d, w) < k
    # On both fibres this proves exact survival for every 0 < sigma < .001.
    for outer in (r, w):
        assert (3*outer*k)**1000 < N**999
        assert outer*d*k > N
    return n


def fibonacci_weights(limit):
    weights = [1, 2]
    while weights[-1] < limit:
        weights.append(weights[-1]+weights[-2])
    return weights


def digit_sign(n, weights):
    sign = 1
    for weight in reversed(weights):
        if weight <= n:
            n -= weight
            sign = -sign
    assert n == 0
    return sign


def check_fixed_cofactors():
    N = 1000000000000000006918963728892
    k = validate_right(N, 354813401, 97, 73)
    tuples = (
        (467735141317, 19000013, 30006465007),
        (452052000223, 10747147, 66559648189),
        (452062000297, 11014139, 54348983791),
        (452107000481, 11101933, 37719544169),
        (452112000409, 11020241, 47990908249),
        (452122000441, 11142751, 48979124239),
        (452137000501, 11070691, 47150788669),
        (452142000509, 11112371, 36334504303),
    )
    weights = fibonacci_weights(N)
    rows = {}
    for r, d, w in tuples:
        n = validate_left(N, k, r, d, w)
        first, second = digit_sign(n, weights), digit_sign(N-n, weights)
        rows[n] = (1, first, second, first*second)
    assert len(rows) == len(tuples)

    pair_counts = Counter()
    unscaled_correlations = defaultdict(lambda: [0]*4)
    for n, other in combinations(rows, 2):
        h = gcd((N-n)//k, (N-other)//k)
        G = gcd(N-n, N-other)
        assert gcd(n, other) == 3 and G//h == k
        a, b = (N-n)//G, (N-other)//G
        assert gcd(a, b) == 1 and a % 3 == b % 3 != 0
        pair_counts[h] += 1
        for column in range(4):
            unscaled_correlations[h][column] += 2*rows[n][column]*rows[other][column]
    expected = [sum(row[i] for row in rows.values())**2 for i in range(4)]
    actual = [len(rows)+sum(values[i] for values in unscaled_correlations.values())
              for i in range(4)]
    assert actual == expected
    assert pair_counts == {1: 24, 5: 3, 7: 1}
    assert any(sum(row[i] for row in rows.values()) < len(rows) for i in range(1, 4))
    print(f"True prime upper edge at N={N} k={k}, {len(rows)} distinct left words")
    print(f"Exact right-cofactor gcd counts {dict(sorted(pair_counts.items()))}")
    print(f"Signed ordered-pair sums divided by k {dict(sorted(unscaled_correlations.items()))}")
    print("PASS fixed-h reconstruction and energy identity")


if __name__ == "__main__":
    check_fee()
    check_fixed_cofactors()
