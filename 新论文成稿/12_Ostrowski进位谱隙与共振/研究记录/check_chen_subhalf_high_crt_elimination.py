"""Exact margins and finite rearrangement checks for the v0.20 CRT module."""

from collections import Counter
from fractions import Fraction
from math import gcd, isqrt, prod


def divisors(n):
    result = []
    for small in range(1, isqrt(n) + 1):
        if n % small == 0:
            result.append(small)
            if small * small != n:
                result.append(n // small)
    return sorted(result)


def prime_factors(n):
    factors = []
    trial = 2
    while trial * trial <= n:
        while n % trial == 0:
            factors.append(trial)
            n //= trial
        trial += 1
    if n > 1:
        factors.append(n)
    return factors


def mobius(n):
    factors = prime_factors(n)
    if len(set(factors)) != len(factors):
        return 0
    return (-1) ** len(factors)


def check_margins():
    F = Fraction
    k_upper, m_lower, m_upper = map(F, (".369", ".252", ".260"))
    secondary, epsilon, eta = map(F, (".130", ".0005", ".999"))
    length = min((1 - epsilon - m_upper) / 2, m_lower + secondary)
    assert eta * length > k_upper
    assert k_upper + m_upper + 2 * secondary < 1

    k_upper, zeta, delta, epsilon = map(F, (".414", ".160", ".003", ".001"))
    assert 2 * k_upper + 2 * delta + zeta + epsilon < 1
    assert eta * delta > (1 - eta) * k_upper

    q, p, r, e, u = map(F, (".312", ".055", ".745", ".110", ".145"))
    cutoff, level = F(".333"), F(".499")
    assert q + p > cutoff and q + 3 * p < level
    assert F(".366") < q + p < F(".369")
    assert F(".252") < e + u < F(".260")
    assert r + e + u == 1 and r + e + q + p == F("1.222")

    q, p1, p2, r, e = map(F, (".285", ".066", ".062", ".389", ".220"))
    k = q + p1 + p2
    factors = tuple(map(F, (".120", ".130", ".141")))
    assert cutoff < k < F(".414") and q + 3 * p1 < level
    assert all(p > F(19, 7500) > F(1, 38000) for p in (p1, p2))
    assert k > F(".3325") and k > F(".295")
    assert r + e + sum(factors) == 1 and r + e + k == F("1.022")
    assert k + delta - r < factors[0] < zeta
    assert min(r + factors[0], 1 - r - factors[0]) > k + delta
    assert max(r, e, sum(factors)) < k
    print("strict margins and both actual Rosser exponent boxes: verified")


def check_smooth_prefix():
    checked = repeated = 0
    for u in range(1, 501):
        factors = prime_factors(u)
        divisor_list = divisors(u)
        for threshold in map(Fraction, ("1.5", "2", "4", "8.2", "13", "30")):
            for cutoff in (2, 3, 5, 7, 11):
                eligible = [p for p in factors if p <= cutoff]
                expected = None
                if prod(eligible) >= threshold:
                    expected = 1
                    for p in eligible:
                        expected *= p
                        if expected >= threshold:
                            break
                    assert expected < threshold * cutoff

                actual = []
                for a in divisor_list:
                    if a < threshold:
                        continue
                    largest = prime_factors(a)[-1]
                    v = u // a
                    least = prime_factors(v)[0] if v > 1 else u + 1
                    if a // largest < threshold and largest <= min(cutoff, least):
                        actual.append(a)
                        repeated += largest == least
                assert actual == ([] if expected is None else [expected])
                checked += 1
    assert repeated > 0
    print(f"smooth-prefix tests: {checked}; splits within a repeated prime: {repeated}")


def first_weight(s):
    return (-1) ** (s % 2) * (s % 7 + 1)


def second_weight(t):
    return t % 5 - 2


def check_shared_vaughan_split():
    N, cutoff = 2048, 3000
    moduli = tuple(k for k in (11, 13, 17, 19, 23, 29, 37, 55, 65) if gcd(k, N) == 1)
    direct, grouped = Counter(), Counter()
    visited = 0
    for n in range(1, N):
        if gcd(n, N) != 1:
            continue
        for m in divisors(n):
            if not 8 <= m <= 50:
                continue
            r = n // m
            for s in divisors(r):
                t = r // s
                if min(s, t) < 4:
                    continue
                for k in moduli:
                    if (N - n) % k:
                        continue
                    for e in divisors(m):
                        if e <= 7 and r * e * k > cutoff:
                            direct[n, k] += mobius(e) * first_weight(s) * second_weight(t)
                            visited += 1

    for A in range(1, N):
        for v in range(4, (N - 1) // A + 1):
            n = A * v
            if gcd(n, N) != 1:
                continue
            for w in divisors(A):
                m = A // w
                if not 8 <= m <= 50 or not 4 <= w <= v:
                    continue
                combined_weight = first_weight(v) * second_weight(w)
                if w < v:
                    combined_weight += first_weight(w) * second_weight(v)
                for k in moduli:
                    if (N - n) % k:
                        continue
                    for e in divisors(m):
                        if e <= 7 and e * w > cutoff // (k * v):
                            grouped[n, k] += mobius(e) * combined_weight
    assert direct == grouped and visited > 0
    print(f"Vaughan regrouping with the exact high cut: {visited} terms")


if __name__ == "__main__":
    check_margins()
    check_smooth_prefix()
    check_shared_vaughan_split()
