"""Exact checks of conductor inversion, signed recursion and exponent cuts."""

from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from math import gcd, isqrt, prod


@lru_cache(maxsize=None)
def divisors(n):
    return tuple(sorted({v for d in range(1, isqrt(n) + 1)
                         if n % d == 0 for v in (d, n // d)}))


@lru_cache(maxsize=None)
def factors(n):
    result = []
    for p in range(2, isqrt(n) + 1):
        while n % p == 0:
            result.append(p)
            n //= p
        if p * p > n:
            break
    return tuple(result + ([n] if n > 1 else []))


def mu(n):
    ps = factors(n)
    return (-1) ** len(ps) if len(ps) == len(set(ps)) else 0


def phi(squarefree):
    return prod(p - 1 for p in factors(squarefree))


def check_projection():
    cases = 0
    for k in (15, 21, 35, 105, 165, 231):
        units = [n for n in range(1, k) if gcd(n, k) == 1]
        for N in units[::4]:
            for n in units:
                for ell in divisors(k):
                    inversion = sum(
                        mu(ell // d) * phi(d)
                        for d in divisors(ell) if (n - N) % d == 0
                    )
                    local_product = prod(
                        (p - 1) * ((n - N) % p == 0) - 1 for p in factors(ell)
                    )
                    assert inversion == local_product
                    cases += 1
    print(f"Primitive conductor inversion on the actual unit classes: {cases} cases")


def check_signed_recursion():
    def log_weight(n):
        return sum(p + 1 for p in factors(n))

    def mangoldt_weight(n):
        ps = factors(n)
        return ps[0] + 1 if ps and ps[0] == ps[-1] else 0

    def last_weight(t, cutoff):
        return sum(mu(d) for d in divisors(t) if d > cutoff)

    def initial_terms(s, cutoff):
        small = mangoldt_weight(s) if s <= cutoff else 0
        middle = sum(mu(d) * log_weight(s // d) for d in divisors(s) if d <= cutoff)
        subtraction = sum(
            mu(d) * mangoldt_weight(e)
            for d in divisors(s) if d <= cutoff
            for e in divisors(s // d) if e <= cutoff
        )
        return small + middle - subtraction

    counts = Counter()

    def evaluate(s, m, stored):
        C = m * prod(stored)
        n = C * s
        if C > 25:
            counts["terminal"] += 1
            cutoff = 4
            return initial_terms(s, cutoff) + sum(
                mangoldt_weight(v) * last_weight(s // v, cutoff)
                for v in divisors(s) if min(v, s // v) > cutoff
            )
        cutoff = 2
        total = initial_terms(s, cutoff)
        for s1 in divisors(s):
            s2 = s // s1
            if min(s1, s2) <= cutoff:
                continue
            if s2 > 55:
                assert s1 <= 55
                counts["large_cofactor"] += 1
                short = -sum(mu(d) for d in divisors(s2) if d <= cutoff)
                assert short == last_weight(s2, cutoff)
                total += mangoldt_weight(s1) * short
            elif s1 > 55:
                counts["repeat"] += 1
                assert C * s2 > C * cutoff
                assert m * prod(stored + (s2,)) * s1 == n
                total += last_weight(s2, cutoff) * evaluate(s1, m, stored + (s2,))
            else:
                counts["balance"] += 1
                total += mangoldt_weight(s1) * last_weight(s2, cutoff)
        return total

    cases = 0
    for m in range(5, 21):
        for r in range(1, 3001 // m):
            assert evaluate(r, m, ()) == mangoldt_weight(r)
            cases += 1
    assert all(counts[key] for key in ("terminal", "large_cofactor", "repeat", "balance"))
    print(f"Signed iterated identities: {cases} cases; branch counts {dict(counts)}")


def check_cutoffs():
    sigma = Q(".0008")

    def verify(k, U, V, tau, b, omega, delta, eps):
        assert U < 1-2*k and V > k+delta and U+V+k < 1
        assert 2*k+omega+b < 1 and k+omega < Q(1, 2)
        assert tau > (3*k-1+omega)/2 + delta + eps/2
        assert 2*k+U+2*delta+eps < 1 and eps+2*delta < min(omega, sigma)
        assert (1-k)/2 < 1-eps-k-omega
        L, end = 3*k-1+omega, k+omega
        gap = min((1-2*k-omega)/2, (omega-2*delta)/2)
        for lo in (L, (3*L+end)/4, (L+end)/2, (L+3*end)/4, end):
            hi = min(end, lo + gap)
            b_min, b_max = max(Q(0), k+delta-lo), (1-k-hi)/2
            b_final = (b_min+b_max)/2
            assert 0 < b_final and lo+b_final > k+delta and 2*b_final+hi+k < 1

    for k in (Q(1, 3), Q(".3999"), Q(".414"), Q(3, 7)-Q(".000001"),
              Q(".471"), Q(".499"), Q(".499999")):
        U = (k/3 + 1-2*k)/2 if k < Q(3, 7) else (1-2*k)/2
        tau = U if k < Q(3, 7) else (3*k-1)/2 + Q(".0001")
        V, b = (1-U)/2, (1-2*k)/3
        omega = min(1-2*k-b, Q(1, 2)-k, 2*tau-(3*k-1), sigma) / 8
        delta = eps = min(omega, V-k, 1-2*k-U, sigma) / 32
        verify(k, U, V, tau, b, omega, delta, eps)
        if k < Q(3, 7):
            assert k+delta < 3*U

    verify(*map(Q, (".414", ".171", ".4145", ".171", ".100", ".002", ".0002", ".0003")))
    verify(*map(Q, (".471", ".055", ".472", ".208", ".028", ".002", ".0002", ".0003")))
    q, *ps = map(Q, (".300", ".060", ".057", ".020", ".019", ".014"))
    assert q+sum(ps) == Q(".470") and q+ps[0] > Q(".3327")
    tests = [q+sum(ps[:j])+3*ps[j] for j in range(0, len(ps), 2)]
    assert tests == list(map(Q, (".480", ".477", ".498")))
    assert max(tests) + Q(".00032") < Q(".499")
    primes_m = list(map(Q, (".0428", ".0429", ".0430", ".0431", ".0432")))
    assert max(primes_m) < Q(".055") < sum(primes_m[:2])
    assert sum(primes_m) == Q(".215") > Q(".208")
    assert Q(".785") + q + sum(ps) == Q("1.255")
    assert Q(".99")*Q(".3249") > Q(".3121")
    print("Strict parameter choices through .499999 and the real .470 Rosser box: verified")


if __name__ == "__main__":
    check_projection()
    check_signed_recursion()
    check_cutoffs()
