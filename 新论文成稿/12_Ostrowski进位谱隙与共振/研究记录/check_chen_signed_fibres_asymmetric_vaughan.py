"""Exact tests for the signed cofactor and asymmetric Vaughan reductions."""

from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import isqrt, prod


@lru_cache(maxsize=None)
def divisors(n):
    result = set()
    for d in range(1, isqrt(n) + 1):
        if n % d == 0:
            result.update((d, n // d))
    return tuple(sorted(result))


@lru_cache(maxsize=None)
def factors(n):
    result = []
    for p in range(2, isqrt(n) + 1):
        while n % p == 0:
            result.append(p)
            n //= p
        if p * p > n:
            break
    if n > 1:
        result.append(n)
    return tuple(result)


@lru_cache(maxsize=None)
def mobius(n):
    fs = factors(n)
    return (-1) ** len(fs) if len(set(fs)) == len(fs) else 0


def check_cofactor_boundaries():
    cases = 0
    for m in range(1, 451):
        for U in map(Q, ("3", "5.5", "9", "17", "33")):
            visible = sorted({p for p in factors(m) if p <= U})
            radical = prod(visible)
            for T in sorted({Q(0), Q(1), U / 3, U / 2, U - 1}):
                direct = sum(mobius(e) for e in divisors(m) if T < e <= U)
                for A in divisors(radical):
                    B = radical // A

                    def h(x):
                        return sum(mobius(a) for a in divisors(A) if a <= x)

                    full, edge = 0, 0
                    for d in divisors(B):
                        upper, lower = h(U / d), h(T / d)
                        full += mobius(d) * (upper - lower)
                        if A > 1:
                            if U / A < d <= U:
                                edge += mobius(d) * upper
                            if T / A < d <= T:
                                edge -= mobius(d) * lower
                    assert direct == full
                    if A > 1:
                        assert edge == full
                    if 1 < radical <= U and T == 0:
                        assert direct == 0
                    cases += 1
    print(f"Exact cofactor and edge identities: {cases} cases")


def check_divisor_allocation():
    cases = ties = 0
    for m in range(1, 651):
        fs = factors(m)
        for cursor in range(len(fs) + 1):
            a, z = prod(fs[:cursor]), prod(fs[cursor:])
            largest_a = fs[cursor - 1] if cursor else 1
            if cursor and cursor < len(fs) and fs[cursor - 1] == fs[cursor]:
                ties += 1
            for U in (4, 17, 64):
                expected = sorted(e for e in divisors(m) if e <= U and mobius(e))
                rebuilt = []
                for e_a in divisors(a):
                    for e_z in divisors(z):
                        if e_a * e_z > U or not mobius(e_a) * mobius(e_z):
                            continue
                        if e_z != 1 and factors(e_z)[0] <= largest_a:
                            continue
                        e = e_a * e_z
                        assert mobius(e) == mobius(e_a) * mobius(e_z)
                        rebuilt.append(e)
                assert sorted(rebuilt) == expected
                cases += 1
    assert ties > 0
    print(f"Unique sorted allocation of square-free divisor: {cases} cases, {ties} tied prefixes")


def check_asymmetric_identity():
    def log_weight(n):
        return sum(p + 1 for p in factors(n))

    def mangoldt_weight(n):
        fs = factors(n)
        return fs[0] + 1 if fs and fs[0] == fs[-1] else 0

    cases = 0
    for U, V in ((4, 11), (9, 15), (6, 23)):
        for n in range(1, 501):
            first = mangoldt_weight(n) if n <= V else 0
            first += sum(mobius(a) * log_weight(n // a) for a in divisors(n) if a <= U)
            first -= sum(
                mobius(a) * mangoldt_weight(b)
                for a in divisors(n) if a <= U
                for b in divisors(n // a) if b <= V
            )
            second = sum(
                mangoldt_weight(r) * sum(mobius(e) for e in divisors(n // r) if e > U)
                for r in divisors(n) if r > V
            )
            assert first + second == mangoldt_weight(n)
            cases += 1
    print(f"Asymmetric Vaughan identity with exact integer log weights: {cases} cases")


def check_box_and_parameters():
    width = Q(".0001")
    for centre, vanishes in (
        (tuple(map(Q, (".389", ".220", ".380", ".285", ".066", ".062"))), True),
        (tuple(map(Q, (".389", ".245", ".355", ".285", ".066", ".062"))), False),
    ):
        for r, e, ell, q, p1, p2 in product(*[(x - width, x + width) for x in centre]):
            a, k = 1 - r - e - ell, q + p1 + p2
            assert Q(1, 4) < min(r, ell) and e < Q(1, 4)
            assert q + 3*p1 < Q(".499") and k > Q(".333")
            assert p1 > p2 > Q(19, 7500) and q + p1 > Q(".310")
            assert p1 > (Q(".333") - q) / 9
            for r0 in (r, ell):
                assert a < 1 - Q(".001") - r0 - k < 1 - r0 - k < e
            assert (e + a < Q(1, 4)) == vanishes

    for k, U, V, delta, eps in (
        tuple(map(Q, (".368", ".261", ".369", ".0005", ".0001"))),
        tuple(map(Q, (".414", ".171", ".4145", ".0002", ".0003"))),
    ):
        assert V > max(U, k + delta) and U + V + k < 1
        assert 2*k + U + 2*delta + eps < 1
        assert U > k + delta - (1 - eps - k - delta)/2
        assert eps + delta < Q(".0008")
        lo = max(U, 3*k - 1 + Q(".001"))
        if k < Q(".4"):
            assert k + delta < 2*U and lo == U
        while lo < k + delta:
            hi = min(k + delta, lo + Q(".0001"))
            lower_b = max(Q(0), k + delta - lo)
            upper_b = (1 - k - hi) / 2
            b = (lower_b + upper_b) / 2
            assert 0 < b and lo + b > k + delta and k + hi + 2*b < 1
            assert b < 1 - eps - hi
            lo = hi

    assert Q(".261") < Q(".310") < Q(".367") and Q(".690") + Q(".367") == Q("1.057")
    print("Both actual signed boxes, strict Type I/II margins and live prime pair: verified")


if __name__ == "__main__":
    check_cofactor_boundaries()
    check_divisor_allocation()
    check_asymmetric_identity()
    check_box_and_parameters()
