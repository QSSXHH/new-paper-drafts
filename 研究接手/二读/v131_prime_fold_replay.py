"""Exact checks for the fixed-modulus prime model and the unit-knot comparison."""

from fractions import Fraction as Q
from functools import cache
from math import gcd, isqrt
from itertools import product


@cache
def phi(n):
    return sum(gcd(x, n) == 1 for x in range(n))


@cache
def mobius(n):
    out = 1
    for p in range(2, isqrt(n) + 1):
        if n % p == 0:
            n //= p
            if n % p == 0:
                return 0
            out = -out
    return -out if n > 1 else out


def principal_lifts():
    sample = 0
    for D, q in product(range(1, 62), range(1, 22)):
        L = D * q
        for b in range(q):
            if gcd(b, q) != 1:
                continue
            denoms = [L // gcd(L, b + j * q) for j in range(D)]
            exact = sum(Q(mobius(d) ** 2, phi(d) ** 2) for d in denoms) / D
            predicted = Q(mobius(q) ** 2, phi(D) * phi(q) ** 2) if gcd(D, q) == 1 else Q(0)
            assert exact == predicted, (D, q, b)
            sample += 1
    return sample


def density_budget():
    beta = Q(47, 50)
    cap = Q(347, 150)
    assert cap == 2 + beta / 3
    assert 3 - 3 * beta / 4 < cap and Q(30, 13) < cap
    # The third coefficient has a square root. Compare it by squaring.
    assert 13 - beta > 0 and 9 * beta ** 2 + 222 * beta - 71 > (13 - beta) ** 2
    assert Q(4) / cap - 1 == Q(253, 347)
    assert Q(4) / Q(7, 3) - 1 == Q(5, 7)
    assert Q(253, 347) > Q(5, 7) > Q(2, 3)

    choices = 0
    for a, b, q, T in product(range(19, 25), range(12, 15), (1, 7, 29, 117), (3, 31, 103, 1303)):
        D = 2 ** a * 3 ** b
        L, chosen = q * D, q
        budget = (L * T) ** 47
        assert (q * T) ** 50 <= budget <= (L * T) ** 50
        for p in [2] * a + [3] * b:
            if (chosen * p * T) ** 50 > budget:
                assert (chosen * p * T) ** 50 > budget >= (chosen * T) ** 50
                break
            chosen *= p
        assert L % chosen == 0 and chosen ** 2 >= L
        choices += 1
    return choices


def multiply_poly(a, b):
    out = [Q(0)] * (len(a) + len(b) - 1)
    for j, x in enumerate(a):
        for k, y in enumerate(b):
            out[j + k] += x * y
    return out


def integrate_poly(coefs, a, b):
    return sum(c * (b ** j - a ** j) / j for j, c in enumerate(coefs, 1))


def unit_tent_witness():
    # Missing knot at x=1 with coarsened widths 2,1. The residual has
    # heights 0,-1/3,2/3,-1/3,0 at x=-1,0,1,2,3.
    u = ([Q(-1, 6), Q(-1, 3), Q(-1, 6)], [Q(-1, 6), Q(-1, 3), Q(1, 2)])
    # U(x) is paired against the hat at y=0, with y=x+1/2.
    pieces = [
        (Q(-1), Q(-1, 2), u[0], [Q(3, 2), Q(1)]),
        (Q(-1, 2), Q(0), u[0], [Q(1, 2), Q(-1)]),
        (Q(0), Q(1, 2), u[1], [Q(1, 2), Q(-1)]),
    ]
    inner = sum(integrate_poly(multiply_poly(f, g), a, b) for a, b, f, g in pieces)
    assert inner < -Q(1, 96)
    # a(phi,phi)=a(opposing_unit_hat,opposing_unit_hat)=1.
    # The residual norm is no larger, so this is a lower bound for gain.
    return inner, inner ** 2


if __name__ == "__main__":
    print("exact principal-lift identities", principal_lifts())
    print("divisor selections with exact power comparison", density_budget())
    # Pivotal exact inequalities in the exterior-face sign proof.
    assert Q(165, 437) - Q(3, 14) * Q(3, 7) > Q(2, 7)
    x = Q(23, 32)
    assert -Q(1, 7) - Q(2, 7) * x + Q(19, 30) * x ** 2 < 0
    lower = Q(81, 20608) ** 2 / Q(7, 6) ** 2
    assert lower == Q(59049, 5202448384)
    assert lower - Q(9, 2 ** 21) > Q(1, 147456)
    assert Q(1, 147456) / Q(145, 64) == Q(1, 334080)
    assert Q(1, 1152) * Q(1, 145) / 2 == Q(1, 334080)
    pairing, gain = unit_tent_witness()
    print("unit-hat pairing", pairing, "lower bound on reinsertion gain", gain)
