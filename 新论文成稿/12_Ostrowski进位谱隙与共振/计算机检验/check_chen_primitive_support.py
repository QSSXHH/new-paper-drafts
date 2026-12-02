"""Exact checks for the signed conductor reduction and the split-level extension.

Run from this directory with python -B check_chen_primitive_support.py.
"""

from fractions import Fraction as Q
from functools import cache
from itertools import combinations
from math import gcd, isqrt, lcm, prod

from recalculate_chen_levels import log_bounds
from recalculate_chen_zero_phase import (
    BASE,
    GAMMA,
    LinearSieveBounds,
    normalized_f,
    normalized_penalty,
    profile,
    switched_loss,
)


@cache
def prime_factors(n):
    factors = {}
    for p in range(2, isqrt(n) + 1):
        while n % p == 0:
            factors[p] = factors.get(p, 0) + 1
            n //= p
        if n == 1:
            break
    if n > 1:
        factors[n] = factors.get(n, 0) + 1
    return factors


@cache
def divisors(n):
    small = [d for d in range(1, isqrt(n) + 1) if n % d == 0]
    return sorted(set(small + [n // d for d in small]))


def phi(n):
    return prod((p - 1) * p ** (exponent - 1)
                for p, exponent in prime_factors(n).items())


def mobius(n):
    factors = prime_factors(n)
    return 0 if any(exponent > 1 for exponent in factors.values()) else (-1) ** len(factors)


def is_prime(n):
    return n >= 2 and prime_factors(n) == {n: 1}


def rosser_weights(target, level):
    small_primes = [p for p in range(2, 20) if is_prime(p) and target % p]
    result = {}
    for q in (23, 29, 31, 37):
        if target % q == 0:
            continue
        for length in range(len(small_primes) + 1):
            for head in combinations(reversed(small_primes), length):
                modulus = q * prod(head)
                if not 200 < modulus <= level:
                    continue
                if all(q * prod(head[:j]) * head[j] ** 3 < level
                       for j in range(0, length, 2)):
                    result[modulus] = (q, (-1) ** length)
    return result


def check_conductors_and_dense_divisors():
    target, level = 418, 180_000
    primes = [p for p in range(2, target) if is_prime(p)]
    modes = set()
    weights = rosser_weights(target, level)

    @cache
    def primitive(mode):
        return sum(
            mobius(mode // s) * phi(s)
            * sum(gcd(p, mode) == 1 and (p - target) % s == 0 for p in primes)
            for s in divisors(mode)
        )

    for modulus, (q, weight) in weights.items():
        direct = sum((p - target) % modulus == 0 for p in primes) - Q(len(primes), phi(modulus))
        folded = Q(sum(primitive(m) for m in divisors(modulus) if m > 1), phi(modulus))
        unit_correction = sum(
            Q(int((p - target) % (modulus // p) == 0), p - 1)
            for p in prime_factors(modulus) if p < target
        )
        assert direct == folded - unit_correction
        for mode in divisors(modulus):
            if mode % q:
                continue
            modes.add(mode)
            tail_divisors = divisors(mode // q)
            assert all(larger * mode <= level * smaller
                       for smaller, larger in zip(tail_divisors, tail_divisors[1:]))

    assert len(weights) >= 20 and len(modes) >= 30
    print(f"Verified primitive projection and dense divisors on {len(weights)} Rosser moduli and {len(modes)} q-conductors.")


def check_conditional_quadratic_form():
    target, q = 418, 31
    small_primes = (3, 5, 7)
    weights = {1: Q(1), 2: Q(-1, 4), 3: Q(-1, 2), 4: Q(-1, 3),
               5: Q(-1, 4), 6: Q(1, 6), 7: Q(-1, 7), 9: Q(1, 8)}
    period = lcm(q, *small_primes, *weights)
    compatible = [n for n in range(period) if (target - n) % q == 0
                  and all((target - n) % p for p in small_primes)]
    direct = sum(sum(a for r, a in weights.items() if n % r == 0) ** 2
                 for n in compatible) / len(compatible)

    @cache
    def density(n):
        return prod(Q(1, (p - 1 if p in small_primes else p) * p ** (j - 1))
                    for p, j in prime_factors(n).items())

    def diagonal_weight(n):
        return sum(Q(mobius(n // d), 1) / density(d) for d in divisors(n))

    quadratic_form = sum(
        diagonal_weight(s) * sum(a * density(r) for r, a in weights.items() if r % s == 0) ** 2
        for s in range(1, max(weights) + 1)
    )
    optimum_denominator = sum(Q(mobius(s) ** 2) / diagonal_weight(s)
                              for s in range(1, max(weights) + 1))
    assert direct == quadratic_form >= 1 / optimum_denominator
    print(f"Verified conditional Selberg diagonalization on {len(compatible)} CRT residues.")


def check_sieve_bracket():
    sieve = LinearSieveBounds()
    f_low, _ = normalized_f(sieve, BASE / GAMMA)
    old_lower = f_low - switched_loss()[1] - sum(
        normalized_penalty(sieve, GAMMA, u, v, level)[1]
        for u, v, level in profile(Q(".560"))
    )
    assert old_lower > Q(".00112673")
    # H_16 - log(17) < gamma_E and is greater than log(1.7).
    harmonic = sum(Q(1, n) for n in range(1, 17))
    log_seventeen = 4 * log_bounds(Q(2), terms=16)[1] + log_bounds(Q(17, 16), terms=16)[1]
    assert harmonic - log_seventeen > log_bounds(Q("1.7"), terms=16)[1]
    chi = Q(7, 32)
    for stop, required, loss_ceiling in [(243, Q(".00117"), Q(".000782312")),
                                         (245, Q(".00054"), Q(".000965533"))]:
        loss = Q(0)
        for j in range(230, stop):
            u, v = Q(j, 1000), Q(j + 1, 1000)
            level = 1 - (chi + 3 * v) / 2 - Q(".00025")
            ceiling = min((1 + u) / 2,
                          (1 - (Q(3, 2) - 2 * chi) * v) / (1 + chi),
                          1 - (chi + 3 * v) / 2)
            assert max(2 * v, v + GAMMA) < level < ceiling
            assert 1 < (level - v) / GAMMA <= (level - u) / GAMMA <= 3
            loss += GAMMA * (Q(".560") - level) * (v - u) / (
                2 * u * (level - v) * (Q(".560") - v)
            )
        assert loss < loss_ceiling
        assert Q("3.4") * (Q(".00112673") - loss) > required
        print(f"Closed q through N^.{stop}, certified new bracket > {float(required):.5f}.")


def check_model_costs():
    ratio = Q(330, 243)
    log_lower = 2 * (ratio - 1) / (ratio + 1)
    assert log_lower / Q(".440") > Q(".69") > Q(".502")

    swap_ratio = Q(289, 108)
    swap_log_lower = 2 * (swap_ratio - 1) / (swap_ratio + 1)
    assert swap_log_lower / (Q(".223") * Q(".662")) > 1 / Q(".169")
    assert Q(".230") + Q(".108") + 2 * Q(".381") > 1
    assert 3 * Q(".230") + Q(".381") > 1
    assert 3 * Q(".330") < 1
    print("Certified the relaxed Selberg lower-cost ratio and the strict reweighting loss.")


if __name__ == "__main__":
    check_conductors_and_dense_divisors()
    check_conditional_quadratic_form()
    check_sieve_bracket()
    check_model_costs()
