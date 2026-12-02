"""Exact checks for the signed Rosser remainder in the moving residue.

Run with python -B check_chen_joint_residue.py.
"""

from fractions import Fraction as Q
from itertools import combinations
from math import gcd, isqrt, prod

from recalculate_chen_levels import LinearSieveBounds, log_bounds
from recalculate_chen_zero_phase import normalized_penalty


def mobius_phi_tables(bound):
    mu = [1] * (bound + 1)
    phi = list(range(bound + 1))
    for p in range(2, bound + 1):
        if phi[p] != p:
            continue
        for n in range(p, bound + 1, p):
            mu[n] *= -1
            phi[n] -= phi[n] // p
        for n in range(p * p, bound + 1, p * p):
            mu[n] = 0
    return mu, phi


def check_ramanujan_identity():
    cutoff, largest_modulus = 113, 60
    primes = [n for n in range(2, cutoff + 1)
              if all(n % p for p in range(2, isqrt(n) + 1))]
    mu, phi = mobius_phi_tables(largest_modulus)
    weights = {k: (-1 if k % 3 else 1) for k in range(1, largest_modulus + 1)
               if k % 5 != 0}
    multipliers = [Q(0)] * (largest_modulus + 1)
    for s in range(1, largest_modulus + 1):
        multipliers[s] = sum(Q(weights.get(k, 0), k)
                             for k in range(s, largest_modulus + 1, s))

    def ramanujan(s, n):
        common = gcd(s, n)
        return sum(d * mu[s // d] for d in range(1, common + 1) if common % d == 0)

    for target in range(130):
        direct = sum(
            weight * (sum((p - target) % k == 0 for p in primes)
                      - Q(len(primes) * (gcd(target, k) == 1), phi[k]))
            for k, weight in weights.items()
        )
        grouped = sum(
            multipliers[s] * (
                sum(ramanujan(s, p - target) for p in primes)
                - Q(mu[s] * len(primes), phi[s]) * ramanujan(s, target)
            )
            for s in range(1, largest_modulus + 1)
        )
        assert direct == grouped
    print("Signed Ramanujan identity: checked 130 targets in exact rationals.")


def check_maynard_region():
    delta = Q(".0009")
    x2, x3, x1 = Q(".042"), Q(".070"), Q(".3889")
    assert x1 + x2 + x3 == Q(".5") + delta
    assert 40 * delta < x2 < Q(".05") - 7 * delta
    assert Q(".1") + 12 * delta < x2 + x3
    assert x3 + Q(3, 5) * x2 < Q(".1") - 4 * delta
    assert Q(".5006") - Q(".0419") - Q(".0699") < x1

    q_band = Q(".30000"), Q(".30002")
    head_bands = [(Q(".06995"), Q(".06996")), (Q(".04795"), Q(".04796")),
                  (Q(".04195"), Q(".04196")), (Q(".04065"), Q(".04066"))]
    assert Q(".0699") < head_bands[0][0] < head_bands[0][1] < x3
    assert Q(".0419") < head_bands[2][0] < head_bands[2][1] < x2
    modulus_low = q_band[0] + sum(left for left, right in head_bands)
    modulus_high = q_band[1] + sum(right for left, right in head_bands)
    assert Q(".5") < modulus_low < modulus_high < Q(".5006")
    assert q_band[1] + 3 * head_bands[0][1] < Q(".56")
    assert q_band[1] + head_bands[0][1] + head_bands[1][1] + 3 * head_bands[2][1] < Q(".56")
    print(f"Maynard rectangle: genuine moduli in [{float(modulus_low):.5f}, {float(modulus_high):.5f}] in log scale.")


def check_three_slot_barrier():
    chi = Q(7, 32)
    for u, h, t in [(Q(".230"), Q(".555"), Q(".224")),
                    (Q(".300"), Q(".552"), Q(".250"))]:
        assert 1 - h - u < t < u < Q(1, 3)
        assert t + h + u > 1
        assert chi + 2 * h + 3 * u > 2

    q_low, q_high = Q(".300"), Q(".3001")
    p_low, p_high, tail = Q(".00504"), Q(".005042"), Q(".001")
    assert q_high + 51 * p_high < Q(".56")  # largest head odd prefix
    assert q_high + 50 * p_high + 3 * tail < Q(".56")
    assert q_low + 50 * p_low == Q(".552")
    assert q_high + 50 * p_high + tail == Q(".5532")
    assert chi + 2 * Q(".555") + 3 * Q(".230") > 2
    assert Q(".555") + 2 * Q(".230") > 1
    print("Three-slot barrier: an open HB window persists for the full upper shell.")


def check_pointwise_compensation():
    head = (19, 17, 13, 11)
    medium_prime = 101
    high = medium_prime * head[0] * head[1] * head[2] ** 3 + 1
    low = medium_prime * (prod(head) - 1)
    original, truncated, compensated = 0, 0, 0
    for size in range(len(head) + 1):
        for primes in combinations(head, size):
            odd_tests = (
                medium_prime * prod(primes[:j]) * primes[j] ** 3 < high
                for j in range(0, size, 2)
            )
            if not all(odd_tests):
                continue
            sign = (-1) ** size
            original += sign
            if medium_prime * prod(primes) <= low:
                truncated += sign
            safe_tests = (
                medium_prime * prod(primes[:j]) * primes[j] ** 2 <= low
                for j in range(0, size, 2)
            )
            if all(safe_tests):
                compensated += sign
    assert (original, truncated, compensated) == (0, -1, 0)
    print("Four-prime polynomial: full=0, naive truncation=-1, stopped tree=0.")


def check_positive_majorant_budget():
    low, high = normalized_penalty(LinearSieveBounds(), Q(".108"), Q(".230"), Q(".330"), Q(".56"))
    # high bounds half the integral divided by 2e^gamma_E.
    assert 2 * high < Q(7, 50)
    # gamma_E < H_1024 - log(1024) < log(25/14).
    harmonic = sum(Q(1, n) for n in range(1, 1025))
    log_two_low = log_bounds(Q(2), terms=16)[0]
    log_ratio_low = log_bounds(Q(25, 14), terms=16)[0]
    assert harmonic - 10 * log_two_low < log_ratio_low
    assert Q(".004") * Q(7, 50) * Q(25, 7) == Q(".002")
    print(f"Majorant budget: normalized integral in [{float(2 * low):.9f}, {float(2 * high):.9f}],")
    print("so a 0.4 percent excess mass costs less than 0.002 in sieve units.")


if __name__ == "__main__":
    check_ramanujan_identity()
    check_maynard_region()
    check_three_slot_barrier()
    check_pointwise_compensation()
    check_positive_majorant_budget()
