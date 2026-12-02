from collections import defaultdict
from fractions import Fraction as Q
from math import gcd, isqrt


def verify_frequency_collisions():
    counts = defaultdict(set)
    checked = 0
    for short in range(1, 18):
        for other_short in range(1, 18):
            for harmonic in range(-6, 7):
                for other_harmonic in range(-6, 7):
                    if harmonic == other_harmonic:
                        continue
                    difference = short - other_short
                    phase_index = short * harmonic - other_short * other_harmonic
                    product = phase_index - harmonic * difference
                    assert product == other_short * (harmonic - other_harmonic)
                    assert product != 0 and product % other_short == 0
                    seen = counts[difference, harmonic, phase_index]
                    assert other_short not in seen
                    seen.add(other_short)
                    checked += 1
    return checked


def verify_rational_cases():
    checked = 0
    for root in (10, 18, 23):
        x = root**2
        for q in range(1, root + 1):
            for a in range(q):
                if gcd(a, q) != 1:
                    continue
                for offset in (Q(0), Q(1, q * x), Q(-1, q * root), Q(1, q * root)):
                    height = q * (1 + x * abs(offset))
                    for length in (isqrt(root), root):
                        long = x // length
                        weight = 0
                        for d in range(1, length + 1):
                            phase = d * (Q(a, q) + offset)
                            distance = abs(phase - round(phase))
                            weight += min(long, 1 / distance) if distance else long
                        baseline = x / height + length + q
                        if q * abs(offset) * length > Q(1, 2):
                            baseline += long
                        assert weight <= 8 * baseline
                        checked += 1
    return checked


def verify_exponents(tau, beta):
    limit = 1 / (2 * tau + 2)
    eta = (limit - beta) / 10
    b = beta + eta
    assert 0 < beta < b < limit
    assert 2 * beta + eta < Q(1, 2)
    assert (2 * tau + 1) * beta + tau * eta < 1
    assert 4 * b < 1 and (2 * tau + 1) * b < 1
    assert (2 * tau + 2) * b < 1
    assert Q(2, 3) < 1 - beta
    return (2 * tau + 2) * b


print(f"Unequal-harmonic divisor recovery verified on {verify_frequency_collisions()} tuples")
print(f"Finite rational-height bounds verified in {verify_rational_cases()} boxes")

for tau, beta in (
    (Q(1), Q(1, 4) - Q(1, 10**9)),
    (Q(101, 100), Q(6, 25)),
    (Q(6, 5), Q(5, 24)),
    (Q(3, 2), Q(19, 100)),
    (Q(7, 3), Q(7, 50)),
    (Q(5), Q(2, 25)),
):
    charge = verify_exponents(tau, beta)
    print(f"tau={tau}, beta={beta}: low-arc charge {charge}")

for beta in (Q(5, 24), Q(6, 25), Q(1, 4) - Q(1, 10**9)):
    arc_exponent = (beta + Q(1, 4)) / 2
    matched_exponent = Q(3, 4)
    assert arc_exponent + Q(1, 2) < matched_exponent
    assert 3 * arc_exponent < matched_exponent
    assert arc_exponent + matched_exponent < 1
    assert beta < arc_exponent < Q(1, 4)
    print(f"Matched exponent {matched_exponent}: beta={beta}, arc exponent {arc_exponent}")
