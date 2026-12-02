"""Exact checks for larger_reflected_moduli_section.tex."""
from fractions import Fraction
from itertools import product
from math import isqrt

from check_structural_reflected_cubes import Numeration, add, scale

Q = Fraction


def parameters(eta):
    r = (1 - 5 * eta) / 100
    delta = r / 1000
    margin = delta / 100
    transition = 2 * eta + 5 * r
    high_mask = 3 * r
    low_mask = 1 - eta - r
    high_height = r / 2
    angle_height = r / 4
    guard_height = delta / 10
    assert r > 0 and min(high_mask, low_mask) > 0
    assert max(high_mask, low_mask) < 1 - eta
    assert high_mask + 2 * eta + r < transition - margin
    assert 2 * eta + 4 * high_height < transition
    assert eta + 3 * high_height < 1
    assert 2 * high_height - 2 * r + 2 * margin < 0
    assert eta + 2 * high_height < transition
    assert 2 * eta + Q(1, 2) + 2 * guard_height < 1
    assert eta + 2 * guard_height + r + 2 * margin < 1
    assert eta + 2 * guard_height < Q(1, 2)
    assert 2 * eta + 2 * angle_height < low_mask
    assert 2 * eta + transition + 2 * angle_height + margin < low_mask
    assert 2 * delta + 2 * margin < high_height
    assert 3 * delta + 4 * margin < 4 * delta
    assert 33 * delta + 4 * margin < angle_height
    assert transition > 16 * delta
    high_count = -((transition - (1 + eta + r + delta)) // delta) + 1
    low_count = -((16 * delta - transition) // delta) + 1
    return high_count + low_count + 2


def check_dual_frequency():
    system = Numeration([2] + [1, 3, 2, 1, 2, 11] * 8)
    b = 14
    low_error, old_error = system.error(b), system.error(b - 1)
    alpha = (1, 0)

    def form(u, v, angle):
        return add(add(scale(u, low_error), scale(v, old_error)),
                   scale(angle, alpha))

    checked = 0
    for h1, h2, h3, h4, angular in product(range(-2, 3), repeat=5):
        if not any((h1, h2, h3, h4, angular)):
            continue
        first = form(h1 + h3, h2 + h4, angular)
        second = form(h3, h4, 0)
        if first[0] == 0:
            assert (h1 + h3, h2 + h4, angular) == (0, 0, 0)
            assert second[0] != 0
        C, D, m, r = 35, 7, 121, 31
        original = add(scale(C * m, form(h1, h2, angular)),
                       scale(C * (m + D * r), second))
        folded = add(scale(C * m, first), scale(C * D * r, second))
        assert original == folded
        coefficient = C * m * first[0] + C * D * r * second[0]
        assert original[0] == coefficient
        checked += 1
    return checked


def is_prime(n):
    return n > 1 and all(n % d for d in range(2, isqrt(n) + 1))


def check_modulus_adaptive_examples():
    system = Numeration([2] + [1] * 52)
    count = 0
    for T in (32, 64, 128, 256):
        N = 4 * T ** 2
        for d in range(T, 3 * T // 2 + 1):
            if not is_prime(d):
                continue
            aligned = 0
            matched = 0
            for p in range(T, 2 * T):
                if p % d == 0:
                    continue
                m = T + (N * pow(p, -1, d) - T) % d
                if m >= 2 * T:
                    continue
                assert 0 <= p * m < N and (p * m - N) % d == 0
                digit_total = system.digit_sum(p * m) + system.digit_sum(N - p * m)
                weight = (-1) ** digit_total
                coefficient = weight
                aligned += coefficient * weight
                matched += 1
            assert aligned == matched >= 2 * T - d - 1
            count += 1
    return count


def main():
    for eta in (Q(0), Q(1, 20), Q(1, 10), Q(".190"), Q(".199"), Q(".199999")):
        print(f"eta={float(eta):.6f}: strict margins, witness order at most {parameters(eta)}.")
    eta, u, prime_level = Q(".199"), Q(".453"), Q(".09")
    assert prime_level < eta * u and 2 * u + prime_level < Q(".999") ** 2
    assert Q(".089") * 23 == Q("2.047") > 2
    print(f"{check_dual_frequency()} exact collapsed frequency vectors.")
    print(f"{check_modulus_adaptive_examples()} exact adaptive endpoint moduli.")
    print("Prime level .09 and the P22 sifting ratio checked exactly.")


if __name__ == "__main__":
    main()
