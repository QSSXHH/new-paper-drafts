"""Independent checks of the critical width-chain profile."""

import cmath
import math
from fractions import Fraction as Q
from itertools import product


def check_bridge():
    count = 0
    for start_cap in (65, 128, 501, 2111):
        caps = (start_cap, start_cap + 1, start_cap + 2)
        moderate = [(a // 8, a // 3, a // 2, 7 * a // 8) for a in caps]
        for left, right in product((1, 2), repeat=2):
            for offsets in product(*moderate):
                routes = []
                for next_values in ((1, 1, 1), (2, 1, 1)):
                    a_state, b_state = left, right
                    pair_sum = 0
                    first_moment = 0
                    difference_variance = 0
                    weighted_b = 0
                    for i, (a, m, next_b) in enumerate(zip(caps, offsets, next_values)):
                        digit_sum = a * b_state + next_b - m - a_state
                        low = max(1, digit_sum - a + 1)
                        high = min(a - 1, digit_sum - 1)
                        interval_length = high - low + 1
                        assert 20 * interval_length >= a
                        pair_sum += digit_sum
                        first_moment += low + high - digit_sum
                        difference_variance += Q(interval_length**2 - 1, 3)
                        weighted_b += (43 + i) * b_state
                        a_state, b_state = b_state, next_b
                    assert first_moment == 0
                    assert a_state == b_state == 1
                    assert difference_variance >= Q(start_cap**2, 10000)
                    routes.append((pair_sum, weighted_b))
                assert routes[1][0] - routes[0][0] == caps[1]
                assert routes[1][1] - routes[0][1] == 44
                count += 1
    return count


def check_gram_and_islands():
    gram_count = 0
    island_count = 0
    for m in (8, 16, 32, 64, 128):
        D = m**3
        L = m**2
        A = D * m
        for j in (D // 17, D // 4, D - L):
            a = j + 2
            for il, ir in product(range(0, L // 4, L // 32), range(3 * L // 4, L, L // 32)):
                xl, xr = Q(il, L), Q(ir, L)
                fl, fr = Q(a + il, D), Q(a + ir, D)
                determinant = fl * xr - fr * xl
                assert determinant == Q(a, D) * (xr - xl)
                assert determinant > Q(1, 40)
                gram_count += 1
            midpoint = a + L // 2
            displacement = 2 * D.bit_length()
            for actual_midpoint in (midpoint - displacement, midpoint, midpoint + displacement):
                maximum_label = int(Q(actual_midpoint, 8 * L) + Q(1, 2))
                for label in range(-maximum_label, maximum_label + 1):
                    shifted = Q(label, actual_midpoint)
                    nominal = Q(label, midpoint)
                    anchor = Q(label, a)
                    assert A * abs(nominal - shifted) <= Q(8 * displacement, m)
                    assert A * abs(anchor - nominal) <= 170 * abs(label)
                    island_count += 1
    return gram_count, island_count


def dot(left, right):
    return sum(a * b for a, b in zip(left, right))


def sigmas(x):
    return (11 * x[0] + 4 * x[1], 4 * x[0] + 9 * x[1])


def inverse_sigmas(x):
    return ((9 * x[0] - 4 * x[1]) / Q(83), (11 * x[1] - 4 * x[0]) / Q(83))


def check_completion():
    mu_minus_z = (Q(-3, 5), Q(4, 7))
    count = 0
    for gamma in ((Q(5), Q(-2)), (Q(7, 3), Q(9, 7))):
        shift = inverse_sigmas(gamma)
        tau_squared = Q(13, 7)
        variance_v = tau_squared + dot(shift, gamma)
        for numerator, x, y in product(range(-4, 5), range(-4, 5), range(-4, 5)):
            frequency = Q(numerator, 11)
            xi = (Q(x, 9), Q(y, 13))
            eta = tuple(a + frequency * b for a, b in zip(xi, shift))
            original = (
                dot(xi, sigmas(xi))
                + 2 * frequency * dot(xi, gamma)
                + frequency**2 * variance_v
            )
            completed = dot(eta, sigmas(eta)) + frequency**2 * tau_squared
            assert original == completed
            schur_phase = -frequency * dot(shift, mu_minus_z)
            assert dot(xi, mu_minus_z) == dot(eta, mu_minus_z) + schur_phase
            count += 1
    return count


def check_gaussian_inversion():
    gamma = (Q(5), Q(-2))
    shift = inverse_sigmas(gamma)
    tau_squared = Q(13, 7)
    variance_v = float(tau_squared + dot(shift, gamma))
    step = 0.02
    coordinates = [k * step for k in range(-100, 101)]
    for frequency, z_minus_mu in (
        (Q(1, 5), (Q(11, 5), Q(-9, 7))),
        (Q(-2, 7), (Q(8, 5), Q(12, 7))),
        (Q(1, 8), (Q(-3, 5), Q(13, 7))),
    ):
        f = float(frequency)
        total = 0j
        for x, y in product(coordinates, repeat=2):
            energy = 11 * x**2 + 8 * x * y + 9 * y**2 + 2 * f * (5 * x - 2 * y)
            energy += f**2 * variance_v
            total += cmath.exp(-2 * math.pi**2 * energy - 2j * math.pi * dot((x, y), z_minus_mu))
        total *= step**2
        density = math.exp(-float(dot(z_minus_mu, inverse_sigmas(z_minus_mu))) / 2)
        density /= 2 * math.pi * math.sqrt(83)
        envelope = density * math.exp(-2 * math.pi**2 * f**2 * float(tau_squared))
        phase = 2j * math.pi * f * dot(shift, z_minus_mu)
        predicted = envelope * cmath.exp(phase)
        wrong_sign = envelope * cmath.exp(-phase)
        assert abs(total - predicted) < 2e-13
        assert abs(total - wrong_sign) > 1e-5
    return 3


if __name__ == "__main__":
    print(f"{check_bridge()} exact two-route bridge comparisons")
    grams, islands = check_gram_and_islands()
    print(f"{grams} exact Gram determinants and {islands} exact island translations")
    print(f"{check_completion()} exact Schur square and phase completions")
    print(f"{check_gaussian_inversion()} direct Gaussian integrations distinguish the phase sign")
    print("PASS")
