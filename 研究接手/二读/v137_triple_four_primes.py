"""Exact checks for v137 right-prime shifts and both analytic exponent budgets."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import gcd, isqrt, prod

from v136_triple_dense_crt import kl2_histogram, prime_powers


def check_four_prime_crt():
    cases = 0
    for left, right in [((5, 7), (11, 13)), ((5, 11), (7, 17)), ((7, 11), (13, 19))]:
        q, other = prod(left), prod(right)
        modulus = q * other
        for left_coefficient, right_coefficient in [(16, 16), (27, 9), (32, 81)]:
            if gcd(left_coefficient, q) != 1 or gcd(right_coefficient, other) != 1:
                continue
            difference = left_coefficient * other**3 - right_coefficient * q**3
            assert gcd(difference, modulus) == 1
            for mode in [1, 2, 3, -1, -2]:
                argument = difference * pow(mode, -1, modulus) % modulus
                exact = kl2_histogram(modulus, argument)
                assembled = Counter({0: 1})
                for prime in left + right:
                    lift = modulus // prime
                    local = kl2_histogram(prime, argument * pow(lift, -2, prime))
                    merged = Counter()
                    for (phase, weight), (index, count) in product(assembled.items(), local.items()):
                        merged[(phase + lift * index) % modulus] += weight * count
                    assembled = merged
                assert assembled == exact
                cases += 1
    return cases


def divisors(number):
    small = [d for d in range(1, isqrt(number) + 1) if number % d == 0]
    return small + [number // d for d in small if number // d != d]


def check_shift_degeneracies():
    good = bad = averages = 0
    for first, second, scale, width in [(13, 7, 91, 67), (17, 11, 187, 140), (23, 13, 299, 220)]:
        moduli = [q for q in range(scale, 2 * scale)
                  if gcd(q, first * second) == 1 and len(prime_powers(q)) == 2
                  and all(p == q_power for p, q_power in prime_powers(q))]
        for h, k in product(range(1, width // first + 1), range(1, width // second + 1)):
            shift_one, shift_two = h * first, k * second
            assert 0 < shift_one < first * second and 0 < shift_two < first * second
            assert shift_one != shift_two
            determinant = shift_one * shift_two * (shift_one - shift_two) * (shift_one + shift_two)
            assert determinant != 0
            for q in moduli:
                exceptional = []
                for prime, _ in prime_powers(q):
                    translated = {0, shift_one % prime, shift_two % prime,
                                  (shift_one + shift_two) % prime}
                    is_bad = len(translated) < 4
                    assert is_bad == (determinant % prime == 0)
                    if is_bad:
                        exceptional.append(prime)
                        bad += 1
                    else:
                        good += 1
                assert prod(exceptional) == gcd(q, determinant)
            divisor_mass = sum(isqrt(d) for q in moduli for d in divisors(gcd(q, determinant)))
            rearranged = sum(isqrt(d) * sum(q % d == 0 for q in moduli)
                             for d in divisors(abs(determinant)) if d < 2 * scale)
            assert divisor_mass == rearranged
            averages += 1
    return good, bad, averages


def check_periodic_shift_identity():
    cases = 0
    weight = {m: 11 - 2 * abs(m) for m in range(-5, 6)}
    for step, remainder in [(5, 7), (7, 11), (11, 13)]:
        first = [x * x % 7 - 3 for x in range(step)]
        second = [x * x * x % 17 - 8 for x in range(remainder)]
        direct = sum(value * first[m % step] * second[m % remainder] for m, value in weight.items())
        for shift in range(1, 8):
            displacement = shift * step
            moved = sum(weight[m + displacement] * first[m % step] *
                        second[(m + displacement) % remainder]
                        for m in range(min(weight) - displacement, max(weight) - displacement + 1))
            assert direct == moved
            cases += 1
    return cases


def check_four_prime_exponents():
    a = Fraction(41, 80)
    g = Fraction(1, 99)
    rho = Fraction(11, 50)
    two_step = [
        3 * a / 4 + g / 8 - Fraction(1, 8) - 5 * rho / 4,
        5 * a / 8 - Fraction(1, 16) - 19 * rho / 16,
    ]
    assert max(two_step) == -Fraction(11, 3200) < -Fraction(1, 400)
    assert 2 * Fraction(1, 4) - a == -Fraction(1, 80)
    one_step = [
        3 * a / 4 + g / 8 - Fraction(1, 8) - Fraction(5, 16),
        3 * a / 4 - Fraction(1, 16) - Fraction(23, 64),
        a / 2 + g / 16 - Fraction(3, 16) - Fraction(3, 16),
    ]
    support = [
        a / 2 + g / 4 - Fraction(1, 4) - rho / 2,
        a + 3 * g / 4 - Fraction(3, 4) - rho / 2,
        a / 2 + g / 2 - Fraction(1, 2),
        a - Fraction(1, 2) - 3 * rho / 2,
    ]
    assert max(one_step + support) < -Fraction(1, 400)
    return two_step, one_step, support


def check_reciprocity_separation():
    cases = 0
    for g, g2, u, v, d, numerator in product([3, 5], [1, 3], [7, 13], [9, 14], [-8, 11], [1, 5]):
        modulus_scale, amp_scale, e_scale = 300, 7, 32
        g_scale, g2_scale, nu_scale, amp = 4, 2, 8, 1024
        coefficient = Fraction(amp * e_scale * nu_scale * g_scale, modulus_scale**2 * amp_scale)
        factorized = coefficient * Fraction(d, e_scale) * Fraction(numerator, nu_scale)
        factorized *= Fraction(g_scale, g) * Fraction(g2_scale, g2)
        factorized *= Fraction(modulus_scale, g_scale * u)
        factorized *= Fraction(modulus_scale, g_scale * g2_scale * v)
        factorized *= Fraction(amp_scale, 5)
        assert factorized == Fraction(amp * d * numerator, g * g2 * u * v * 5)
        cases += 1

    def form(x, y):
        return (3 + 5j) * x[0] * y[0].conjugate() + (2 - 7j) * x[0] * y[1].conjugate()

    x, y = [2 - 1j, 3 + 4j], [1 + 6j, -9 + 2j]
    polarized = 0j
    for unit in [1, -1, 1j, -1j]:
        diagonal = [a + unit * b for a, b in zip(x, y)]
        polarized += unit * form(diagonal, diagonal)
    assert polarized == 4 * form(x, y)
    return cases


def check_joint_spectral_exponents():
    results = []
    for a in [Fraction(0), Fraction(1, 20), Fraction(41, 518), Fraction(2, 25), Fraction(1, 12)]:
        amplifier = Fraction(1, 8) - a / 2
        exponents = [
            a - amplifier,
            -Fraction(1, 2) + 2 * a - amplifier / 2,
            Fraction(3, 2) * (a - amplifier),
            -Fraction(1, 2) + 2 * a + 2 * amplifier + (2 - 8 * amplifier) / 8,
        ]
        assert max(exponents) == (12 * a - 1) / 8
        results.append((a, amplifier, tuple(exponents)))
    assert results[-2][1] == Fraction(17, 200)
    assert max(results[-2][2]) == -Fraction(1, 200)
    assert -max(results[-3][2]) / 2 == Fraction(13, 4144)
    return results


def main():
    print("Exact four-prime CRT polynomials:", check_four_prime_crt())
    print("Good and bad shift factors, divisor mass rearrangements:", check_shift_degeneracies())
    print("Periodic shift identities:", check_periodic_shift_identity())
    print("Two-step, one-step, auxiliary exponents:",
          [[str(entry) for entry in row] for row in check_four_prime_exponents()])
    print("Real-phase separations and polarization:", check_reciprocity_separation())
    print("Joint spectral exponents:")
    for a, amplifier, exponents in check_joint_spectral_exponents():
        print(a, amplifier, " ".join(map(str, exponents)))


if __name__ == "__main__":
    main()
