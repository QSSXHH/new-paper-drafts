"""Exact finite checks for the one-completion Kloosterman moment and tail exponents."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import gcd, isqrt

from v136_triple_dense_crt import prime_powers, root_sum_remainder, unit_inverses


def kl_histogram(q, first, second):
    return Counter((first * x + second * inverse) % q for x, inverse in unit_inverses(q))


def multiply(left, right, modulus, left_scale=1, right_scale=1):
    result = Counter()
    for (a, multiplicity_a), (b, multiplicity_b) in product(left.items(), right.items()):
        result[(left_scale * a + right_scale * b) % modulus] += multiplicity_a * multiplicity_b
    return result


def weighted_units(q, length):
    return [(b, (b * b + 1) % 7 - 3) for b in range(1, length + 1) if gcd(b, q) == 1]


def finite_f(q, c, m, weights):
    out = Counter()
    if gcd(m, q) == 1:
        for b, weight in weights:
            out[c * pow(m * b, -1, q) % q] += weight
    return out


def finite_h(q, c, w, weights):
    out = Counter()
    for b, weight in weights:
        for exponent, count in kl_histogram(q, 1, c * w * pow(b, -1, q)).items():
            out[exponent] += weight * count
    return out


def check_transforms():
    fourier = shifts = cross = 0
    for q in (4, 5, 7, 8, 9, 12, 15, 18, 21):
        for length in (q - 2, 2 * q + 1):
            c = q - 1
            weights = weighted_units(q, length)
            f_values = [finite_f(q, c, m, weights) for m in range(q)]
            h_values = [finite_h(q, c, w, weights) for w in range(q)]
            for w, direct in enumerate(h_values):
                transformed = Counter()
                for m, f in enumerate(f_values):
                    transformed.update({(exponent + m * w) % q: count
                                        for exponent, count in f.items()})
                assert direct == transformed
                fourier += 1
            for h in range(q):
                direct = Counter()
                expected = Counter()
                for w, h_value in enumerate(h_values):
                    pair = multiply(h_value, h_value, q, right_scale=-1)
                    direct.update({(exponent - h * w) % q: count
                                   for exponent, count in pair.items()})
                for m, f in enumerate(f_values):
                    pair = multiply(f_values[(m + h) % q], f, q, right_scale=-1)
                    expected.update({exponent: q * count for exponent, count in pair.items()})
                assert root_sum_remainder(direct, q) == root_sum_remainder(expected, q)
                shifts += 1

    for q, other in ((5, 7), (5, 8), (7, 12), (8, 9), (9, 10)):
        modulus = q * other
        first_weights = weighted_units(q, q + 2)
        second_weights = weighted_units(other, 2 * other - 1)
        first_h = [finite_h(q, q - 1, w, first_weights) for w in range(q)]
        second_h = [finite_h(other, 1, w, second_weights) for w in range(other)]
        products = [multiply(first_h[w % q], second_h[w % other], modulus,
                             left_scale=other, right_scale=-q) for w in range(modulus)]
        for mode in (0, 1, -1, 2, -3, 5, 7, 9):
            direct = Counter()
            for w, pair in enumerate(products):
                direct.update({(exponent - mode * w) % modulus: count
                               for exponent, count in pair.items()})
            first_f = finite_f(q, q - 1, mode * pow(other, -1, q), first_weights)
            second_f = finite_f(other, 1, -mode * pow(q, -1, other), second_weights)
            expected = multiply(first_f, second_f, modulus, left_scale=other, right_scale=-q)
            expected = Counter({exponent: modulus * count for exponent, count in expected.items()})
            assert root_sum_remainder(direct, modulus) == root_sum_remainder(expected, modulus)
            cross += 1
    return fourier, shifts, cross


def completed_correlation(q, c, i, j, h):
    out = Counter()
    for m, inv in unit_inverses(q):
        if gcd(m + h, q) != 1:
            continue
        first = kl_histogram(q, i, c * pow(m + h, -1, q))
        second = kl_histogram(q, j, c * inv)
        out.update(multiply(first, second, q, right_scale=-1))
    return out


def check_crt_and_nonunits():
    crt = factors = zeros = 0
    for q in (6, 8, 9, 12, 15, 18, 20, 21, 25, 30, 35, 45):
        c = q - 1
        for i, j, h in product((0, 1, 3), (0, 1, 2), (0, 1, 2, 3, 6)):
            direct = completed_correlation(q, c, i, j, h)
            assembled = Counter({0: 1})
            for _, power in prime_powers(q):
                lift = q // power
                multiplier = pow(lift, -1, power)
                local = completed_correlation(power, c * multiplier, i * multiplier,
                                              j * multiplier, h)
                assembled = multiply(assembled, local, q, right_scale=lift)
            assert direct == assembled
            crt += 1
        for i in range(1, q):
            direct = kl_histogram(q, i, c)
            s = gcd(i, q)
            if any(power > prime and i % prime == 0 for prime, power in prime_powers(q)):
                assert not any(root_sum_remainder(direct, q))
                zeros += 1
                continue
            q0 = q // s
            local = kl_histogram(q0, 1, (i // s) * c * pow(s, -1, q0))
            sign = (-1) ** len(prime_powers(s))
            expected = Counter({s * phase: sign * count for phase, count in local.items()})
            assert root_sum_remainder(direct, q) == root_sum_remainder(expected, q)
            factors += 1
    return crt, factors, zeros


def check_parameters():
    rho = Fraction(83, 400)
    a = Fraction(41, 80)
    g = Fraction(1, 99)
    balanced_first = a - Fraction(1, 4) + g / 4 - 3 * rho / 2
    second = a / 2 - 5 * rho / 4
    c = 3 * (1 - rho) / 2
    first_z = (2 * c + Fraction(1, 2)) / 3 - Fraction(199, 200)
    natural_rho = Fraction(411, 2000)
    beta = Fraction(1, 200)
    natural_first_z = Fraction(1, 6) + beta - natural_rho
    natural_second_z = (1 + 3 * beta - 5 * natural_rho) / 6
    big_r = (a - 2 * Fraction(13, 50),
             a - Fraction(13, 50) - Fraction(9, 25), a - 1)
    assert second == -Fraction(1, 320)
    assert first_z == -Fraction(43, 1200)
    assert natural_first_z == -Fraction(203, 6000)
    assert natural_second_z == -Fraction(1, 480)
    assert 3 * natural_second_z / 2 == -Fraction(1, 320)
    assert max(balanced_first, second, first_z, *big_r) < -Fraction(1, 400)
    samples = 0
    for first in range(121):
        for middle in range(first, 121):
            last = 120 - first - middle
            if last >= middle:
                bound = c * Fraction(first + middle, 120) + Fraction(middle, 240)
                assert bound <= (2 * c + Fraction(1, 2)) / 3
                samples += 1
    return balanced_first, second, first_z, big_r, (natural_first_z, natural_second_z), samples


def primes_between(low, high):
    return [n for n in range(low, high + 1) if n >= 2
            and all(n % d for d in range(2, isqrt(n) + 1))]


def check_r1_collisions():
    counts = []
    for p, scale in ((2, 96), (3, 128), (2, 144), (3, 192)):
        q_physical = 1
        while q_physical < scale**3 // 16:
            q_physical *= p
        rows = {}
        for a, b, c in product(primes_between(scale, scale + scale // 3),
                               primes_between(scale + scale // 2, scale + 5 * scale // 6),
                               range(scale, scale + scale // 2)):
            if (a * b * c) % p:
                rows.setdefault(a * b * c % q_physical, []).append((a, b, c))
        found = 0
        for row in rows.values():
            for left, right in product(row, repeat=2):
                a, b, c = left
                aa, bb, cc = right
                shift = (a * b * c - aa * bb * cc) // q_physical
                if not shift:
                    continue
                assert abs(shift) < scale
                physical_q = aa * bb
                assert gcd(a * b, physical_q) == 1
                lifted = q_physical * shift * pow(a * b, -1, physical_q)
                assert (lifted - c) % physical_q == 0
                eta = ((lifted - c) // physical_q) % p
                assert eta
                exact = Counter({eta * index % p: p * int(index == 0) - 1 for index in range(p)})
                assert root_sum_remainder(exact, p) == root_sum_remainder({0: p}, p)
                for nu in range(1, scale // 8):
                    assert gcd(shift * nu, physical_q) == 1
                found += 1
        counts.append(found)
    assert all(counts)
    return counts


if __name__ == "__main__":
    print("One-leg Fourier, shift, and signed cross-modulus identities:", check_transforms())
    print("Three-variable CRT, nonunit splits, and prime-power zeros:", check_crt_and_nonunits())
    print("Exact tail exponents and ordered boxes:", check_parameters())
    print("Finite four-prime r=1 physical collisions:", check_r1_collisions())
