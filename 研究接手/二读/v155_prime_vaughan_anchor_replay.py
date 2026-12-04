"""Replay the finite identities in the combined Vaughan-anchor argument."""

from cmath import exp, pi
from math import gcd, isclose, isqrt, lcm


def tm(value):
    return (-1) ** value.bit_count()


def exponential(phase):
    return exp(2j * pi * phase)


def autocorrelation(length):
    return {
        shift: sum(tm(j) * tm(j + shift) for j in range(length - shift))
        for shift in range(length)
    }


def convolution_value(quotient, length, frequency):
    start = max(0, quotient - length + 1)
    stop = min(length - 1, quotient)
    return sum(
        tm(j) * tm(quotient - j) * exponential(frequency * j)
        for j in range(start, stop + 1)
    )


def verify_fourth_moment():
    moments = []
    phase_tests = 0
    previous = {}
    for power in range(9):
        length = 2**power
        current = autocorrelation(length)
        if power:
            for shift in range(length):
                paired = previous.get(shift // 2, 0)
                predicted = 2 * paired if shift % 2 == 0 else -paired - previous.get((shift + 1) // 2, 0)
                assert current[shift] == predicted
        energy = current[0] ** 2 + 2 * sum(value**2 for shift, value in current.items() if shift)
        neighbor = 2 * sum(current.get(shift, 0) * current.get(shift + 1, 0) for shift in range(length))
        if power:
            old_energy, old_neighbor = moments[-1]
            assert energy == 6 * old_energy + 2 * old_neighbor
            assert neighbor == -4 * old_energy - 4 * old_neighbor
        moments.append((energy, neighbor))
        if power <= 6:
            for frequency in (0, 1 / 7, 3 / 17, 5 / 29, 1 / 2):
                spectral = sum(
                    abs(convolution_value(n, length, frequency)) ** 2
                    for n in range(2 * length - 1)
                )
                correlation = current[0] ** 2 + 2 * sum(
                    (value**2 * exponential(frequency * shift)).real
                    for shift, value in current.items() if shift
                )
                assert isclose(spectral, correlation, rel_tol=1e-9, abs_tol=1e-7)
                phase_tests += 1
        previous = current
    # (1 + sqrt(17))**5 = 1616 + 464*sqrt(17).
    assert 464**2 * 17 < (2**12 - 1616) ** 2
    return [energy for energy, _ in moments], phase_tests


def crt_class(target, first_divisor, second_divisor):
    period = 2 * lcm(first_divisor, second_divisor)
    common = gcd(first_divisor, second_divisor)
    if target % common:
        return period, None
    reduced_second = second_divisor // common
    multiplier = 0
    if reduced_second > 1:
        multiplier = (target // common) * pow(first_divisor // common, -1, reduced_second)
        multiplier %= reduced_second
    residue = first_divisor * multiplier
    if residue % 2 == 0:
        residue += period // 2
    return period, residue


def exact_cell_sum(target, size, period, residue):
    n = target // size - 1
    total = 0
    for cell in range(n + 1):
        left = size * cell
        first = left + (residue - left) % period
        count = len(range(first, left + size, period))
        total += tm(cell) * tm(n - cell) * count
    return total


def cell_counter_fourier(size, period, residue, quotient):
    result = sum(
        (
            sum(exponential(harmonic * lower / period) for lower in range(size))
            * exponential(harmonic * (size * quotient - residue) / period)
        )
        for harmonic in range(period)
    ) / period
    return result


def check_physical_cell_fourier():
    checks = 0
    for size in (8, 16, 32):
        for period in (6, 14, 18, 30, 34, 50, 66, 106, 154):
            for residue in (1, 3, period // 2, period - 1):
                for quotient in (0, 1, 4, 7, 13):
                    first = size * quotient
                    direct = sum(p % period == residue for p in range(first, first + size))
                    observed = cell_counter_fourier(size, period, residue, quotient)
                    assert abs(observed - direct) < 1e-8
                    checks += 1
    return checks


def prime_and_mobius_tables(limit):
    primes = [
        number for number in range(2, limit + 1)
        if all(number % divisor for divisor in range(2, isqrt(number) + 1))
    ]
    mobius = [0] + [1] * limit
    for prime in primes:
        for multiple in range(prime, limit + 1, prime):
            mobius[multiple] *= -1
        for multiple in range(prime**2, limit + 1, prime**2):
            mobius[multiple] = 0
    return primes, mobius


def verify_vaughan_real_prime_support():
    size, limit = 8, 320
    primes, mobius = prime_and_mobius_tables(limit)
    anchors = {}
    short_labels = {}
    for prime in primes:
        if prime <= 2:
            continue
        for divisor in range(3, limit // prime + 1, 2):
            if not mobius[divisor]:
                continue
            anchor = divisor * prime
            coefficient = mobius[divisor] * prime
            anchors[anchor] = anchors.get(anchor, 0) + coefficient
            for value in range(anchor, limit + 1, 2 * anchor):
                label = min(divisor, value // divisor)
                key = value, label
                short_labels[key] = short_labels.get(key, 0) + coefficient
    anchor_checks = 0
    wide_anchor_checks = 0
    adaptive_checks = 0
    ratio_checks = 0
    for target in range(48, limit + 1, size):
        powers = target // size - 1
        contributions = {}
        direct = 0
        for p in range(1, target, 2):
            sign = tm(p // size) * tm(powers - p // size)
            for first, c_first in anchors.items():
                if p % first:
                    continue
                for second, c_second in anchors.items():
                    if (target - p) % second:
                        continue
                    if lcm(first, second) > size * isqrt(target // size):
                        continue
                    factor = (target // size + first + 3 * second) % 3 - 1
                    contributions[first, second] = contributions.get((first, second), 0) + sign
                    direct += sign * c_first * c_second * factor
        reconstructed = 0
        for first, second in contributions:
            period, residue = crt_class(target, first, second)
            assert residue is not None
            value = exact_cell_sum(target, size, period, residue)
            assert value == contributions[first, second]
            factor = (target // size + first + 3 * second) % 3 - 1
            reconstructed += value * anchors[first] * anchors[second] * factor
            anchor_checks += 1
            wide_anchor_checks += lcm(first, second) > size
        assert direct == reconstructed
        adaptive_checks += 1
        present = [((p, label), weight) for (p, label), weight in short_labels.items() if p < target]
        for (p, first), w1 in present:
            assert first <= isqrt(p) and p % first == 0
            for (p_other, second), w2 in present:
                if p + p_other != target or not (w1 and w2):
                    continue
                for modulus in (2, 4, 8):
                    ratio = first * pow(second, -1, modulus) % modulus
                    for divisor in range(3, isqrt(target) + 1, 2):
                        first_label = (divisor * ratio) % modulus
                        assert (first_label * second - divisor * first) % modulus == 0
                        ratio_checks += 1
    assert wide_anchor_checks
    return anchor_checks, wide_anchor_checks, adaptive_checks, ratio_checks


def verify_residue_parseval():
    checks = 0
    for size, length, period in ((16, 8, 18), (16, 8, 38), (32, 8, 70), (64, 16, 130)):
        coefficients = [
            sum(exponential(harmonic * low / period) for low in range(size)) / period
            for harmonic in range(1, period)
        ]
        for n in range(2 * length - 1):
            pieces = [
                coefficient * convolution_value(n, length, size * harmonic / period)
                for harmonic, coefficient in enumerate(coefficients, 1)
            ]
            residue_average = sum(
                abs(sum(
                    value * exponential(-harmonic * residue / period)
                    for harmonic, value in enumerate(pieces, 1)
                ))**2
                for residue in range(period)
            ) / period
            assert isclose(residue_average, sum(abs(value)**2 for value in pieces), rel_tol=1e-8, abs_tol=1e-8)
            checks += 1
    return checks


if __name__ == "__main__":
    fourth_moments, phase_checks = verify_fourth_moment()
    cells = check_physical_cell_fourier()
    anchors, wide, targets, ratios = verify_vaughan_real_prime_support()
    residue_parseval = verify_residue_parseval()
    print(f"Exact fourth moments: {fourth_moments}. Shifted spectral identities: {phase_checks}.")
    print(f"Physical cells checked: {cells}. Residue Parseval identities: {residue_parseval}.")
    print(f"Real-prime anchor checks: {anchors}, including {wide} above D. Adaptive targets: {targets}.")
    print(f"Exact modular slope checks: {ratios}.")
