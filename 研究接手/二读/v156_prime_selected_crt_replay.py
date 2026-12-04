"""Finite checks for the selected CRT phases, completion and physical smoothing."""

from cmath import exp, pi
from fractions import Fraction
from math import gcd, isqrt, lcm, sin


def exponential(x):
    return exp(2j * pi * x)


def thue_morse(n):
    return (-1) ** n.bit_count()


def crt_residue(binary_modulus, quotient, left, right):
    common = gcd(left, right)
    period = 2 * lcm(left, right)
    if quotient % common:
        return period, None
    u, v = left // common, right // common
    inverse = pow(u, -1, v) if v > 1 else 0
    selected = left * (v + binary_modulus * inverse * (quotient // common)) % period
    return period, selected


def check_crt_phase():
    identities = 0
    impossible = 0
    for binary_modulus in (8, 16, 32, 64, 256):
        for quotient in range(1, 32):
            target = binary_modulus * quotient
            for left in range(1, 34, 2):
                for right in range(1, 31, 2):
                    period, residue = crt_residue(binary_modulus, quotient, left, right)
                    common = gcd(left, right)
                    if residue is None:
                        assert target % common
                        impossible += 1
                        continue
                    u, v = left // common, right // common
                    inverse = pow(u, -1, v) if v > 1 else 0
                    assert residue % 2 and residue % left == 0 and (target - residue) % right == 0
                    assert gcd(right, target) == common * gcd(v, quotient // common)
                    for harmonic in (-11, -3, 0, 2, 7, 19):
                        predicted = Fraction(harmonic, 2) - Fraction(binary_modulus * harmonic * inverse * (quotient // common), 2 * v)
                        actual = Fraction(-harmonic * residue, period)
                        assert (predicted - actual).denominator == 1
                        identities += 1
    return identities, impossible


def check_inverse_completion():
    checks = 0
    strict_subsets = 0
    harmonic_range = list(range(-16, 17))
    coefficients = {l: (l * l % 7 - 2) + (l % 5 - 1) * 1j for l in harmonic_range}
    for v in range(3, 50, 2):
        for nu in (1, 3, 5, 11, 12, v):
            divisor = gcd(v, nu)
            collapsed_period = v // divisor
            grouped = [0j] * collapsed_period
            for harmonic in harmonic_range:
                grouped[harmonic % collapsed_period] += coefficients[harmonic]
            expected_complete = v * sum(abs(value)**2 for value in grouped)
            complete = sum(
                abs(sum(coefficients[l] * exponential(Fraction(-8 * nu * l * y, v)) for l in harmonic_range))**2
                for y in range(v)
            )
            assert abs(expected_complete - complete) < 1e-6
            for start in (1, v, 2 * v + 1):
                us = [u for u in range(start, start + max(1, v // 3)) if gcd(u, 2 * v) == 1]
                if not us:
                    continue
                selected = sum(
                    abs(sum(coefficients[l] * exponential(Fraction(-8 * nu * l * pow(u, -1, v), v))
                            for l in harmonic_range))**2
                    for u in us
                )
                assert selected <= complete + 1e-7
                strict_subsets += 1
            checks += 1
    # An actual shortened inverse matrix has squared norm at least its column count.
    v, l_limit, first_u = 71, 19, 3
    exponents = range(-l_limit, l_limit + 1)
    undo_row = {l: exponential(Fraction(8 * l * pow(first_u, -1, v), v)) for l in exponents}
    first_output = sum(undo_row[l] * exponential(Fraction(-8 * l * pow(first_u, -1, v), v)) for l in exponents)
    assert abs(first_output - len(exponents)) < 1e-10
    return checks, strict_subsets, abs(first_output)


def tent_primitive(x, width):
    if x <= -width:
        return Fraction(0)
    if x <= 0:
        return Fraction((x + width)**2, 2 * width**2)
    if x <= width:
        return 1 - Fraction((width - x)**2, 2 * width**2)
    return Fraction(1)


def smoothed_sum_exact(binary_modulus, quotient, period, residue, width):
    total = Fraction(0)
    for x in range(-width, binary_modulus * quotient + width + 1):
        if x % period != residue:
            continue
        for j in range(quotient):
            integral = tent_primitive(x - binary_modulus * j, width)
            integral -= tent_primitive(x - binary_modulus * (j + 1), width)
            total += thue_morse(j) * thue_morse(quotient - 1 - j) * integral
    return total


def smoothed_sum_fourier(binary_modulus, quotient, period, residue, width, cutoff=1400):
    n = quotient - 1
    signs = [thue_morse(j) * thue_morse(n - j) for j in range(quotient)]
    estimate = binary_modulus * sum(signs) / period
    for harmonic in range(1, cutoff + 1):
        angle = Fraction(harmonic, period)
        integrated_cell = (exponential(binary_modulus * angle) - 1) / (2j * pi * float(angle))
        tent_transform = (sin(pi * width * float(angle)) / (pi * width * float(angle)))**2
        rotated = sum(sign * exponential(binary_modulus * angle * j) for j, sign in enumerate(signs))
        estimate += 2 * (integrated_cell * tent_transform * rotated * exponential(-angle * residue)).real / period
    return estimate


def check_smoothing():
    checks = 0
    worst_error = 0
    for binary_modulus, width in ((16, 3), (32, 5)):
        for quotient, left, right in ((9, 15, 21), (11, 7, 9), (13, 5, 9), (15, 5, 11)):
            period, residue = crt_residue(binary_modulus, quotient, left, right)
            if residue is None:
                continue
            exact = smoothed_sum_exact(binary_modulus, quotient, period, residue, width)
            approximate = smoothed_sum_fourier(binary_modulus, quotient, period, residue, width)
            error = abs(exact - approximate)
            assert error < 2e-4
            worst_error = max(worst_error, error)
            checks += 1
    return checks, worst_error


def is_prime(number):
    return number >= 2 and all(number % trial for trial in range(2, isqrt(number) + 1))


def check_true_prime_factors():
    binary_modulus, initial_quotient = 256, 16
    raw_factors = (
        (7, 11, 3, 5),
        (3, 37, 3, 5),
        (7, 17, 3, 5),
        (3, 19, 5, 7),
    )
    anchors = []
    for a, b, c, d in raw_factors:
        assert is_prime(a) and is_prime(b) and is_prime(c) and is_prime(d)
        # Here mu(a)=mu(c)=-1, with the formal prime weights P(b)=b and P(d)=d.
        anchors.append((a * b, c * d, b * d))
    wide_checks = 0
    noncoprime_checks = 0
    target_checks = 0
    different_real_residue_counts = 0
    for quotient in range(initial_quotient, 2 * initial_quotient + 1):
        target = binary_modulus * quotient
        exact = 0
        by_cells = 0
        for left, right, coefficient in anchors:
            period, residue = crt_residue(binary_modulus, quotient, left, right)
            phase_weight = (quotient + left + right) % 3 - 1
            exact += coefficient * phase_weight * sum(
                thue_morse(p // binary_modulus) * thue_morse(quotient - 1 - p // binary_modulus)
                for p in range(1, target, 2)
                if p % left == 0 and (target - p) % right == 0
            )
            if residue is None:
                continue
            count = 0
            for j in range(quotient):
                start = binary_modulus * j
                first = start + (residue - start) % period
                count += thue_morse(j) * thue_morse(quotient - 1 - j) * len(range(first, start + binary_modulus, period))
            by_cells += coefficient * phase_weight * count
            wide_checks += period > binary_modulus * isqrt(initial_quotient)
            noncoprime_checks += gcd(left, right) > 1
            zero_mode = Fraction(binary_modulus, period) * sum(
                thue_morse(j) * thue_morse(quotient - 1 - j) for j in range(quotient)
            )
            different_real_residue_counts += count != zero_mode
        assert exact == by_cells
        target_checks += 1
    assert wide_checks and noncoprime_checks and different_real_residue_counts
    return wide_checks, noncoprime_checks, target_checks, different_real_residue_counts


if __name__ == "__main__":
    phases, incompatible = check_crt_phase()
    completions, subsets, rank_example = check_inverse_completion()
    smooth_cases, smooth_error = check_smoothing()
    wide, shared, targets, nonuniform = check_true_prime_factors()
    print(f"Exact selected CRT phases: {phases}. Incompatible labels: {incompatible}.")
    print(f"Complete inverse identities: {completions}. Partial inverse blocks: {subsets}.")
    print(f"Actual short-block rank witness: one row returns {rank_example:.0f} on its conjugate.")
    print(f"Smoothed Poisson checks: {smooth_cases}. Maximum absolute residual: {smooth_error:.2g}.")
    print(f"Real-prime anchor checks above D sqrt(Y): {wide}. Shared-factor cases: {shared}.")
    print(f"Target-dependent signed sums: {targets}. Real residue count differs from its residue mean: {nonuniform}.")
