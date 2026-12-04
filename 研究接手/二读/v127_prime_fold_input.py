"""Exact checks of the center arithmetic in the v127 prime-fold review."""

from bisect import bisect_right
from fractions import Fraction
from math import gcd


def prime_powers(number):
    powers = []
    prime = 2
    while prime * prime <= number:
        exponent = 0
        while number % prime == 0:
            number //= prime
            exponent += 1
        if exponent:
            powers.append((prime, exponent))
        prime += 1
    if number > 1:
        powers.append((number, 1))
    return powers


def units(number):
    return [value for value in range(number) if gcd(value, number) == 1]


def principal_coefficient(denominator):
    factors = prime_powers(denominator)
    if any(exponent > 1 for _, exponent in factors):
        return Fraction(0)
    return Fraction((-1) ** len(factors), len(units(denominator)))


def check_lifts_and_gcd_averages():
    checks = 0
    for target_modulus in range(1, 91):
        for denominator in range(1, 18):
            expected = Fraction(1)
            for prime, exponent in prime_powers(target_modulus):
                if denominator % prime != 0:
                    expected *= 1 + exponent * (1 - Fraction(1, prime))
            for numerator in units(denominator):
                gcd_sum = 0
                for shift in range(target_modulus):
                    lift_numerator = numerator + shift * denominator
                    common_factor = gcd(lift_numerator, target_modulus)
                    lift = Fraction(lift_numerator, target_modulus * denominator)
                    assert lift.denominator == target_modulus * denominator // common_factor
                    gcd_sum += common_factor
                assert Fraction(gcd_sum, target_modulus) == expected
                checks += 1
    return checks


def check_center_groups():
    checks = 0
    for target_modulus in range(1, 151):
        for denominator in range(1, 91):
            if not principal_coefficient(denominator):
                continue
            common_factor = gcd(denominator, target_modulus)
            reduced_denominator = denominator // common_factor
            counts = {}
            for numerator in units(denominator):
                image = Fraction(target_modulus * numerator, denominator) % 1
                assert image.denominator == reduced_denominator
                counts[image] = counts.get(image, 0) + 1
            assert len(counts) == len(units(reduced_denominator))
            assert set(counts.values()) == {len(units(common_factor))}
            checks += 1
    return checks


def model_arcs(target_modulus, cutoff, scale, quotient_model):
    arcs = {}
    denominator_limit = cutoff * target_modulus if quotient_model else cutoff
    for denominator in range(1, denominator_limit + 1):
        coefficient = principal_coefficient(denominator)
        if not coefficient:
            continue
        arc_parameter = denominator
        if quotient_model:
            arc_parameter //= gcd(denominator, target_modulus)
        if arc_parameter > cutoff:
            continue
        width = Fraction(cutoff, scale * arc_parameter)
        for numerator in units(denominator):
            arcs[Fraction(numerator, denominator)] = (width, coefficient, arc_parameter)
    return arcs


def locate_arc(arcs, sorted_centers, point):
    index = bisect_right(sorted_centers, point)
    for center in (sorted_centers[index - 1], sorted_centers[index % len(sorted_centers)]):
        width, coefficient, arc_parameter = arcs[center]
        distance = (point - center + Fraction(1, 2)) % 1 - Fraction(1, 2)
        if abs(distance) <= width:
            return center, distance, coefficient, arc_parameter
    return None


def check_half_shift():
    checks = 0
    for quotient_model in (False, True):
        for physical_modulus in (2, 4, 8, 16):
            for cutoff in (5, 7, 13, 19):
                scale = 5 * physical_modulus * cutoff**2
                arcs = model_arcs(physical_modulus, cutoff, scale, quotient_model)
                centers = sorted(arcs)
                for center, (width, coefficient, arc_parameter) in arcs.items():
                    for position in (Fraction(0), Fraction(1, 4), Fraction(3, 4)):
                        point = (center + position * width) % 1
                        hits = {}
                        for shift in range(physical_modulus):
                            hit = locate_arc(
                                arcs, centers, (point + Fraction(shift, physical_modulus)) % 1
                            )
                            if hit is not None:
                                hits[shift] = hit
                        half_shift = physical_modulus // 2
                        assert set(hits) <= {0, half_shift}
                        assert hits[0] == (center, position * width, coefficient, arc_parameter)
                        if half_shift in hits:
                            other_center, other_offset, other_coefficient, other_parameter = hits[half_shift]
                            assert other_center == (center + Fraction(1, 2)) % 1
                            assert other_offset == position * width
                            assert other_coefficient == -coefficient
                            if quotient_model:
                                assert other_parameter == arc_parameter
                        if quotient_model:
                            assert set(hits) == {0, half_shift}
                        else:
                            paired_denominator = center.denominator
                            if paired_denominator % 2 == 0:
                                paired_denominator //= 2
                            else:
                                paired_denominator *= 2
                            should_pair = (
                                paired_denominator <= cutoff
                                and position * width <= Fraction(cutoff, scale * paired_denominator)
                            )
                            assert (half_shift in hits) == should_pair
                        checks += 1
    return checks


def divisors(number):
    result = [1]
    for prime, exponent in prime_powers(number):
        result = [base * prime**power for base in result for power in range(exponent + 1)]
    return result


def radical(number):
    result = 1
    for prime, _ in prime_powers(number):
        result *= prime
    return result


def ramanujan_sum(denominator, row):
    total = 0
    for divisor in divisors(gcd(denominator, row)):
        reduced = denominator // divisor
        mobius = principal_coefficient(reduced) * len(units(reduced))
        total += divisor * mobius
    return total


def check_physical_projection():
    checks = 0
    for target_modulus in range(1, 61):
        target_radical = radical(target_modulus)
        for physical_modulus in divisors(target_modulus):
            physical_radical = radical(physical_modulus)
            coprime_radical = target_radical // physical_radical
            for cutoff in (1, 2, 5, 11):
                for residue in units(physical_modulus):
                    row_values = [
                        sum(
                            principal_coefficient(factor) * ramanujan_sum(factor, row)
                            for factor in divisors(target_radical)
                            if factor >= cutoff
                        )
                        for row in range(residue, target_modulus, physical_modulus)
                    ]
                    direct = sum(value**2 for value in row_values)
                    orthogonal = Fraction(0)
                    for factor in divisors(coprime_radical):
                        partial_weight = sum(
                            (
                                Fraction(1, len(units(part)))
                                for part in divisors(physical_radical)
                                if factor * part >= cutoff
                            ),
                            Fraction(0),
                        )
                        orthogonal += partial_weight**2 / len(units(factor))
                    orthogonal *= target_modulus // physical_modulus
                    assert direct == orthogonal, (target_modulus, physical_modulus, cutoff, residue)
                    if cutoff == 1:
                        count_units = sum(value != 0 for value in row_values)
                        expected = len(units(target_modulus)) // len(units(physical_modulus))
                        assert count_units == expected
                    checks += 1
    return checks


if __name__ == "__main__":
    print(f"Lift and gcd-average cases: {check_lifts_and_gcd_averages():,}")
    print(f"Squarefree CRT groups: {check_center_groups():,}")
    print(f"Half-shift and truncated-arc cases: {check_half_shift():,}")
    print(f"Physical projection orthogonality cases: {check_physical_projection():,}")

