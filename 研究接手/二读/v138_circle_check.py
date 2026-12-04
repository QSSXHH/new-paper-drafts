"""Exact checks of the local factors, interval convolution, and sample prime triple."""

from fractions import Fraction
from itertools import product
from math import gcd, isqrt


def phi_power(prime, exponent):
    return 1 if exponent == 0 else prime ** (exponent - 1) * (prime - 1)


def factor_from_counts(prime, exponents, residues, target):
    free = sum(exponent == 0 for exponent in exponents)
    fixed_mass = Fraction(1)
    for exponent in exponents:
        fixed_mass /= phi_power(prime, exponent)
    offset = target - sum(residue for exponent, residue in zip(exponents, residues) if exponent)
    if not free:
        common = prime ** min(exponents)
        return fixed_mass * common if offset % common == 0 else Fraction(0)
    denominator = (prime - 1) ** free
    return fixed_mass * (1 + Fraction((-1) ** free * (prime * (offset % prime == 0) - 1), denominator))


def ramanujan_power(prime, exponent, argument):
    if argument % prime**exponent == 0:
        return phi_power(prime, exponent)
    return -prime ** (exponent - 1) if argument % prime ** (exponent - 1) == 0 else 0


def factor_from_fourier(prime, exponents, residues, target):
    free = exponents.count(0)
    mass = Fraction(1)
    for exponent in exponents:
        mass /= phi_power(prime, exponent)
    offset = target - sum(residue for exponent, residue in zip(exponents, residues) if exponent)
    if free:
        return mass * (1 + Fraction(-1, prime - 1) ** free * ramanujan_power(prime, 1, offset))
    return mass * (1 + sum(ramanujan_power(prime, h, offset) for h in range(1, min(exponents) + 1)))


def cyclic_convolve(left, right):
    length = len(left)
    result = [0] * length
    for i, a in enumerate(left):
        if not a:
            continue
        for j, b in enumerate(right):
            if b:
                result[(i + j) % length] += a * b
    return result


def check_local_factors():
    cases = 0
    for prime in (2, 3, 5, 7):
        for exponents in product(range(3), repeat=3):
            presets = (1, prime - 1, prime + 1)
            for offset in range(3):
                residues = tuple(presets[(offset + i) % 3] % prime**v for i, v in enumerate(exponents))
                base_level = max(1, max(exponents))
                levels = (base_level, base_level + 1) if prime <= 3 else (base_level,)
                for k in levels:
                    modulus = prime**k
                    allowed = [
                        [int(value % prime != 0 and (value - residue) % prime**v == 0) for value in range(modulus)]
                        for residue, v in zip(residues, exponents)
                    ]
                    totals = cyclic_convolve(cyclic_convolve(allowed[0], allowed[1]), allowed[2])
                    for target, total in enumerate(totals):
                        brute = Fraction(modulus * total, phi_power(prime, k)**3)
                        expected = factor_from_counts(prime, exponents, residues, target)
                        assert brute == expected == factor_from_fourier(prime, exponents, residues, target)
                        cases += 1
    assert factor_from_counts(3, (1, 1, 0), (1, 1, 0), 101) == 0
    return cases


def area_inclusion_exclusion(intervals, target):
    lower = sum(a for a, _ in intervals)
    widths = [b - a for a, b in intervals]
    numerator = 0
    for take in product((0, 1), repeat=3):
        translated = max(0, target - lower - sum(bit * width for bit, width in zip(take, widths)))
        numerator += (-1) ** sum(take) * translated**2
    return Fraction(numerator, 2)


def area_by_fibers(intervals, target):
    (a, b), (c, d), (e, f) = intervals
    breakpoints = {a, b}
    breakpoints.update(x for x in (target - c - e, target - c - f, target - d - e, target - d - f) if a < x < b)
    ordered = sorted(breakpoints)

    def length_at(x):
        return max(0, min(d, target - x - e) - max(c, target - x - f))

    numerator = sum((right - left) * (length_at(left) + length_at(right)) for left, right in zip(ordered, ordered[1:]))
    return Fraction(numerator, 2)


def check_area():
    cases = 0
    options = ((2, 4), (1, 20), (12, 29), (31, 37), (2, 13), (7, 9))
    for intervals in product(options, repeat=3):
        for target in range(sum(a for a, _ in intervals) - 2, sum(b for _, b in intervals) + 3):
            first = area_inclusion_exclusion(intervals, target)
            assert first == area_by_fibers(intervals, target)
            assert (first > 0) == (sum(a for a, _ in intervals) < target < sum(b for _, b in intervals))
            cases += 1
    return cases


def pattern_parity(number, length):
    result = 0
    for place in range(length - 2):
        result ^= 1 << ((number >> place) & 7)
    return result


def check_example():
    length = 18
    scale = 2**length
    primes = (131617, 172321, 212161)
    target = 63 * scale // 32 + 3
    assert sum(primes) == target == 516099
    assert all(all(prime % divisor for divisor in range(2, isqrt(prime) + 1)) for prime in primes)
    intervals = [(start * scale // 16, (start + 1) * scale // 16) for start in (8, 10, 12)]
    moduli = (4, 12, 20)
    wanted = (1 << 1) | (1 << 4)
    for prime, (left, right), modulus, parity in zip(primes, intervals, moduli, (wanted, wanted, wanted | 1 | (1 << 6))):
        assert left <= prime < right and prime % modulus == 1
        assert pattern_parity(prime, length) == parity
    assert gcd(gcd(*moduli[:2]), moduli[2]) == 4 and target % 4 == 3
    assert area_inclusion_exclusion(intervals, target) == Fraction(3 * scale**2, 1024) - 9
    factors = [factor_from_counts(p, powers, (1, 1, 1), target) for p, powers in ((2, (2, 2, 2)), (3, (0, 1, 0)), (5, (0, 0, 1))) ]
    assert factors == [Fraction(1, 2), Fraction(3, 8), Fraction(15, 64)]


if __name__ == '__main__':
    print(f'Local density against finite lift counts and Ramanujan expansions: {check_local_factors()} cases.')
    print(f'Interval convolution against exact integrations of fibers: {check_area()} cases.')
    check_example()
    print('Three independent pattern cells checked at 516099 = 131617 + 172321 + 212161.')
