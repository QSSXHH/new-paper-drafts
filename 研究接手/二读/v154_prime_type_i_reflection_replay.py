from fractions import Fraction
from itertools import product
from math import gcd


def thue_morse(number):
    return (-1) ** number.bit_count()


def odd_progression(target, first_divisor, second_divisor):
    common = gcd(first_divisor, second_divisor)
    if target % common:
        return None
    first_reduced = first_divisor // common
    second_reduced = second_divisor // common
    multiplier = 0
    if second_reduced > 1:
        multiplier = target // common * pow(first_reduced, -1, second_reduced)
        multiplier %= second_reduced
    period = first_divisor * second_reduced
    residue = first_divisor * multiplier
    if residue % 2 == 0:
        residue += period
    return residue, 2 * period


def contributions_from_cells(target, modulus, divisors, endpoints):
    progression = odd_progression(target, *divisors)
    if progression is None:
        return []
    residue, period = progression
    results = []
    for cell in range(target // modulus):
        start = max(cell * modulus, endpoints[0])
        stop = min((cell + 1) * modulus, endpoints[1])
        first = start + (residue - start) % period
        results.extend(range(first, stop, period))
    return results


def check_carry_and_crt():
    carry_count = 0
    crt_count = 0
    incompatible = 0
    for binary_length in range(2, 8):
        modulus = 2**binary_length
        for quotient in range(1, 18):
            target = modulus * quotient
            for number in range(1, target, 2):
                cell = number // modulus
                upper_sign = thue_morse(cell) * thue_morse(quotient - 1 - cell)
                full_sign = thue_morse(number) * thue_morse(target - number)
                assert full_sign == (-1) ** (binary_length + 1) * upper_sign
                carry_count += 1
            for first in range(1, 19, 2):
                for second in range(1, 19, 2):
                    for start, stop in [(1, target), (max(1, modulus // 3), (3 * target) // 4)]:
                        direct = [
                            number
                            for number in range(start, stop)
                            if number % 2 and number % first == 0 and (target - number) % second == 0
                        ]
                        found = contributions_from_cells(target, modulus, (first, second), (start, stop))
                        assert direct == found
                        crt_count += 1
                        incompatible += target % gcd(first, second) != 0
    return carry_count, crt_count, incompatible


def primes_through(limit):
    primes = []
    for number in range(2, limit + 1):
        if all(number % prime for prime in primes if prime * prime <= number):
            primes.append(number)
    return primes


def convolution(left, right):
    limit = len(left) - 1
    assert len(left) == len(right)
    result = [0] * (limit + 1)
    for divisor in range(1, limit + 1):
        if left[divisor]:
            for quotient in range(1, limit // divisor + 1):
                result[divisor * quotient] += left[divisor] * right[quotient]
    return result


def cutoff(values, cutoff_point):
    low = [value if number <= cutoff_point else 0 for number, value in enumerate(values)]
    high = [value - small for value, small in zip(values, low)]
    return low, high


def signed_target(left, right, modulus, target):
    quotient = target // modulus
    return sum(
        left[p] * right[target - p] * thue_morse(p // modulus) * thue_morse(quotient - 1 - p // modulus)
        for p in range(1, target, 2)
    )


def check_exact_prime_reduction():
    limit = 1536
    primes = primes_through(limit)
    prime_weights = [0] * (limit + 1)
    mangoldt = [0] * (limit + 1)
    mobius = [0] + [1] * limit
    ones = [0] + [1] * limit
    for prime in primes:
        # Assign the exact formal integer value p to log(p).
        prime_weights[prime] = prime
        power = prime
        while power <= limit:
            mangoldt[power] = prime
            power *= prime
        for multiple in range(prime, limit + 1, prime):
            mobius[multiple] *= -1
        for multiple in range(prime**2, limit + 1, prime**2):
            mobius[multiple] = 0
    logarithm = convolution(mangoldt, ones)
    tested_reductions = 0
    tested_rows = 0
    for first_cutoff, second_cutoff in [(3, 11), (11, 5), (5, 13)]:
        low_mobius, high_mobius = cutoff(mobius, first_cutoff)
        low_mangoldt, high_mangoldt = cutoff(mangoldt, second_cutoff)
        first_type_i = convolution(low_mobius, logarithm)
        second_type_i = convolution(convolution(low_mobius, low_mangoldt), ones)
        scalar_term = [u - v for u, v in zip(first_type_i, second_type_i)]
        residual = convolution(convolution(high_mobius, high_mangoldt), ones)
        assert mangoldt == [a + b + c for a, b, c in zip(scalar_term, low_mangoldt, residual)]
        for modulus in (8, 16, 32, 64):
            for target in range(3 * modulus, 18 * modulus, modulus):
                original = signed_target(mangoldt, mangoldt, modulus, target)
                mixed = signed_target(mangoldt, scalar_term, modulus, target)
                scalar = signed_target(scalar_term, scalar_term, modulus, target)
                total_residual = [a + b for a, b in zip(low_mangoldt, residual)]
                assert original == 2 * mixed - scalar + signed_target(total_residual, total_residual, modulus, target)
                tested_reductions += 1
                for anchor in (3, 5, 9, 11, 15):
                    row_primes = [p for p in primes if p < target and p % 2 and p % anchor == target % anchor]
                    if gcd(target, anchor) > 1:
                        assert all(anchor % p == 0 for p in row_primes)
                    direct = sum(
                        prime_weights[p] * thue_morse(p // modulus) * thue_morse(target // modulus - 1 - p // modulus)
                        for p in row_primes
                    )
                    anchor_values = [int(number % anchor == 0) for number in range(limit + 1)]
                    assert direct == signed_target(prime_weights, anchor_values, modulus, target)
                    tested_rows += 1
    return tested_reductions, tested_rows


def cell_pairs(row, column, size, divisor, weights):
    for low_first in range(1, size, 2):
        for low_second in range((-low_first) % divisor, size, divisor):
            p = size * row + low_first
            q = size * column + low_second
            if p in weights and q in weights:
                yield p, q


def check_four_prime_variance():
    size, smaller_divisor = 16, 8
    max_cell = 7
    weights = {p: p for p in primes_through((max_cell + 1) * size) if p % 2}
    coefficients = {size: size // 2, smaller_divisor: -(smaller_divisor // 2)}
    for quotient in range(3, max_cell + 1):
        matrix = {}
        for row in range(quotient + 1):
            column = quotient - row
            matrix[row] = sum(
                scale * sum(weights[p] * weights[q] for p, q in cell_pairs(row, column, size, divisor, weights))
                for divisor, scale in coefficients.items()
            )
        diagonal = sum(value**2 for value in matrix.values())
        for shift in range(-3, 4):
            cross = 0
            direct_variance = 0
            for row in range(-3, quotient + 4):
                column = quotient - row
                direct_variance += (matrix.get(row, 0) - matrix.get(row + shift, 0)) ** 2
                if not (0 <= row <= quotient and 0 <= row + shift <= quotient):
                    continue
                for first_divisor, first_scale in coefficients.items():
                    for second_divisor, second_scale in coefficients.items():
                        for p, q in cell_pairs(row, column, size, first_divisor, weights):
                            for p_shifted, q_shifted in cell_pairs(row + shift, column - shift, size, second_divisor, weights):
                                cross += first_scale * second_scale * weights[p] * weights[q] * weights[p_shifted] * weights[q_shifted]
            assert direct_variance == 2 * (diagonal - cross)
    return (max_cell - 2) * 7


def check_odd_local_factors():
    size = 16
    checked = 0
    for prime in (3, 5, 7, 11):
        for first_sum, second_sum in ((8, 16), (16, 16), (10, 16)):
            ramanujan = prime - 1 if (first_sum - second_sum) % prime == 0 else -1
            expected = 1 + Fraction(ramanujan, (prime - 1) ** 4)
            for shift in (-3, 0, 4):
                count = 0
                for row, column, left_digit, right_digit in product(range(prime), repeat=4):
                    left = 2 * left_digit + 1
                    right = 2 * right_digit + 1
                    values = (size * row + left, size * column + first_sum - left,
                              size * (row + shift) + right, size * (column - shift) + second_sum - right)
                    count += all(value % prime for value in values)
                assert Fraction(count, (prime - 1) ** 4) == expected
                checked += 1
    return checked


if __name__ == "__main__":
    carry, progressions, incompatible = check_carry_and_crt()
    vaughan, prime_rows = check_exact_prime_reduction()
    variances = check_four_prime_variance()
    odd_local_factors = check_odd_local_factors()
    lower_quotient_exponent = Fraction(94, 347)
    density_cap = Fraction(13, 30)
    first_density_base = Fraction(7, 3) * (density_cap - lower_quotient_exponent) + 2 * lower_quotient_exponent
    assert first_density_base < 1 and density_cap < Fraction(1, 2)
    assert Fraction(2, 3) < Fraction(253, 347)
    print(f"Carry instances: {carry}. CRT instances: {progressions} ({incompatible} incompatible).")
    print(f"Signed Vaughan targets: {vaughan}. Actual-prime supports in progressions: {prime_rows}.")
    print(f"Four-prime variance identities: {variances}.")
    print(f"Odd-prime local factors independent of shifts: {odd_local_factors}.")
    print(f"Worst first density base at the proposed cap: {first_density_base} < 1.")
