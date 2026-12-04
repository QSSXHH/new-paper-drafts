"""Exact checks of reflected cubes, quotient strips, and prime cell cross terms."""

from fractions import Fraction
from itertools import product
from math import isqrt


FIELD = 65537
GENERATOR = 3


def tm(word):
    return (-1) ** word.bit_count()


def group_root(order):
    return pow(GENERATOR, (FIELD - 1) // order, FIELD)


def cube_offsets(increments):
    offsets = [0]
    for length in increments:
        offsets.extend(value + length for value in offsets[:])
    return offsets


def cube_sum(function, degree, cyclic):
    modulus = len(function)
    support = tuple(j for j, value in enumerate(function) if value)
    answer = 0
    for start, *neighbors in product(support, repeat=degree + 1):
        contribution = 1
        for offset in cube_offsets([value - start for value in neighbors]):
            index = start + offset
            if cyclic:
                index %= modulus
            if not 0 <= index < modulus or not function[index]:
                contribution = 0
                break
            contribution *= function[index]
        answer += contribution
    return answer


def reflected_cube_checks():
    count = 0
    for width in (4, 8):
        modulus = 8 * width
        padded = tuple(tm(j) if j < width else 0 for j in range(modulus))
        for degree in (2, 3):
            total = 0
            for target in range(2 * width - 1):
                reflected = tuple(padded[j] * padded[(target - j) % modulus] for j in range(modulus))
                cyclic = cube_sum(reflected, degree, cyclic=True)
                assert cyclic == cube_sum(reflected, degree, cyclic=False)
                total += cyclic
                count += 1
            assert total == cube_sum(padded, degree + 1, cyclic=True)
            assert total == cube_sum(padded, degree + 1, cyclic=False)
            count += 1
    return count


def carry_checks():
    checks = 0
    for width in (4, 8, 16, 32):
        for target in range(2 * width, 4 * width):
            target_high, target_low = divmod(target, width)
            for j in range(target + 1):
                high, low = divmod(j, width)
                carry = int(low > target_low)
                reflected_low = target_low - low + carry * width
                reflected_high = target_high - high - carry
                direct = tm(j) * tm(target - j)
                split = tm(high) * tm(reflected_high) * tm(low) * tm(reflected_low)
                assert direct == split
                checks += 1
    return checks


def strip_multiplier_checks():
    count = 0
    for length in (8, 16):
        primitive = group_root(length)
        matrix = [[(j * j - 3 * k * k) * (j + k + 1) for k in range(length)] for j in range(length)]
        kernel = [(-1) ** u * (u * u + 1) for u in range(length)]
        for center in (0, 2, 5):
            filtered = [
                [
                    sum(
                        kernel[u] * pow(primitive, center * u, FIELD)
                        * matrix[(j - u) % length][(k + u) % length]
                        for u in range(length)
                    ) % FIELD
                    for k in range(length)
                ]
                for j in range(length)
            ]
            for first, second in product(range(length), repeat=2):
                left = sum(
                    filtered[j][k] * pow(primitive, -first * j - second * k, FIELD)
                    for j, k in product(range(length), repeat=2)
                )
                ordinary = sum(
                    matrix[j][k] * pow(primitive, -first * j - second * k, FIELD)
                    for j, k in product(range(length), repeat=2)
                )
                multiplier = sum(
                    weight * pow(primitive, (center - first + second) * u, FIELD)
                    for u, weight in enumerate(kernel)
                )
                assert (left - ordinary * multiplier) % FIELD == 0
                count += 1
    return count


def odd_primes(limit):
    sieve = bytearray(b"\x01") * limit
    sieve[:2] = b"\x00\x00"
    for prime in range(2, isqrt(limit - 1) + 1):
        if sieve[prime]:
            start = prime * prime
            sieve[start:limit:prime] = b"\x00" * ((limit - 1 - start) // prime + 1)
    return tuple(prime for prime in range(3, limit, 2) if sieve[prime])


def true_prime_cell_checks():
    cross_checks = variance_checks = 0
    cells = 12
    for modulus, lower in ((16, 4), (32, 8)):
        prime_rows = [[] for _ in range(cells)]
        for prime in odd_primes(modulus * cells):
            prime_rows[prime // modulus].append(prime % modulus)
        primitive = group_root(modulus)
        modes = [
            [sum(pow(primitive, m * a, FIELD) for a in row) % FIELD for row in prime_rows]
            for m in range(modulus)
        ]
        active = tuple(m for m in range(modulus) if m % (modulus // lower))
        partition = [
            tuple(m for m in active if m % 3 == residue)
            for residue in range(3)
        ]
        for target in range(5, 12):
            def entry(packet, j, k):
                if not (0 <= j < cells and 0 <= k < cells):
                    return 0
                return sum(modes[m][j] * modes[m][k] for m in packet)

            strip_terms = []
            conjugate_terms = []
            for packet in partition:
                conjugate = tuple(-mode % modulus for mode in packet)
                conjugate_terms.append(sum(
                    tm(j) * tm(target - j) * entry(conjugate, j, target - j)
                    for j in range(target + 1)
                ))
                strip_terms.append(sum(
                    tm(j) * tm(target - j)
                    * weight * pow(primitive, (target + 2) * u, FIELD)
                    * entry(packet, j - u, target - j + u)
                    for j, (u, weight) in product(range(target + 1), ((-1, 1), (0, 3), (1, 2)))
                ))
            direct = sum(
                strip_terms[i] * conjugate_terms[j]
                for i, j in product(range(3), repeat=2) if i != j
            )
            regrouped = sum(strip_terms) * sum(conjugate_terms) - sum(
                left * right for left, right in zip(strip_terms, conjugate_terms)
            )
            assert (direct - regrouped) % FIELD == 0
            cross_checks += 1

            ordinary = []
            for j in range(target + 1):
                k = target - j
                options = tuple(product(prime_rows[j], prime_rows[k]))
                count_top = sum((a + b) % modulus == 0 for a, b in options)
                count_lower = sum((a + b) % lower == 0 for a, b in options)
                ordinary.append(modulus // 2 * count_top - lower // 2 * count_lower)
            width = 4
            within = Fraction(0)
            for start in range(0, len(ordinary) - width + 1, width):
                block = ordinary[start : start + width]
                mean = Fraction(sum(block), width)
                variance = sum((value - mean) ** 2 for value in block)
                assert variance == Fraction(sum((a - b) ** 2 for a, b in product(block, repeat=2)), 2 * width)
                within += variance
            shifts = sum(
                (a - b) ** 2
                for (i, a), (j, b) in product(enumerate(ordinary), repeat=2)
                if abs(i - j) < width
            )
            assert within <= Fraction(shifts, 2 * width)
            variance_checks += 1
    return cross_checks, variance_checks


if __name__ == "__main__":
    print("Padded reflection and exact Gowers moment identities:", reflected_cube_checks())
    print("Exact aligned-block carry checks:", carry_checks())
    print("Signed quotient strip Fourier identities:", strip_multiplier_checks())
    print("True-prime cross packet and short-shift checks:", true_prime_cell_checks())
