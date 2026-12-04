"""Exact checks of row transfer, quotient Jensen, and the power margins."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import isqrt
from random import Random


FIELD = 65537
GENERATOR = 3


def sign(word):
    return (-1) ** word.bit_count()


def kernel(modulus, residue, left):
    right = (residue - left) % modulus
    carry = (left + right - residue) // modulus
    assert right % 2 and carry in (0, 1)
    return right, carry, sign(left) * sign(right)


def inverse_characters(modulus):
    order = modulus // 4
    root = pow(GENERATOR, (FIELD - 1) // order, FIELD)
    coordinates = {
        ((-1) ** parity * pow(5, exponent, modulus)) % modulus: (parity, exponent)
        for parity, exponent in product(range(2), range(order))
    }
    assert len(coordinates) == modulus // 2
    indices = tuple(product(range(2), range(order)))
    return indices, {
        (parity, frequency): {
            word: (-1) ** (parity * side) * pow(root, (-frequency * power) % order, FIELD) % FIELD
            for word, (side, power) in coordinates.items()
        }
        for parity, frequency in indices
    }


def reflected_transform_checks():
    checked = 0
    quotient_root = pow(GENERATOR, (FIELD - 1) // 8, FIELD)
    for modulus in (8, 16, 32):
        units = tuple(range(1, modulus, 2))
        indices, inverse_character = inverse_characters(modulus)
        inverse_count = pow(len(units), -1, FIELD)
        for angle in (0, 1, 3, 7):
            value = {word: word**2 + (word % 5) * (angle + 2) for word in units}
            transform = {
                index: sum(
                    pow(inverse_character[index][word], -1, FIELD) * value[word]
                    for word in units
                ) % FIELD
                for index in indices
            }
            for residue in range(0, modulus, 2):
                pairs = []
                for word in units:
                    other, carry, multiplier = kernel(modulus, residue, word)
                    weight = multiplier * pow(quotient_root, angle * carry, FIELD) % FIELD
                    pairs.append((word, other, weight))
                assert sorted(other for _, other, _ in pairs) == list(units)
                direct = sum(
                    weight * value[word] * value[other] for word, other, weight in pairs
                ) % FIELD
                transformed = 0
                for first, second in product(indices, repeat=2):
                    matrix_entry = inverse_count * sum(
                        weight * inverse_character[first][word] * inverse_character[second][other]
                        for word, other, weight in pairs
                    ) % FIELD
                    transformed += matrix_entry * transform[first] * transform[second]
                    if residue == 0:
                        parity, frequency = first
                        conjugate = (parity, -frequency % (modulus // 4))
                        if second == conjugate:
                            rotation = pow(quotient_root, angle, FIELD)
                            sign_factor = (-1) ** (modulus.bit_length() + parity)
                            assert matrix_entry == sign_factor * rotation % FIELD
                        else:
                            assert matrix_entry == 0
                assert inverse_count * transformed % FIELD == direct
                checked += 1
    return checked


def quotient_jensen_checks():
    rng = Random(20261204)
    count = 0
    for modulus in (2, 4, 17, 32):
        for blocks in (2, 8, 31):
            sample_count = modulus * blocks
            for shifts in ((-2, 1, 4), (-1, 0, 1), (0, 0, 0)):
                weights = (2, 3, 7)
                normalizer = sum(weights)
                mass = [[0] * sample_count for _ in range(blocks)]
                for index in range(sample_count):
                    for weight, shift in zip(weights, shifts):
                        block = (index + shift) // modulus
                        if 0 <= block < blocks:
                            mass[block][index] += weight
                assert all(sum(row) <= modulus * normalizer for row in mass)
                assert all(sum(column) <= normalizer for column in zip(*mass))
                real = [rng.randrange(-20, 21) for _ in range(sample_count)]
                imaginary = [rng.randrange(-20, 21) for _ in range(sample_count)]
                lhs = sum(
                    sum(weight * term for weight, term in zip(row, real)) ** 2
                    + sum(weight * term for weight, term in zip(row, imaginary)) ** 2
                    for row in mass
                )
                rhs = modulus * normalizer**2 * sum(
                    u * u + v * v for u, v in zip(real, imaginary)
                )
                assert lhs <= rhs
                count += 1
    return count


def prime_list(limit):
    sieve = bytearray(b"\x01") * limit
    sieve[:2] = b"\x00\x00"
    for p in range(2, isqrt(limit - 1) + 1):
        if sieve[p]:
            start = p * p
            sieve[start:limit:p] = b"\x00" * ((limit - 1 - start) // p + 1)
    return tuple(p for p in range(3, limit, 2) if sieve[p])


def finite_prime_checks():
    limit, modulus = 4096, 256
    primes = prime_list(limit)
    prime_set = set(primes)
    rows = {word: [] for word in range(1, modulus, 2)}
    for prime in primes:
        quotient, word = divmod(prime, modulus)
        rows[word].append((quotient, sign(quotient)))
    targets = 0
    for residue in (0, 2, 42, 128, 254):
        rows_total = Counter()
        for word, row in rows.items():
            other, carry, multiplier = kernel(modulus, residue, word)
            for (k, left), (j, right) in product(row, rows[other]):
                rows_total[k + j + carry] += multiplier * left * right
        for quotient in range(8, 24):
            target = residue + modulus * quotient
            direct = sum(
                sign(prime) * sign(target - prime)
                for prime in primes
                if target - prime in prime_set
            )
            assert rows_total[quotient] == direct
            targets += 1
    return targets


def power_checks():
    for step in range(51, 100):
        sigma = Fraction(step, 100)
        density = min(Fraction(30, 13), 3 / (2 - sigma), 3 / (3 * sigma - 1))
        gamma = max(Fraction(13, 15), (4 - 2 * sigma) / 3, 2 * sigma - Fraction(2, 3))
        assert density * gamma == 2
    epsilon = Fraction(1, 10_000)
    ratios = {}
    for theta in (Fraction(67, 100), Fraction(7, 10), Fraction(18, 25), Fraction(728, 1000)):
        quotient = 1 - theta
        integrated_error = 2 - quotient
        parity_target = 1 + quotient / 2
        assert (2 + integrated_error) / 2 - theta == parity_target
        conditional = quotient / 2 - theta / 4 + 2 * epsilon
        assert conditional == (2 - 3 * theta) / 4 + 2 * epsilon < 0
        ratios[str(theta)] = str(conditional)
    return ratios


if __name__ == "__main__":
    print("Exact character-row identities:", reflected_transform_checks())
    print("Exact weighted Jensen instances:", quotient_jensen_checks())
    print("True-prime coefficient checks:", finite_prime_checks())
    print("Conditional error exponents at sample scales:", power_checks())
