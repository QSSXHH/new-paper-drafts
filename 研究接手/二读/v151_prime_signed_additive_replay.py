"""Exact checks for signed lower modes, real rank two, and the sieve model."""

from fractions import Fraction
from itertools import product
from math import gcd, isqrt
from random import Random


FIELD = 65537
GENERATOR = 3


def tm(word):
    return (-1) ** word.bit_count()


def degree_root(order):
    return pow(GENERATOR, (FIELD - 1) // order, FIELD)


def odd_primes(limit):
    sieve = bytearray(b"\x01") * limit
    sieve[:2] = b"\x00\x00"
    for p in range(2, isqrt(limit - 1) + 1):
        if sieve[p]:
            start = p * p
            sieve[start:limit:p] = b"\x00" * ((limit - 1 - start) // p + 1)
    return tuple(p for p in range(3, limit, 2) if sieve[p])


def prime_mode_checks():
    cell_checks = pair_checks = packet_checks = 0
    for modulus, cutoff in ((16, 8), (32, 8), (64, 16)):
        rows = [[] for _ in range(8)]
        primes = odd_primes(modulus * len(rows))
        for p in primes:
            j, a = divmod(p, modulus)
            rows[j].append(a)

        root = degree_root(modulus)
        rows_by_mode = [
            [sum(pow(root, m * a, FIELD) for a in row) % FIELD for row in rows]
            for m in range(modulus)
        ]
        active = tuple(m for m in range(modulus) if m % (modulus // cutoff))
        factor = pow(2, -1, FIELD)
        low = [[0] * len(rows) for _ in rows]
        high = [[0] * len(rows) for _ in rows]
        for j, k in product(range(len(rows)), repeat=2):
            top = sum((a + b) % modulus == 0 for a, b in product(rows[j], rows[k]))
            bottom = sum((a + b) % cutoff == 0 for a, b in product(rows[j], rows[k]))
            low[j][k] = bottom
            high[j][k] = sum(rows_by_mode[m][j] * rows_by_mode[m][k] for m in active) * factor % FIELD
            assert high[j][k] == (modulus // 2 * top - cutoff // 2 * bottom) % FIELD
            cell_checks += 1

        prime_set = set(primes)
        for n in range(4, 8):
            sum_high = sum(tm(j) * tm(n - j) * high[j][n - j] for j in range(n + 1))
            sum_low = cutoff // 2 * sum(tm(j) * tm(n - j) * low[j][n - j] for j in range(n + 1))
            observed = (-1) ** modulus.bit_length() * (sum_high + sum_low)
            observed = observed * pow(modulus // 2, -1, FIELD) % FIELD
            target = modulus * (n + 1)
            direct = sum(tm(p) * tm(target - p) for p in primes if target - p in prime_set)
            assert observed == direct % FIELD
            pair_checks += 1

        for packet_width in (4, 8):
            assert cutoff % packet_width == 0
            representatives = modulus // packet_width
            for m in range(representatives):
                if m not in active:
                    continue
                for beta in (0, 1, 3):
                    angle = degree_root(8)
                    weights = [tm(j) * pow(angle, beta * j, FIELD) for j in range(len(rows))]
                    residues = [0] * packet_width
                    for j, row in enumerate(rows):
                        for a in row:
                            residues[a % packet_width] += weights[j] * pow(root, m * a, FIELD)
                    left = 0
                    for offset in range(packet_width):
                        mode = m + offset * representatives
                        assert mode in active
                        twist = sum(weight * value for weight, value in zip(weights, rows_by_mode[mode]))
                        left += twist**2
                    right = packet_width * sum(a * residues[-r % packet_width] for r, a in enumerate(residues))
                    assert (left - right) % FIELD == 0
                    packet_checks += 1
    return cell_checks, pair_checks, packet_checks


def rank_two_checks():
    rng = Random(20261204)
    for _ in range(100):
        points = [(rng.randrange(-11, 12), rng.randrange(-11, 12)) for _ in range(18)]
        real = sum(x * x - y * y for x, y in points)
        imaginary = sum(2 * x * y for x, y in points)
        matrix = tuple(sum(entry[a] * entry[b] for entry in points) for a, b in ((0, 0), (0, 1), (1, 1)))
        xx, xy, yy = matrix
        gap_squared = (xx + yy) ** 2 - 4 * (xx * yy - xy**2)
        assert gap_squared == real**2 + imaginary**2
    return 100


def orbit_coordinates(modulus, reflection):
    assignment = {}
    for a in range(1, modulus, 2):
        if a in assignment:
            continue
        orbit = len(assignment) // 4
        opposite = -a % modulus
        half = modulus // 2
        assignment[a] = orbit, 1
        assignment[opposite] = orbit, reflection
        assignment[(a + half) % modulus] = orbit, -1
        assignment[(opposite + half) % modulus] = orbit, -reflection
    return assignment


def local_sieve_checks():
    local_checks = covariance_checks = 0
    modulus, delta = 32, Fraction(1, 3)
    units = tuple(range(1, modulus, 2))
    for primes in ((3, 5), (3, 7), (3, 5, 7)):
        period = 1
        for prime in primes:
            period *= prime
        omega = {}
        for j in range(6):
            omega[j] = {
                a: int(gcd(a + modulus * j, period) == 1)
                for a in units
            }
        for j, k in product(range(6), repeat=2):
            target = modulus * (j + k + 1)
            expected = Fraction(modulus, 2)
            for prime in primes:
                expected *= 1 - Fraction(2 - int(target % prime == 0), prime)
            counted = sum(omega[j][a] * omega[k][-a % modulus] for a in units)
            assert abs(counted - expected) <= period
            local_checks += 1

        for reflection in (-1, 1):
            coordinates = orbit_coordinates(modulus, reflection)
            sign_space = tuple(product((-1, 1), repeat=modulus // 8))
            for j, k, divisor in product((1, 3), (2, 4), (4, 8, modulus)):
                restricted = tuple(
                    (a, b) for a, b in product(units, repeat=2) if (a + b) % divisor == 0
                )
                summed = Fraction(0)
                for signs in sign_space:
                    bias = {a: signs[index] * sign for a, (index, sign) in coordinates.items()}
                    summed += sum(
                        omega[j][a] * omega[k][b]
                        * (1 + delta * bias[a] * tm(j)) * (1 + delta * bias[b] * tm(k))
                        for a, b in restricted
                    )
                direct = summed / len(sign_space)
                baseline = sum(omega[j][a] * omega[k][b] for a, b in restricted)
                diagonal = sum(
                    omega[j][a] * omega[k][b] * coordinates[a][1] * coordinates[b][1]
                    for a, b in restricted if coordinates[a][0] == coordinates[b][0]
                )
                assert direct == baseline + delta**2 * tm(j) * tm(k) * diagonal
                if divisor == modulus:
                    assert diagonal == reflection * baseline
                covariance_checks += 1
    return local_checks, covariance_checks


if __name__ == "__main__":
    print("True-prime cell, carry, and additive coset checks:", prime_mode_checks())
    print("Rank-two energy gap identities:", rank_two_checks())
    print("Sieved local factors and exhaustive orbit covariance:", local_sieve_checks())
