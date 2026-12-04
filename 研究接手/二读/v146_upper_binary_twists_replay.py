"""Finite checks of the reflected-row and upper-word identities."""

from itertools import product
from math import isqrt


MOD = 257
ROOT = 3


def thue(value):
    return (-1) ** value.bit_count()


def check_complements():
    count = 0
    for h in range(3, 9):
        modulus = 2**h
        for b in range(2, h + 1):
            block = 2**b
            upper_size = modulus // block
            for high_target in range(upper_size):
                target = block * high_target
                for a in range(1, modulus, 2):
                    upper_a, lower_a = divmod(a, block)
                    reflected = (target - a) % modulus
                    upper_b, lower_b = divmod(reflected, block)
                    assert lower_b == block - lower_a
                    assert upper_b == (high_target - 1 - upper_a) % upper_size
                    assert lower_a.bit_count() + lower_b.bit_count() == b + 1
                    assert thue(a) * thue(reflected) == (-1) ** (b + 1) * thue(upper_a) * thue(upper_b)
                    count += 1
    return count


def normalized_fft(values):
    count = len(values)
    root = pow(ROOT, (MOD - 1) // count, MOD)
    assert pow(root, count // 2, MOD) != 1
    return [
        sum(value * pow(root, (-a * n) % count, MOD) for n, value in enumerate(values))
        * pow(count, -1, MOD) % MOD
        for a in range(count)
    ]


def check_physical_lift():
    count = 0
    for block, quotient, upper in ((4, 16, 4), (8, 8, 2), (16, 8, 4)):
        length = block * quotient
        root = pow(ROOT, (MOD - 1) // length, MOD)
        words = [thue(k // upper) * (2 + (k % upper)) for k in range(quotient)]
        upper_hat = normalized_fft(words)
        physical_hat = normalized_fft([words[n // block] for n in range(length)])
        for b, j in product(range(quotient), range(block)):
            frequency = b + quotient * j
            dirichlet = sum(pow(root, (-frequency * a) % length, MOD) for a in range(block))
            dirichlet = dirichlet * pow(block, -1, MOD) % MOD
            assert physical_hat[frequency] == upper_hat[b] * dirichlet % MOD
            count += 1
    return count


def check_character_balance():
    count = 0
    for h in (3, 4, 5, 6):
        modulus = 2**h
        order = modulus // 4
        generator_root = pow(ROOT, (MOD - 1) // order, MOD)
        coordinates = {
            ((-1) ** sign * pow(5, k, modulus)) % modulus: (sign, k)
            for sign, k in product(range(2), range(order))
        }
        assert len(coordinates) == modulus // 2
        normalize = pow(modulus // 2, -1, MOD)
        for angle in range(8):
            rows = {a: (a**2 + (a - 3) * angle + angle**2) % MOD for a in coordinates}
            direct = sum(rows[a] * rows[-a % modulus] for a in rows) % MOD
            spectral = 0
            for sign, frequency in product(range(2), range(order)):
                first = second = 0
                for a, (group_sign, group_power) in coordinates.items():
                    parity = (-1) ** (sign * group_sign)
                    phase = pow(generator_root, frequency * group_power % order, MOD)
                    first += parity * phase * rows[a]
                    second += parity * pow(phase, -1, MOD) * rows[a]
                spectral += (-1) ** sign * first * second
            assert direct == normalize * spectral % MOD
            count += 1
    return count


def check_proxy_rows():
    count = 0
    for length, h in ((12, 10), (15, 12)):
        modulus = 2**h
        steps = 2 ** (length - h)
        position = 2 * length // 3
        residues = range(1, modulus, 2)
        for one_side_only in (False, True):
            profile = {
                a: (-1) ** ((a >> position) & 1) * (not one_side_only or a % 4 == 1)
                for a in residues
            }
            pairing = sum(profile[a] * profile[-a % modulus] for a in residues)
            energy = sum(value**2 for value in profile.values()) * steps**2
            assert energy > 0
            assert sum(profile.values()) == 0
            assert pairing == (0 if one_side_only else -(modulus // 2))
            for target in range(steps - 2, steps + 3):
                pairs = [(k, target - k) for k in range(steps) if 0 <= target - k < steps]
                convolution = sum(thue(k) * thue(j) for k, j in pairs)
                direct = sum(
                    (2 * thue(k) + profile[a]) * (2 * thue(j) + profile[-a % modulus])
                    for a in residues for k, j in pairs
                )
                assert direct == 4 * (modulus // 2) * convolution + pairing * len(pairs)
                count += 1
    return count


def likely_prime(value):
    if value < 2 or value % 2 == 0:
        return value == 2
    odd = value - 1
    exponent = 0
    while odd % 2 == 0:
        odd //= 2
        exponent += 1
    for base in (2, 3, 5, 7, 11, 13, 17):
        power = pow(base, odd, value)
        if power in (1, value - 1):
            continue
        for _ in range(exponent - 1):
            power = power**2 % value
            if power == value - 1:
                break
        else:
            return False
    return True


def check_true_prime_cell():
    modulus, block = 2**28, 2**27
    target = 2600 * modulus + block
    assert target % modulus == block
    examples = []
    for left_parity, right_low_parity in product(range(2), repeat=2):
        quotient = next(k for k in range(1290, 1310) if k.bit_count() % 2 == left_parity ^ right_low_parity)
        for residue in range(3, 100_000, 2):
            left = quotient * modulus + residue
            right = target - left
            if left.bit_count() % 2 != left_parity or (right % modulus).bit_count() % 2 != right_low_parity:
                continue
            if likely_prime(left) and likely_prime(right):
                assert all(all(p % d for d in range(2, isqrt(p) + 1)) for p in (left, right))
                examples.append((left_parity, right_low_parity, left, right))
                break
        else:
            raise AssertionError((left_parity, right_low_parity))
    return target, examples


if __name__ == '__main__':
    print('Complement identity checks:', check_complements())
    print('Finite-field physical lift checks:', check_physical_lift())
    print('Finite-field signed character balance checks:', check_character_balance())
    print('Nonzero and zero reflected-proxy checks:', check_proxy_rows())
    print('True prime examples by full and lower parity:', check_true_prime_cell())
