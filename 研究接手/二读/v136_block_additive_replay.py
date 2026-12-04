"""Exact finite replay of the block-additive reflection witnesses."""
from itertools import product
from math import comb, gcd
from random import Random


def digits(value, base, length):
    word = []
    for _ in range(length):
        value, digit = divmod(value, base)
        word.append(digit)
    return tuple(word)


def value(word, base):
    return sum(digit * base**j for j, digit in enumerate(word))


def exponent(word, table, memory):
    return sum(table[word[j:j + memory + 1]] for j in range(len(word) - memory))


def digit_increment(n, base, table):
    while n % base == base - 1:
        n //= base
        yield -table[-1]
    yield table[n % base + 1] - table[n % base]


def plain_phase(n, base, table):
    total = 0
    while n:
        n, digit = divmod(n, base)
        total += table[digit]
    return total


def longest_cell(q, depth, memory, shift):
    top = q**depth
    width = q**(depth - memory)
    edges = set(range(0, top + 1, width))
    edges.update((k - shift) % top for k in range(0, top, width))
    edges = sorted(edges)
    return max(zip(edges, edges[1:]), key=lambda cell: cell[1] - cell[0])


def partial_step(base, m, degree):
    coprime = m
    while gcd(coprime, base) != 1:
        coprime //= gcd(coprime, base)
    remainder = coprime
    for prime in range(2, coprime + 1):
        if remainder % prime:
            continue
        while remainder % prime == 0:
            remainder //= prime
        power = prime
        while power <= degree - 1:
            coprime *= prime
            power *= prime
    return coprime


def first_depth(base, m, degree, coprime, requested):
    depth = requested
    while any(comb(base**depth * coprime, j) % m for j in range(1, degree)):
        depth += 1
    return depth


def add_coprime_step(residue, base_power, coprime):
    if coprime == 1:
        return residue or base_power
    multiplier = -residue * pow(base_power, -1, coprime) % coprime
    return residue + multiplier * base_power or base_power * coprime


def mixed_endpoint(table, q, r, m):
    for a, middle, b, bp in product(range(q - 1), product(range(q), repeat=r - 1),
                                    range(q), range(q)):
        phase = (table[(a+1, *middle, bp)] - table[(a+1, *middle, b)]
                 - table[(a, *middle, bp)] + table[(a, *middle, b)])
        if phase % m:
            return a, middle, b, bp, phase % m
    return None


def verify_upper_steps():
    generator = Random(136)
    checked = [0, 0]
    for q, m, R, degree in product((2, 3, 4), (2, 3, 4, 5, 7, 9), (1, 2, 3), (2, 5)):
        table_keys = list(product(range(q), repeat=R + 1))
        first = {word: generator.randrange(m) for word in table_keys}
        if not mixed_endpoint(first, q, R, m):
            first = {word: word[0] * word[-1] % m for word in table_keys}
        theta = {word: generator.randrange(m) for word in table_keys}
        coprime = partial_step(q, m, degree)
        base_cut = first_depth(q, m, degree, coprime, R + 3)
        block_depth = base_cut + 3 * R + coprime.bit_length() + 9
        M = q**block_depth

        for test in range(12):
            aligned = test % 3 == 0
            if aligned:
                r = max(1, R - (test // 3) % 3)
                diag = {word: word[0] * word[-1] % m
                        for word in product(range(q), repeat=r + 1)}
                second = {word: (diag[word[:r + 1]] - first[word]) % m for word in table_keys}
                shift = generator.randrange(M // q**(base_cut + R)) * q**(base_cut + R)
                cut, active = base_cut, diag
            else:
                r = R
                second = theta
                v = generator.randrange(base_cut - 2, base_cut + R)
                shift = q**v * (q * generator.randrange(M // q**(v + 1)) + 1)
                cut, active = max(base_cut, v + 2), first

            P = q**cut
            lower_shift = shift % P
            if aligned:
                assert lower_shift == 0 and shift // P % q**R == 0
            else:
                assert lower_shift % (P // q) != 0

            a, middle, b, bp, expected = mixed_endpoint(active, q, r, m)
            upper_residue = value((*middle, b), q)
            stride = add_coprime_step((bp - b) * q**(r - 1) % q**r, q**r, coprime)
            shift_stride = stride * P
            assert all(comb(shift_stride, j) % m == 0 for j in range(1, degree))
            lo, hi = longest_cell(q, block_depth, R, shift)
            u = (lo + P - 1) // P
            u += (upper_residue - u) % q**r
            w = (a + 1) * (P // q) - 1
            assert lo <= u * P + w < u * P + w + 1 + shift_stride < hi

            def joint(n):
                return (exponent(digits(n, q, block_depth), first, R)
                        + exponent(digits((n + shift) % M, q, block_depth), second, R))

            x = u * P + w
            diff = joint(x + 1 + shift_stride) - joint(x + 1) - joint(x + shift_stride) + joint(x)
            assert diff % m == expected
            checked[aligned] += 1
    return checked


def verify_digit_steps():
    checked = 0
    for q, m, degree in product((2, 3, 4, 5), (2, 3, 4, 5, 6), (2, 4)):
        D0 = partial_step(q, m, degree)
        width = first_depth(q, m, degree, D0, 3)
        step = q**width * D0
        for theta in product(range(m), repeat=q - 1):
            theta = (0, *theta)
            additive = all((theta[a] - a * theta[1]) % m == 0 for a in range(q))
            if additive and (q - 1) * theta[1] % m == 0:
                continue
            y = 0
            while (sum(digit_increment(y + D0, q, theta)) -
                   sum(digit_increment(y, q, theta))) % m == 0:
                y += 1
                assert y < 10000
            x = q**width * (y + 1) - 1
            shift = q**width + q - 1
            first = ((plain_phase(x + step + 1, q, theta) - plain_phase(x + step, q, theta))
                     - (plain_phase(x + 1, q, theta) - plain_phase(x, q, theta)))
            assert first % m
            shifted = (sum(digit_increment(x + shift + step, q, theta)) -
                       sum(digit_increment(x + shift, q, theta)))
            assert shifted == 0
            checked += 1
    return checked


def verify_obstruction():
    def lag_difference(n, k):
        word = digits(n, 2, k)
        return (sum(a*b for a,b in zip(word, word[2:])) -
                sum(a*b for a,b in zip(word, word[1:])))

    checked = 0
    for k in range(4, 13):
        target = 1 << k
        assert lag_difference(target - 2, k) - lag_difference(2, k) == -1
        for p in range(1, target, 2):
            x = digits(p - 1, 2, k)
            expected = 2*x[1] - x[2] + x[k-2] - 1
            assert lag_difference(target - p, k) - lag_difference(p, k) == expected
            assert -2 <= expected <= 2
            checked += 1
    return checked


if __name__ == "__main__":
    unaligned, aligned = verify_upper_steps()
    print("Exact upper-step witnesses: unaligned", unaligned, "aligned", aligned)
    print("Pure digit steps with a frozen second track:", verify_digit_steps())
    print("Exact binary spectral obstruction identities:", verify_obstruction())
