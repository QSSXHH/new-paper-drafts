"""Replay the true primitive packet factorization and sharp-cut budget."""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product
from math import gcd

from v135_triple_near_square import root_sum_remainder
from v143_triple_physical_shared import signed_table


def add_roots(out, terms, shift, weight, modulus):
    for exponent, coefficient in terms:
        out[(exponent + shift) % modulus] += coefficient * weight


def check_kernel_gram():
    cases = 0
    for prime in [3, 5, 7, 11, 13]:
        constant = Fraction(1, prime - 1)
        units = range(1, prime)
        for h, a, b in product([1, prime - 1], units, units):
            literal = Counter()
            for x in units:
                add_roots(literal, [(h * (a - b) * x, 1), (h * a * x, constant),
                                    (-h * b * x, constant), (0, constant**2)],
                          0, 1, prime)
            predicted = prime * (int(a == b) - constant)
            assert root_sum_remainder(literal, prime) == root_sum_remainder({0: predicted}, prime)
            cases += 1
    return cases


def dyadic_partition(left, right, size):
    """Partition [left, right), padded to a common binary grid."""
    blocks = []

    def visit(start, width):
        if right <= start or start + width <= left:
            return
        if left <= start and start + width <= right:
            blocks.append((start, width))
            return
        visit(start, width // 2)
        visit(start + width // 2, width // 2)

    visit(0, size)
    return blocks


def partition_right_weights(first, right_weights, centre, radius):
    size = 1 << (len(first) - 1).bit_length()
    by_block = defaultdict(Counter)
    for value, weight in right_weights.items():
        slots = [index for index, (b, _) in enumerate(first)
                 if abs(b * value - centre) <= radius]
        if not slots:
            continue
        assert slots == list(range(slots[0], slots[-1] + 1))
        boxes = dyadic_partition(slots[0], slots[-1] + 1, size)
        rebuilt = [index for start, width in boxes for index in range(start, start + width)]
        assert sorted(rebuilt) == slots
        assert max(Counter(width for _, width in boxes).values()) <= 2
        for box in boxes:
            by_block[box][value] = weight
    return by_block


def primitive_on_units(first, right_weights, s, u, centre, radius):
    modulus = s * u
    total = Counter()
    for (b, weight_b), (value, weight_b_product) in product(first, right_weights.items()):
        if gcd(b * value, modulus) == 1 and abs(b * value - centre) > radius:
            total[b * value % modulus] += weight_b * weight_b_product
    by_s = Counter()
    by_u = Counter()
    for r, mass in total.items():
        by_s[r % s] += mass
        by_u[r % u] += mass
    mean = Fraction(sum(total.values()), (s - 1) * (u - 1))
    return {r: total[r] - Fraction(by_s[r % s], u - 1) - Fraction(by_u[r % u], s - 1)
            + mean for r in range(modulus) if gcd(r, modulus) == 1}


def literal_packet(first, right_weights, moduli, length, d, short, modes):
    s, u = moduli
    modulus = s * u
    primitive = primitive_on_units(first, right_weights, s, u, length * d, modulus * short)
    inv_length = pow(length, -1, modulus)
    literal = Counter()
    for (r, weight), (mode, weight_mode) in product(primitive.items(), modes.items()):
        literal[(-mode * inv_length * r + mode * d) % modulus] += weight * weight_mode
    return literal


def folded_packet(first, right_weights, moduli, length, d, offset, step, modes):
    s, u = moduli
    modulus = s * u
    shift = offset * pow(step, -1, modulus)
    a_total = Counter()
    for (b, weight_b), (mode, weight_mode) in product(first, modes.items()):
        if gcd(b, modulus) == 1:
            order = (mode - offset) // step
            x = (order + shift) % modulus
            assert (mode - step * x) % modulus == 0
            a_total[(x * b % modulus, mode * d % modulus)] += weight_b * weight_mode
    folded_right = Counter()
    for value, weight in right_weights.items():
        if gcd(value, modulus) == 1:
            folded_right[value % modulus] += weight
    base_s = -u * pow(length * u, -1, s) * step
    base_u = -s * pow(length * s, -1, u) * step
    constant_s, constant_u = Fraction(1, s - 1), Fraction(1, u - 1)
    out = Counter()
    for ((a, phase), weight_a), (b, weight_b) in product(a_total.items(), folded_right.items()):
        local_s = base_s * a * b
        local_u = base_u * a * b
        terms = [(local_s + local_u, 1), (local_s, constant_u),
                 (local_u, constant_s), (0, constant_s * constant_u)]
        add_roots(out, terms, phase, weight_a * weight_b, modulus)
    return out


def check_shifted_and_sharp():
    cases = blocks = 0
    for p, moduli in product([2, 3], [(5, 7), (7, 11), (5, 11)]):
        modulus = moduli[0] * moduli[1]
        length = p**4
        first, z_leg, k_leg = signed_table(p)
        first = first[2:11]
        right_weights = Counter()
        for (z, z_weight), (k, k_weight) in product(z_leg[10:28], k_leg[12:24]):
            right_weights[z * k] += z_weight * k_weight
        for d, short, (offset, step) in product([-2, 1], [0, 3, 10],
                                               [(0, 1), (0, p), (-11, p**2), (9, 4)]):
            modes = {}
            for n in range(-8, 10):
                mode = offset + step * n
                allowed = step != p or n % p
                if abs(mode) <= modulus // 2 and gcd(mode, modulus) == 1 and allowed:
                    modes[mode] = 1 if mode % 3 else -1
            expected = literal_packet(first, right_weights, moduli, length, d, short, modes)
            rhs = folded_packet(first, right_weights, moduli, length, d, offset, step, modes)
            cut = partition_right_weights(first, right_weights, length * d, modulus * short)
            for (start, width), subset in cut.items():
                part = folded_packet(first[start:start+width], subset, moduli, length, d,
                                     offset, step, modes)
                rhs.subtract(part)
                blocks += 1
            assert root_sum_remainder(expected, modulus) == root_sum_remainder(rhs, modulus)
            cases += 1
    return cases, blocks


def valuation(m, prime):
    order = 0
    while m % prime == 0:
        m //= prime
        order += 1
    return order


def check_ramified_sets():
    checks = 0
    for (q, p), bound, cutoff in product([(35, 2), (77, 3), (143, 2), (187, 3)],
                                        [1, 9, 23, 41], [1, 4, 40, 180]):
        full = p**7
        bound = min(bound, q // 2)
        literal = {m for m in range(-bound, bound + 1) if gcd(m, q) == 1
                   and full // p**valuation(m, p) <= cutoff}
        folded = set()
        for j in range(8):
            if full // p**j > cutoff:
                continue
            limit = bound // p**j
            folded.update(p**j*n for n in range(-limit, limit + 1)
                          if n % p and gcd(n, q) == 1)
        assert literal == folded
        checks += 1
    return checks


def check_budgets():
    max_h = Fraction(1, 50)
    out = []
    for conductor, width_excess, expected in [
        (Fraction(19, 10), 0, -Fraction(1, 200)),
        (Fraction(189, 100), max_h, -Fraction(1, 400)),
        (Fraction(48, 25), 0, 0),
        (Fraction(19, 10), max_h, 0),
    ]:
        folded_exponent = conductor + width_excess
        assert folded_exponent < 2
        gram_relative = (2 * max_h + folded_exponent / 2 - 1) / 2
        assert gram_relative == expected
        out.append((conductor, width_excess, gram_relative))
    return out


if __name__ == "__main__":
    print("exact local Gram entries:", check_kernel_gram())
    print("shifted signed packets and sharp binary blocks:", check_shifted_and_sharp())
    print("full-representative ramified mode sets:", check_ramified_sets())
    print("relative Gram exponents (base K):", check_budgets())

