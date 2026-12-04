"""Exact finite checks for the double completion and physical-shift resonance."""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product
from math import gcd, isqrt


def units(modulus):
    return [a for a in range(modulus) if gcd(a, modulus) == 1]


def mobius(n):
    sign = 1
    for prime in range(2, isqrt(n) + 1):
        if n % prime == 0:
            n //= prime
            if n % prime == 0:
                return 0
            sign = -sign
    return -sign if n > 1 else sign


def ramanujan(modulus, shift):
    common = gcd(modulus, shift)
    return sum(d * mobius(modulus // d) for d in range(1, common + 1) if common % d == 0)


def canonical_prime_power(histogram, prime, modulus):
    """Represent a root-of-unity sum modulo the cyclotomic polynomial."""
    step = modulus // prime
    degree = modulus - step
    coefficients = Counter()
    for phase, weight in histogram.items():
        phase %= modulus
        if phase < degree:
            coefficients[phase] += weight
        else:
            for middle_lift in range(prime - 1):
                coefficients[phase % step + middle_lift * step] -= weight
    return {phase: coefficient for phase, coefficient in coefficients.items() if coefficient}


def kernel_histogram(modulus, coefficient, first, second):
    inverse_table = [(value, pow(value, -1, modulus)) for value in units(modulus)]
    return Counter((coefficient * inv_a * inv_b + first * a + second * b) % modulus
                   for (a, inv_a), (b, inv_b) in product(inverse_table, repeat=2))


def stationary_histogram(prime, exponent, coefficient, first, second):
    modulus = prime**exponent
    step = prime**(exponent // 2)
    stationary = []
    for a, b in product(units(step), repeat=2):
        inverse_a, inverse_b = pow(a, -1, step), pow(b, -1, step)
        if (first - coefficient * inverse_a**2 * inverse_b) % step:
            continue
        if (second - coefficient * inverse_a * inverse_b**2) % step:
            continue
        stationary.append((a, b))
    assert len(stationary) <= 3
    if stationary:
        roots = {first * a % step for a, _ in stationary}
        reference_roots = {w for w in units(step) if (w**3 - coefficient * first * second) % step == 0}
        assert len(roots) == len(stationary) and roots == reference_roots

    narrowed = Counter()
    quadratic_checks = 0
    width = 1 if exponent % 2 == 0 else prime
    for a, b in stationary:
        middle = Counter()
        reference = (coefficient * pow(a * b, -1, modulus) + first * a + second * b) % modulus
        for j, k in product(range(width), repeat=2):
            u, v = a + j * step, b + k * step
            phase = (coefficient * pow(u * v, -1, modulus) + first * u + second * v) % modulus
            narrowed[phase] += step * step
            if width == prime:
                difference = (phase - reference) % modulus
                assert difference % (step * step) == 0
                middle[difference // (step * step)] += 1
        if width == prime and prime not in (2, 3):
            squared_magnitude = Counter()
            for (x, count_x), (y, count_y) in product(middle.items(), repeat=2):
                squared_magnitude[(x - y) % prime] += count_x * count_y
            assert canonical_prime_power(squared_magnitude, prime, prime) == {0: prime**2}
            quadratic_checks += 1
    return narrowed, quadratic_checks


def check_prime_power_kernels():
    axes = stationary_checks = quadratic_checks = rank_three_checks = 0
    for prime, exponent in [(2, 1), (2, 2), (2, 3), (2, 5), (3, 1), (3, 2), (3, 3), (3, 4),
                            (5, 1), (5, 2), (5, 3), (7, 3)]:
        modulus = prime**exponent
        coefficients = [1, modulus - 1]
        indices = list(dict.fromkeys(value % modulus for value in [0, 1, prime, 2, 3, modulus - 1]))
        for coefficient, first, second in product(coefficients, indices, indices):
            direct = kernel_histogram(modulus, coefficient, first, second)
            direct_reduced = canonical_prime_power(direct, prime, modulus)
            if first == 0 or second == 0:
                axis_value = mobius(modulus) * ramanujan(modulus, first + second)
                assert direct_reduced == ({0: axis_value} if axis_value else {})
                axes += 1
            if gcd(first * second, modulus) == 1:
                rank_three = kernel_histogram(modulus, coefficient * first * second, 1, 1)
                assert direct == rank_three
                rank_three_checks += 1
            if exponent >= 2:
                narrowed, middle_checks = stationary_histogram(prime, exponent, coefficient, first, second)
                assert direct_reduced == canonical_prime_power(narrowed, prime, modulus)
                stationary_checks += 1
                quadratic_checks += middle_checks
    return axes, stationary_checks, quadratic_checks, rank_three_checks


def check_composite_kernels():
    checks = 0
    for left, right in [(3, 4), (4, 9), (5, 7), (8, 9), (9, 25)]:
        modulus = left * right
        left_unit = pow(right, -1, left)
        right_unit = pow(left, -1, right)
        for coefficient, first, second in product([1, modulus - 1], [0, 2, 3, 5], [0, 1, 4, 7]):
            direct = kernel_histogram(modulus, coefficient, first, second)
            left_histogram = kernel_histogram(left, coefficient * left_unit,
                                             first * left_unit, second * left_unit)
            right_histogram = kernel_histogram(right, coefficient * right_unit,
                                               first * right_unit, second * right_unit)
            merged = Counter()
            for (a, weight_a), (b, weight_b) in product(left_histogram.items(), right_histogram.items()):
                merged[(right * a + left * b) % modulus] += weight_a * weight_b
            assert direct == merged
            checks += 1
    return checks


def check_physical_resonance(prime, quotient):
    core = [value for value in range(32, 49) if value % prime]
    first_two = Counter(a * b for a, b in product(core, repeat=2))
    rows = defaultdict(list)
    row_sizes = Counter()
    for x, weight in first_two.items():
        for c in core:
            n = x * c
            rows[n % quotient].append((n, x, c))
            row_sizes[n % quotient] += weight
    assert sum(row_sizes.values()) == len(core)**3
    assert quotient * sum(weight**2 for weight in row_sizes.values()) >= len(core)**6

    for unit in range(1, prime):
        periodic_mean = Counter()
        for mode in range(prime):
            periodic_mean[(unit * mode) % prime] += prime * (mode % prime == 0) - 1
        assert canonical_prime_power(periodic_mean, prime, prime) == {0: prime}

    collisions = checked_phases = 0
    for row in rows.values():
        for (n, x, c), (other, y, _) in product(row, repeat=2):
            if n <= other:
                continue
            shift = (n - other) // quotient
            g = gcd(x, y)
            assert shift % g == 0
            if y // g <= 2 * max(core):
                continue
            v, v_prime, displacement = x // g, y // g, shift // g
            inverse = pow(v, -1, v_prime)
            delta, remainder = divmod(quotient * displacement * inverse - c, v_prime)
            assert remainder == 0 and delta % prime
            collisions += first_two[x] * first_two[y]
            for mode in [-7, -1, 1, 2, 13]:
                left_phase = Fraction((quotient // prime) * displacement * inverse * mode, v_prime)
                right_phase = Fraction(mode * c, prime * v_prime) + Fraction(delta * mode, prime)
                assert (left_phase - right_phase).denominator == 1
                checked_phases += 1
    assert collisions > 0
    return collisions, checked_phases


def check_exponents():
    beta = Fraction(1, 200)
    minimum_g_layer = Fraction(1, 2) - beta
    high_r = Fraction(27, 100)
    maximum_a = Fraction(1, 2) + Fraction(1, 80)
    minimum_leg = Fraction(9, 25)
    assert Fraction(1, 2) + beta / minimum_g_layer < maximum_a
    assert Fraction(3, 2) * (Fraction(1, 4) - beta) > minimum_leg
    exponents = [maximum_a - 2 * high_r, maximum_a - high_r - minimum_leg, maximum_a - 1]
    assert max(exponents) < -Fraction(1, 50)
    return exponents


def check_modulus_splitting():
    allocations = 0
    for left, right in product(range(1, 25), repeat=2):
        number = left * right
        for common in range(1, number + 1):
            if number % common:
                continue
            first = gcd(common, left)
            second = common // first
            assert right % second == 0
            assert (left // first) * (right // second) == number // common
            allocations += 1
    exceptional_exponent = Fraction(1, 2) + Fraction(1, 80) - Fraction(2, 3) + Fraction(2, 300)
    assert exceptional_exponent == -Fraction(59, 400)
    return allocations, exceptional_exponent


def main():
    axes, stationary, quadratic, rank_three = check_prime_power_kernels()
    print(f"Prime powers: {axes} axes, {stationary} stationary checks, "
          f"{quadratic} quadratic sums, {rank_three} rank-three identifications")
    print(f"Composite CRT: {check_composite_kernels()} exact kernels")
    for prime, quotient in [(2, 512), (3, 729)]:
        collisions, phases = check_physical_resonance(prime, quotient)
        print(f"p={prime}: {collisions} weighted core collisions, {phases} exact resonance phases")
    print("High-gcd exponents:", ", ".join(map(str, check_exponents())))
    allocations, exceptional_exponent = check_modulus_splitting()
    print(f"Reduced moduli: {allocations} factor allocations, high-prime-power exponent {exceptional_exponent}")


if __name__ == "__main__":
    main()
