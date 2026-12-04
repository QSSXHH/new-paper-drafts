from fractions import Fraction
from math import isqrt


def is_prime(value):
    return value >= 2 and all(value % divisor for divisor in range(2, isqrt(value) + 1))


def weight(kind, value):
    if kind == "prime":
        included = is_prime(value)
    else:
        included = value > 1 and not is_prime(value) and value % 3 != 0 and value % 5 != 0
    return (2 + value % 7) if included else 0


def tm(word):
    return (-1) ** word.bit_count()


def profile(n, a, b, x, modulus):
    lower = modulus * (3 + (n + a) % 5)
    upper = modulus * (26 + (n + b) % 5)
    return int(lower <= x <= upper)


def phase_add(vector, coefficient, exponent, modulus):
    exponent %= modulus
    if exponent >= modulus // 2:
        exponent -= modulus // 2
        coefficient = -coefficient
    vector[exponent] = vector.get(exponent, 0) + coefficient


def clean(vector):
    return {exponent: coefficient for exponent, coefficient in vector.items() if coefficient}


def combine(left, right, modulus):
    for exponent, coefficient in right.items():
        phase_add(left, coefficient, exponent, modulus)


def product_with_conjugate(left, right, modulus):
    result = {}
    for left_exponent, left_coefficient in left.items():
        for right_exponent, right_coefficient in right.items():
            phase_add(result, left_coefficient * right_coefficient, left_exponent - right_exponent, modulus)
    return clean(result)


def physical_tables(modulus, a, b, kind):
    odd_values = range(3, 36 * modulus // min(a, b) + 1, 2)
    first = [(a * u, weight(kind, u)) for u in odd_values if weight(kind, u)]
    second = [(b * v, weight(kind, v)) for v in odd_values if weight(kind, v)]
    return [(x, amount) for x, amount in first if 4 * modulus <= x <= 31 * modulus], [
        (y, amount) for y, amount in second if 4 * modulus <= y <= 31 * modulus
    ]


def cofactor_table(modulus, a, b, kind, target_indices):
    first, second = physical_tables(modulus, a, b, kind)
    target_set = set(target_indices)
    coefficients = {n: [0] * modulus for n in target_indices}
    for x, left_amount in first:
        j_x, r_x = divmod(x, modulus)
        for y, right_amount in second:
            j_y, r_y = divmod(y, modulus)
            n = j_x + j_y
            if n in target_set:
                # Both the cutoff and the physical factors are retained at the original n.
                value = left_amount * right_amount * tm(j_x) * tm(j_y) * profile(n, a, b, x, modulus)
                coefficients[n][(r_x + r_y) % modulus] += value
    return coefficients, first, second


def check_displacement(modulus, a, b, coefficients, first, second):
    checked = 0
    second_amount = dict(second)
    for n, row in coefficients.items():
        central = modulus * (n + 1)
        for r in range(0, modulus // 2, 2):
            nearby, near_boundary, lower_boundary, displaced = 0, 0, 0, 0
            for x, left_amount in first:
                j_x, r_x = divmod(x, modulus)
                factor = left_amount * tm(j_x) * profile(n, a, b, x, modulus)
                y = central + r - x
                term = factor * second_amount.get(y, 0) * tm(max(0, y // modulus))
                nearby += term
                if r_x <= r:
                    near_boundary += term
                    y_lower = y - modulus
                    lower_boundary += factor * second_amount.get(y_lower, 0) * tm(max(0, y_lower // modulus))
                elif r % b == 0:
                    original_y = central - x
                    if original_y % b == 0:
                        actual_v = original_y // b + r // b
                        displaced += factor * second_amount.get(b * actual_v, 0) * tm(max(0, original_y // modulus))
            assert row[r] == nearby - near_boundary + lower_boundary
            if r % b == 0:
                assert displaced == nearby - near_boundary
            checked += 1
    return checked


def check_difference_classes(modulus, rows):
    energy = [sum(row[r] ** 2 for row in rows.values()) for r in range(modulus)]
    transforms = []
    for row in rows.values():
        row_transforms = []
        for m in range(modulus):
            value = {}
            for r, coefficient in enumerate(row):
                phase_add(value, coefficient, m * r, modulus)
            row_transforms.append(clean(value))
        transforms.append(row_transforms)

    previous = None
    checked = 0
    d = 1
    while d <= modulus:
        quotient = modulus // d
        actual = [{} for _ in range(quotient)]
        for row_transforms in transforms:
            packets = []
            for j in range(quotient):
                packet = {}
                for index in range(j, modulus, quotient):
                    for exponent, coefficient in row_transforms[index].items():
                        phase_add(packet, Fraction(coefficient, modulus), exponent, modulus)
                packets.append(clean(packet))
            for j, value in enumerate(packets):
                for tau in range(quotient):
                    other = packets[(j + tau) % quotient]
                    combine(actual[tau], product_with_conjugate(value, other, modulus), modulus)

        aggregate, square_aggregate = {}, {}
        for tau, value in enumerate(actual):
            expected = {}
            for r in range(0, modulus, d):
                phase_add(expected, Fraction(d * energy[r], modulus), -tau * r, modulus)
            assert clean(value) == clean(expected)
            if previous is not None:
                original = previous[tau].copy()
                combine(original, previous[tau + quotient], modulus)
                assert clean(original) == clean(value)
            combine(aggregate, value, modulus)
            combine(square_aggregate, product_with_conjugate(value, value, modulus), modulus)
            checked += 1
        assert clean(aggregate) == clean({0: energy[0]})
        square_expected = Fraction(d, modulus) * sum(energy[r] ** 2 for r in range(0, modulus, d))
        assert clean(square_aggregate) == clean({0: square_expected})
        previous = [clean(value) for value in actual]
        d *= 2
    return checked, energy[0]


def check_exponents():
    theta_min = Fraction(29, 40)
    theta_max = Fraction(253, 347)
    alpha = Fraction(147, 1000)
    nu = Fraction(21, 200)
    density_exponent = Fraction(30, 13)
    kappa = theta_max + nu
    assert 4 * alpha < theta_min and alpha + kappa < 1 and density_exponent * kappa < 2
    assert 3**1000 < 4**793  # Gives 1 - log(3)/log(4) > 207/1000 exactly.
    x = max(Fraction(0), (density_exponent + Fraction(1, 2)) * kappa - 2)
    delta = x**2 / (2 * density_exponent * kappa)
    digit_saving_lower = 2 * Fraction(207, 1000) * (1 - theta_max - nu)
    residual = digit_saving_lower - 2 * delta
    assert residual > Fraction(7, 1000)

    for a_index in range(148):
        a = Fraction(a_index, 1000)
        for u_index in range(501):
            u = Fraction(u_index, 1000)
            gain = (density_exponent * kappa - 2 + 2 * a) * u
            gain += min(Fraction(0), kappa * (1 - density_exponent * u) / 4 - a)
            assert gain <= delta
    return residual


def main():
    residual = check_exponents()
    displacement_count, difference_count, zero_energies = 0, 0, []
    for modulus in (16, 32):
        for a, b in ((3, 5), (3, 7), (5, 7)):
            for kind in ("prime", "rough"):
                rows, first, second = cofactor_table(modulus, a, b, kind, range(16, 43))
                displacement_count += check_displacement(modulus, a, b, rows, first, second)
                checked, energy = check_difference_classes(modulus, rows)
                difference_count += checked
                zero_energies.append((kind, energy))
    for kind in ("prime", "rough"):
        assert any(label == kind and energy > 0 for label, energy in zero_energies)
    print(f"Rational low--low exponent margin > {float(residual):.8f}")
    print(f"Exact cofactor displacements and carry identities passed: {displacement_count}")
    print(f"Exact cyclotomic difference classes, nesting and square sums passed: {difference_count}")
    positive_count = sum(energy > 0 for _, energy in zero_energies)
    print(f"Positive zero-residue energies retained: {positive_count} of {len(zero_energies)}")


if __name__ == "__main__":
    main()
