from collections import Counter
from fractions import Fraction


def units_by_sign_and_power(modulus):
    table = {}
    value = 1
    for power in range(modulus // 4):
        table[value] = (0, power)
        table[-value % modulus] = (1, power)
        value = value * 5 % modulus
    assert len(table) == modulus // 2
    return table


def phase(value, exponent, parity, table, modulus):
    sign, power = table[value % modulus]
    group_order = modulus // 4
    return (exponent * power + sign * parity * (group_order // 2)) % group_order


def exact_root_sum(phases, group_order):
    coefficients = Counter()
    half = group_order // 2
    for value in phases:
        if value < half:
            coefficients[value] += 1
        else:
            coefficients[value - half] -= 1
    return {power: count for power, count in coefficients.items() if count}


def all_characters_trace(u, v, modulus):
    return (modulus // 2 if (u - v) % modulus == 0 else 0)


def primitive_trace(u, v, modulus):
    return all_characters_trace(u, v, modulus) - all_characters_trace(u, v, modulus // 2)


def expected_trace(u, v, modulus, parity):
    value = primitive_trace(u, v, modulus) + (-1)**parity * primitive_trace(u, -v, modulus)
    assert value % 2 == 0
    return {0: value // 2} if value else {}


def check_trace(modulus):
    table = units_by_sign_and_power(modulus)
    group_order = modulus // 4
    checked = 0
    for u in table:
        for v in table:
            ratio = u * pow(v, -1, modulus) % modulus
            for parity in (0, 1):
                phases = (phase(ratio, k, parity, table, modulus) for k in range(1, group_order, 2))
                assert exact_root_sum(phases, group_order) == expected_trace(u, v, modulus, parity)
                checked += 1
    return checked


def check_rational_dictionary(modulus, first, second):
    table = units_by_sign_and_power(modulus)
    group_order = modulus // 4
    ratios = [(a, b) for a in first for b in second]
    checked = 0
    for a, b in ratios:
        for a_prime, b_prime in ratios:
            u, v = a * b_prime, a_prime * b
            assert u + v < modulus // 2
            for parity in (0, 1):
                argument = u * pow(v, -1, modulus) % modulus
                phases = (phase(argument, k, parity, table, modulus) for k in range(1, group_order, 2))
                expected = {0: group_order // 2} if (a, b) == (a_prime, b_prime) else {}
                assert exact_root_sum(phases, group_order) == expected
                checked += 1
    return checked


def check_weil_prime_support(modulus, first, second):
    checked = 0
    for a in first:
        for b in second:
            # Includes all odd integers, hence the prime powers, in this size range.
            for m in range(3, 2 * modulus // (8 * max(a, b)), 2):
                assert a * m + b < modulus // 2 and a + b * m < modulus // 2
                for parity in (0, 1):
                    assert not expected_trace(a * m, b, modulus, parity)
                    assert not expected_trace(a, b * m, modulus, parity)
                    checked += 2
    return checked


def zero_pattern(length, extra):
    positive = [i + offset for i in range(1, length + 1) for offset in (Fraction(1, 4), extra)]
    return tuple(sorted(positive + [-height for height in positive]))


def empirical_zero_pairs(assignments):
    result = Counter()
    for pattern in assignments.values():
        result.update((first, second) for first in pattern for second in pattern)
    return result


def check_permuted_zero_patterns(modulus, a, b):
    table = units_by_sign_and_power(modulus)
    group_order = modulus // 4
    ratio = a * pow(b, -1, modulus) % modulus
    assert table[ratio][1] % 2 == 1
    length = 18
    pattern_a = zero_pattern(length, Fraction(1, 2))
    pattern_b = zero_pattern(length, Fraction(3, 4))
    checked = 0
    for parity in (0, 1):
        phases = {k: phase(ratio, k, parity, table, modulus) for k in range(1, group_order, 2)}
        positive = {k for k, root in phases.items() if min(root, group_order - root) < group_order // 4}
        assert len(positive) * 2 == len(phases)
        assert all((-k % group_order in positive) == (k in positive) for k in phases)
        predicted = exact_root_sum((root for k, root in phases.items() if k in positive), group_order)
        assert predicted
        first = {k: pattern_a if k in positive else pattern_b for k in phases}
        second = {k: pattern_b if k in positive else pattern_a for k in phases}
        assert empirical_zero_pairs(first) == empirical_zero_pairs(second)
        for i in range(1, length + 1):
            for j in range(1, length + 1):
                common_anchor = i + Fraction(1, 4)
                chosen_partner = j + Fraction(1, 2)
                assert all(common_anchor in pattern for pattern in first.values())
                first_trace = exact_root_sum((phases[k] for k in first if chosen_partner in first[k]), group_order)
                second_trace = exact_root_sum((phases[k] for k in second if chosen_partner in second[k]), group_order)
                assert first_trace == predicted and second_trace == {power: -count for power, count in predicted.items()}
                checked += 1
    return checked


def check_exponents():
    lowest_modulus = Fraction(725, 1000)
    highest_modulus = Fraction(253, 347)
    lowest_a = Fraction(125, 1000)
    highest_b = Fraction(147, 1000)
    max_ratio = highest_b - lowest_a
    assert highest_b + max_ratio < Fraction(18, 100)
    assert highest_b + max_ratio + Fraction(2, 5) < lowest_modulus - Fraction(1, 10)
    endpoint_margin = (1 - highest_modulus - max_ratio) / 2
    discarded_margin = lowest_modulus - Fraction(18, 100) - max_ratio / 2 - (1 - lowest_modulus) / 2
    assert endpoint_margin > Fraction(12, 100)
    assert discarded_margin > Fraction(39, 100)
    return endpoint_margin, discarded_margin


def main():
    trace_tests = sum(check_trace(modulus) for modulus in (32, 64, 128))
    factor_a, factor_b = (11, 13, 17), (19, 23, 29)
    dictionary_tests = check_rational_dictionary(4096, factor_a, factor_b)
    support_tests = check_weil_prime_support(4096, factor_a, factor_b)
    model_tests = check_permuted_zero_patterns(256, 11, 17)
    edge, discarded = check_exponents()
    print(f"Primitive parity trace identities: {trace_tests}")
    print(f"Distinct true prime ratio orthogonality checks: {dictionary_tests}")
    print(f"Weil prime-term trace checks: {support_tests}")
    print(f"Same untwisted statistics with opposite local ratio coefficients: {model_tests}")
    print(f"Rational hard-window endpoint and lower-conductor margins: {float(edge):.6f}, {float(discarded):.6f}")


if __name__ == "__main__":
    main()
