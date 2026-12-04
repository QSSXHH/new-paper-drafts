"""Exact finite checks for digit-pattern flow classes and locked Chen targets."""

from collections import defaultdict
from itertools import product
from math import gcd, isqrt


def digits(number, base, length):
    result = []
    for _ in range(length):
        number, digit = divmod(number, base)
        result.append(digit)
    return result


def integer(word, base):
    return sum(digit * base**position for position, digit in enumerate(word))


def path_counts(source, appended_digits, base, width):
    vertices = base ** (width - 1)
    counts = [0] * (base * vertices)
    current = source
    for digit in appended_digits:
        edge = current + digit * vertices
        counts[edge] += 1
        current = edge // base
    return counts, current


def pattern_counts(number, base, width, length):
    digits_of_word = digits(number, base, length)
    first = width - 1
    source = integer(digits_of_word[:first], base)
    return path_counts(source, digits_of_word[first:], base, width)[0]


def divergence(counts, base, width):
    vertices = base ** (width - 1)
    result = [0] * vertices
    for edge, value in enumerate(counts):
        result[edge // base] += value
        result[edge % vertices] -= value
    return result


def required_divergence(source, target, vertices):
    result = [0] * vertices
    result[source] -= 1
    result[target] += 1
    return result


def digit_label(counts, base, width):
    return sum(value * (edge // base ** (width - 1)) for edge, value in enumerate(counts))


def check_full_support(base, width, residue_modulus, arithmetic_modulus, length):
    vertex_count = base ** (width - 1)
    edge_count = base * vertex_count
    common = gcd(gcd(residue_modulus, base - 1), arithmetic_modulus)
    observed = defaultdict(set)
    for number in range(base**length):
        source, target = number % vertex_count, number // base ** (length - width + 1)
        raw = pattern_counts(number, base, width, length)
        observed[source, target, number % arithmetic_modulus].add(tuple(value % residue_modulus for value in raw))

    candidates = defaultdict(list)
    for vector in product(range(residue_modulus), repeat=edge_count):
        if (sum(vector) - (length - width + 1)) % residue_modulus == 0:
            boundary = tuple(value % residue_modulus for value in divergence(vector, base, width))
            candidates[boundary].append((vector, digit_label(vector, base, width)))

    checked = 0
    for source, target, residue in product(range(vertex_count), range(vertex_count), range(arithmetic_modulus)):
        boundary = tuple(value % residue_modulus for value in required_divergence(source, target, vertex_count))
        low_sum = sum(digits(source, base, width - 1))
        if (residue - source) % gcd(vertex_count, arithmetic_modulus):
            expected = set()
        else:
            expected = {vector for vector, digit_total in candidates[boundary] if (low_sum + digit_total - residue) % common == 0}
            assert len(expected) == residue_modulus ** (edge_count - vertex_count) // common
        assert observed[source, target, residue] == expected
        checked += 1
    return checked


def return_correction(vertex, base, width):
    to_root, target = path_counts(vertex, [0] * (width - 1), base, width)
    assert target == 0
    result = [-value for value in to_root]
    result[0] += width - 1
    return result


def normalized_label(source, word, base, width):
    raw, target = path_counts(source, word, base, width)
    raw[0] -= len(word)
    start = return_correction(source, base, width)
    end = return_correction(target, base, width)
    return [count + a - b for count, a, b in zip(raw, start, end)], target


def check_gcd_motifs():
    cases = 0
    for base, width, modulus in product(range(2, 7), range(2, 5), range(2, 8)):
        slots = (modulus + 2) * (width + 2)
        zeros = [0] * slots
        first, moved, repeated = zeros.copy(), zeros.copy(), zeros.copy()
        at = width + 1
        first[at], moved[at + 1] = 1, 1
        for rep in range(modulus):
            repeated[at + rep * (width + 1)] = 1
        first_label, first_target = normalized_label(0, first, base, width)
        moved_label, moved_target = normalized_label(0, moved, base, width)
        repeated_label, repeated_target = normalized_label(0, repeated, base, width)
        assert first_label == moved_label and first_target == moved_target == repeated_target == 0
        assert all(value % modulus == 0 for value in repeated_label)
        first_difference = integer(moved, base) - integer(first, base)
        second_difference = integer(repeated, base)
        assert first_difference == base**at * (base - 1)
        assert second_difference % (base - 1) == modulus % (base - 1)
        assert gcd(base - 1, second_difference) == gcd(base - 1, modulus)
        assert digit_label(repeated_label, base, width) == modulus
        for source in range(base ** (width - 1)):
            zero_label, target = normalized_label(source, [0] * (width - 1), base, width)
            assert not any(zero_label) and target == 0
        cases += 1
    return cases


def realize_path(source, target, residues, length, base, width, modulus):
    vertex_count = base ** (width - 1)
    precise = required_divergence(source, target, vertex_count)
    residue_boundary = divergence(residues, base, width)
    assert all((a - b) % modulus == 0 for a, b in zip(precise, residue_boundary))
    counts = list(residues)
    for vertex in range(1, vertex_count):
        adjustment = precise[vertex] - residue_boundary[vertex]
        path, end = path_counts(0, digits(vertex, base, width - 1), base, width)
        assert end == vertex
        counts = [value + adjustment * used for value, used in zip(counts, path)]
    lift = max(0, (modulus - min(counts)) // modulus)
    counts = [value + modulus * lift for value in counts]
    assert min(counts) > 0 and (length - sum(counts)) % modulus == 0
    assert length >= sum(counts)
    counts[0] += length - sum(counts)
    stack, traversed, reversed_path = [source], [], []
    while stack:
        current = stack[-1]
        possible = (current + digit * vertex_count for digit in range(base))
        next_edge = next((edge for edge in possible if counts[edge]), None)
        if next_edge is None:
            stack.pop()
            if traversed:
                reversed_path.append(traversed.pop())
        else:
            counts[next_edge] -= 1
            traversed.append(next_edge)
            stack.append(next_edge // base)
    assert len(reversed_path) == length and not any(counts)
    return digits(source, base, width - 1) + [edge // vertex_count for edge in reversed(reversed_path)]


def check_reflections():
    cases = 0
    for base, width, length in product(range(2, 6), (2, 3), (4, 5, 6)):
        scale, alphabet = base**length, base**width
        for number in range(1, scale - 1):
            vector = pattern_counts(number, base, width, length)
            complement = pattern_counts(scale - 1 - number, base, width, length)
            assert complement == vector[::-1]
            if gcd(number, base) == 1:
                preimage = pattern_counts(number - 1, base, width, length)
                first_edge = (number - 1) % alphabet
                preimage[first_edge] -= 1
                preimage[first_edge + 1] += 1
                assert preimage == vector
                assert pattern_counts(scale - number, base, width, length) == pattern_counts(number - 1, base, width, length)[::-1]
            cases += 1
    return cases


def check_short_offsets():
    cases = 0
    for base, width, offset in product(range(2, 6), (2, 3), (-8, -3, -1, 0, 1, 3, 8)):
        tail = 1
        block = base
        while block <= 2 * abs(offset):
            block *= base
            tail += 1
        length = tail + width + 1
        scale, modulus = base**length, base ** (tail + width - 1)
        target = scale - 1 + offset
        for number in range(1, min(scale, target, 4 * modulus)):
            lower = number % block
            if not 0 <= lower - offset < block:
                continue
            preimage = number - offset
            assert number // block == preimage // block and 0 <= target - number < scale
            left_tail = pattern_counts(number % modulus, base, width, tail + width - 1)
            right_tail = pattern_counts(preimage % modulus, base, width, tail + width - 1)
            delta = [a - b for a, b in zip(left_tail, right_tail)]
            left = pattern_counts(number, base, width, length)
            right = pattern_counts(target - number, base, width, length)
            assert right == [a - b for a, b in zip(left, delta)][::-1]
            cases += 1
    return cases


def is_prime(number):
    return number >= 2 and all(number % divisor for divisor in range(2, isqrt(number) + 1))


def check_ternary_example():
    wanted = [int(edge == 3) for edge in range(27)]
    alternative = wanted[::-1]
    alternative[0] = alternative[-1] = 1
    for length in (113, 151, 251):
        word = realize_path(1, 3, wanted, length - 2, 3, 3, 2)
        number = integer(word, 3)
        assert number % 18 == 1
        assert [count % 2 for count in pattern_counts(number, 3, 3, length)] == wanted
        assert [count % 2 for count in pattern_counts(3**length - 1 - number, 3, 3, length)] == wanted[::-1]
        alternative_word = realize_path(7, 5, alternative, length - 2, 3, 3, 2)
        alternative_number = integer(alternative_word, 3)
        assert alternative_number % 18 == 7
        assert [count % 2 for count in pattern_counts(alternative_number, 3, 3, length)] == alternative
    prime, first_factor, second_factor = 59779, 241, 487
    assert all(is_prime(n) for n in (prime, first_factor, second_factor))
    assert prime + first_factor * second_factor == 3**11 - 1
    assert prime % 18 == 1 and 3**10 <= prime < 3**10 + 3**9
    assert [count % 2 for count in pattern_counts(prime, 3, 3, 11)] == wanted
    assert [count % 2 for count in pattern_counts(first_factor * second_factor, 3, 3, 11)] == wanted[::-1]
    other_prime, other_factor = 5296987, 9051919
    assert is_prime(other_prime) and is_prime(other_factor)
    assert other_prime + other_factor == 3**15 - 1
    assert other_prime % 18 == 1 and 3**14 <= other_prime < 3**14 + 3**13
    assert [count % 2 for count in pattern_counts(other_factor, 3, 3, 15)] == alternative


if __name__ == '__main__':
    binary = check_full_support(2, 3, 2, 6, 16)
    ternary = check_full_support(3, 2, 2, 6, 10)
    print(f'Full flow-and-congruence support: {binary + ternary} endpoint/residue cells.')
    print(f'Exact effective-extension gcd: {check_gcd_motifs()} parameter choices.')
    print(f'Locked reflection identities: {check_reflections()} words.')
    print(f'Signed offsets without carry through the gate: {check_short_offsets()} words.')
    check_ternary_example()
    print('Ternary three-digit modes: six Euler lifts and two checked prime / semiprime examples.')
