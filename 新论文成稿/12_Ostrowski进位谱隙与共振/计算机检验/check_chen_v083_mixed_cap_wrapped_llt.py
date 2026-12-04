"""Exact path and lattice checks for the mixed-cap local limit."""

from collections import Counter
from fractions import Fraction
from math import gcd


def continuants(caps):
    q_previous, q = 0, 1
    denominators = [q]
    for cap in caps:
        q_previous, q = q, cap * q + q_previous
        denominators.append(q)
    return denominators


def digits(n, denominators):
    word = []
    for q in reversed(denominators[:-1]):
        digit, n = divmod(n, q)
        word.append(digit)
    return tuple(reversed(word))


def edges(state, cap):
    if state == "F":
        return (
            ("G", cap - 1, range(cap)),
            ("C", cap, range(cap + 1)),
        )
    if state == "G":
        return (
            ("G", cap, range(1, cap)),
            ("C", cap + 1, range(1, cap + 1)),
        )
    return (("F", 0, (0,)),)


def transfer(word, terminal):
    types = tuple(sorted(set(word)))
    type_index = {cap: i for i, cap in enumerate(types)}
    initial_skips = (0,) * len(types)
    distribution = Counter({("F", initial_skips, 0, 0): 1})
    for cap in reversed(word):
        updated = Counter()
        for (state, skips, z, other), count in distribution.items():
            for next_state, digit_total, first_digits in edges(state, cap):
                next_skips = skips
                if state == "C":
                    values = list(skips)
                    values[type_index[cap]] += 1
                    next_skips = tuple(values)
                for first_digit in first_digits:
                    updated[
                        next_state, next_skips,
                        z + first_digit, other + digit_total - first_digit,
                    ] += count
        distribution = updated
    return Counter({
        (skips, z, other): count
        for (state, skips, z, other), count in distribution.items()
        if state == terminal
    })


def validate_exact_paths():
    caps_to_check = (
        (2, 3, 2, 3, 2, 3),
        (3, 2, 3, 2, 3, 2),
        (3, 3, 4, 4, 3, 3),
        (4, 6, 4, 6, 4),
        (4, 7, 4, 4, 7),
        (5, 8, 8, 5, 5),
        (7, 8, 8, 7, 8),
        (5, 6, 7, 5, 7),
        (2, 2, 3, 4, 3, 4),
        (5, 5, 5, 6, 6, 6),
    )
    pairs_checked = 0
    counters_checked = 0
    for caps in caps_to_check:
        q = continuants(caps)
        target = q[-1] - 1
        words = [digits(n, q) for n in range(target + 1)]
        for depth in range(1, len(caps) - 1):
            suffix_caps = caps[depth:]
            types = tuple(sorted(set(suffix_caps)))
            first_and_second = {
                "F": (q[depth] - 1, 0),
                "G": (q[depth] - 1, q[depth - 1]),
                "C": (q[depth - 1] - 1, 0),
            }
            low_words = {
                (words[i][:depth], words[j][:depth]): terminal
                for terminal, (i, j) in first_and_second.items()
            }
            actual = {state: Counter() for state in first_and_second}
            for n, first in enumerate(words):
                second = words[target - n]
                terminal = low_words.get((first[:depth], second[:depth]))
                if terminal is None:
                    continue
                paired_digits = list(zip(first[depth:], second[depth:]))
                skips = tuple(
                    sum(
                        cap == kind and pair == (0, 0)
                        for cap, pair in zip(suffix_caps, paired_digits)
                    )
                    for kind in types
                )
                z = sum(first[depth:])
                other = sum(second[depth:])
                endpoint_term = -1 if terminal == "G" else 0
                total = sum(suffix_caps) + endpoint_term
                assert z + other == total - sum(c * k for c, k in zip(types, skips))
                actual[terminal][skips, z, other] += 1
                pairs_checked += 1
            for terminal, observed in actual.items():
                assert observed
                assert observed == transfer(suffix_caps, terminal)
                counters_checked += 1
    return pairs_checked, counters_checked


def validate_projection():
    squares_checked = 0
    congruences_checked = 0
    for a in range(4, 25):
        for b in range(a + 1, 33):
            g = gcd(a, b)
            modulus = a // g
            inverse = pow(b // g, -1, modulus)
            var_a = Fraction(2 * a + 1, 3)
            var_b = Fraction(3 * b + 2, 5)
            mu_a = Fraction(5 * a + 3, 7)
            mu_b = Fraction(6 * b + 2, 11)
            var_s = a * a * var_a + b * b * var_b
            conditional_var = a * a * var_a * var_b / var_s
            assert conditional_var * var_s == a * a * var_a * var_b
            for ka in range(7):
                for kb in range(9):
                    value = a * ka + b * kb
                    delta = value - a * mu_a - b * mu_b
                    centre = mu_b + b * var_b * delta / var_s
                    left = (ka - mu_a) ** 2 / var_a + (kb - mu_b) ** 2 / var_b
                    right = delta**2 / var_s + (kb - centre) ** 2 / conditional_var
                    assert left == right
                    assert (inverse * (value // g) - kb) % modulus == 0
                    squares_checked += 1
            representatives = {(inverse * m) % modulus for m in range(modulus)}
            assert len(representatives) == modulus
            congruences_checked += modulus
    return squares_checked, congruences_checked


if __name__ == "__main__":
    paths, counters = validate_exact_paths()
    squares, residues = validate_projection()
    print(f"{paths:,} reflected pairs, {counters} independent path distributions")
    print(f"{squares:,} exact Gaussian square completions, {residues:,} residue cases")
