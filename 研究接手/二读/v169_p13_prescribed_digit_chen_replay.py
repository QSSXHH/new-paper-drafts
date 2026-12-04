"""Exact checks of the projection, fixed-density weights, and carry boxes."""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product
from math import gcd
from random import Random


def supported_part(value, base):
    residue = value
    while (common := gcd(residue, base)) > 1:
        residue //= common
    return value // residue


def check_major_arc_classes():
    distinct = covered = projectors = 0
    for base in (2, 3, 4, 6, 10):
        power, cutoff = base, 15
        while any(power % supported_part(q, base) for q in range(1, cutoff + 1)):
            power *= base
        centers = {}
        for denominator in range(1, cutoff + 1):
            if gcd(denominator, base) != 1:
                continue
            for numerator in range(denominator):
                if gcd(numerator, denominator) != 1:
                    continue
                for frequency in range(power):
                    value = (Fraction(frequency, power) + Fraction(numerator, denominator)) % 1
                    assert value not in centers
                    centers[value] = frequency, numerator, denominator
                    distinct += 1
        for denominator in range(1, cutoff + 1):
            for numerator in range(denominator):
                if gcd(numerator, denominator) == 1:
                    assert Fraction(numerator, denominator) in centers
                    covered += 1
        for difference in range(-min(power, 24), min(power, 24) + 1):
            common = gcd(difference, power)
            residues = Counter((frequency * difference) % power for frequency in range(power))
            if difference % power == 0:
                assert residues == Counter({0: power})
            else:
                assert len(residues) == power // common
                assert set(residues.values()) == {common}
                assert set(residues) == set(range(0, power, common))
            projectors += 1
    return distinct, covered, projectors


def check_composite_base_coverage():
    checks = 0
    for base in (2, 6, 10, 2 * 3**49, 2 * 5**23, 3 * 7**29):
        for cutoff in (50, 200, 1000):
            power = base
            while any(power % supported_part(q, base) for q in range(1, cutoff + 1)):
                power *= base
            for denominator in range(1, cutoff + 1):
                part = supported_part(denominator, base)
                assert power % part == 0 and gcd(denominator // part, base) == 1
                checks += 1
    return checks


def mobius(number):
    value = number
    sign = 1
    prime = 2
    while prime * prime <= value:
        if value % prime == 0:
            value //= prime
            sign = -sign
            if value % prime == 0:
                return 0
        prime += 1
    if value > 1:
        sign = -sign
    return sign


def ramanujan(modulus, frequency):
    return sum(
        divisor * mobius(modulus // divisor)
        for divisor in range(1, modulus + 1)
        if modulus % divisor == frequency % divisor == 0
    )


def check_fixed_unit_recovery():
    checks = 0
    for modulus in range(1, 81):
        for j in range(modulus):
            common = gcd(j, modulus)
            reduced = modulus // common
            assert Fraction(
                ramanujan(modulus, j),
                sum(gcd(a, modulus) == 1 for a in range(modulus)),
            ) == Fraction(
                mobius(reduced),
                sum(gcd(a, reduced) == 1 for a in range(reduced)),
            )
            checks += 1
        # Exact transform identity: the reduced average equals the Fourier
        # transform of the uniform unit measure, via inclusion--exclusion
        # on the exponent vectors, before any numerical root of unity.
        for shift in range(modulus):
            predicted = [0] * modulus
            for d in range(1, modulus + 1):
                if modulus % d == 0:
                    for x in range(0, modulus, d):
                        predicted[(x - shift) % modulus] += mobius(d)
            observed = [int(gcd((x + shift) % modulus, modulus) == 1) for x in range(modulus)]
            assert predicted == observed
            checks += 1
    return checks


def digits(value, base, width):
    word = []
    for _ in range(width):
        value, digit = divmod(value, base)
        word.append(digit)
    return word


def check_cylinder_histograms():
    rng = Random(16914)
    checks = 0
    for base in (2, 3, 4, 6):
        low, middle, width = 2, 5, 6
        low_scale, cylinder_scale = base**low, base**middle
        for _ in range(30):
            fixed = {position: rng.randrange(base) for position in range(width) if rng.random() < 0.25}
            first_low = sum((fixed.get(i, rng.randrange(base))) * base**i for i in range(low))
            free_choices = [
                (fixed[i],) if i in fixed else range(base) for i in range(low, middle)
            ]
            independent_words = [sum(digit * base**j for j, digit in enumerate(word)) for word in product(*free_choices)]
            for top in range(base ** (width - middle)):
                cylinder = top * cylinder_scale
                for denominator in (5, 7, 11, 13):
                    if gcd(denominator, base) != 1:
                        continue
                    actual = Counter()
                    for number in range(cylinder + first_low, cylinder + cylinder_scale, low_scale):
                        word = digits(number, base, width)
                        if all(word[i] == digit for i, digit in fixed.items()):
                            actual[((number - cylinder - first_low) // low_scale) % denominator] += 1
                    if middle in fixed and fixed[middle] != top:
                        assert not actual
                    else:
                        assert actual == Counter(w % denominator for w in independent_words)
                    checks += 1
    return checks


def steps(target_word, first_word):
    state = 0
    result = []
    for target_digit, first_digit in zip(target_word, first_word):
        state = int(first_digit + state > target_digit)
        result.append(state)
    return result


def exact_signature(target_word, x_word, base, low, top):
    path = steps(target_word, x_word)
    forced = {i: x_word[i] for i in range(len(x_word)) if i < low or i >= top}
    cursor = low
    while cursor < top:
        target_digit = target_word[cursor]
        if target_digit not in (0, base - 1):
            forced[cursor] = x_word[cursor]
            cursor += 1
            continue
        end = cursor + 1
        while end < top and target_word[end] == target_digit:
            end += 1
        stable = int(target_digit == 0)
        if path[cursor - 1] != stable:
            for i in range(cursor, end):
                forced[i] = x_word[i]
                if x_word[i] != target_digit:
                    break
        cursor = end
    return tuple(sorted(forced.items())), sum(path)


def check_disjoint_carry_boxes():
    rng = Random(16927)
    box_count = member_count = 0
    for base in (2, 3, 4, 6):
        width, low, top = 6, 1, 4
        for _ in range(12):
            target = rng.randrange(base ** (width - 1), base**width)
            target_word = digits(target, base, width)
            observed = defaultdict(set)
            for n in range(1, target):
                x_word = digits(n, base, width)
                # Top and bottom words are fixed in the full digit box.
                prefix = n // base**top
                if gcd(n * (target - n), base) != 1 or prefix == 0 or prefix >= target // base**top:
                    continue
                observed[exact_signature(target_word, x_word, base, low, top)].add(n)
            seen = set()
            for (signature, count), inputs in observed.items():
                fixed = dict(signature)
                choices = [(fixed[i],) if i in fixed else range(base) for i in range(width)]
                restored = set()
                for first in product(*choices):
                    n = sum(digit * base**j for j, digit in enumerate(first))
                    carry = steps(target_word, first)
                    assert carry[-1] == 0 and sum(carry) == count
                    assert sum(first) + sum(digits(target - n, base, width)) == sum(target_word) + (base - 1) * count
                    assert n not in seen
                    seen.add(n)
                    restored.add(n)
                    member_count += 1
                assert restored == inputs
                box_count += 1
    return box_count, member_count


def check_exponents():
    checks = 0
    delta = Fraction(1, 200)
    eta = Fraction(1, 10)
    high_saving = Fraction(1, 500)
    alpha_zero = Fraction(1, 10000)
    for epsilon in (Fraction(1, 100000), Fraction(1, 200000), Fraction(1, 500000)):
        zero_scale = 2 * (alpha_zero + epsilon + Fraction(1, 100)) + Fraction(1, 20)
        assert 3 * zero_scale < Fraction(1, 3)
        assert 2 * (alpha_zero + epsilon) < delta
        assert alpha_zero + (Fraction(7, 2) + eta) * epsilon < high_saving
        assert (
            Fraction(1, 5) + (alpha_zero + epsilon) / 2
            + Fraction(3, 2) * (Fraction(1, 2) - delta)
            < 1 - high_saving
        )
        assert Fraction(1, 100) + Fraction(1, 2) * epsilon < Fraction(2, 21) - high_saving
        checks += 5
    return checks


def main():
    arcs, covered, projectors = check_major_arc_classes()
    print("Distinct expanded arcs:", arcs, "ordinary centers covered:", covered)
    print("Exact root-of-unity projectors:", projectors)
    print("Composite-base supported denominator checks:", check_composite_base_coverage())
    print("Exact fixed-unit recovery checks:", check_fixed_unit_recovery())
    print("Local cylinder histogram checks:", check_cylinder_histograms())
    boxes, members = check_disjoint_carry_boxes()
    print("Disjoint exact carry boxes:", boxes, "members:", members)
    print("Exact fixed exponent inequalities:", check_exponents())


if __name__ == "__main__":
    main()
