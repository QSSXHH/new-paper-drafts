"""Exact support, conductor, and guard checks for the two carry selectors."""

from itertools import product
from math import prod
from random import Random


def digits(value, base, length):
    word = []
    for _ in range(length):
        value, digit = divmod(value, base)
        word.append(digit)
    return word


def integer(word, base):
    value = 0
    for digit in reversed(word):
        value = base * value + digit
    return value


def numerator(x, period, left, width, clearance, radius):
    """Integer numerator of the local convolution, with a cyclic interval."""
    assert clearance + radius <= width // 8
    return sum(clearance + radius <= (x - shift - left) % period
               < width - clearance - radius
               for shift in range(-radius, radius + 1))


def total_convolution_checks():
    checked = 0
    killed = 0
    for base, first, second, clearance in ((2, 6, 8, 2),
                                           (3, 4, 6, 3),
                                           (4, 3, 5, 4)):
        domains = [(base ** (u + 1), base**u) for u in (first, second)]
        period = domains[-1][0]
        radii = [max(1, width // 32) for _, width in domains]
        scale = prod(2 * radius + 1 for radius in radii)
        for letters in product(range(base), repeat=2):
            weights = []
            for (domain, width), radius, letter in zip(domains, radii, letters):
                weights.append([numerator(x, domain, letter * width, width,
                                          clearance, radius)
                                for x in range(domain)])
            before = [prod(row[x % len(row)] for row in weights)
                      for x in range(period)]
            after = [sum(before[(x - shift) % period]
                         for shift in range(clearance))
                     for x in range(period)]

            original = [all((x - letter * width) % domain < width
                            for (domain, width), letter in zip(domains, letters))
                        for x in range(period)]
            assert all(0 <= item <= scale * clearance * int(support)
                       for item, support in zip(after, original))
            assert sum(after) == clearance * sum(before)
            assert sum(after) > 0
            checked += period
            for conductor in range(2, clearance + 1):
                if clearance % conductor:
                    continue
                classes = [sum(after[j::conductor])
                           for j in range(conductor)]
                assert len(set(classes)) == 1
                killed += 1
    return checked, killed


def carry_step(target, operand, incoming):
    carry = incoming
    count = 0
    for target_digit, operand_digit in zip(target, operand):
        carry = int(operand_digit + carry > target_digit)
        count += carry
    return count, carry


def first_tuning_piece(target, base, modulus):
    outcomes = {0: {}, 1: {}}
    for operand in product(range(base), repeat=len(target)):
        count, exit_state = carry_step(target, operand, 1)
        outcomes[exit_state].setdefault(count % modulus, operand)
        if len(outcomes[exit_state]) == modulus:
            return exit_state, outcomes[exit_state]
    raise AssertionError("tuning failed")


def continuation(target, pieces, after, state):
    parts = []
    count = 0
    for lo, hi, stable in pieces:
        lo = max(lo, after)
        if hi <= lo:
            continue
        if stable is None:
            operand = [0] * (hi - lo)
            increment, state = carry_step(target[lo:hi], operand, state)
            count += increment
            parts.append((lo, operand))
        else:
            if state != stable:
                operand = [int(stable == 1)]
                assert carry_step(target[lo:lo + 1], operand, state)[1] == stable
                parts.append((lo, operand))
                state = stable
            count += stable * (hi - lo)
    assert state == 0
    return parts, count


def merge_with_one_free_digit(parts):
    merged = []
    for lo, word in parts:
        if merged:
            last, existing = merged[-1]
            distance = lo - last - len(existing)
            assert distance >= 0
            if distance <= 1:
                existing.extend([0] * distance + list(word))
                continue
        merged.append((lo, list(word)))
    return merged


def replay_path(base, central, modulus, runs):
    rng = Random((10 * base + modulus) * 30 + len(central))
    bottom = 9
    target = [0] * bottom
    pieces = []
    arbitrary_digits = 0
    for word, run in zip(central, runs):
        lo = len(target)
        target.extend(word)
        stable = int(word[0] == 0) if run else None
        assert stable is None or len(set(word)) == 1
        arbitrary_digits += len(word) if stable is None else 0
        pieces.append((lo, len(target), stable))
    high = len(target)
    target.extend([base - 1] * (2 * modulus + 4))
    pieces.append((high, len(target), 0))
    first = next(i for i, letter in enumerate(target) if letter)
    after = first + 2 * modulus
    state, tuning = first_tuning_piece(target[first:after], base, modulus)
    suffix, suffix_count = continuation(target, pieces, after, state)
    target_value = integer(target, base)
    passed = 0
    for desired in range(modulus):
        lo_word = tuning[(desired - first - suffix_count) % modulus]
        prescribed = merge_with_one_free_digit([(first, lo_word), *suffix])
        guards = digits(base**2 // 2, base, 2)
        fixed = {}
        for lo, word in prescribed:
            for i, letter in enumerate([*guards, *word], lo - 2):
                assert i not in fixed
                fixed[i] = letter
        assert len(fixed) <= arbitrary_digits + 4 * len(pieces) + 2 * modulus + 2
        fixed[0] = 1
        for i, letter in enumerate(guards, len(target) - 2):
            assert i not in fixed
            fixed[i] = letter
        clearance = base ** (bottom - 7)
        for _ in range(60):
            operand = [fixed[i] if i in fixed else rng.randrange(base)
                       for i in range(len(target))]
            x = integer(operand, base)
            assert 4*x > target_value and 4*x < 3*base**len(target) + 1
            assert 0 < x < target_value
            count, final = carry_step(target, operand, 0)
            assert final == 0 and count % modulus == desired
            for lo, word in prescribed:
                width = base**lo
                period = base ** (lo + len(word))
                left = width * integer(word, base)
                radius = width // 64
                for shift in (0, clearance - 1):
                    distance = (x - shift - left) % period
                    assert clearance + 2*radius <= distance < width - clearance - 2*radius
            passed += 1
    return passed


def main():
    checked, killed = total_convolution_checks()
    paths = 0
    for base, modulus in product(range(2, 7), (1, 2, 3)):
        top = base - 1
        paths += replay_path(base, [[top] * 3, [0], [1, top], [0, 0]],
                             modulus, [True, True, False, True])
        paths += replay_path(base, [[0, 0], [top], [0, 1, top]],
                             modulus, [True, True, False])
        paths += replay_path(base, [[0] * 5], modulus, [True])
    print(f"{checked} exact integer convolution support and mass checks")
    print(f"{killed} exact nonconstant low-conductor vanishings by residue counts")
    print(f"{paths} guarded physical inputs across all tested carry residues")


if __name__ == "__main__":
    main()
