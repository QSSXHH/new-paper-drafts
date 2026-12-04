"""Exact checks of compressed borrows, physical high cells, and path cost."""
from fractions import Fraction
from itertools import product
from math import gcd, prod
from random import Random


def borrows(base, target, value, entry):
    state = entry
    states = [state]
    for digit, part in zip(target, value):
        state = int(part + state > digit)
        states.append(state)
    return states


def split_parts(base, target):
    parts = []
    cursor = 0
    while cursor < len(target):
        first = target[cursor]
        extreme = first in (0, base - 1)
        end = cursor + 1
        while end < len(target):
            next_digit = target[end]
            if extreme and next_digit != first:
                break
            if not extreme and next_digit in (0, base - 1):
                break
            end += 1
        parts.append((cursor, end, first if extreme else None))
        cursor = end
    return parts


def compress(base, target, witness, entry, mod, parts):
    states = borrows(base, target, witness, entry)
    forced = {}
    no_switch_cost = 0
    arbitrary = 0
    for start, end, extreme in parts:
        if extreme is None:
            forced.update((i, witness[i]) for i in range(start, end))
            arbitrary += end - start
            continue
        if states[start] == int(extreme == 0):
            continue
        change = next((i for i in range(start, end) if witness[i] != extreme), end)
        if change == end:
            forced.update((i, extreme) for i in range(start, end))
            no_switch_cost += end - start
            continue
        shortened = start + (change - start) % mod
        forced.update((i, extreme) for i in range(start, shortened))
        forced[shortened] = witness[change]
    assert len(forced) <= arbitrary + mod * len(parts) + no_switch_cost
    return forced, states


def verify_path(base, target, x, entry, original, mod, parts):
    new = borrows(base, target, x, entry)
    assert all(new[start] == original[start] and new[end] == original[end]
               for start, end, _ in parts)
    assert (sum(new[1:]) - sum(original[1:])) % mod == 0


def check_exact_paths():
    checks = 0
    for base, largest in ((2, 5), (3, 3), (4, 2)):
        for degree in range(1, largest + 1):
            words = list(product(range(base), repeat=degree))
            for target in words:
                parts = split_parts(base, target)
                for entry, mod, witness in product((0, 1), (1, 2, 5), words):
                    forced, states = compress(base, target, witness, entry, mod, parts)
                    free = [i for i in range(degree) if i not in forced]
                    candidate = list(witness)
                    for i, digit in forced.items():
                        candidate[i] = digit
                    for choice in product(range(base), repeat=len(free)):
                        for i, digit in zip(free, choice):
                            candidate[i] = digit
                        verify_path(base, target, candidate, entry, states, mod, parts)
                        checks += 1
    return checks


def separated_words(forced):
    result = []
    for pos in sorted(forced):
        if not result or result[-1][1] + 1 < pos:
            result.append((pos, pos + 1))
        else:
            start, _ = result[-1]
            result[-1] = (start, pos + 1)
    return result


def word_value(base, digits):
    return sum(value * base**i for i, value in enumerate(digits))


def check_buffered_cells():
    rng = Random(167)
    tried = 0
    for base in (2, 3, 4, 6, 10):
        for lower, upper in product((0, base - 1), repeat=2):
            for _ in range(350):
                target = [rng.randrange(base)] + [lower] * 3
                target += [rng.randrange(base) for _ in range(3)] + [upper] * 3
                target.append(rng.randrange(1, base))
                N = word_value(base, target)
                sample = rng.randrange(1, N)
                if gcd(sample * (N - sample), base) != 1:
                    continue
                digits = [(sample // base**i) % base for i in range(len(target))]
                if digits[1] == lower or digits[7] == upper:
                    continue
                original = borrows(base, target, digits, 0)
                counts = [1, 2, 3, 5]
                for modulus in counts:
                    parts = split_parts(base, target[4:7])
                    parts.append((3, 6, upper))
                    forced_low, change_states = compress(
                        base, target[4:10], digits[4:10], original[4], modulus, parts
                    )
                    assert change_states[-1] == original[10] == int(upper == 0)
                    forced = {k + 4: val for k, val in forced_low.items()}
                    fresh = [rng.randrange(base) for _ in digits]
                    fresh[:2] = digits[:2]
                    fresh[-1:] = digits[-1:]
                    fresh = [forced.get(i, x) for i, x in enumerate(fresh)]
                    for start, end in separated_words(forced):
                        assert start >= 4
                        assert start - 1 not in forced and start - 2 not in forced
                        guard = base**2 // 2
                        fresh[start-2], fresh[start-1] = guard % base, guard // base
                        tail = word_value(base, fresh[:start])
                        width = base**start
                        assert 4 * tail >= width and 4 * (width - tail) >= width
                    compressed = word_value(base, fresh)
                    states = borrows(base, target, fresh, 0)
                    assert 0 <= compressed <= N and states[-1] == 0
                    assert compressed // base**10 == sample // base**10
                    assert compressed % base**2 == sample % base**2
                    assert (sum(states[1:]) - sum(original[1:])) % modulus == 0
                    tried += 1
    return tried


def check_exponential_cost():
    checked = 0
    for base in (4, 9):
        factor = 2 if base == 4 else 3
        for lengths in ((1, 1), (1, 2), (2, 1, 2), (4,), (1, 1, 1, 2)):
            total = sum(lengths)
            actual = 0
            for x in product(range(base), repeat=total):
                offset, cost = 0, 0
                for j, length in enumerate(lengths):
                    if all(digit == j % base for digit in x[offset:offset + length]):
                        cost += length
                    offset += length
                actual += factor**cost
            expected = prod(Fraction(base**l + factor**l - 1, base**l) for l in lengths)
            assert Fraction(actual, base**total) == expected
            checked += base**total
    return checked


def check_clipping():
    checks = 0
    for width, tolerance, n_cells in product((8, 32, 128), range(3), (1, 2, 5, 11)):
        for last in (0, width - tolerance):
            N = width * n_cells + last
            for trim in range(1, N // 2):
                intervals = []
                for p in range(n_cells + (1 if last else 0)):
                    lo = max(p * width, trim)
                    hi = min((p + 1) * width, N - trim)
                    if hi - lo >= width / 2:
                        intervals.append((lo, hi))
                dropped = N - sum(hi - lo for lo, hi in intervals)
                # Each discarded thin end can be paid by the physical trim.
                assert dropped <= 6 * trim + 2 * tolerance
                checks += 1
    return checks


def check_terminal_blocks():
    cases = 0
    for base, max_len in ((2, 6), (3, 4), (4, 3), (6, 2)):
        for size in range(1, max_len + 1):
            columns = list(product(range(base), repeat=size))
            for target in columns:
                for entry, exit_state in product((0, 1), repeat=2):
                    required_digit = exit_state * (base - 1)
                    length = size
                    while length and target[length - 1] == required_digit:
                        length -= 1
                    whole, restored = {}, {}
                    for digits in columns:
                        state = borrows(base, target, digits, entry)
                        if state[-1] != exit_state:
                            continue
                        assert all(x == required_digit for x in digits[length:])
                        carry = sum(state[1:])
                        key = (carry % 3, sum(digits) % 5,
                               word_value(base, digits) % (base + 1))
                        whole[key] = whole.get(key, 0) + 1
                    for prefix in product(range(base), repeat=length):
                        state = borrows(base, target[:length], prefix, entry)
                        if state[-1] != exit_state:
                            continue
                        digits = prefix + (required_digit,) * (size - length)
                        carry = sum(state[1:]) + exit_state * (size - length)
                        key = (carry % 3, sum(digits) % 5,
                               word_value(base, digits) % (base + 1))
                        restored[key] = restored.get(key, 0) + 1
                    assert whole == restored
                    cases += 1
    return cases


if __name__ == "__main__":
    print("Preserved boundary states and carry residues:", check_exact_paths())
    print("Actual buffered integer cells and guards:", check_buffered_cells())
    print("Disjoint-run exponential-moment trials:", check_exponential_cost())
    print("Physical endpoint clipping trials:", check_clipping())
    print("Exact terminal-state tail transport:", check_terminal_blocks())
