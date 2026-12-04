"""Replay the physical carry and exact Fourier-support interfaces."""
from collections import Counter
from math import gcd
from random import Random


def digits(value, base, length):
    result = []
    for _ in range(length):
        value, digit = divmod(value, base)
        result.append(digit)
    assert value == 0
    return result


def value_of(word, base):
    return sum(digit * base**k for k, digit in enumerate(word))


def subtract_window(target, operand, start, end, incoming):
    count = 0
    for i in range(start, end):
        incoming = int(operand[i] + incoming > target[i])
        count += incoming
    return count, incoming


def split_count(target, operand, base, u, k, windows, guard=2):
    """The end-cell and independent central-window reconstruction."""
    first_left = windows[0][0]
    first_digit = target[u]
    assert first_digit in (0, base - 1)
    assert first_left >= u + guard
    assert all(d == first_digit for d in target[u:first_left])
    if all(d == first_digit for d in operand[u:u + guard]):
        return None
    b = int(first_digit == 0)
    prefix, outgoing = subtract_window(target, operand, 0, u + guard, 0)
    assert outgoing == b
    total = prefix + (first_left - u - guard) * b

    # Read each mask from its already stabilized input.
    for j, (left, right) in enumerate(windows):
        next_left = windows[j + 1][0] if j + 1 < len(windows) else k
        run_digit = target[right]
        assert run_digit in (0, base - 1)
        assert next_left >= right + guard
        assert all(d == run_digit for d in target[right:next_left])
        if all(d == run_digit for d in operand[right:right + guard]):
            return None
        local, outgoing = subtract_window(target, operand, left, right + guard, b)
        b = int(run_digit == 0)
        assert outgoing == b
        total += local + (next_left - right - guard) * b
    high, last = subtract_window(target, operand, k, len(target), b)
    return total + high, last, b


def make_target(base, length, u, k, windows, rng):
    target = [0] * length
    target[:u] = [rng.randrange(base) for _ in range(u)]
    position = u
    for left, right in (*windows, (k, k)):
        target[position:left] = [rng.choice((0, base - 1))] * (left - position)
        target[left:right] = [rng.randrange(base) for _ in range(right - left)]
        position = right
    target[k:] = [rng.randrange(base) for _ in range(length - k)]
    if k < length:
        target[-1] = rng.randrange(1, base)
    else:
        target[windows[-1][1]:k] = [base - 1] * (k - windows[-1][1])
    return target


def check_support(period, brick):
    checked = 0
    for mode in range(1, period):
        reduced = period // gcd(mode, period)
        if brick % reduced:
            continue
        numerator = mode // gcd(mode, period)
        loads = Counter(numerator * offset % reduced for offset in range(brick))
        assert len(loads) == reduced and set(loads.values()) == {brick // reduced}
        checked += 1
    return checked


def main():
    rng = Random(16204)
    cases = (
        (2, 13, 1, 11, ((4, 5), (7, 8))),
        (2, 14, 2, 14, ((5, 5), (8, 9))),
        (3, 12, 1, 10, ((3, 4), (6, 7))),
        (4, 13, 1, 10, ((3, 4), (6, 7))),
        (6, 12, 1, 10, ((3, 4), (6, 7))),
        (10, 13, 1, 10, ((4, 5), (7, 8))),
    )
    admitted, discarded, tops, strict_units = 0, 0, 0, 0
    supports = sum(check_support(base**5, base**3) for base in (2, 3, 4, 6))
    for base, length, u, k, windows in cases:
        for _ in range(5):
            target = make_target(base, length, u, k, windows, rng)
            number = value_of(target, base)
            h = base**k
            low = number % h
            last_digit = target[k - 1]
            if last_digit == 0:
                assert low < base**windows[-1][1]
            else:
                assert low >= h - base**windows[-1][1]
            samples = range(1, number) if base == 2 else (
                rng.randrange(1, number) for _ in range(14000)
            )
            for x in samples:
                operand = digits(x, base, length)
                separated = split_count(target, operand, base, u, k, windows)
                if separated is None:
                    discarded += 1
                    continue
                count, last, into_top = separated
                assert last == 0
                # This check uses integer subtraction, independently of the borrow machine.
                other = digits(number - x, base, length)
                numerator = sum(operand) + sum(other) - sum(target)
                assert numerator == (base - 1) * count
                assert into_top == int(x % h > low)
                assert x // h <= number // h - into_top
                admitted += 1
                tops += int(x // h == number // h)
                strict_units += int(gcd(x * (number - x), base) == 1)
    assert admitted > 200000 and strict_units > 0 and tops > 0
    print(f"{admitted:,} actual splits, {strict_units:,} strict-unit splits, "
          f"{tops:,} top-cell splits, {discarded:,} synchronization deletions")
    print(f"{supports:,} exact canceled Fourier modes in prime and composite bases")


if __name__ == "__main__":
    main()
