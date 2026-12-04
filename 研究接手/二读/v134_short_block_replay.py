"""Exact digit regrouping, first differences, and modulus cutoffs for Paper IV."""
from fractions import Fraction
from itertools import product


def digit_sum(n, base):
    total = 0
    while n:
        n, digit = divmod(n, base)
        total += digit
    return total


def verify_digits():
    """Use integer phase exponents modulo 60, including an arbitrary additive twist."""
    regroupings = 0
    differences = 0
    for base, length in product(range(2, 6), range(1, 4)):
        block = base**length
        digits = [digit_sum(n, base) for n in range(7 * block)]
        high = (4, 31, 7, 56)
        for residue, low in product(range(block), repeat=2):
            for high_shift, j in product((0, 2), range(3)):
                n = block * j + low
                shift = block * high_shift + residue
                low_phase = 11 * digits[low] - 17 * digits[(low + residue) % block]
                full_phase = high[j] + 11 * digits[n] - 17 * digits[n + shift]
                high_phase = high[j] + 11 * digits[j]
                high_phase -= 17 * digits[j + high_shift + (low + residue >= block)]
                assert (full_phase - low_phase - high_phase) % 60 == 0
                assert (low_phase - 11 * digits[low] + 17 * digits[low + residue]
                        - 17 * (low + residue >= block)) % 60 == 0
                regroupings += 1

        for depth in range(1, length + 1):
            cutoff = base**depth
            for shift, n, step in product(range(0, 2 * block, 3), range(2 * block),
                                          range(1, base + 1)):
                end = n + step
                if (n // cutoff != end // cutoff or
                        (n + shift) // cutoff != (end + shift) // cutoff):
                    continue
                assert n // block == end // block
                phase_difference = 11 * (digits[end] - digits[n])
                phase_difference -= 17 * (digits[end + shift] - digits[n + shift])
                truncated = 11 * (digits[end % cutoff] - digits[n % cutoff])
                truncated -= 17 * (digits[(end + shift) % cutoff]
                                   - digits[(n + shift) % cutoff])
                assert (phase_difference - truncated) % 60 == 0
                for period in (block, cutoff):
                    wrapped = 11 * (digits[end % period] - digits[n % period])
                    wrapped -= 17 * (digits[(end + shift) % period]
                                     - digits[(n + shift) % period])
                    assert (phase_difference - wrapped) % 60 == 0
                differences += 1
    return regroupings, differences


def verify_bounds():
    margins = []
    for delta, portion in product((Fraction(1, 200), Fraction(1, 10000)),
                                  (Fraction(1, 100), Fraction(1, 7),
                                   Fraction(1, 2), Fraction(99, 100))):
        xi = portion * delta
        epsilon = xi / 100
        minimum_block = 1 - delta + xi
        smooth_cutoff = Fraction(1, 2) - xi / 2
        old_cutoff = Fraction(1, 2) - delta + 3 * epsilon
        smallest_group = Fraction(1, 3) - delta / 2 - 3 * epsilon
        sieve_outer_floor = Fraction(1, 3) - delta
        batch = (
            minimum_block - (1 - delta + epsilon / 400),
            minimum_block - (1 - 2 * delta + 2 * epsilon + epsilon / 400),
            minimum_block - (Fraction(1, 2) + 6 * epsilon + epsilon / 400),
            minimum_block * (1 - xi / 4) - (1 - delta + xi / 2),
            smooth_cutoff - old_cutoff,
            smallest_group - 2 * epsilon - sieve_outer_floor,
            2 * smallest_group - 4 * epsilon - (Fraction(1, 2) - delta),
            1 - 6 * epsilon - (1 - 2 * delta),
        )
        assert all(value > 0 for value in batch), batch
        margins.extend(batch)
    return len(margins), min(margins)


if __name__ == "__main__":
    blocks, ratios = verify_digits()
    bounds, minimum = verify_bounds()
    print(f"Exact block decompositions: {blocks:,}")
    print(f"Carry-free first ratios: {ratios:,}")
    print(f"Strict exponent comparisons: {bounds}, minimum margin {minimum}")
