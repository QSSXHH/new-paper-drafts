"""Finite exact replay of the colour projection and the linear-stage ledger."""

from fractions import Fraction
from functools import cache
from math import gcd


def divide_by_monic(coefficients, divisor):
    degree = len(divisor) - 1
    remainder = list(coefficients)
    quotient = [0] * max(0, len(remainder) - degree)
    assert divisor[-1] == 1
    for top in range(len(remainder) - 1, degree - 1, -1):
        leading = remainder[top]
        offset = top - degree
        quotient[offset] = leading
        if leading:
            for i, coefficient in enumerate(divisor):
                remainder[offset + i] -= leading * coefficient
    return quotient, remainder[:degree]


@cache
def cyclotomic(order):
    polynomial = [-1] + [0] * (order - 1) + [1]
    for divisor in range(1, order):
        if order % divisor == 0:
            polynomial, rest = divide_by_monic(polynomial, cyclotomic(divisor))
            assert not any(rest)
    return tuple(polynomial)


@cache
def grid_exponents(modulus, first, second):
    counts = [0] * modulus
    for u in range(modulus):
        for v in range(modulus):
            counts[(u * first + v * second) % modulus] += 1
    return tuple(counts)


def check_frequency_grid():
    cases = 0
    terms = 0
    for h in (1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 12, 16, 24, 31):
        for first in range(h):
            for second in range(h):
                polynomial = list(grid_exponents(h, first, second))
                if (first, second) == (0, 0):
                    polynomial[0] -= h**2
                _, remainder = divide_by_monic(polynomial, cyclotomic(h))
                assert not any(remainder)
                cases += 1
                terms += h**2
    return cases, terms


def legal_words(caps):
    denominators = [1]
    previous = 0
    for cap in caps:
        previous, new = denominators[-1], cap * denominators[-1] + previous
        denominators.append(new)
    words = []
    for value in range(denominators[-1]):
        remainder = value
        word = [0] * len(caps)
        for i in range(len(caps) - 1, -1, -1):
            word[i], remainder = divmod(remainder, denominators[i])
        assert remainder == 0
        assert word[0] < caps[0]
        for i in range(1, len(caps)):
            assert word[i] <= caps[i]
            if word[i] == caps[i]:
                assert word[i - 1] == 0
        words.append(tuple(word))
    return words


def replay_translated_windows():
    caps = (4, 3, 2, 6, 2, 5)
    words = legal_words(caps)
    target = 2100
    ell = 19
    assert target < len(words)
    cases = 0
    sample_terms = 0
    for h in (1, 2, 3, 4, 6, 8, 9, 12):
        for g in (h, 2 * h, 3 * h):
            joined = g * ell
            for residue in range(g):
                if gcd(residue * (target - residue), g) != 1:
                    continue
                sample = []
                for n in range(target // 8, 7 * target // 8):
                    if (n % g, n % ell) != (residue, 1):
                        continue
                    assert gcd(n * (target - n), joined) == 1
                    assert (n - residue) % h == 0
                    left, right = words[n], words[target - n]
                    full = (sum(left), sum(right))
                    trimmed = (sum(left[2:-1]), sum(right[2:-1]))
                    signed_weight = (17 * n + 5) % 11 - 5
                    sample.append((full, trimmed, signed_weight))
                if not sample:
                    continue
                targets = {sample[0][0], sample[-1][0], (1, 2), (h + 1, 2 * h + 2)}
                for label in targets:
                    for den, direction in ((1, (0, 0)), (11, (2, -3)), (13, (-1, 2))):
                        order = h * den
                        for use_trimmed in (False, True):
                            full_grid = [0] * order
                            projected = [0] * order
                            for full, trimmed, weight in sample:
                                colour_difference = tuple(
                                    (a - b) % h for a, b in zip(full, label)
                                )
                                # Only the residual phase is trimmed.
                                small = trimmed if use_trimmed else full
                                phase = h * sum(
                                    c * (a - b)
                                    for c, a, b in zip(direction, small, label)
                                )
                                for j, count in enumerate(
                                    grid_exponents(h, *colour_difference)
                                ):
                                    full_grid[(den * j + phase) % order] += count * weight
                                if colour_difference == (0, 0):
                                    projected[phase % order] += h**2 * weight
                                sample_terms += 1
                            difference = [a - b for a, b in zip(full_grid, projected)]
                            _, rest = divide_by_monic(difference, cyclotomic(order))
                            assert not any(rest)
                            cases += 1
    return len(words), cases, sample_terms


def check_linear_stages():
    kappa = Fraction(6, 10**10)
    lock_fraction = Fraction(1, 10**11)
    zeta = Fraction(1, 10**13)
    checked_lags = 0
    for depth in (2**49, 2**56, 10**20, 2**100):
        desired = int(zeta * depth)
        g = 1 << (desired.bit_length() - 1)
        low = int(kappa * depth / 4)
        high = int(kappa * depth / 2)
        assert int(lock_fraction * depth) < low
        first_quotient = (low + 2 + g - 1) // g
        end_quotient = (high + 2) // g
        size = end_quotient - first_quotient
        assert size >= 8
        assert size * g >= (high - low) * Fraction(1, 2)
        for y in (
            Fraction(1, 800 * size),
            Fraction(1, 13 * size),
            Fraction(1, 7 * size),
            Fraction(1, 13),
            Fraction(1, 5),
            Fraction(1, 2),
        ):
            lag = min(size // 2, max(1, int(Fraction(1, 4) / y)))
            lag_distance = min((lag * y) % 1, 1 - (lag * y) % 1)
            assert lag_distance >= min(size * y, 1) / 8
            drivers = 0
            for quotient in range(first_quotient, end_quotient):
                phase = (quotient * y) % 1
                drivers += min(phase, 1 - phase) >= lag_distance / 2
            assert 4 * drivers >= size
            checked_lags += 1

    size_exponent = Fraction(1, 10)
    radius_after_multiplying_by_g = size_exponent / 2 - Fraction(1, 2)
    projected_error_exponent = Fraction(5, 2) * size_exponent - Fraction(1, 2)
    unprojected_error_exponent = 2 + projected_error_exponent
    assert radius_after_multiplying_by_g == -Fraction(9, 20)
    assert projected_error_exponent == -Fraction(1, 4)
    assert unprojected_error_exponent == Fraction(7, 4)
    return checked_lags, projected_error_exponent, unprojected_error_exponent


def main():
    grids, character_terms = check_frequency_grid()
    words, translated, terms = replay_translated_windows()
    stages, projected, unprojected = check_linear_stages()
    print(f"exact finite-grid checks: {grids}; character terms: {character_terms}")
    print(f"legal words: {words}; signed translated-window identities: {translated}; terms: {terms}")
    print(f"linear-stage quotient lag checks: {stages}")
    print(f"linear-stage restoration exponents: projected {projected}, unprojected {unprojected}")


if __name__ == "__main__":
    main()
