"""Finite exact checks of coprime-grid counts and the three-stage exponent budget."""

from fractions import Fraction
from itertools import combinations, product
from math import ceil, floor, prod


def log_union_as_ratio(intervals):
    merged = []
    for left, right in sorted(intervals):
        if merged and left <= merged[-1][1]:
            merged[-1] = (merged[-1][0], max(right, merged[-1][1]))
        else:
            merged.append((left, right))
    return prod(Fraction(right, left) for left, right in merged)


def check_exponent_budget():
    schedules = hard_schedules = 0
    for p, q in ((2, 3), (2, 5), (4, 9), (10, 11)):
        for length in range(1, 19):
            scale = p**length
            for start in range(length + 1):
                for stop in range(start, length + 1):
                    early_length = Fraction(1, p**start)
                    P, Q = p**stop, q**start
                    larger_width = Fraction(1, min(scale, q**stop))
                    smaller_width = Fraction(1, max(scale, q**stop))
                    second_term = smaller_width * larger_width * P * Q * early_length
                    assert second_term == Fraction(1, scale) * Fraction(p, q) ** (stop - start)
                    assert smaller_width + second_term <= Fraction(2, scale)

                    union_ratio = log_union_as_ratio(((1, p**start), (Q, q**stop), (P, scale)))
                    if union_ratio < scale:
                        deficit_ratio = Fraction(scale) / union_ratio
                        assert Fraction(min(scale, q**stop), max(P, Q)) >= deficit_ratio
                        assert Fraction(q, p) ** start >= deficit_ratio
                        assert q ** (stop - start) >= deficit_ratio
                        assert p ** (length - stop) >= deficit_ratio
                        hard_schedules += 1
                    schedules += 1
    return schedules, hard_schedules


def direct_pairs(P, Q, left, right, first_shift, second_shift, tolerance):
    pairs = set()
    for A in range(ceil(P * (left - first_shift)), floor(P * (right - first_shift)) + 1):
        center = first_shift + Fraction(A, P)
        first = ceil(Q * (center - second_shift - tolerance))
        last = floor(Q * (center - second_shift + tolerance))
        pairs.update((A, B) for B in range(first, last + 1))
    return pairs


def crt_residues(P, Q, first_shift, second_shift, tolerance):
    displacement = P * Q * (second_shift - first_shift)
    radius = P * Q * tolerance
    inverse = pow(Q, -1, P)
    return sorted(
        (residue * inverse % P, residue)
        for residue in range(ceil(displacement - radius), floor(displacement + radius) + 1)
    )


def prime_divisors(value):
    divisors = []
    trial = 2
    while trial * trial <= value:
        if value % trial == 0:
            divisors.append(trial)
            while value % trial == 0:
                value //= trial
        trial += 1
    if value > 1:
        divisors.append(value)
    return divisors


def padic_value(value, prime):
    scale = 1
    while value % prime == 0:
        value //= prime
        scale *= prime
    return Fraction(1, scale)


def check_shifted_grids():
    # Deliberately use shifts unrelated to either denominator.
    first_shift, second_shift = Fraction(1, 37), Fraction(4, 53)
    for p, q, length, start, stop in (
        (2, 3, 32, 13, 20),
        (3, 5, 24, 11, 16),
        (4, 9, 22, 9, 14),
    ):
        P, Q = p**stop, q**start
        tolerance = Fraction(1, min(p**length, q**stop))
        window = Fraction(1, p**start)
        assert 2 * tolerance * max(P, Q) < 1

        residues = crt_residues(P, Q, first_shift, second_shift, tolerance)
        assert len({center for center, _ in residues}) == len(residues)
        best = (0, 0)
        right_index = 0
        for left_index, (first_A, _) in enumerate(residues):
            while right_index < len(residues) and residues[right_index][0] - first_A <= P * window:
                right_index += 1
            if right_index - left_index > best[1] - best[0]:
                best = left_index, right_index

        selected = residues[slice(*best)]
        left = first_shift + Fraction(selected[0][0], P)
        direct = direct_pairs(P, Q, left, left + window, first_shift, second_shift, tolerance)
        congruence = {(A, (A * Q - residue) // P) for A, residue in selected}
        assert direct == congruence

        wider_right = min(first_shift + 1 - Fraction(1, P), left + 64 * window)
        wider_left = max(first_shift, wider_right - 64 * window)
        wider = direct_pairs(P, Q, wider_left, wider_right, first_shift, second_shift, tolerance)
        wider_congruence = {
            (A, (A * Q - residue) // P)
            for A, residue in residues
            if wider_left <= first_shift + Fraction(A, P) <= wider_right
        }
        assert wider == wider_congruence and len(wider) > 1
        for (first_A, first_B), (second_A, second_B) in combinations(sorted(wider), 2):
            X, Y = Q * (second_A - first_A), P * (second_B - first_B)
            assert X and Y and X != Y
            product_bound = (
                abs(X - Y)
                * abs(X)
                * prod(padic_value(X, prime) for prime in prime_divisors(q))
                * prod(padic_value(Y, prime) for prime in prime_divisors(p))
            )
            assert product_bound <= 2 * P * Q * tolerance * (wider_right - wider_left)
        print(
            f"Bases {p},{q}: {len(residues)} full-period near pairs, "
            f"{len(direct)} in the maximizing short window, {len(wider)} in the wider check"
        )


def check_stage_witnesses():
    for p, q in ((2, 3), (3, 5), (4, 9), (10, 11)):
        values = [2 * (p**index + q**index) for index in range(30)]
        for index, (current, following) in enumerate(zip(values, values[1:])):
            assert q * current - following == 2 * (q - p) * p**index
            assert p * current - following == -2 * (q - p) * q**index


if __name__ == "__main__":
    checked, hard = check_exponent_budget()
    print(f"Exact schedules checked: {checked:,}, including {hard:,} with logarithmic union below one")
    check_shifted_grids()
    check_stage_witnesses()
    print("Both mode identities checked in each base pair")
