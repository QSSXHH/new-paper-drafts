"""Exact checks for the fixed-angle metric-centres proof."""

from collections import Counter
from fractions import Fraction
from math import gcd, lcm


def check_density_budgets():
    top_limit = Fraction(5, 12)
    configurations = 0
    linked_points = 0
    assert 3 * Fraction(389, 676) ** 2 < 1
    assert Fraction(85, 312) > Fraction(27, 100)

    for diophantine_type in (
        Fraction(1),
        Fraction(201, 200),
        Fraction(51, 50),
        Fraction(26, 25),
    ):
        assert 1 - 1 / diophantine_type**2 <= Fraction(51, 676)
        classical_limit = 1 / (3 * diophantine_type)
        for beta in (
            classical_limit,
            Fraction(3, 8),
            Fraction(2, 5),
            top_limit - Fraction(1, 10**6),
            top_limit - Fraction(1, 10**12),
        ):
            top = (top_limit + beta) / 2
            gap = top_limit - top
            height_inflation = gap / 10_000
            zero_slack = gap / 10_000
            endpoint_smoothing = height_inflation / 100
            bin_mesh = zero_slack / 100
            low_denominator = (1 / diophantine_type - beta) / 2 - gap / 20
            first_count_slack = gap / 40
            assert low_denominator > Fraction(27, 100)
            assert 2 * low_denominator < 1 / diophantine_type - beta - first_count_slack
            assert 0 <= 1 - 1 / diophantine_type < 1

            for index in range(81):
                height = low_denominator + (top - low_denominator) * index / 80
                inflated_height = height + height_inflation
                density_denominator = 1 - 2 * inflated_height
                joint_budget = top - height + 4 * zero_slack
                assert joint_budget / (2 * density_denominator) < Fraction(1, 5)
                assert low_denominator > joint_budget
                assert height > joint_budget

                smaller_real_parts = max(
                    Fraction(3, 4) + 3 * inflated_height / 5,
                    Fraction(4, 5) + 3 * inflated_height / 7,
                    Fraction(11, 20) + inflated_height,
                )
                assert smaller_real_parts - height / 2 + 2 * endpoint_smoothing < 1 - top / 2
                assert 1 - height < 1 - top / 2

                family_cap = joint_budget * (2 * height + height_inflation) / density_denominator
                for step in range(61):
                    conductor_drop = joint_budget * step / 60
                    real_deficit = (joint_budget - conductor_drop) / (2 * density_denominator)
                    family_exponent = conductor_drop + 2 * real_deficit * (
                        2 * height + height_inflation - 2 * conductor_drop
                    )
                    assert family_exponent <= family_cap
                    linked_points += 1

                assert family_cap + 4 * bin_mesh + height + beta < 1 - Fraction(1, 100)
                discrepancy_exponent = (
                    family_cap + 4 * bin_mesh + height / diophantine_type + beta
                    - 1 / diophantine_type**2 + first_count_slack / diophantine_type
                )
                assert discrepancy_exponent < -Fraction(1, 100)
                configurations += 1

    print(f"Exact finite-type and density budgets: {configurations}")
    print(f"Exact conductor-deficit points: {linked_points}")


def check_numerator_grids():
    configurations = 0
    for q in range(1, 21):
        for other_q in range(1, 21):
            grid = lcm(q, other_q)
            differences = Counter(
                (a * (grid // q) - other_a * (grid // other_q)) % grid
                for a in range(q)
                for other_a in range(other_q)
            )
            assert len(differences) == grid
            assert set(differences.values()) == {gcd(q, other_q)}
            for modulus in (1, 2, 6, 12):
                common_modulus = lcm(modulus, q, other_q)
                assert common_modulus % q == common_modulus % other_q == 0
                assert grid <= common_modulus <= modulus * grid
                configurations += 1

    print(f"Exact denominator-centre grids: {configurations}")


def circle_segments(start, length):
    start %= 1
    end = start + length
    if end <= 1:
        return [(start, end)]
    else:
        return [(start, Fraction(1)), (Fraction(0), end - 1)]


def circle_intersection(left, right):
    result = []
    for a, b in left:
        for c, d in right:
            start, end = max(a, c), min(b, d)
            if start < end:
                result.append((start, end))
    return result


def check_conditional_centre_identity():
    first_start, first_length = Fraction(1, 10), Fraction(3, 10)
    second_start, second_length = Fraction(5, 7), Fraction(2, 7)
    first = circle_segments(first_start, first_length)
    primes = (3, 5, 7, 11, 13, 17, 19, 23, 29)
    configurations = 0
    for theta in (Fraction(3, 11), Fraction(8, 21), Fraction(12, 29)):
        for target in range(8, 44, 2):
            pairs = [(p, target - p) for p in primes if target - p in primes]
            weights = {(p, other_p): (p + 1) * (other_p + 1) for p, other_p in pairs}
            weight_sum = sum(weights.values())
            for centre_sum in (Fraction(0), Fraction(2, 9), Fraction(17, 19)):
                target_phase = (target + 2) * theta - centre_sum
                reflected = circle_segments(target_phase - second_start - second_length, second_length)
                intersection = circle_intersection(first, reflected)
                overlap = sum((end - start for start, end in intersection), Fraction(0))

                breakpoints = {Fraction(0), Fraction(1)}
                for p, _ in pairs:
                    for start, end in intersection:
                        breakpoints.add(((p + 1) * theta - start) % 1)
                        breakpoints.add(((p + 1) * theta - end) % 1)

                first_moment = Fraction(0)
                second_moment = Fraction(0)
                ordered = sorted(breakpoints)
                for left, right in zip(ordered, ordered[1:]):
                    first_centre = (left + right) / 2
                    second_centre = centre_sum - first_centre
                    direct = 0
                    combined = 0
                    for p, other_p in pairs:
                        a = ((p + 1) * theta - first_centre) % 1
                        b = ((other_p + 1) * theta - second_centre) % 1
                        first_ok = ((a - first_start) % 1) < first_length
                        second_ok = ((b - second_start) % 1) < second_length
                        weight = weights[p, other_p]
                        direct += weight * (first_ok and second_ok)
                        combined += weight * any(c < a < d for c, d in intersection)
                    assert direct == combined
                    first_moment += direct * (right - left)
                    second_moment += direct**2 * (right - left)

                assert first_moment == overlap * weight_sum
                expected_second = Fraction(0)
                for p, other_p in pairs:
                    for q, other_q in pairs:
                        phase_difference = (q - p) * theta
                        shifted = [
                            segment
                            for start, end in intersection
                            for segment in circle_segments(start - phase_difference, end - start)
                        ]
                        overlap_twice = sum(
                            (end - start for start, end in circle_intersection(intersection, shifted)),
                            Fraction(0),
                        )
                        expected_second += weights[p, other_p] * weights[q, other_q] * overlap_twice
                assert second_moment == expected_second
                configurations += 1

    print(f"Exact conditional centre integrals: {configurations}")


if __name__ == "__main__":
    check_density_budgets()
    check_numerator_grids()
    check_conditional_centre_identity()
