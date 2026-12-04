"""Exact replays for the phase cutoff and two physical residues in v0.84."""

from fractions import Fraction
from itertools import product
from math import ceil, floor, gcd


def dot(left, right):
    return sum(x * y for x, y in zip(left, right))


def period_distance(number, period):
    residue = number % period
    return min(residue, period - residue)


def projection_components(caps, radius):
    """Enumerate every lift intersecting the retained tube on one period."""
    common = gcd(*caps)
    period = Fraction(1, common)
    norm_squared = dot(caps, caps)
    components = {}
    for first in range(caps[0] // common + 1):
        # If |caps[i]*t-k[i]| <= radius and |caps[0]*t-k[0]| <=
        # radius, this interval contains every possible i-th label.
        remaining = []
        for cap in caps[1:]:
            ratio = Fraction(cap, caps[0])
            low = max(0, ceil(first * ratio - radius * (1 + ratio)))
            high = min(cap // common, floor(first * ratio + radius * (1 + ratio)))
            remaining.append(range(low, high + 1))
        for tail in product(*remaining):
            label = (first, *tail)
            center = Fraction(dot(caps, label), norm_squared)
            projection = tuple(k - center * cap for k, cap in zip(label, caps))
            projected_norm = dot(projection, projection)
            if projected_norm > radius**2:
                continue
            half_width_squared = (radius**2 - projected_norm) / norm_squared
            component = (center % period, half_width_squared)
            old = components.setdefault(projection, component)
            assert old == component
    return period, components


def test_interval_formula():
    cap_vectors = [(4, 6, 10), (9, 12, 13), (15, 18, 20), (16, 20, 21),
                   (8, 10, 12, 14), (27, 36, 30, 28)]
    tests = 0
    for caps, radius in product(cap_vectors, map(Fraction, ('1/6', '1/3', '5/12'))):
        period, components = projection_components(caps, radius)
        intervals = list(components.values())
        for index, (left, width_left) in enumerate(intervals):
            for right, width_right in intervals[index + 1:]:
                distance_squared = period_distance(right - left, period)**2
                excess = distance_squared - width_left - width_right
                assert excess >= 0 and excess**2 >= 4 * width_left * width_right
        phases = {period * Fraction(index, 401) for index in range(401)}
        phases.update(center for center, _ in intervals)
        for phase in phases:
            deviations = [cap * phase - floor(cap * phase + Fraction(1, 2))
                          for cap in caps]
            membership = sum(period_distance(phase - center, period)**2 <= width
                             for center, width in intervals)
            assert membership == int(dot(deviations, deviations) <= radius**2)
            tests += 1
    print(f'projection tube: {tests} exact memberships for 18 tubes; all intervals disjoint')


def continuants(caps):
    p, q = [0], [1]
    p_prev, q_prev = 1, 0
    for cap in caps:
        p_prev, p_next = p[-1], cap * p[-1] + p_prev
        q_prev, q_next = q[-1], cap * q[-1] + q_prev
        p.append(p_next)
        q.append(q_next)
    return p, q


def greedy(number, caps, q):
    digits = [0] * len(caps)
    for index in range(len(caps) - 1, -1, -1):
        digits[index], number = divmod(number, q[index])
    assert number == 0 and digits[0] < caps[0]
    for index in range(1, len(caps)):
        assert digits[index] <= caps[index]
        assert digits[index] < caps[index] or digits[index - 1] == 0
    return digits


def test_two_residues():
    examples = [(4, 6, 8, 4), (4, 8, 4, 6), (6, 12, 18, 6),
                (6, 18, 6, 12), (5, 6, 7, 5), (7, 6, 5, 6)]
    tested = even_targets = label_count = 0
    for caps in examples:
        depth = len(caps)
        p, q = continuants(caps + caps + caps)
        modulus = min(caps)
        common = gcd(*caps)
        target = q[depth] - 1
        even_targets += target % 2 == 0
        rows = []
        for n in range(target + 1):
            digits = greedy(n, caps, q)
            # Two adjacent convergents bound the true angle of the chosen periodic tail.
            floors = [(n + 1) * p[index] // q[index] for index in (depth + 3, depth + 4)]
            assert floors[0] == floors[1] == dot(digits, p)
            rows.append((digits, floors[0]))

        for lock in (1, 2, 3):
            sheets = {}
            colours = {}
            for n, (left, left_floor) in enumerate(rows):
                right, right_floor = rows[target - n]
                low_pair = (tuple(left[:lock]), tuple(right[:lock]))
                floor_sum = left_floor + right_floor
                assert sheets.setdefault(low_pair, floor_sum) == floor_sum
                physical = (n % modulus, left_floor % modulus)
                left_fiber = (n - dot(left[:lock], q), left_floor - dot(left[:lock], p))
                right_fiber = (target - n - dot(right[:lock], q),
                               right_floor - dot(right[:lock], p))
                determinant = q[lock] * p[lock - 1] - q[lock - 1] * p[lock]
                assert abs(determinant) == 1
                predicted = []
                for n_tail, f_tail in (left_fiber, right_fiber):
                    first = determinant * (p[lock - 1] * n_tail - q[lock - 1] * f_tail)
                    second = determinant * (q[lock] * f_tail - p[lock] * n_tail)
                    predicted.append(first + second)
                assert predicted[0] % common == sum(left[lock:]) % common
                assert predicted[1] % common == sum(right[lock:]) % common
                colour = (sum(left) % common, sum(right) % common)
                assert colours.setdefault((low_pair, physical), colour) == colour
                tested += 1
            label_count += len(colours)
    assert even_targets > 0
    print(f'two physical residues: {tested} unlocked pairs, {label_count} colour fibres, '
          f'{even_targets} even complete targets')


def cross(first, second):
    return (first[1] * second[2] - first[2] * second[1],
            first[2] * second[0] - first[0] * second[2],
            first[0] * second[1] - first[1] * second[0])


def test_three_cap_family():
    dual_cases = phase_cases = 0
    for r in (2, 3, 5, 8, 13, 21, 34):
        caps = (r**2, r**2 + r, r**2 + r + 1)
        first, second = (-r - 1, r, 0), (-r, -1, r)
        assert cross(first, second) == caps and gcd(*caps) == 1
        assert (dot(first, first), dot(first, second), dot(second, second)) == (
            2 * r**2 + 2 * r + 1, r**2, 2 * r**2 + 1)
        _, components = projection_components(caps, Fraction(5, 12))
        minimum = min(dot(vector, vector) for vector in components if any(vector))
        assert minimum == Fraction(2 * r**2 + 1, dot(caps, caps))
        initial_caps = caps * 6
        _, q = continuants(initial_caps)
        assert q[-1] % 2 == 1
        dual_cases += 1

        first_lift, second_lift = (r - 1, r, r), (-r, -r - 1, -r - 1)
        assert (dot(first, first_lift), dot(second, first_lift)) == (1, 0)
        assert (dot(first, second_lift), dot(second, second_lift)) == (0, 1)
        # When cap type counts agree, the conditional phase moves at these rational rates.
        weights = (1, 1, 1)
        denominator = dot(weights, caps)
        speed_first = Fraction(dot(first_lift, weights), denominator)
        speed_second = Fraction(dot(second_lift, weights), denominator)
        speed_slow = speed_first + speed_second
        assert speed_slow == Fraction(-3, 3 * r**2 + 2 * r + 1)
        assert speed_first == Fraction(3 * r - 1, 3 * r**2 + 2 * r + 1)
        for left, right in product(range(11), range(13)):
            start = (Fraction(2, 7), -Fraction(5, 9))
            destination = (Fraction(left, 11), Fraction(right, 13))
            delta_slow = (sum(start) - sum(destination)) % 1
            slow_steps = round(delta_slow / -speed_slow)
            delta_fast = (destination[0] - start[0] - slow_steps * speed_first) % 1
            fast_steps = round(delta_fast / speed_first)
            steps = slow_steps + fast_steps
            assert 0 <= steps <= 3 * r**2
            assert period_distance(start[0] + steps * speed_first - destination[0], 1) <= Fraction(3, r)
            assert period_distance(start[1] + steps * speed_second - destination[1], 1) <= Fraction(3, r)
            phase_cases += 1
    print(f'three-cap family: {dual_cases} exact shortest-vector checks and '
          f'{phase_cases} rational two-phase sweep checks')


if __name__ == '__main__':
    test_interval_formula()
    test_two_residues()
    test_three_cap_family()
