"""Exact continuation-basis checks for eventually periodic colour windows."""

from dataclasses import dataclass
from functools import cache, cmp_to_key
from itertools import product
from math import gcd, lcm

from check_prefix_colour_boundary import (
    Affine, Interval, ONE, ZERO, QuadraticAlpha, add, convergents, digits,
    knots, overlap, sign, subtract,
)


def scale(pair: Affine, multiplier: int) -> Affine:
    return pair[0] * multiplier, pair[1] * multiplier


@cache
def periodic_alpha(prefix: tuple[int, ...], period: tuple[int, ...]) -> QuadraticAlpha:
    a, b, c, d = 1, 0, 0, 1
    for cap in period:
        a, b, c, d = a * cap + b, a, c * cap + d, c
    discriminant = (a - d)**2 + 4 * b * c
    numerators, denominators = convergents(prefix)
    previous_numerator = numerators[-2] if prefix else 1
    previous_denominator = denominators[-2] if prefix else 0
    nr = numerators[-1] * (a - d) + 2 * c * previous_numerator
    ns = numerators[-1]
    dr = denominators[-1] * (a - d) + 2 * c * previous_denominator
    ds = denominators[-1]
    rational = nr * dr - ns * ds * discriminant
    radical = ns * dr - nr * ds
    denominator = dr**2 - ds**2 * discriminant
    common = sign(denominator) * gcd(rational, radical, denominator)
    return QuadraticAlpha(rational // common, radical // common, denominator // common, discriminant)


@dataclass(frozen=True)
class System:
    prefix: tuple[int, ...]
    period: tuple[int, ...]

    @property
    def alpha(self) -> QuadraticAlpha:
        return periodic_alpha(self.prefix, self.period)

    def phase(self, index: int) -> int:
        return (index - len(self.prefix) - 1) % len(self.period)

    def cap(self, index: int) -> int:
        return self.prefix[index - 1] if index <= len(self.prefix) else self.period[self.phase(index)]

    def caps(self, depth: int) -> tuple[int, ...]:
        return tuple(self.cap(index) for index in range(1, depth + 1))

    @cache
    def convergents(self, depth: int) -> tuple[list[int], list[int]]:
        return convergents(self.caps(depth))

    @cache
    def reverse_ratio(self, phase: int) -> QuadraticAlpha:
        reversed_period = tuple(self.period[(phase - offset) % len(self.period)]
                                for offset in range(len(self.period)))
        return periodic_alpha((), reversed_period)


def true_master_arcs(system: System, modulus: int) -> tuple[int, list[tuple[Affine, Affine, int]]]:
    depth = len(system.prefix)
    alpha = system.alpha
    numerators, denominators = system.convergents(depth)
    q, p = denominators[depth], numerators[depth]
    previous_q, previous_p = denominators[depth - 1], numerators[depth - 1]
    determinant = previous_q * p - q * previous_p
    linear = determinant * (p - previous_p) % modulus
    sheet_slope = determinant * (previous_q - q) % modulus
    error = (-p, q)
    previous_error = (-previous_p, previous_q)
    orientation = (-1)**depth
    partition = []
    for low in range(q):
        word = digits(low, denominators, system.prefix)
        correction = sum(value * (1 - linear * denominators[index] - sheet_slope * numerators[index])
                         for index, value in enumerate(word))
        terminal = int(word[-1] != 0)
        left = (0, low + 1)
        if orientation > 0:
            left = subtract(left, error)
        else:
            left = subtract(subtract(left, previous_error), scale(error, terminal))
        width = add(scale(previous_error, -orientation), scale(error, (1 - terminal) * orientation))
        left = alpha.wrap(left, 1)
        right = add(left, width)
        arcs = [(left, right)]
        if alpha.compare(right, ONE) > 0:
            arcs = [(left, ONE), (ZERO, subtract(right, ONE))]
        for sheet in range(modulus):
            offset = (sheet, 0)
            colour = (correction + sheet_slope * sheet) % modulus
            partition.extend((add(start, offset), add(stop, offset), colour) for start, stop in arcs)
    key = cmp_to_key(alpha.compare)
    partition.sort(key=lambda item: key(item[0]))
    previous = ZERO
    for start, stop, _ in partition:
        assert start == previous and alpha.compare(start, stop) < 0
        assert start[1] <= 0 and stop[1] <= 0
        previous = stop
    assert previous == (modulus, 0)
    return linear, partition


def colour_union(partition: list[tuple[Affine, Affine, int]], residue: int, modulus: int) -> list[Interval]:
    result = []
    for start, stop, colour in partition:
        if colour % modulus != residue:
            continue
        if result and result[-1][1] == start:
            result[-1] = result[-1][0], stop
        else:
            result.append((start, stop))
    return result


def circular_ends(alpha: QuadraticAlpha, intervals: list[Interval], modulus: int) -> tuple[set[Affine], set[Affine]]:
    starts = {alpha.wrap(start, modulus) for start, _ in intervals}
    stops = {alpha.wrap(stop, modulus) for _, stop in intervals}
    return starts - stops, stops - starts


@dataclass(frozen=True)
class ThinSide:
    endpoint: Affine
    direction: int
    radius: Affine
    contacts: tuple[Affine, ...]
    adjacent_to_zero_interval: bool


def thin_sides(alpha: QuadraticAlpha, first: list[Interval], second: list[Interval], modulus: int
               ) -> tuple[list[ThinSide], Affine | None]:
    targets = knots(alpha, first, second, modulus)
    values = [overlap(alpha, first, second, target, modulus) for target in targets]
    key = cmp_to_key(alpha.compare)
    minimum = min((value for value in values if value != ZERO), key=key, default=None)
    first_ends = circular_ends(alpha, first, modulus)
    second_ends = circular_ends(alpha, second, modulus)
    sides = []
    for index, endpoint in enumerate(targets):
        if values[index] != ZERO:
            continue
        for direction, end_type in ((1, 0), (-1, 1)):
            following = (index + direction) % len(targets)
            if values[following] == ZERO:
                continue
            gap = alpha.wrap(scale(subtract(targets[following], endpoint), direction), modulus)
            contacts = tuple(sorted(
                start for start in first_ends[end_type]
                if alpha.wrap(subtract(endpoint, start), modulus) in second_ends[end_type]
            ))
            assert contacts and scale(gap, len(contacts)) == values[following]
            assert all(start[1] <= 0 and endpoint[1] - start[1] <= 0 for start in contacts)
            zero_interval = values[(index - direction) % len(targets)] == ZERO
            sides.append(ThinSide(endpoint, direction, gap, contacts, zero_interval))
    return sides, minimum


@dataclass(frozen=True)
class Vector:
    first: int
    second: int
    denominator: int
    numerator: int

    @property
    def error(self) -> Affine:
        return -self.numerator, self.denominator


def small_vectors(system: System, index: int, numerators: list[int], denominators: list[int],
                  modulus: int, threshold: int) -> list[Vector]:
    q, p = denominators[index], numerators[index]
    previous_q, previous_p = denominators[index - 1], numerators[index - 1]
    bound = max(system.prefix + system.period) + 3 + modulus * threshold
    result = []
    for first, second in product(range(-bound, bound + 1), repeat=2):
        denominator = first * q + second * previous_q
        if abs(denominator) > (max(system.prefix + system.period) + 2) * q:
            continue
        numerator = first * p + second * previous_p
        error = scale((-numerator, denominator), q)
        if system.alpha.compare(error, (-modulus * threshold, 0)) < 0:
            continue
        if system.alpha.compare(error, (modulus * threshold, 0)) <= 0:
            result.append(Vector(first, second, denominator, numerator))
    return result


def scan_geometry(system: System, digit_moduli: tuple[int, int], arithmetic_modulus: int,
                  limit: int, lower: int = 50, threshold: int = 4) -> set[tuple[int, int, int]]:
    tail_gcd = gcd(*system.period)
    first_d, second_d = (gcd(modulus, tail_gcd) for modulus in digit_moduli)
    modulus = lcm(first_d, second_d)
    alpha = system.alpha
    linear, partition = true_master_arcs(system, modulus)
    depth = len(system.prefix) + 1
    while system.convergents(depth)[1][-1] <= limit:
        depth += 1
    numerators, denominators = system.convergents(depth)
    caps = system.caps(depth)
    sums = [sum(digits(number, denominators, caps)) for number in range(limit + 1)]
    targets = {target: alpha.wrap((0, target + 2), modulus) for target in range(lower, limit + 1, 2)}
    vectors = {index: small_vectors(system, index, numerators, denominators, modulus, threshold)
               for index in range(2, depth) if denominators[index + 1] > lower}
    thin_count = empty_count = nonisolated_count = 0
    digit_forms = set()
    for target_residue in range(0, arithmetic_modulus, 2):
        for arithmetic_residue in range(arithmetic_modulus):
            second_residue = target_residue - arithmetic_residue
            if gcd(arithmetic_residue, arithmetic_modulus) != 1 or gcd(second_residue, arithmetic_modulus) != 1:
                continue
            for first_class, second_class in product(range(first_d), range(second_d)):
                first = colour_union(partition, (first_class - linear * arithmetic_residue) % first_d, first_d)
                second = colour_union(partition, (second_class - linear * second_residue) % second_d, second_d)
                sides, minimum = thin_sides(alpha, first, second, modulus)
                if minimum is None:
                    assert not sides
                    continue

                def in_range(target: int) -> bool:
                    return (lower <= target <= limit and target % arithmetic_modulus == target_residue
                            and alpha.compare(scale(minimum, target), (threshold * modulus, 0)) > 0)

                predicted = {}
                for side in sides:
                    constant, code = side.endpoint
                    for index, rows in vectors.items():
                        for row in rows:
                            target = row.denominator + code - 2
                            if not denominators[index] <= target < denominators[index + 1] or not in_range(target):
                                continue
                            error = scale(row.error, side.direction)
                            if row.numerator % modulus != constant % modulus or alpha.compare(error, ZERO) <= 0:
                                continue
                            if alpha.compare(error, side.radius) >= 0:
                                continue
                            width = scale(error, len(side.contacts))
                            if alpha.compare(scale(width, target), (threshold * modulus, 0)) <= 0:
                                assert target not in predicted
                                predicted[target] = index, row, side, width

                actual = {}
                for target, rotation in targets.items():
                    if not in_range(target):
                        continue
                    width = overlap(alpha, first, second, rotation, modulus)
                    if width != ZERO and alpha.compare(scale(width, target), (threshold * modulus, 0)) <= 0:
                        actual[target] = width
                assert {target: row[3] for target, row in predicted.items()} == actual

                for target, (index, row, side, _) in predicted.items():
                    thin_count += 1
                    nonisolated_count += side.adjacent_to_zero_interval
                    expected_lifts = {}
                    for number in range(arithmetic_residue, target, arithmetic_modulus):
                        if (sums[number] % first_d, sums[target - number] % second_d) == (first_class, second_class):
                            expected_lifts[number] = tuple(sums[leg] % modulus_i for leg, modulus_i in
                                                           zip((number, target - number), digit_moduli))
                    actual_lifts = {}
                    for sheet, coefficient in side.contacts:
                        for leg in vectors[index]:
                            number = leg.denominator + coefficient - 1
                            if not 1 <= number < target or number % arithmetic_modulus != arithmetic_residue:
                                continue
                            if leg.numerator % modulus != sheet % modulus:
                                continue
                            error = scale(leg.error, side.direction)
                            if not (alpha.compare(ZERO, error) < 0 and
                                    alpha.compare(error, scale(row.error, side.direction)) < 0):
                                continue
                            assert number not in actual_lifts
                            actual_lifts[number] = tuple(sum(digits(value, denominators, caps)) % modulus_i
                                                         for value, modulus_i in zip((number, target - number), digit_moduli))
                            digit_forms.add((leg.first, leg.second, coefficient - 1))
                            digit_forms.add((row.first - leg.first, row.second - leg.second,
                                             side.endpoint[1] - coefficient - 1))
                    assert expected_lifts == actual_lifts
                    empty_count += not actual_lifts
    assert 0 < empty_count < thin_count and digit_forms
    print(f"{system.prefix}+overline{system.period}, digits {digit_moduli}, arithmetic D={arithmetic_modulus}: "
          f"{thin_count} thin unit-sector matches, {empty_count} empty, {nonisolated_count} at zero intervals")
    return digit_forms


def floor(alpha: QuadraticAlpha, value: Affine) -> int:
    return value[0] - alpha.wrap(value, 1)[0]


@cache
def stable_cutoff(system: System, coefficient_bound: int, constant: int) -> int:
    fractions = []
    for phase in range(len(system.period)):
        ratio = system.reverse_ratio(phase)
        for multiplier in range(1, coefficient_bound + 1):
            part = ratio.wrap((0, multiplier), 1)
            fractions.append((ratio, part))
            fractions.append((ratio, subtract(ONE, part)))
    index = len(system.prefix) + 3
    while True:
        shared = index - len(system.prefix)
        fibonacci, following = 0, 1
        for _ in range(shared + 1):
            fibonacci, following = following, fibonacci + following
        q = system.convergents(index)[1][-1]
        uncertainty = coefficient_bound * q + abs(constant) * fibonacci**2
        denominator = q * fibonacci**2
        if q > abs(constant) and all(ratio.compare(scale(part, denominator), (uncertainty, 0)) > 0
                                     for ratio, part in fractions):
            return index
        index += 1


DigitState = tuple[int, int, int, int]


@dataclass(frozen=True)
class DigitCycle:
    top_offset: int
    cutoff: int
    history: tuple[DigitState, ...]
    cycle_start: int

    @property
    def cycle_length(self) -> int:
        return len(self.history) - self.cycle_start

    def residue(self, system: System, index: int, constant: int, modulus: int) -> int:
        steps = index + self.top_offset - self.cutoff + 1
        assert steps >= 0
        if steps >= len(self.history):
            steps = self.cycle_start + (steps - self.cycle_start) % self.cycle_length
        first, second, phase, residue = self.history[steps]
        assert phase == system.phase(self.cutoff - 1)
        low_depth = self.cutoff - 1
        denominators = system.convergents(low_depth)[1]
        low = first * denominators[low_depth] + second * denominators[low_depth - 1] + constant
        full_denominators = system.convergents(low_depth + 1)[1]
        return (residue + sum(digits(low, full_denominators, system.caps(low_depth + 1)))) % modulus


def build_digit_cycle(system: System, phase: int, form: tuple[int, int, int], modulus: int
                     ) -> DigitCycle | None:
    first, second, constant = form
    ratio = system.reverse_ratio(phase)
    direction = ratio.compare((first, second), ZERO)
    if direction < 0 or (direction == 0 and constant < 0):
        return None
    reference = len(system.prefix) + 1 + phase
    top_offset = 0
    lower, upper = ONE, (system.cap(reference + 1), 1)
    while (comparison := ratio.compare(upper, (first, second))) < 0 or (comparison == 0 and constant >= 0):
        top_offset += 1
        lower, upper = upper, add(scale(upper, system.cap(reference + top_offset + 1)), lower)
    for shift in range(1, top_offset + 1):
        first, second = second, first - system.cap(reference + shift) * second
    maximum_cap = max(system.prefix + system.period)
    coefficient_bound = max(abs(second), (1 + abs(constant)) * (maximum_cap + 2))
    cutoff = stable_cutoff(system, coefficient_bound, constant)
    state = first, second, (phase + top_offset) % len(system.period), 0
    seen = {}
    history = []
    while state not in seen:
        seen[state] = len(history)
        history.append(state)
        first, second, current_phase, residue = state
        assert abs(second) <= coefficient_bound
        if second:
            digit = first + floor(system.reverse_ratio(current_phase), (0, second))
        else:
            digit = first - (constant < 0)
        assert 0 <= digit <= system.period[(current_phase + 1) % len(system.period)]
        difference = first - digit
        state = (system.period[current_phase] * difference + second, difference,
                 (current_phase - 1) % len(system.period), (residue + digit) % modulus)
    return DigitCycle(top_offset, cutoff, tuple(history), seen[state])


def check_digit_cycles(system: System, moduli: tuple[int, int], forms: set[tuple[int, int, int]]) -> None:
    forms = forms | {(1, 0, -4), (1, 0, -3), (1, 0, -2), (0, 1, -1), (2, -3, -4),
                     (2, -1, 0), (1, 1, 3), (0, 0, 2), (1, -1, 0), (-1, 3, 2)}
    checks = 0
    for form, phase, modulus in product(sorted(forms), range(len(system.period)), moduli):
        cycle = build_digit_cycle(system, phase, form, modulus)
        if cycle is None:
            continue
        period = len(system.period)
        start = cycle.cutoff + 5
        start += (phase - system.phase(start)) % period
        # Include indices beyond the stored orbit and compare to direct greedy division.
        for offset in (0, 1, 3, cycle.cycle_length + 7, 2 * cycle.cycle_length + 7, 100):
            index = start + offset * period
            depth = index + cycle.top_offset + 1
            denominators = system.convergents(depth)[1]
            first, second, constant = form
            number = first * denominators[index] + second * denominators[index - 1] + constant
            expected = sum(digits(number, denominators, system.caps(depth))) % modulus
            assert cycle.residue(system, index, constant, modulus) == expected
            checks += 1
    print(f"  {checks} exact digit-orbit checks against greedy expansion")


def check_critical_value() -> None:
    system = System((3, 1), (2,))
    alpha = system.alpha
    numerators, denominators = system.convergents(30)
    linear, partition = true_master_arcs(system, 2)
    assert linear == 0
    zero, one = (colour_union(partition, residue, 2) for residue in (0, 1))
    for index in range(6, 31, 2):
        q, p = denominators[index], numerators[index]
        error = (-p, q)
        target = q - 4
        width = overlap(alpha, zero, one, alpha.wrap((0, target + 2), 2), 2)
        assert width == scale(error, 3)
        assert alpha.compare(scale(width, 4 * target), (18, -51)) < 0
        target = 2 * q - 4
        width = overlap(alpha, one, one, alpha.wrap((0, target + 2), 2), 2)
        assert width == scale(error, 6)
        assert alpha.compare(scale(width, target), (18, -51)) < 0
    print("The two three-arc critical thresholds are approached from below in exact arithmetic.")


def check_nonisolated_tracks() -> None:
    system = System((3,), (3, 6))
    alpha = system.alpha
    assert alpha.rational == 0 and 11 * alpha.radical**2 * alpha.radicand == alpha.denominator**2
    linear, partition = true_master_arcs(system, 3)
    assert linear == 1
    numerators, denominators = system.convergents(39)
    high_target = 4 * denominators[6] - 2
    low_caps = system.caps(7)
    low_sums = [sum(digits(number, denominators, low_caps)) for number in range(high_target + 1)]
    for index in (2, 6, 10, 14, 26, 38):
        q, p = denominators[index], numerators[index]
        assert q % 6 == 4 and p % 3 == 0
        error = (-p, q)
        for multiplier in (1, 4):
            target = multiplier * q - 2
            rotation = alpha.wrap((0, target + 2), 3)
            assert rotation == scale(error, multiplier)
            for residue in range(6):
                first = colour_union(partition, (1 - residue) % 3, 3)
                second = colour_union(partition, (1 - target + residue) % 3, 3)
                assert overlap(alpha, first, second, rotation, 3) == rotation
                sides, _ = thin_sides(alpha, first, second, 3)
                assert len(sides) == 2 and all(side.adjacent_to_zero_interval for side in sides)
            if index <= 6:
                candidates = [number for number in range(target + 1)
                              if low_sums[number] % 3 == low_sums[target - number] % 3 == 1]
                assert candidates == ([] if multiplier == 1 else [2 * q - 1])
        word = digits(2 * q - 1, denominators, system.caps(index + 1))
        assert sum(word) == 1 + 3 * index // 2
        if index % 12 == 2:
            assert sum(word) % 6 == sum(word) % 9 == 4
            assert q % 19 == 10 and (2 * q - 1) % 19 == 0
    for first, second in ((1, 0), (0, 1)):
        state = first, second
        for _ in range(3):
            x, y = state
            state = (19 * x + 3 * y) % 19, (6 * x + y) % 19
        assert state == (-first % 19, -second % 19)
    print("Zero-interval tracks: exact empty/unique examples, with divisor 19 on j=2 mod 12.")


if __name__ == "__main__":
    cases = (
        (System((3, 1), (2,)), (4, 6), 6, 1200),
        (System((3,), (3, 6)), (6, 9), 6, 2200),
        (System((4,), (4, 8)), (6, 8), 4, 1400),
    )
    for system, moduli, arithmetic_modulus, limit in cases:
        forms = scan_geometry(system, moduli, arithmetic_modulus, limit)
        check_digit_cycles(system, moduli, forms)
    check_critical_value()
    check_nonisolated_tracks()
