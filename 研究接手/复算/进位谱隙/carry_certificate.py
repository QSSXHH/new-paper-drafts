"""Exact local cancellation certificates for two reflected digit sums."""

from argparse import ArgumentParser
from collections import defaultdict, deque
from dataclasses import dataclass
from functools import total_ordering
from itertools import combinations_with_replacement, product
from math import isqrt


FIBONACCI_CARRIES = (
    (-2, 2), (-1, 1), (-1, 2), (0, -1), (0, 0), (0, 1), (0, 2),
    (0, 3), (1, -3), (1, -2), (1, -1), (1, 0), (1, 1), (1, 2),
    (2, -2), (2, -1), (2, 0), (3, -2),
)
CHARACTERS = tuple(product((1, 2), repeat=2))
START = (0, 0, 0, 0)


def closure(seeds, adjacency):
    found = set(seeds)
    todo = deque(seeds)
    while todo:
        state = todo.popleft()
        for target in adjacency[state]:
            if target not in found:
                found.add(target)
                todo.append(target)
    return found


def transition_graph(base):
    """Construct the allowed output transitions and discard dead states."""
    digits = range(base + 1)
    if base == 1:
        carries = FIBONACCI_CARRIES
    else:
        carries = tuple(product(range(-4, 5), range(-8, 9)))
    states = {(*carry, x, y) for carry, x, y in product(carries, digits, digits)}
    forward = defaultdict(set)
    backward = defaultdict(set)
    by_digit = {}
    for state in states:
        u, v, last_x, last_y = state
        x_digits = (0,) if last_x == base else digits
        y_digits = (0,) if last_y == base else digits
        for nu in digits:
            edges = []
            for x, y in product(x_digits, y_digits):
                target = (base * u + v, u + nu - x - y, x, y)
                if target in states:
                    edges.append((target, x, y))
                    forward[state].add(target)
                    backward[target].add(state)
            by_digit[state, nu] = edges
    accepting = {s for s in states if 2 * s[0] + s[1] == 0 and max(s[2:]) <= 1}
    kept = closure((START,), forward) & closure(accepting, backward)
    edges = {
        (s, nu): tuple((t, x, y) for t, x, y in by_digit[s, nu] if t in kept)
        for s, nu in product(kept, digits)
    }
    return tuple(sorted(kept)), tuple(sorted(accepting & kept)), edges


def legal_words(base, length):
    """Enumerate legal words in reading order, high digit first."""
    if length == 0:
        yield ()
        return
    for prefix in legal_words(base, length - 1):
        digits = (0,) if prefix and prefix[-1] == base else range(base + 1)
        for digit in digits:
            yield prefix + (digit,)


def frequency_basis(base, length):
    coefficients = [(1, 0), (0, 1)]
    for _ in range(2, length):
        a, b = coefficients[-2]
        c, d = coefficients[-1]
        coefficients.append((a + base * c, b + base * d))
    return coefficients[:length]


@dataclass(frozen=True)
class Path:
    A: int = 0
    B: int = 0
    digit_sum_x: int = 0
    digit_sum_y: int = 0
    x_digits: tuple = ()
    y_digits: tuple = ()

    def extend(self, frequency, x, y):
        g, h = frequency
        return Path(
            self.A + g * x, self.B + h * x,
            self.digit_sum_x + x, self.digit_sum_y + y,
            self.x_digits + (x,), self.y_digits + (y,),
        )

    def phase(self, character):
        a, b = character
        return (a * self.digit_sum_x + b * self.digit_sum_y) % 3


def row_paths(start, word, basis, edges):
    entries = {start: [Path()]}
    for digit, frequency in zip(word, reversed(basis)):
        next_entries = defaultdict(list)
        for state, paths in entries.items():
            for target, x, y in edges[state, digit]:
                next_entries[target].extend(path.extend(frequency, x, y) for path in paths)
        entries = next_entries
    return entries


def cancellation_witnesses(paths):
    """Find equal pair sums with distinct digit phases, for all characters."""
    seen = defaultdict(dict)
    witnesses = {}
    phases = [tuple(path.phase(character) for character in CHARACTERS) for path in paths]
    for i, j in combinations_with_replacement(range(len(paths)), 2):
        first, second = paths[i], paths[j]
        key = (first.A + second.A, first.B + second.B)
        phase = tuple((a + b) % 3 for a, b in zip(phases[i], phases[j]))
        previous = seen[key]
        for other_phase, (k, l) in previous.items():
            for index, character in enumerate(CHARACTERS):
                if phase[index] != other_phase[index] and character not in witnesses:
                    witnesses[character] = (first, second, paths[k], paths[l])
        previous.setdefault(phase, (i, j))
        if len(witnesses) == len(CHARACTERS):
            break
    return witnesses


def primitive_axis_flags(paths, base):
    """Find pair-sum relations with digit-sum changes (±base,0) or (0,±base)."""
    seen = defaultdict(set)
    flags = set()
    for first, second in combinations_with_replacement(paths, 2):
        key = (first.A + second.A, first.B + second.B)
        a = first.digit_sum_x + second.digit_sum_x
        b = first.digit_sum_y + second.digit_sum_y
        previous = seen[key]
        if (a - base, b) in previous or (a + base, b) in previous:
            flags.add(0)
        if (a, b - base) in previous or (a, b + base) in previous:
            flags.add(1)
        if len(flags) == 2:
            break
        previous.add((a, b))
    return flags


def weights(base, length):
    values = [1, 2]
    for _ in range(2, length):
        values.append(base * values[-1] + values[-2])
    return values[:length]


def digits_of(value, values):
    digits = []
    for weight in reversed(values):
        digit, value = divmod(value, weight)
        digits.append(digit)
    assert value == 0
    return tuple(digits)


def verify_transfer(base, states, accepting, edges, bound):
    length = 1
    while weights(base, length + 1)[-1] <= bound:
        length += 1
    values = weights(base, length)
    for number in range(bound + 1):
        word = digits_of(number, values)
        entries = row_paths(START, word, frequency_basis(base, length), edges)
        accepted = [path for target in accepting for path in entries.get(target, ())]
        direct = {
            (digits_of(n, values), digits_of(number - n, values))
            for n in range(number + 1)
        }
        assert len(accepted) == len(direct)
        assert {(path.x_digits, path.y_digits) for path in accepted} == direct
    print(f"base={base}, states={len(states)}, accepting={len(accepting)}: direct agreement N=0..{bound}")


def cancellation_scan(base, states, edges, length):
    basis = frequency_basis(base, length)
    counts = defaultdict(int)
    example = {}
    nonempty = 0
    num_words = 0
    for word in legal_words(base, length):
        num_words += 1
        for start in states:
            entries = row_paths(start, word, basis, edges)
            nonempty += len(entries)
            for target, paths in entries.items():
                for character, witness in cancellation_witnesses(paths).items():
                    counts[character] += 1
                    example.setdefault(character, (word, start, target, witness))
    print(f"base={base}, L={length}: {num_words} legal words, {nonempty} nonempty block entries")
    for character in CHARACTERS:
        print(f"  character={character}: {counts[character]} entries with pair-sum witnesses")
        if character in example:
            word, start, target, witness = example[character]
            print(f"    example word={word}, source={start}, target={target}")
            for path in witness:
                print(f"      {path}, phase={path.phase(character)}")


def verify_negative_controls():
    pell = weights(2, 11)
    signs = []
    for n in range(pell[-1]):
        digit_parity = sum(digits_of(n, pell)) % 2
        floor_value = isqrt(2 * (n + 1)**2) - (n + 1)
        assert digit_parity == (n + floor_value) % 2
        signs.append(1 - 2 * digit_parity)
    print(f"Pell parity agrees with the Beatty formula for n=0..{pell[-1] - 1}")
    for q in pell[2::2]:
        N = q - 2
        signed_count = sum(signs[n] * signs[N - n] for n in range(N + 1))
        assert abs(signed_count) == N + 1
        print(f"  Pell resonance N={N}, S(0)={signed_count}")
    for k in range(1, 13):
        N = 2**k
        sums = [(n.bit_count() + (N - n).bit_count()) for n in range(N + 1)]
        counts = [sum(s % 3 == a for s in sums) for a in range(3)]
        expected = [0, 2, 0]
        for digit in range(k):
            expected[(digit + 2) % 3] += 2**digit
        assert counts == expected
        assert 3 * sum((-1)**s for s in sums) == -5 - (-2)**k
    print("Binary reflected resonance counts agree for k=1..12, moduli 2 and 3")


@total_ordering
@dataclass(frozen=True)
class Quadratic:
    """An element u*beta+v of Z[beta], where beta**2=base*beta+1."""

    base: int
    u: int = 0
    v: int = 0

    def __add__(self, other):
        return Quadratic(self.base, self.u + other.u, self.v + other.v)

    def __sub__(self, other):
        return Quadratic(self.base, self.u - other.u, self.v - other.v)

    def __mul__(self, other):
        if isinstance(other, int):
            return Quadratic(self.base, self.u * other, self.v * other)
        return Quadratic(
            self.base,
            self.u * other.v + self.v * other.u + self.base * self.u * other.u,
            self.u * other.u + self.v * other.v,
        )

    def sign(self):
        constant = 2 * self.v + self.base * self.u
        radical = self.u
        if constant >= 0 and radical >= 0:
            return int(constant > 0 or radical > 0)
        if constant <= 0 and radical <= 0:
            return -1
        if constant**2 < (self.base**2 + 4) * radical**2:
            return 1 if radical > 0 else -1
        return 1 if constant > 0 else -1

    def __lt__(self, other):
        return (self - other).sign() < 0


def overlap(residual, first_length, second_length):
    zero = Quadratic(residual.base)
    return max(zero, min(first_length, residual) - max(zero, residual - second_length))


def positive_overlap(residual, first_length, second_length):
    return residual.sign() > 0 and residual < first_length + second_length


def block_bound(base, states, accepting, edges, length, floor_inverse, gap_inverse, axis):
    zero = Quadratic(base)
    one = Quadratic(base, 0, 1)
    beta = Quadratic(base, 1)
    inv_beta = Quadratic(base, 1, -base)
    beta_power, inv_power = one, one
    for _ in range(length):
        beta_power *= beta
        inv_power *= inv_beta
    lengths = {digit: inv_beta if digit == base else one for digit in range(base + 1)}
    shape = {s: (Quadratic(base, s[0], s[1]), lengths[s[2]], lengths[s[3]]) for s in states}
    terminal_ok = all(
        positive_overlap(carry * 2 + one, first * 2, second * 2)
        for carry, first, second in (shape[s] for s in accepting)
    ) and (base == 2 or one < inv_beta * 2)
    print(f"base={base}: terminal t=1/2, positive on all accepted states={terminal_ok}")
    basis = frequency_basis(base, length)
    # Multiplying (beta^L - 1/gap_inverse)(h + 1/floor_inverse) by
    # 4*gap_inverse*floor_inverse removes all denominators for the comparison.
    target_factor = (beta_power * gap_inverse - one) * 4
    channels = (0, 1) if axis else ((1, 1), (1, 2))
    failures = defaultdict(int)
    uncovered = defaultdict(int)
    first_failure = {}
    checked = 0
    for word in legal_words(base, length):
        word_value = zero
        for digit in word:
            word_value = word_value * beta + one * digit
        domain_end = lengths[word[-1]]
        for start in states:
            carry, first, second = shape[start]
            source_offset = carry * beta_power + word_value
            points = {zero, domain_end}
            for value in (zero, first, second, first + second):
                corner = value * beta_power - source_offset
                if zero < corner < domain_end:
                    points.add(corner)
            if source_offset >= (first + second) * beta_power or source_offset + domain_end <= zero:
                continue
            entries = row_paths(start, word, basis, edges)
            data = []
            for target, paths in entries.items():
                output_carry, output_first, output_second = shape[target]
                if output_carry >= output_first + output_second or output_carry + domain_end <= zero:
                    continue
                for value in (zero, output_first, output_second, output_first + output_second):
                    corner = value - output_carry
                    if zero < corner < domain_end:
                        points.add(corner)
                flags = primitive_axis_flags(paths, base) if axis else cancellation_witnesses(paths)
                coeffs = tuple(4 * len(paths) - int(channel in flags) for channel in channels)
                data.append((target, len(paths), coeffs))
            sorted_points = sorted(points)
            doubled_first = first * beta_power * 2
            doubled_second = second * beta_power * 2
            for left, right in zip(sorted_points, sorted_points[1:]):
                twice_midpoint = left + right
                if not positive_overlap(source_offset * 2 + twice_midpoint, doubled_first, doubled_second):
                    continue
                active = []
                for target, count, coeffs in data:
                    carry, first_length, second_length = shape[target]
                    if positive_overlap(carry * 2 + twice_midpoint, first_length * 2, second_length * 2):
                        active.append((target, count, coeffs))
                checked += 1
                for index, channel in enumerate(channels):
                    if all(count * 4 == coeffs[index] for _, count, coeffs in active):
                        uncovered[channel] += 1
                for point in (left, right):
                    source_height = overlap(source_offset + point, first * beta_power, second * beta_power) * inv_power
                    right_side = target_factor * (source_height * floor_inverse + one)
                    left_sides = [zero, zero]
                    for target, count, coefficients in active:
                        carry, first_length, second_length = shape[target]
                        output_height = overlap(carry + point, first_length, second_length) * floor_inverse
                        for index, coefficient in enumerate(coefficients):
                            floor_cost = 4 * count if axis else coefficient
                            left_sides[index] += (output_height * coefficient + one * floor_cost) * gap_inverse
                    for channel, left_side in zip(channels, left_sides):
                        if left_side > right_side:
                            failures[channel] += 1
                            first_failure.setdefault(channel, (word, start, point.u, point.v, sum(x[1] for x in active)))
    print(f"base={base}, L={length}, c=1/{floor_inverse}, gap=1/{gap_inverse}, primitive-axis={axis}: {checked} intervals")
    for channel in channels:
        print(f"  channel={channel}: failures={failures[channel]}, intervals without witnesses={uncovered[channel]}")
        if channel in first_failure:
            print(f"    first failure (word, source, t's beta coeff, t's constant, active paths)={first_failure[channel]}")
    return terminal_ok and not any(failures.values())


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--base", type=int, choices=(1, 2), required=True)
    parser.add_argument("--length", type=int, default=5)
    parser.add_argument("--direct-bound", type=int, default=120)
    parser.add_argument("--block-bound", action="store_true")
    parser.add_argument("--floor-inverse", type=int, default=1000)
    parser.add_argument("--gap-inverse", type=int, default=10000)
    parser.add_argument("--primitive-axis", action="store_true")
    parser.add_argument("--negative-controls", action="store_true")
    args = parser.parse_args()
    if min(args.length, args.floor_inverse, args.gap_inverse) < 1 or args.direct_bound < 0:
        parser.error("length and denominators must be positive, direct-bound must be nonnegative")
    if args.primitive_axis and not args.block_bound:
        parser.error("primitive-axis requires block-bound")
    states, accepting, edges = transition_graph(args.base)
    verify_transfer(args.base, states, accepting, edges, args.direct_bound)
    if args.block_bound:
        success = block_bound(
            args.base, states, accepting, edges, args.length, args.floor_inverse, args.gap_inverse,
            args.primitive_axis,
        )
        if not success:
            raise SystemExit(1)
    else:
        cancellation_scan(args.base, states, edges, args.length)
    if args.negative_controls:
        verify_negative_controls()


if __name__ == "__main__":
    main()
