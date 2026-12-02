"""Exact reflected Fourier checks for Ostrowski [0;overline{1,2}]."""

from argparse import ArgumentParser
from collections import Counter, defaultdict, deque
from dataclasses import dataclass
from functools import total_ordering
from itertools import combinations_with_replacement, product


CAP = (2, 1)


def flood(seeds, graph):
    found = set(seeds)
    todo = deque(found)
    while todo:
        for state in graph[todo.popleft()]:
            if state not in found:
                found.add(state)
                todo.append(state)
    return found


def build_graph():
    states = {
        (phase, u, v, p, p_prime)
        for phase in (0, 1)
        for u, v, p, p_prime in product(
            range(-9, 10), range(-14, 15), *[range(CAP[1-phase] + 1)] * 2,
        )
    }
    starts = [(phase, 0, 0, 0, 0) for phase in (0, 1)]
    accepts = {s for s in states if s[0] == 1 and 3 * s[1] + s[2] == 0}
    outgoing, incoming = defaultdict(set), defaultdict(set)
    labeled_edges = defaultdict(list)
    for state in states:
        phase, u, v, p, p_prime = state
        top = CAP[1-phase]
        digits = range(CAP[phase] + 1)
        for nu, x, y in product(digits, (0,) if p == top else digits, (0,) if p_prime == top else digits):
            target = (1-phase, top * u + v, u + nu - x - y, x, y)
            if target in states:
                outgoing[state].add(target)
                incoming[target].add(state)
                labeled_edges[state, nu].append((target, x, y))
    kept = flood(starts, outgoing) & flood(accepts, incoming)
    edges = {
        (s, nu): tuple((t, x, y) for t, x, y in labeled_edges[s, nu] if t in kept)
        for s in sorted(kept) for nu in range(CAP[s[0]] + 1)
    }
    return tuple(sorted(kept)), tuple(sorted(kept & accepts)), edges


def q_weights(upper):
    values = [1, 3]
    while values[-1] <= upper:
        extend_weights(values)
    return values


def extend_weights(values):
    values.append(CAP[(len(values) - 1) % 2] * values[-1] + values[-2])


def greedy(n, values):
    word = []
    for weight in reversed(values):
        digit, n = divmod(n, weight)
        word.append(digit)
    assert n == 0
    return tuple(word)


def verify_representation(bound, accepts, edges):
    values = q_weights(bound)
    full_digits = [greedy(n, values) for n in range(bound + 1)]
    checks = 0
    for n in range(bound + 1):
        length = len(values)
        while length > 1 and values[length - 1] > n:
            length -= 1
        phase = (length - 1) % 2
        word = full_digits[n][-length:]
        current = {(phase, 0, 0, 0, 0): [((), ())]}
        for nu in word:
            future = defaultdict(list)
            for state in current:
                for target, x, y in edges[state, nu]:
                    future[target].extend((a + (x,), b + (y,)) for a, b in current[state])
            current = future
        got = Counter(path for s in accepts for path in current.get(s, ()))
        desired = Counter((full_digits[x][-length:], full_digits[n-x][-length:]) for x in range(n+1))
        assert got == desired, n
        checks += n + 1
    print(f"Representation agrees for N=0..{bound} ({checks} accepted pairs), active Q starts {values[:8]}")


def legal_words(phase, length, blocked=False):
    if length == 0:
        yield ()
        return
    cap = CAP[phase]
    for first in (0,) if blocked else range(cap + 1):
        for rest in legal_words(1-phase, length - 1, first == cap):
            yield (first,) + rest


def frequency_coordinates(low_phase, length):
    coordinates = [(1, 0), (0, 1)]
    for j in range(2, length):
        previous_a, previous_b = coordinates[-1]
        other_a, other_b = coordinates[-2]
        cap = CAP[(low_phase + j - 1) % 2]
        coordinates.append((cap * previous_a + other_a, cap * previous_b + other_b))
    return tuple(reversed(coordinates))


def verify_frequency_basis(low_phase, basis):
    values = [1, 3]
    while len(values) < len(basis) + 8:
        extend_weights(values)
    for low in range(low_phase, low_phase + 6, 2):
        for j, (a, b) in enumerate(reversed(basis)):
            assert a*values[low]+b*values[low+1] == values[low+j]


def paths_by_output(source, word, basis, edges):
    groups = {source: [(0, 0, 0, 0)]}
    for nu, (a, b) in zip(word, basis):
        next_groups = defaultdict(list)
        for state, paths in groups.items():
            for target, x, y in edges[state, nu]:
                next_groups[target].extend((A+a*x, B+b*x, D+x, E+y) for A, B, D, E in paths)
        groups = next_groups
    return groups


CHANNELS = ((1, 1), (1, 2))


def pair_witnesses(paths, axis):
    """Return a concrete equal-frequency pair-of-pairs for each channel."""
    seen = defaultdict(dict)
    witnesses = {}
    for p, q in combinations_with_replacement(paths, 2):
        frequency = (p[0]+q[0], p[1]+q[1])
        dx, dy = p[2]+q[2], p[3]+q[3]
        entries = seen[frequency]
        if axis:
            for channel, neighbors in ((0, ((dx-1, dy), (dx+1, dy))), (1, ((dx, dy-1), (dx, dy+1)))):
                for neighbor in neighbors:
                    if channel not in witnesses and neighbor in entries:
                        witnesses[channel] = (p, q, *entries[neighbor])
            entries.setdefault((dx, dy), (p, q))
        else:
            residues = (dx % 3, dy % 3)
            for (ex, ey), pair in entries.items():
                for channel in CHANNELS:
                    a, b = channel
                    if channel not in witnesses and (a*(dx-ex)+b*(dy-ey)) % 3:
                        witnesses[channel] = (p, q, *pair)
            entries.setdefault(residues, (p, q))
        if len(witnesses) == 2:
            break
    return witnesses


@total_ordering
@dataclass(frozen=True)
class Root3:
    """An element a+b*sqrt(3) of Z[sqrt(3)]."""

    a: int = 0
    b: int = 0

    def __add__(self, other):
        return Root3(self.a+other.a, self.b+other.b)

    def __sub__(self, other):
        return Root3(self.a-other.a, self.b-other.b)

    def __mul__(self, other):
        if isinstance(other, int):
            return Root3(other*self.a, other*self.b)
        return Root3(self.a*other.a+3*self.b*other.b, self.a*other.b+self.b*other.a)

    def __lt__(self, other):
        a, b = self.a-other.a, self.b-other.b
        if a <= 0 and b <= 0:
            return a < 0 or b < 0
        if a >= 0 and b >= 0:
            return False
        return b < 0 if a*a < 3*b*b else a < 0

    def half(self):
        assert self.a % 2 == 0 and self.b % 2 == 0
        return Root3(self.a // 2, self.b // 2)


ZERO, ONE, TWO = Root3(), Root3(1), Root3(2)
GAMMA, GAMMA_INVERSE = Root3(2, 1), Root3(2, -1)


def double_length(phase, previous_digit):
    return Root3(-1, 1) * (phase+1) if previous_digit == CAP[1-phase] else TWO


def double_shapes(states):
    return {
        s: (Root3(2*v+(phase+1)*u, (phase+1)*u),
            double_length(phase, p), double_length(phase, p_prime))
        for s in states for phase, u, v, p, p_prime in (s,)
    }


def double_word_value(top_phase, word):
    result = ZERO
    phase = top_phase
    for digit in word:
        result *= Root3(1, 1)
        if phase == 1:
            result = result.half()
        result += TWO * digit
        phase = 1-phase
    return result


def overlap(residual, first, second):
    return max(ZERO, min(first, residual) - max(ZERO, residual-second))


def is_positive(residual, first, second):
    return ZERO < residual < first + second


def add_corners(points, end, offset, first, second):
    for corner in (ZERO, first, second, first + second):
        point = corner - offset
        if ZERO < point < end:
            points.add(point)


def check_endpoints(states, accepts, edges, length, low_phase, floor_inverse, gap_inverse, axis):
    top_phase, exit_phase = 1-low_phase, 1-low_phase
    channels = (0, 1) if axis else CHANNELS
    scale, inverse = ONE, ONE
    for _ in range(length // 2):
        scale *= GAMMA
        inverse *= GAMMA_INVERSE
    shapes = double_shapes(states)
    # Terminal real input tail 5/8, represented as 2t=10/8.
    end_positive = all(is_positive(a*8+Root3(10), b*8, c*8) for a, b, c in (shapes[s] for s in accepts))
    assert end_positive and Root3(10) < double_length(1, 2)*8
    basis = frequency_coordinates(low_phase, length)
    verify_frequency_basis(low_phase, basis)
    stats, deficits, missing = Counter(), Counter(), Counter()
    failures, examples = {}, {}
    right_multiplier = (scale * gap_inverse - ONE) * 4
    for word in legal_words(top_phase, length):
        stats['words'] += 1
        value = double_word_value(top_phase, word)
        end = double_length(exit_phase, word[-1])
        for source in states:
            if source[0] != top_phase:
                continue
            a, b, c = shapes[source]
            source_offset, source_first, source_second = a*scale+value, b*scale, c*scale
            if source_offset >= source_first+source_second or source_offset+end <= ZERO:
                continue
            points = {ZERO, end}
            add_corners(points, end, source_offset, source_first, source_second)
            entries = []
            for target, paths in paths_by_output(source, word, basis, edges).items():
                offset, first, second = shapes[target]
                if offset >= first+second or offset+end <= ZERO:
                    continue
                add_corners(points, end, offset, first, second)
                witnesses = pair_witnesses(paths, axis)
                flags = tuple(int(channel in witnesses) for channel in channels)
                entries.append((offset, first, second, len(paths), flags))
                for channel, witness in witnesses.items():
                    examples.setdefault(channel, (word, source, target, witness))
            ordered = sorted(points)
            for left, right in zip(ordered, ordered[1:]):
                mid = left+right
                if not is_positive(source_offset*2+mid, source_first*2, source_second*2):
                    continue
                active = [item for item in entries if is_positive(item[0]*2+mid, item[1]*2, item[2]*2)]
                stats['intervals'] += 1
                for i, channel in enumerate(channels):
                    if not any(item[4][i] for item in active):
                        missing[channel] += 1
                for point in (left, right):
                    source_height = overlap(source_offset+point, source_first, source_second)*inverse
                    right_side = (source_height*floor_inverse+TWO)*right_multiplier
                    left_sides = [ZERO, ZERO]
                    unsigned_height = ZERO
                    for offset, first, second, count, flags in active:
                        actual_height = overlap(offset+point, first, second)
                        unsigned_height += actual_height*count
                        height = actual_height*floor_inverse
                        for i, flag in enumerate(flags):
                            # The stronger axis check charges the unsigned floor term.
                            coeff = 4*count-flag
                            floor_coeff = 4*count if axis else coeff
                            left_sides[i] += (height*coeff+TWO*floor_coeff)*gap_inverse
                    assert unsigned_height <= source_height*scale
                    for i, channel in enumerate(channels):
                        difference = left_sides[i]-right_side
                        if difference > ZERO:
                            deficits[channel] += 1
                            record = (difference, word, source, point, sum(row[3] for row in active))
                            if channel not in failures or failures[channel][0] < difference:
                                failures[channel] = record
    print(f"L={length}, low_phase={low_phase}, axis={axis}, c=1/{floor_inverse}, gap=1/{gap_inverse}: {dict(stats)}")
    for channel in channels:
        print(f"  channel={channel}: failed endpoints={deficits[channel]}, no-witness intervals={missing[channel]}")
        if channel in failures:
            print(f"    worst (scaled excess, word, source, twice tail, active paths)={failures[channel]}")
        if channel in examples:
            print(f"    example (word, source, target, signatures)={examples[channel]}")
    return not failures


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--length', type=int, default=8)
    parser.add_argument('--low-phase', choices=('0', '1', 'both'), default='both')
    parser.add_argument('--direct-bound', type=int, default=192)
    parser.add_argument('--floor-inverse', type=int, default=1000)
    parser.add_argument('--gap-inverse', type=int, default=10000)
    parser.add_argument('--axis', action='store_true')
    args = parser.parse_args()
    if args.length < 2 or args.length % 2 or args.direct_bound < 0 or min(args.floor_inverse, args.gap_inverse) < 1:
        parser.error('length must be positive and even, other bounds must be valid')
    states, accepts, edges = build_graph()
    print(f"Trimmed counts by phase: {[sum(s[0]==i for s in states) for i in range(2)]}, accepted states: {len(accepts)}")
    verify_representation(args.direct_bound, accepts, edges)
    phases = (0, 1) if args.low_phase == 'both' else (int(args.low_phase),)
    passed = [check_endpoints(states, accepts, edges, args.length, phase, args.floor_inverse, args.gap_inverse, args.axis)
              for phase in phases]
    if not all(passed):
        raise SystemExit(1)


if __name__ == '__main__':
    main()
