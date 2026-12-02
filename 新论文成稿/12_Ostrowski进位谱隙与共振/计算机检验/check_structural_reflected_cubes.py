"""Exact finite checks for structural_reflected_cubes_section.tex."""
from bisect import bisect_right
from itertools import combinations
from math import comb, gcd


def add(left, right):
    return left[0] + right[0], left[1] + right[1]


def scale(factor, pair):
    return factor * pair[0], factor * pair[1]


def sub(left, right):
    return add(left, scale(-1, right))


def lattice_index(vectors):
    determinants = (a * d - b * c for (a, b), (c, d) in combinations(vectors, 2))
    return gcd(*determinants)


def small_band():
    caps = (2, 2, 3, 1, 2)
    places = [(1, 0), (0, 1)]
    for cap in caps[1:-1]:
        places.append(add(scale(cap, places[-1]), places[-2]))
    words = {}

    def generate(index, blocked, value, digit_sum):
        if index < 0:
            assert value not in words
            words[value] = digit_sum
            return
        cap = caps[index]
        for digit in range(1 if blocked else cap + 1):
            generate(index - 1, digit == cap, add(value, scale(digit, places[index])),
                     digit_sum + digit)

    generate(len(caps) - 1, False, (0, 0), 0)
    return places, words


def finite_cubes(words, target, order, require_step_words):
    def project(value):
        # Consecutive actual anchors with previous denominator 55 and cap 2.
        return 89 * value[0] + 233 * value[1]

    points = {left: (digit_sum, words[sub(target, left)])
              for left, digit_sum in words.items() if sub(target, left) in words}
    assert len({project(point) for point in words}) == len(words)
    oriented = sorted(points, key=project)
    directions = {sub(right, left) for left, right in combinations(oriented, 2)}
    if require_step_words:
        directions.intersection_update(words)
    directions = sorted(directions, key=project)
    count = 0
    vectors = set()

    def visit(vertices, start, depth):
        nonlocal count
        if depth == order:
            count += 1
            vector = (0, 0)
            for mask, vertex in enumerate(vertices):
                vector = add(vector, scale((-1) ** mask.bit_count(), points[vertex]))
            if vector != (0, 0):
                vectors.add(vector)
            return
        for position in range(start, len(directions)):
            direction = directions[position]
            if project(add(vertices[-1], direction)) > project(target):
                break
            translated = [add(vertex, direction) for vertex in vertices]
            if all(vertex in points for vertex in translated):
                visit(vertices + translated, position, depth + 1)

    for base in oriented:
        visit([base], 0, 0)
    return len(points), count, vectors


def check_obstruction():
    places, words = small_band()
    low_target = places[4]
    high_target = add(places[4], scale(2, places[1]))
    assert places == [(1, 0), (0, 1), (1, 2), (3, 7), (4, 9)]
    observed = finite_cubes(words, high_target, 3, False)
    assert observed == (14, 51, {(-5, -3), (-2, 2), (3, 5)}), observed
    assert lattice_index(observed[2]) == 16
    for vector in observed[2]:
        assert sum(vector) % 8 == 0
    check = [finite_cubes(words, low_target, order, True)
             for order in range(3, 6)]
    assert all(lattice_index(vectors) == 1 for _, _, vectors in check), check
    print("Five-place band: 51 oriented triples, lattice index 16 at (4, 11).")
    print("Same band at (4, 9): full lattice in orders 3, 4, and 5.")


class Numeration:
    """Greedy integer digit sums and exact comparisons of forms u*alpha+v."""

    def __init__(self, caps):
        self.caps = caps
        self.q = [1]
        self.p = [0]
        old_q, old_p = 0, 1
        for cap in caps:
            new_q = cap * self.q[-1] + old_q
            new_p = cap * self.p[-1] + old_p
            old_q, old_p = self.q[-1], self.p[-1]
            self.q.append(new_q)
            self.p.append(new_p)
        self.cache = {0: ()}

    def error(self, index):
        return self.q[index], -self.p[index]

    def sign(self, form):
        if form == (0, 0):
            return 0
        u, v = form
        sides = [u * self.p[i] + v * self.q[i] for i in (-2, -1)]
        assert all(sides) and (sides[0] > 0) == (sides[1] > 0), form
        return 1 if sides[0] > 0 else -1

    def digits(self, value):
        assert 0 <= value < self.q[-1]
        if value in self.cache:
            return self.cache[value]
        remainder = value
        digits = []
        while remainder:
            index = bisect_right(self.q, remainder) - 1
            digit, remainder = divmod(remainder, self.q[index])
            cap = self.caps[index]
            assert digit <= cap
            if index == 0:
                assert digit < cap
            if digit == cap:
                assert remainder < self.q[index - 1]
            digits.append((index, digit))
        result = tuple(digits)
        self.cache[value] = result
        return result

    def digit_sum(self, value):
        return sum(digit for _, digit in self.digits(value))

    def low(self, value, cutoff):
        return sum(self.q[i] * digit for i, digit in self.digits(value) if i < cutoff)

    def inward_sign(self, value, cutoff):
        orientation = (-1) ** cutoff
        low = self.low(value, cutoff)
        tail = (0, 0)
        for index, digit in self.digits(value):
            if index >= cutoff:
                tail = add(tail, scale(digit, self.error(index)))
        assert self.in_tail(tail, cutoff, low)
        e_here = scale(orientation, self.error(cutoff))
        e_old = scale(-orientation, self.error(cutoff - 1))
        terminal_positive = int(low >= self.q[cutoff - 1])
        room_difference = sub(sub(e_old, scale(1 + terminal_positive, e_here)),
                              scale(2 * orientation, tail))
        return orientation if self.sign(room_difference) >= 0 else -orientation

    def in_tail(self, tail, cutoff, low):
        assert 0 <= low < self.q[cutoff]
        orientation = (-1) ** cutoff
        oriented = scale(orientation, tail)
        e_here = scale(orientation, self.error(cutoff))
        e_old = scale(-orientation, self.error(cutoff - 1))
        terminal_positive = int(low >= self.q[cutoff - 1])
        return (self.sign(add(oriented, e_here)) > 0
                and self.sign(sub(sub(e_old, scale(terminal_positive, e_here)),
                                  oriented)) > 0)


def offsets(start, p_bits):
    return (start + 2 * p_bits, start + 3 + 2 * p_bits,
            start + 7 + 4 * p_bits, start + 8 + 6 * p_bits)


def vertex_masks(order):
    if order <= 9:
        yield from range(1 << order)
        return
    alternating = list(range(0, order, 2)) + list(range(1, order, 2))
    mixed = 0
    for layer in range(order + 1):
        low = (1 << layer) - 1
        yield from sorted({low, low << (order - layer), mixed})
        if layer < order:
            mixed |= 1 << alternating[layer]


def full_replay(order, start, shift, blocks):
    A = max(max(block) for block in blocks)
    L = 2 * len(blocks[0])
    assert len(blocks) == 2 and len(blocks[1]) == len(blocks[0])
    P = (4 * (order + 2) - 1).bit_length()
    guard_length = 2 * P + 4 + 2 * (64 * (A + 1) - 1).bit_length()
    zero_length = 26 + 8 * P + L
    _, b_cut, a_step, u = offsets(start, P)
    r = u + zero_length
    v = r + L + 5
    stop = v + zero_length + guard_length
    motif = []
    while len(motif) < stop - start + shift:
        parity = len(motif).bit_count() % 2
        motif.extend(blocks[parity])
    caps = ([7 + (i % 3) * 2 for i in range(start)]
            + motif[shift:shift + stop - start]
            + [11 + (j % 2) * 2 for j in range(64)])
    system = Numeration(caps)
    q = system.q
    d = q[a_step]
    counts = {"early-first": 0, "early-last": 0, "late-zero": 0,
              "forward": 0, "mirror": 0}
    tested_top_signs = set()
    tested_parities = set()

    def interior_prefix(scenario, high_digit):
        M = q[r - 1] if high_digit == caps[r] else q[r]
        low = (q[u], M // 2, M - 1 - q[u])[scenario]
        middle = low - system.low(low, u)
        last = (M - 1) - system.low(M - 1, u)
        assert 0 < middle < last
        return low + high_digit * q[r], low

    # Allow nearly maximal incoming low words independently of the two bases.
    def incoming_tuple(depth, kind):
        if kind == 0:
            return [q[depth] - 1] * (order + 1)
        if kind == 1:
            return [q[depth - 1] - 1 if j % 2 else 0 for j in range(order + 1)]
        return [0] * (order + 1)

    def replay(name, expected, target, target_low, target_tail, depth,
               w, p, base_plus, base_minus, step, kind, borrow_denominator=None):
        nu = w + guard_length
        assert nu <= stop
        incoming = incoming_tuple(depth, kind)
        tails = []
        tail_integers = []
        for coordinate in range(order + 1):
            terminal = (0 if kind == 0 else
                        (caps[nu - 1] if kind == 1 or coordinate % 2 == 0 else 0))
            suffix = nu + 3 + (coordinate % 2)
            tail_integers.append(q[p] + terminal * q[nu - 1] + q[suffix])
            tails.append(add(add(system.error(p), scale(terminal, system.error(nu - 1))),
                             system.error(suffix)))
        layer_differences = {}
        for mask in vertex_masks(order):
            vertices = [0] + [j + 1 for j in range(order) if mask & (1 << j)]
            j = len(vertices) - 1
            tail_integer = sum(tail_integers[coordinate] for coordinate in vertices)
            vertex_tail = (0, 0)
            for coordinate in vertices:
                vertex_tail = add(vertex_tail, tails[coordinate])
            reflected_tail = sub(target_tail, vertex_tail)
            reflected_adjustment = 0
            if borrow_denominator is not None:
                reflected_adjustment = q[borrow_denominator]
                reflected_tail = sub(reflected_tail, system.error(borrow_denominator))
            values = []
            for base in (base_plus, base_minus):
                forward_low = base + j * step + sum(incoming[k] for k in vertices)
                reflected_low = target_low + reflected_adjustment - forward_low
                x = forward_low + tail_integer
                assert system.low(x, w) == forward_low
                assert system.low(target - x, w) == reflected_low
                assert system.in_tail(vertex_tail, w, forward_low)
                assert system.in_tail(reflected_tail, w, reflected_low)
                values.append((system.digit_sum(x), system.digit_sum(target - x)))
            difference = sub(values[0], values[1])
            assert layer_differences.setdefault(j, difference) == difference
        assert len(layer_differences) == order + 1
        result = (0, 0)
        for j, difference in layer_differences.items():
            result = add(result, scale((-1) ** j * comb(order, j), difference))
        assert result == expected, (name, order, shift, result, expected)
        counts[name] += 1

    target_high = stop + 12
    for name, depth in (("early-first", u), ("early-last", u), ("late-zero", v)):
        g, _, a, zero_u = offsets(depth, P)
        zero_band = range(zero_u + 4, zero_u + 4 + L)
        assert lattice_index({(-caps[i], caps[i + 1]) for i in zero_band}) == 1
        representatives = {}
        for i in zero_band:
            representatives.setdefault((caps[i], caps[i + 1]), i)
        for i in representatives.values():
            D = i + 3
            w = D + 1
            p = w + 2 * P + 2
            for kind in range(3):
                c0 = (0, q[depth] - 1, -q[depth])[kind]
                high = q[target_high + (kind % 2)]
                target_tail = system.error(target_high + (kind % 2))
                if name == "early-last":
                    top = r - 1 - (kind % 2)
                    bottom = depth + ((top - depth) % 2)
                    c0 = (0 if kind == 2 else q[depth - 1] - 1) - q[bottom - 1]
                    high += q[top + 1]
                    target_tail = add(target_tail, system.error(top + 1))
                    if top == r - 2:
                        high += caps[r] * q[r]
                        target_tail = add(target_tail, scale(caps[r], system.error(r)))
                if name == "late-zero":
                    high_digit = (0, 1, caps[r])[kind]
                    c0, _ = interior_prefix(kind, high_digit)
                    c0 += q[v - 2 - kind]
                target = c0 + high
                if name == "late-zero":
                    assert system.low(target, v + zero_length) == c0
                pivot = q[i - 1] - order * q[a]
                positive = caps[i] * q[i] + pivot + q[g]
                negative = positive - q[i]
                replay(name, scale((-1) ** order, (-caps[i], caps[i + 1])),
                       target, c0, target_tail, depth, w, p, positive, negative,
                       q[a], kind, D)

    for high_digit in (0, 1, caps[r]):
        for scenario in range(3):
            lower_prefix, low = interior_prefix(scenario, high_digit)
            m = (v, v + 1, v + zero_length - 1)[scenario]
            w = m + 1
            top_digit = 2 if scenario == 1 else 1
            C = lower_prefix + top_digit * q[m]
            assert system.low(C, r) == low
            assert system.digits(C)[0] == (m, top_digit)
            c0 = system.low(C, start + 1)
            direction = system.inward_sign(C, r + 1)
            parity = 0 if direction > 0 else 1
            tested_parities.add(parity)
            indices = [i for i in range(r + 4, r + 4 + L) if i % 2 == parity]
            assert gcd(*(caps[i] for i in indices)) == 1
            assert all(system.low(C - q[i + 1] + delta, r + 1)
                       == system.low(C, r + 1) for i in indices for delta in (0, q[i]))
            low_direction = system.inward_sign(C - c0, start + 1)
            g = next(candidate for candidate in (b_cut, b_cut + 1)
                     if system.sign(scale(-1, system.error(candidate))) == low_direction)
            assert all(system.low(C - q[i + 1] + delta - c0 - q[g], start + 1) == 0
                       for i in indices for delta in (0, q[i]))
            representatives = {}
            for i in indices:
                representatives.setdefault(caps[i], i)
            for i in representatives.values():
                for suffix in (target_high, target_high + 1):
                    target_tail = system.error(suffix)
                    tail_integer = q[suffix]
                    # In this case sample a positive continuation just below its cap.
                    if scenario == 1 and system.sign(system.error(w)) == system.sign(target_tail):
                        tail_integer += (caps[w] - 1) * q[w]
                        target_tail = add(target_tail, scale(caps[w] - 1, system.error(w)))
                    sign = system.sign(target_tail)
                    tested_top_signs.add(sign)
                    p = w + 2 * P + 2
                    if system.sign(system.error(p)) != sign:
                        p += 1
                    N = C + tail_integer
                    assert system.low(N, w) == C
                    pivot = q[i - 1] - order * d
                    W_plus = caps[i] * q[i] + pivot
                    W_minus = W_plus - q[i]
                    replay("forward", ((-1) ** (order + 1) * caps[i], 0),
                           N, C, target_tail, start, w, p, W_plus, W_minus,
                           d, scenario)
                    mirror_plus = C - q[i + 1] - c0 - q[g]
                    mirror_minus = mirror_plus + q[i]
                    replay("mirror", (0, -caps[i]), N, C, target_tail, start,
                           w, p, mirror_plus, mirror_minus, d, scenario)
    assert tested_top_signs == {-1, 1}
    assert all(counts.values())
    return sum(counts.values()), tested_parities


def check_explicit_lattice():
    for band, expected in (((3, 3, 5, 5), 2), ((4, 4, 6, 6), 4),
                           ((3, 3, 5, 5, 8, 8), 1)):
        assert lattice_index([(-left, right)
                              for left, right in zip(band, band[1:])]) == expected
    print("Exact zero-band indices: 3355 -> 2, 4466 -> 4, 335588 -> 1.")


def replay_parities(order, blocks):
    cases = [full_replay(order, 12 + shift, shift, blocks) for shift in range(2)]
    parities = set().union(*(parity for _, parity in cases))
    assert parities == {0, 1}
    return sum(count for count, _ in cases)


def main():
    check_obstruction()
    check_explicit_lattice()
    blocks = ((2, 2, 3, 3, 2, 2), (2, 2, 3, 3, 3, 2))
    for order in range(2, 10):
        checks = replay_parities(order, blocks)
        print(f"s={order}: {checks} exact translated cube pairs across both parities.")
    wider_alphabet = ((3, 3, 5, 5, 8, 8),) * 2
    checks = replay_parities(8, wider_alphabet)
    print(f"s=8 on 335588: {checks} exact pairs across both parities.")
    checks = replay_parities(79, blocks)
    print(f"s=79: sampled vertices in every layer of {checks} pairs across both parities.")


if __name__ == "__main__":
    main()
