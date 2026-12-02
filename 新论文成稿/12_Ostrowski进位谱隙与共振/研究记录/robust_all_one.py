"""An exact two-parameter carry certificate for an eight-position all-one block."""

from collections import defaultdict
from dataclasses import dataclass
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement, product


LENGTH = 8
LEFT, RIGHT = Q(1617, 1000), Q(1619, 1000)
FLOOR, GAP = Q(1, 1000), Q(1, 500000)


def sign_quadratic(a, b):
    """Sign of a+b*sqrt(5), for integer a and b."""
    if a >= 0 and b >= 0:
        return int(a != 0 or b != 0)
    if a <= 0 and b <= 0:
        return -1
    return (1 if a > 0 else -1) if a*a > 5*b*b else (1 if b > 0 else -1)


def build_graph():
    carries = [
        (u, v) for u, v in product(range(-3, 4), range(-7, 8))
        if sign_quadratic(10*u+20*v+31, 10*u) >= 0
        and sign_quadratic(10*u+20*v-75, 10*u) <= 0
    ]
    states = tuple((u, v, p, p_prime) for (u, v), p, p_prime in product(carries, (0, 1), (0, 1)))
    allowed = set(states)
    edges = {}
    for state in states:
        u, v, p, p_prime = state
        for nu in (0, 1):
            next_steps = []
            for x, y in product(range(2-p), range(2-p_prime)):
                target = (u+v, u+nu-x-y, x, y)
                if target in allowed:
                    next_steps.append((target, x, y))
            edges[state, nu] = next_steps
    return states, edges


def legal_words(length, previous=0):
    if not length:
        yield ()
        return
    for digit in range(2-previous):
        for lower in legal_words(length-1, digit):
            yield (digit, *lower)


@dataclass(frozen=True)
class Line:
    """Constant and r coefficient of a rational-affine function."""

    a: int = 0
    b: int = 0

    def __add__(self, other):
        return Line(self.a+other.a, self.b+other.b)

    def __sub__(self, other):
        return Line(self.a-other.a, self.b-other.b)

    def __mul__(self, count):
        return Line(self.a*count, self.b*count)

    def __call__(self, r):
        return self.a+self.b*r


ZERO, ONE, R = Line(), Line(1), Line(0, 1)
LOW_SHORT = R-ONE


def coordinates(length):
    terms = [ONE, R]
    while len(terms) < length+2:
        terms.append(terms[-1]+terms[-2])
    return terms


def paths(source, word, q, edges):
    current = {source: [(0, 0, 0, 0)]}
    for nu, coeff in zip(word, reversed(q[:LENGTH])):
        future = defaultdict(list)
        for state, signatures in current.items():
            for target, x, y in edges[state, nu]:
                future[target].extend((a+coeff.a*x, b+coeff.b*x, d+x, e+y) for a, b, d, e in signatures)
        current = future
    return current


def flags(signatures):
    """Which unit digit-coordinate changes occur at fixed sum frequency."""
    seen = defaultdict(set)
    good_x = good_y = False
    for (a, b, d, e), (c, k, f, g) in combinations_with_replacement(signatures, 2):
        previous = seen[a+c, b+k]
        x, y = d+f, e+g
        good_x |= (x-1, y) in previous or (x+1, y) in previous
        good_y |= (x, y-1) in previous or (x, y+1) in previous
        if good_x and good_y:
            break
        previous.add((x, y))
    return int(good_x), int(good_y)


@dataclass(frozen=True)
class Shape:
    offset: Line
    left: Line
    right: Line

    def height(self, r, t):
        value = self.offset(r)+t
        return max(0, min(self.left(r), value)-max(0, value-self.right(r)))

    def borders(self):
        return [line-self.offset for line in (ZERO, self.left, self.right, self.left+self.right)]

    def may_be_positive(self, upper):
        lower, higher = self.offset-self.left-self.right, self.offset+upper
        return min(lower(LEFT), lower(RIGHT)) < 0 and max(higher(LEFT), higher(RIGHT)) > 0


def cells(shapes, upper):
    """Yield interior samples and all four corners of the exact r,t cells."""
    candidates = {line for shape in shapes for line in shape.borders()}
    lines = [line for line in candidates if max(line(LEFT), line(RIGHT)) > 0
             and min((line-upper)(LEFT), (line-upper)(RIGHT)) < 0]
    lines.extend((ZERO, upper))
    r_cuts = {LEFT, RIGHT}
    for p, q in combinations(lines, 2):
        if p.b == q.b:
            continue
        r = Q(q.a-p.a, p.b-q.b)
        if LEFT < r < RIGHT and 0 <= p(r) <= upper(r):
            r_cuts.add(r)
    ordered_r = sorted(r_cuts)
    for left, right in zip(ordered_r, ordered_r[1:]):
        r = (left+right)/2
        order = [line for line in lines if 0 <= line(r) <= upper(r)]
        order.sort(key=lambda line: line(r))
        for low, high in zip(order, order[1:]):
            if low(r) < high(r):
                yield (r, (low(r)+high(r))/2), ((left, low(left)), (left, high(left)),
                                                (right, low(right)), (right, high(right)))


def run():
    states, edges = build_graph()
    q = coordinates(LENGTH)
    minimum = None
    worst = None
    checked = 0
    for word in legal_words(LENGTH):
        upper = LOW_SHORT if word[-1] else ONE
        tail_offset = ZERO
        for nu, weight in zip(word, reversed(q[:LENGTH])):
            tail_offset += weight*nu
        for source in states:
            u, v, p, p_prime = source
            shape = Shape(q[LENGTH+1]*u+q[LENGTH]*v+tail_offset,
                          q[LENGTH-p], q[LENGTH-p_prime])
            if not shape.may_be_positive(upper):
                continue
            options = []
            for target, signatures in paths(source, word, q, edges).items():
                a, b, x, y = target
                out = Shape(R*a+ONE*b, LOW_SHORT if x else ONE, LOW_SHORT if y else ONE)
                if out.may_be_positive(upper):
                    options.append((out, len(signatures), flags(signatures)))
            for sample, corners in cells([shape, *(row[0] for row in options)], upper):
                if shape.height(*sample) == 0:
                    continue
                active = [row for row in options if row[0].height(*sample) > 0]
                checked += 1
                for r, t in corners:
                    high = shape.height(r, t)
                    unsigned = 0
                    cancelled = [0, 0]
                    count = 0
                    for out, path_count, witness in active:
                        height = out.height(r, t)
                        unsigned += path_count*height
                        count += path_count
                        for channel in (0, 1):
                            cancelled[channel] += witness[channel]*height
                    assert unsigned <= high
                    wanted = (1-GAP)*(high+FLOOR*q[LENGTH](r))
                    for channel in (0, 1):
                        margin = wanted-(unsigned-Q(cancelled[channel])/4+FLOOR*count)
                        if minimum is None or margin < minimum:
                            minimum = margin
                            worst = (source, word, r, t, channel)
    print(f"length={LENGTH}, states={len(states)}, ratio=[{LEFT},{RIGHT}], cells={checked}")
    print(f"floor={FLOOR}, relative_gap={GAP}, minimum_margin={minimum}, location={worst}")
    assert minimum is not None and minimum >= 0


if __name__ == '__main__':
    run()
