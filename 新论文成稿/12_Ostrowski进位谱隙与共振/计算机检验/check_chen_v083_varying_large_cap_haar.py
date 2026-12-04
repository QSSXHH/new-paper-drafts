"""Exact varying-cap replay using real quadratic arithmetic."""

from dataclasses import dataclass
from fractions import Fraction
from itertools import product
from math import isqrt, lcm
from random import Random


@dataclass(frozen=True)
class Quadratic:
    """The number a + b sqrt(discriminant)."""

    a: Fraction
    b: Fraction
    discriminant: int

    def __post_init__(self):
        object.__setattr__(self, "a", Fraction(self.a))
        object.__setattr__(self, "b", Fraction(self.b))

    def lift(self, value):
        if isinstance(value, Quadratic):
            assert value.discriminant == self.discriminant
            return value
        return Quadratic(value, 0, self.discriminant)

    def __add__(self, value):
        value = self.lift(value)
        return Quadratic(self.a+value.a, self.b+value.b, self.discriminant)

    __radd__ = __add__

    def __neg__(self):
        return Quadratic(-self.a, -self.b, self.discriminant)

    def __sub__(self, value):
        return self + (-self.lift(value))

    def __rsub__(self, value):
        return self.lift(value) + (-self)

    def __mul__(self, value):
        value = self.lift(value)
        return Quadratic(self.a*value.a + self.discriminant*self.b*value.b,
                         self.a*value.b + self.b*value.a, self.discriminant)

    __rmul__ = __mul__

    def inverse(self):
        norm = self.a**2-self.discriminant*self.b**2
        return Quadratic(self.a/norm, -self.b/norm, self.discriminant)

    def __truediv__(self, value):
        return self * self.lift(value).inverse()

    def __rtruediv__(self, value):
        return self.lift(value) * self.inverse()

    def sign(self):
        if not self.b:
            return (self.a > 0)-(self.a < 0)
        if (self.a >= 0 and self.b > 0) or (self.a <= 0 and self.b < 0):
            return 1 if self.b > 0 else -1
        gap = self.a**2 - self.discriminant*self.b**2
        assert gap
        return (1 if self.a > 0 else -1)*(1 if gap > 0 else -1)

    def __lt__(self, value):
        return (self-self.lift(value)).sign() < 0

    def floor(self):
        denominator = lcm(self.a.denominator, self.b.denominator)
        a, b = int(denominator*self.a), int(denominator*self.b)
        radical = isqrt(b*b*self.discriminant)
        if b < 0:
            radical = -radical-1
        return (a+radical)//denominator

    def fractional(self):
        return self-self.floor()


def irrational(caps, tail=3):
    alpha = Quadratic(Fraction(-tail, 2), Fraction(1, 2), tail*tail+4)
    for cap in reversed(caps):
        alpha = 1/(cap+alpha)
    return alpha


def continuants(caps):
    q, p = [1], [0]
    previous_q, previous_p = 0, 1
    for cap in caps:
        q.append(cap*q[-1]+previous_q)
        p.append(cap*p[-1]+previous_p)
        previous_q, previous_p = q[-2], p[-2]
    return q, p


def errors(alpha, q, p):
    return [den*alpha-num for den, num in zip(q, p)]


def digits(n, q):
    result = [0]*(len(q)-1)
    for i in reversed(range(len(result))):
        result[i], n = divmod(n, q[i])
    assert n == 0
    return result


def tiles(alpha, q, signed_error, depth, reflection=None):
    orientation = (-1)**depth
    left_edge = -orientation*signed_error[depth]
    right_edge = -orientation*signed_error[depth-1]
    out = []
    zero, one = alpha.lift(0), alpha.lift(1)
    for n in range(q[depth]):
        lo = n*alpha+orientation*left_edge
        hi = n*alpha+orientation*(right_edge+(n >= q[depth-1])*left_edge)
        if orientation < 0:
            lo, hi = hi, lo
        if reflection is not None:
            lo, hi = reflection-hi, reflection-lo
        lo, hi = lo.fractional(), hi.fractional()
        if lo < hi:
            out.append((lo, hi, n))
        else:
            if lo < one:
                out.append((lo, one, n))
            if zero < hi:
                out.append((zero, hi, n))
    out.sort(key=lambda cell: cell[0])
    assert out[0][0] == zero and out[-1][1] == one
    assert all(left[1] == right[0] for left, right in zip(out, out[1:]))
    return out


def three_sector_widths(signed_error, depth, target_depth):
    sign = (-1)**depth
    e, previous = sign*signed_error[depth], -sign*signed_error[depth-1]
    delta = sign*signed_error[target_depth]
    return e+delta, previous-e-delta, previous-delta


def check_overlay(h, depth, offset, patterned):
    prefix = [h+(i % 2 if patterned else int(i == 1)) for i in range(depth+1)]
    caps = prefix+[1, h*h, 1, 3, 5]
    alpha = irrational(caps, tail=5)
    q, p = continuants(caps)
    signed_error = errors(alpha, q, p)
    target_depth = depth+offset
    target = q[target_depth]-1
    forward = tiles(alpha, q, signed_error, depth)
    backward = tiles(alpha, q, signed_error, depth, target*alpha)
    actual = {}
    i, j = 0, 0
    while i < len(forward) and j < len(backward):
        lo = max(forward[i][0], backward[j][0])
        hi = min(forward[i][1], backward[j][1])
        if lo < hi:
            pair = forward[i][2], backward[j][2]
            actual[pair] = actual.get(pair, 0)+(hi-lo)
        i += hi == forward[i][1]
        j += hi == backward[j][1]
    assert i == len(forward) and j == len(backward)
    Q, old = q[depth], q[depth-1]
    sums = (Q-1, Q+old-1, old-1)
    widths = three_sector_widths(signed_error, depth, target_depth)
    ranges = (range(Q), range(old, Q), range(old))
    expected = {(n, u-n): width for u, width, words in zip(sums, widths, ranges) for n in words}
    assert expected == actual
    return len(actual)


def check_cube(order, start, trial, branch, rng):
    height = 20000*(order+1)**2
    active_caps = [height*factor+rng.randrange(0, 11)
                   for factor in (1, 9, 2, 3, 50, 1)]
    if trial == 1:
        active_caps = [height+int(i % 2) for i in range(6)]
    caps = [1, 2, 1][:start] + active_caps + [1, 1, 7000, 2, 1]
    alpha = irrational(caps, tail=4)
    q, p = continuants(caps)
    E = errors(alpha, q, p)
    center, b = start+3, start+5
    depth = b+1
    target_depth = b+2+trial % 2
    offsets = [q[start]-1]*(order+1) if not trial else [
        rng.randrange(q[start]) for _ in range(order+1)]
    matrix = [[0]*6 for _ in range(order+1)]
    shift = 0
    for pos, cap in enumerate(active_caps):
        m = cap//(1000*(order+1)**2)
        assert m >= 20
        if pos == 3:
            steps = [rng.randint(4*order*m, (4*order+1)*m) for _ in range(order)]
            step_sum = sum(steps)
            shift = 8*order*m
            if branch == 0:
                lower = cap-(4*order**2+order)*m-shift+(order+2)*m
                base = rng.randint(lower, lower+m)
            elif branch == 1:
                base = cap-shift-step_sum
            else:
                base, shift = shift, -shift
        elif pos == 5:
            base, *steps = [rng.randint(m, 2*m) for _ in range(order+1)]
        else:
            steps = [rng.randint(m, 2*m) for _ in range(order)]
            base = rng.randint(cap//3, cap//3+m)
        for row, value in zip(matrix, [base]+steps):
            row[pos] = value
    independent_labels = [offset + sum(value*q[start+i] for i, value in enumerate(row))
                          for offset, row in zip(offsets, matrix)]
    for low, row, n in zip(offsets, matrix, independent_labels):
        assert digits(n, q[:depth+1]) == digits(low, q[:start+1])+row
    shifted_row = list(matrix[0])
    shifted_row[3] += shift
    assert digits(independent_labels[0]+shift*q[center], q[:depth+1]) == (
        digits(offsets[0], q[:start+1])+shifted_row)

    orientation = (-1)**b
    e, previous = orientation*E[b], -orientation*E[b-1]
    future, delta = -orientation*E[b+1], orientation*E[target_depth]
    upper = previous-e
    target = q[b]+q[b-1]-1
    change_in_cube = [0, 0]
    for vertex in product((0, 1), repeat=order):
        chi = (1,)+vertex
        height_weight = sum(vertex)
        guard = sum(on*row[-1] for on, row in zip(chi, matrix))
        n1 = sum(on*n for on, n in zip(chi, independent_labels))-guard*q[b]
        n2 = target-n1
        assert all(q[b-1] <= n < q[b] for n in (n1, n2, n1+shift*q[center], n2-shift*q[center]))
        lo = (guard-1-height_weight)*e+(height_weight+1)*future
        hi = guard*e+(height_weight+1)*future
        assert delta < lo < hi < upper
        assert delta < upper+delta-hi < upper+delta-lo < upper
        for leg, n in enumerate((n1, n2)):
            leg_shift = (-1)**leg*shift
            old, new = digits(n, q[:b+1]), digits(n+leg_shift*q[center], q[:b+1])
            assert old[-1] > 0 and new[-1] > 0
            assert old[:center-1] == new[:center-1]
            assert sum((after-before)*error for before, after, error in zip(old, new, E)) == leg_shift*E[center]
            change_in_cube[leg] += (-1)**height_weight*(sum(new)-sum(old))
    a, sign = caps[center], (-1)**order
    assert tuple(change_in_cube) == ((-sign*a, sign*a), (-sign*a, 0), (0, -a))[branch]
    return 2**order


def column_moments(caps, h, initial):
    # Count, sum of the signed skip count, sum of its square.
    rows = [[int(state == initial), 0, 0] for state in range(3)]
    for cap in reversed(caps):
        out = [[0, 0, 0] for _ in range(3)]
        sign = 1 if cap == h else -1
        options = ([(1, cap, 0), (2, cap+1, 0)],
                   [(1, cap-1, 0), (2, cap, 0)],
                   [(0, 1, sign)])
        for (mass, first, second), edges in zip(rows, options):
            for state, weight, move in edges:
                out[state][0] += weight*mass
                out[state][1] += weight*(first+move*mass)
                out[state][2] += weight*(second+2*move*first+move*move*mass)
        rows = out
    mass, first, second = rows[1]
    shift = 0 if initial == 1 else -2
    return mass, first+shift*mass, second+2*shift*first+shift*shift*mass


def check_secondary_peak(h, alternating):
    j, length = 2, h*h
    active = [h+i % 2 for i in range(length)] if alternating else [
        h+int(i >= length//3) for i in range(length)]
    caps = [h, h+1]+active+[h+1, 2, 1]
    b, D = j+length, j+length+2
    alpha = irrational(caps)
    q, p = continuants(caps)
    E = errors(alpha, q, p)
    widths = three_sector_widths(E, b, D)
    moments = [column_moments(active, h, s) for s in range(3)]
    mass, first, second = (sum(width*moment[i] for width, moment in zip(widths, moments))
                           for i in range(3))
    assert mass == three_sector_widths(E, j, D)[1]
    variance = second/mass-(first/mass)*(first/mass)
    assert (variance-Fraction(length-2, 2*(h+1))).sign() > 0
    assert variance < Fraction(3*length, h)
    # With z=2*pi/(2h+1), Jensen's quadratic loss is at most 32 Var/(2h+1)^2.
    assert 32*variance/(2*h+1)**2 < Fraction(24, h)
    return 1


def main():
    pairs = sum(check_overlay(*args) for args in product((5, 8, 13), (1, 2, 3), (1, 2), (False, True)))
    print(f"{pairs} exact mixed-cap Haar intersections, including shortened endpoint tiles")
    rng = Random(83006)
    samples = list(product(range(2, 7), (1, 2, 3), (0, 1, 2), range(3)))
    vertices = sum(check_cube(*sample, rng) for sample in samples)
    print(f"{len(samples)} full outgoing cube pairs and {vertices} exact vertices with unequal caps")
    peaks = sum(check_secondary_peak(*args) for args in product((16, 24, 32), (False, True)))
    print(f"{peaks} exact locked Haar signed-skip variances and secondary-peak lower bounds")


if __name__ == "__main__":
    main()
