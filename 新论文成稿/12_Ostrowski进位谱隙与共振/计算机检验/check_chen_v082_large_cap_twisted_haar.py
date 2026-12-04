"""Exact checks for the three Haar sectors and the compensated carry moves."""

from fractions import Fraction
from functools import cmp_to_key
from itertools import product
from math import isqrt
from random import Random


F, G, C = range(3)
ZERO, ONE, ALPHA = (0, 0), (1, 0), (0, 1)


def continuants(cap, depth):
    q, p = [1, cap], [0, 1]
    while len(q) <= depth:
        q.append(cap*q[-1]+q[-2])
        p.append(cap*p[-1]+p[-2])
    return q, p


def add(left, right):
    return left[0]+right[0], left[1]+right[1]


def multiply(a, z):
    return a*z[0], a*z[1]


def subtract(left, right):
    return add(left, multiply(-1, right))


def algebraic_sign(cap, number):
    """The sign of a+b*alpha, evaluated using only integers."""
    a, beta = number
    alpha_part = 2*a-cap*beta
    if not beta:
        return (alpha_part > 0)-(alpha_part < 0)
    if (alpha_part >= 0 and beta > 0) or (alpha_part <= 0 and beta < 0):
        return 1 if beta > 0 else -1
    gap = alpha_part**2 - beta**2*(cap**2+4)
    assert gap != 0
    return (1 if alpha_part > 0 else -1) * (1 if gap > 0 else -1)


def floor_algebraic(cap, number):
    a, beta = number
    root = isqrt(beta**2*(cap**2+4))
    if beta < 0:
        root = -root-1
    return (2*a-cap*beta+root)//2


def mod_one(cap, number):
    return subtract(number, (floor_algebraic(cap, number), 0))


def circle_fragments(cap, lo, hi, label):
    lo, hi = mod_one(cap, lo), mod_one(cap, hi)
    if algebraic_sign(cap, subtract(hi, lo)) > 0:
        return [(lo, hi, label)]
    out = [(lo, ONE, label)]
    if hi != ZERO:
        out.append((ZERO, hi, label))
    return out


def ordered_cylinders(cap, depth, q, p, reflect=None):
    orientation = (-1)**depth
    e = multiply(orientation, (-p[depth], q[depth]))
    previous = multiply(-orientation, (-p[depth-1], q[depth-1]))
    order = cmp_to_key(lambda x, y: algebraic_sign(cap, subtract(x, y)))
    tiles = []
    for label in range(q[depth]):
        digit_is_positive = int(label >= q[depth-1])
        lower = add((0, label), multiply(-orientation, e))
        upper = add((0, label), multiply(orientation, subtract(previous, multiply(digit_is_positive, e))))
        if orientation < 0:
            lower, upper = upper, lower
        if reflect is not None:
            lower, upper = subtract(reflect, upper), subtract(reflect, lower)
        tiles += circle_fragments(cap, lower, upper, label)
    tiles.sort(key=lambda cell: order(cell[0]))
    assert tiles[0][0] == ZERO and tiles[-1][1] == ONE
    assert all(a[1] == b[0] for a, b in zip(tiles, tiles[1:]))
    return tiles


def overlay(cap, left, right):
    order = cmp_to_key(lambda x, y: algebraic_sign(cap, subtract(x, y)))
    out = {}
    i, j = 0, 0
    while i < len(left) and j < len(right):
        lo = max(left[i][0], right[j][0], key=order)
        hi = min(left[i][1], right[j][1], key=order)
        if algebraic_sign(cap, subtract(hi, lo)) > 0:
            pair = left[i][2], right[j][2]
            out[pair] = add(out.get(pair, ZERO), subtract(hi, lo))
        left_ends = left[i][1] == hi
        right_ends = right[j][1] == hi
        i += left_ends
        j += right_ends
    assert i == len(left) and j == len(right)
    return out


def verify_haar_table(cap, depth, target_depth):
    q, p = continuants(cap, target_depth)
    target = q[-1]-1
    e = multiply((-1)**depth, (-p[depth], q[depth]))
    previous = multiply((-1)**(depth-1), (-p[depth-1], q[depth-1]))
    delta = multiply((-1)**depth, (-p[-1], q[-1]))
    left = ordered_cylinders(cap, depth, q, p)
    right = ordered_cylinders(cap, depth, q, p, reflect=(0, target))
    actual = overlay(cap, left, right)
    Q, old = q[depth], q[depth-1]
    lengths = {Q-1: add(e, delta), Q+old-1: subtract(subtract(previous, e), delta),
               old-1: subtract(previous, delta)}
    bounds = {Q-1: range(Q), Q+old-1: range(old, Q), old-1: range(old)}
    expected = {(v, s-v): lengths[s] for s in lengths for v in bounds[s]}
    assert actual == expected
    return len(actual)


def transfer(cap, steps, initial, marker=1):
    row = [int(state == initial) for state in range(3)]
    for _ in range(steps):
        f, g, c = row
        row = [marker*c, cap*f+(cap-1)*g, (cap+1)*f+cap*g]
    return row


def check_guard_counts():
    checks = 0
    for cap in (16, 17, 31, 100):
        left_counts = (cap*(cap-1), (cap-1)**2, cap)
        right_counts = (cap, (cap-1)**2, cap*(cap-1))
        for initial, terminal in product(range(3), repeat=2):
            total = transfer(cap, 7, initial)[terminal]
            main = left_counts[initial]*(cap-1)**3*right_counts[terminal]
            skip = left_counts[initial]*cap**2*right_counts[terminal]
            assert 4*main >= total >= main+skip
            assert Fraction(1, cap) <= Fraction(skip, main) <= Fraction(2, cap)
            checks += 1
    return checks


def nearest(v):
    return (v+Fraction(1, 2))//1


def centered(v):
    return v-nearest(v)


def exact_motif_phase(cap, index, difference, common, xi, eta):
    q, p = continuants(cap, index+1)
    residues = [centered(difference+xi*q[j]+eta*p[j]) for j in (index+1, index, index-1)]
    top, middle, bottom = residues
    ell = top-cap*middle-bottom+cap*difference
    assert ell.denominator == 1
    second = common-difference/2
    motif = -cap*second+(top-cap*middle-bottom)/2
    assert motif == -cap*common+ell/2
    if all(abs(cap*r) <= Fraction(1, 8) for r in residues):
        assert ell == nearest(cap*difference)
    return residues


def check_twist_arithmetic():
    count = 0
    rng = Random(82741)
    for cap in (16, 17, 31, 64):
        for index in range(1, 11):
            q, p = continuants(cap, index+1)
            for _ in range(100):
                phases = [Fraction(rng.randint(-1000, 1000), rng.randint(5, 1000)) for _ in range(4)]
                exact_motif_phase(cap, index, *phases)
                count += 1
            for carry, offset in product(range(-4, 5), (-1, 0, 1)):
                u = Fraction(carry, cap)+Fraction(offset, 16*cap)
                t_plus = Fraction(1, 3*cap)
                goal = Fraction(offset, 16*cap)-u, -u
                det = q[index]*p[index-1]-q[index-1]*p[index]
                xi = (goal[0]*p[index-1]-goal[1]*p[index])/det
                eta = (q[index]*goal[1]-q[index-1]*goal[0])/det
                assert exact_motif_phase(cap, index, u, t_plus, xi, eta) == [
                    0, Fraction(offset, 16*cap), 0]
                count += 1
    return count


def digits(n, q):
    result = [0]*(len(q)-1)
    for i in reversed(range(len(result))):
        result[i], n = divmod(n, q[i])
    assert n == 0
    return result


def compensated_cubes():
    checked = 0
    depth, index, lock = 9, 4, 3
    for dim in range(2, 8):
        cap = 16*dim
        q, p = continuants(cap, depth)
        target = q[-1]-1
        for branch, shift in (("both", 5), ("first", 4), ("second", -4)):
            delta = shift*(q[index]-q[index+2])
            delta_p = shift*(p[index]-p[index+2])
            assert delta % cap == delta_p % cap == 0
            signed = [0, 0]
            for vertex in product((0, 1), repeat=dim):
                total = sum(vertex)
                center = 4+2*total if branch == "second" else cap-2*dim-4+2*total
                word = [cap//2]*depth
                word[index] = center
                n = sum(a*den for a, den in zip(word, q))
                inputs = n, target-n
                outputs = n+delta, target-n-delta
                changed = []
                for leg, (old, new) in enumerate(zip(inputs, outputs)):
                    assert 0 <= new <= target
                    before, after = digits(old, q), digits(new, q)
                    assert before[:lock] == after[:lock] and before[index+3:] == after[index+3:]
                    old_floor = floor_algebraic(cap, (0, old+1))
                    new_floor = floor_algebraic(cap, (0, new+1))
                    assert new_floor-old_floor == (-1)**leg*delta_p
                    changed.append(sum(after)-sum(before))
                if branch == "both":
                    expected = (-cap, cap) if total == dim else (0, 0)
                elif branch == "first":
                    expected = (-cap, 0) if total == dim else (0, 0)
                else:
                    expected = (0, -cap) if total == 0 else (0, 0)
                assert tuple(changed) == expected
                for leg in range(2):
                    signed[leg] += (-1)**total*changed[leg]
                checked += 1
            sign = (-1)**dim
            assert tuple(signed) == {"both": (-sign*cap, sign*cap),
                                     "first": (-sign*cap, 0),
                                     "second": (0, -cap)}[branch]
    return checked


def check_seam():
    for cap in (16, 32, 64, 127):
        length = cap*cap
        ordinary = transfer(cap, length, F, 1)[G]
        alternating = transfer(cap, length, F, -1)[G]
        assert alternating*cap**length > ordinary*(cap-4)**length
    return 4


def check_carrier_height():
    rows, labels = 0, 0
    for cap, depth in product((4, 7, 16, 25), (1, 2, 3)):
        q, p = continuants(cap, depth)
        orientation = (-1)**depth
        limit = (orientation*(p[-2]-p[-1]), orientation*(q[-1]-q[-2]))
        wanted = orientation*(q[-1]-q[-2]), orientation*(p[-1]-p[-2])
        assert algebraic_sign(cap, limit) > 0
        found = []
        first = -q[-1]+(1+q[-1]) % cap
        for a in range(first, q[-1]+1, cap):
            lower = floor_algebraic(cap, (0, a))
            for b in (lower, lower+1):
                if b % cap != cap-1:
                    continue
                error = (-b, a)
                if (algebraic_sign(cap, add(error, limit)) >= 0
                        and algebraic_sign(cap, subtract(limit, error)) >= 0):
                    found.append((a, b))
        assert found == [wanted]
        a, b = wanted
        for label in range(q[-1]):
            z = sum(digits(label, q))
            floor = floor_algebraic(cap, (0, label+1))
            assert (z-a*floor+b*label) % cap == 0
            labels += 1
        rows += 1
    return rows, labels


def main():
    geometry = sum(verify_haar_table(cap, depth, depth+offset)
                   for cap, depth, offset in product((4, 7, 16, 25), (1, 2, 3), (1, 2)))
    print(f"{geometry} exact reflected cylinder pairs in the three Haar sectors")
    print(f"{check_guard_counts()} exact seven-step bridge counts")
    print(f"{check_twist_arithmetic()} rational twist identities")
    print(f"{compensated_cubes()} compensated cube vertices with exact physical and floor labels")
    print(f"{check_seam()} exact alternating-skip lower bounds")
    carriers, labels = check_carrier_height()
    print(f"{carriers} exact minimum carrier heights and {labels} seam label phases")


if __name__ == "__main__":
    main()
