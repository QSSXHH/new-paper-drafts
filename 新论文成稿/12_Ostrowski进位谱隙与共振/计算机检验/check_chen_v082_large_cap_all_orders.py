"""Exact replay of the six-position true-cylinder carry families."""

from itertools import product
from pathlib import Path
from random import Random
from runpy import run_path


source = run_path(str(Path(__file__).with_name("check_chen_v082_large_cap_twisted_haar.py")))
continuants = source["continuants"]
digits = source["digits"]
add = source["add"]
multiply = source["multiply"]
subtract = source["subtract"]
algebraic_sign = source["algebraic_sign"]


def error(q, p, depth):
    return -p[depth], q[depth]


def positive_error(q, p, depth):
    return multiply((-1)**depth, error(q, p, depth))


def strictly_between(h, lo, point, hi):
    return algebraic_sign(h, subtract(point, lo)) > 0 and algebraic_sign(h, subtract(hi, point)) > 0


def outgoing_rows(cap, order, trial, branch, rng):
    # Rows are independent base/step coordinates. Columns are the six positions.
    scale = cap//(1000*(order+1)**2)
    assert scale >= 20
    rows = [[] for _ in range(order+1)]

    def choice(lo, hi):
        if trial == 0:
            return lo
        if trial == 1:
            return hi
        return rng.randint(lo, hi)

    for pos in range(6):
        if pos == 3:
            steps = [choice(4*order*scale, (4*order+1)*scale) for _ in range(order)]
            displacement = 8*order*scale
            if branch == "wrap":
                start = cap-(4*order**2+order)*scale-displacement+(order+2)*scale
                base = choice(start, start+scale)
            elif branch == "upper-touch":
                base = cap-displacement-sum(steps)
            elif branch == "lower-touch":
                base, displacement = displacement, -displacement
            else:
                raise ValueError(branch)
        else:
            steps = [choice(scale, 2*scale) for _ in range(order)]
            if pos == 5:
                base = choice(scale, 2*scale)
            else:
                base = choice(cap//3, cap//3+scale)
        for row, digit in zip(rows, [base]+steps):
            row.append(digit)
    return rows, displacement


def check_sample(cap, order, incoming, trial, branch, rng):
    center, top, outgoing = incoming+3, incoming+5, incoming+6
    final_depth = outgoing+1+trial % 2
    q, p = continuants(cap, final_depth)
    rows, shift = outgoing_rows(cap, order, trial, branch, rng)
    if trial == 0:
        parents = [q[incoming]-1]*(order+1)
    elif trial == 1:
        parents = [0]*(order+1)
    else:
        parents = [rng.randrange(q[incoming]) for _ in range(order+1)]

    descendant = [parent + sum(a*q[incoming+i] for i, a in enumerate(row))
                  for parent, row in zip(parents, rows)]
    moved_base = descendant[0]+shift*q[center]
    actual = [digits(n, q[:outgoing+1]) for n in descendant]
    moved = digits(moved_base, q[:outgoing+1])
    for parent, word, row in zip(parents, actual, rows):
        assert word == digits(parent, q[:incoming+1])+row
    base_expected = list(actual[0])
    base_expected[center] += shift
    assert moved == base_expected
    assert moved[-1] == actual[0][-1] > 0

    e, previous, future = (positive_error(q, p, k) for k in (top, top-1, outgoing))
    delta = multiply((-1)**top, error(q, p, final_depth))
    g_upper = subtract(previous, e)
    target = q[top]+q[top-1]-1
    signed = [0, 0]
    checked = 0
    for vertex in product((0, 1), repeat=order):
        height = sum(vertex)
        active = (1,)+vertex
        low = sum(parent*on for parent, on in zip(parents, active))
        for i in (0, 1):
            low += q[incoming+i]*sum(row[i]*on for row, on in zip(rows, active))
        assert q[incoming+1] <= low < q[incoming+2]
        labels_from_guards = sum(on*(n-row[-1]*q[top])
                                 for on, n, row in zip(active, descendant, rows))
        n1, n2 = labels_from_guards, target-labels_from_guards
        for n in (n1, n2, n1+shift*q[center], n2-shift*q[center]):
            assert q[top-1] <= n < q[top]

        # Both extreme sums of the complete future child intervals.
        guard_sum = sum(row[-1]*on for row, on in zip(rows, active))
        lo = add(multiply(guard_sum-1-height, e), multiply(height+1, future))
        hi = add(multiply(guard_sum, e), multiply(height+1, future))
        for endpoint in (lo, hi):
            assert strictly_between(cap, delta, endpoint, g_upper)
            reflected = subtract(add(g_upper, delta), endpoint)
            assert strictly_between(cap, delta, reflected, g_upper)

        before = [digits(n, q[:top+1]) for n in (n1, n2)]
        after = [digits(n, q[:top+1]) for n in (n1+shift*q[center], n2-shift*q[center])]
        exceptional = (height == order) if branch != "lower-touch" else (height == 0)
        difference = [shift, -shift]
        if exceptional:
            if branch != "lower-touch":
                difference[0] -= cap
            if branch == "lower-touch":
                difference[1] -= cap
            if branch == "wrap":
                difference[1] += cap
        for leg in range(2):
            assert before[leg][:center-1] == after[leg][:center-1]
            assert before[leg][-1] > 0 and after[leg][-1] > 0
            assert sum(after[leg])-sum(before[leg]) == difference[leg]
            signed[leg] += (-1)**height*difference[leg]
            old_label_error = (0, 0)
            new_label_error = (0, 0)
            for position, (a, b) in enumerate(zip(before[leg], after[leg])):
                old_label_error = add(old_label_error, multiply(a, error(q, p, position)))
                new_label_error = add(new_label_error, multiply(b, error(q, p, position)))
            assert subtract(new_label_error, old_label_error) == multiply((-1)**leg*shift, error(q, p, center))
        checked += 1
    sign = (-1)**order
    expected = {"wrap": (-sign*cap, sign*cap), "upper-touch": (-sign*cap, 0),
                "lower-touch": (0, -cap)}
    assert tuple(signed) == expected[branch]
    return checked


def main():
    rng = Random(82006)
    pairs, vertices = 0, 0
    for order, incoming, trial, branch in product(
            range(2, 8), (1, 2, 3), range(6), ("wrap", "upper-touch", "lower-touch")):
        cap = 20000*(order+1)**2 if trial % 2 else 70000*(order+1)**2+17
        vertices += check_sample(cap, order, incoming, trial, branch, rng)
        pairs += 1
    print(f"{pairs} paired outgoing product cylinders, {vertices} exact reflected cube vertices")
    print("Checked extreme whole-child real tails, legal carries, and all three signed phase changes.")


if __name__ == "__main__":
    main()
