"""Exact finite checks for Problem 6.1(iv)(d) and Problem 6.1(i) of Paper IV (v1.8.1).

Run with:
    python3 -I -B verify_problem61.py
"""
from collections import Counter, deque
from fractions import Fraction as F
from itertools import product
from math import gcd

if not __debug__:
    raise RuntimeError("checks require assertions")


def digits(n, q, width=0):
    out = []
    while n or len(out) < width:
        n, a = divmod(n, q)
        out.append(a)
    return tuple(reversed(out))


def value(w, q):
    x = 0
    for a in w:
        x = q * x + a
    return x


def bits(mask):
    while mask:
        x = mask & -mask
        yield x.bit_length() - 1
        mask ^= x


def act(mask, mat):
    y = 0
    for i in bits(mask):
        y |= mat[i]
    return y


def mul(a, b):
    return tuple(act(x, b) for x in a)


def sharp(e):
    recurrent = sum(
        1 << i
        for i, row in enumerate(e)
        if all(e[j] >> i & 1 for j in bits(row))
    )
    return tuple(x & recurrent for x in e)


def closure(gens, identity, compose):
    tab = {identity: ()}
    queue = deque([identity])
    while queue:
        a = queue.popleft()
        for i, b in enumerate(gens):
            c = compose(a, b)
            if c not in tab:
                tab[c] = tab[a] + (i,)
                queue.append(c)
    return tab


def support(maps, size):
    return tuple(sum(1 << j for j in {f[i] for f in maps}) for i in range(size))


def compose_sets(a, b):
    return frozenset(tuple(g[j] for j in f) for g in b for f in a)


def carry(name, a, b, expected, formula):
    # Full state space Sigma, including unreachable and inconsistent flag values.
    q = len(a[0])
    for t in (a, b):
        assert all(
            len(row) == q and (s == 1) == (row[0] == 1)
            for s, row in enumerate(t)
        )
    two = range(2)
    sig = list(product(two, range(len(a)), range(len(b)), two, two))
    index = {s: i for i, s in enumerate(sig)}
    size = len(sig)
    v = 1 << index[0, 1, 1, 1, 1]
    u = index[0, 0, 0, 0, 0]

    def step(state, d, x):
        c, s, t, left, right = state
        neg, y = divmod(d - c - x, q)
        assert neg in (-1, 0) and d - x - c == y - q * (-neg)
        return index[-neg, a[s][x], b[t][y], left | (x != 0), right | (y != 0)]

    fs = [[tuple(step(s, d, x) for s in sig) for x in range(q)] for d in range(q)]
    matrices = [support(g, size) for g in fs]
    one = tuple(1 << i for i in range(size))
    mon = closure(matrices, one, mul)
    idems = {e: sharp(e) for e in mon if mul(e, e) == e}
    assert all(mul(h, h) == h and mul(e, h) == h for e, h in idems.items())
    trans = [(d, d) for d in matrices] + list(idems.items())
    rows = closure(
        trans,
        (1 << u, 1 << u),
        lambda p, g: (act(p[0], g[0]), act(p[1], g[1])),
    )
    failures = []
    for (s, t), path in rows.items():
        assert t & ~s == 0
        for d in range(1, q):
            if act(s, matrices[d]) & v and not act(t, matrices[d]) & v:
                failures.append(path + (d,))
    assert (not failures) == expected
    print(
        name,
        "Sigma",
        size,
        "monoid",
        len(mon),
        "idempotents",
        len(idems),
        "pair_rows",
        len(rows),
        "bad_last_steps",
        len(failures),
    )
    if failures:
        path = min(failures, key=lambda p: (len(p), p))
        parts = [
            str(i) if i < q else "(" + "".join(map(str, mon[trans[i][0]])) + ")^j"
            for i in path
        ]
        print("  first MP failure (low first)", " ".join(parts))

    # Enriched deterministic transformation-set monoid F(w).
    full = closure(
        [frozenset(g) for g in fs],
        frozenset([tuple(range(size))]),
        compose_sets,
    )
    rank = min(len(set(f)) for block in full for f in block)
    images = {
        frozenset(f)
        for block in full
        for f in block
        if len(set(f)) == rank
    }
    assert all(
        frozenset(f[i] for i in image) in images
        for g in fs
        for f in g
        for image in images
    )

    def minimum(t):
        actions = list(zip(*t))
        ident = tuple(range(len(t)))
        group = closure(actions, ident, lambda f, g: tuple(g[j] for j in f))
        return min((len(set(f)), len(w)) for f, w in group.items())

    ra, la = minimum(a)
    rb, lb = minimum(b)
    assert rank == ra * rb
    length = 3 + la + lb

    # Verify uniform minimal-rank reachability at length L and coupled partial-sum bounds.
    intervals = {}
    for w in product(range(q), repeat=length):
        blk = frozenset([tuple(range(size))])
        for d in w:
            blk = compose_sets(blk, fs[d])
        intervals[w] = {frozenset(f) for f in blk if len(set(f)) == rank}
        assert intervals[w] and intervals[w] <= images

    cases = 0
    for w, ends in intervals.items():
        for pre in ((), (0,), (1, 0, 0, 1), (0, 1) * 4):
            for target in (
                v,
                sum(1 << i for i in range(size) if sig[i][0] == 0),
                sum(1 << i for i in range(size) if sig[i][1] == 1),
            ):
                h = [int(target >> i & 1) for i in range(size)]
                earlier = h
                for d in reversed(pre + w):
                    earlier = [sum(earlier[f[i]] for f in fs[d]) for i in range(size)]
                for src, dst in product(images, ends):
                    z = sorted(earlier[i] for i in src)
                    y = sorted(h[i] for i in dst)
                    for l in range(1, rank + 1):
                        assert sum(z[:l]) >= q ** len(pre) * sum(y[:l])
                        cases += 1
    print(
        "  reset length",
        length,
        "targets",
        len(intervals),
        "partial-sum inequalities",
        cases,
    )

    projections = set()
    certified = idcount = 0
    for blk in full:
        e = support(blk, size)
        projections.add(e)
        low = [f for f in blk if len(set(f)) == rank]
        if low and compose_sets(blk, blk) == blk:
            idcount += 1
            rr = support(low, size)
            assert all(not (x & ~y) for x, y in zip(idems[e], rr))
            certified += sum(x.bit_count() for x in idems[e])
    assert projections == set(mon) and idcount
    print(
        "  enriched",
        len(full),
        "min_rank",
        rank,
        "images",
        len(images),
        "eligible_idempotents",
        idcount,
        "sharp_edges_lifted",
        certified,
    )

    def count(n):
        dist = {u: 1}
        for d in digits(n, q)[::-1]:
            new = Counter()
            for s, z in dist.items():
                for f in fs[d]:
                    new[f[s]] += z
            dist = new
        assert sum(dist.values()) == q ** len(digits(n, q))
        return sum(dist.get(i, 0) for i in bits(v))

    def accepted(t, x):
        s = 0
        for d in digits(x, q)[::-1]:
            s = t[s][d]
        return s == 1

    for n in range(1, 257):
        assert count(n) == sum(
            accepted(a, x) and accepted(b, n - x) for x in range(1, n)
        )
    vals = []
    for j in range(1, 81):
        n, target = formula(j)
        assert count(n) == target
        if j <= 6:
            vals.append(target)
    print("  direct N=1..256, formula j=1..80, first six", vals)


def mp_tests():
    parity = ((0, 1), (1, 0))
    power = ((0, 1), (1, 2), (2, 2))
    carry("binary odd/odd", parity, parity, True, lambda j: (4**j - 1, 4**j // 2))
    carry("binary powers", power, power, False, lambda j: (2**j, 1))
    carry("binary odd/power", parity, power, False, lambda j: (2**j, (j + 1) // 2))


def ordinary_control():
    # Three-state row-stochastic control (states A, B, C).
    probs = (((0, 0), (1, 2), (2, 2)), ((0, 1), (0, 0), (1, 1)))
    a, b = tuple(
        tuple(sum(1 << j for j in set(row)) for row in mat) for mat in probs
    )
    mon = closure([a, b], (1, 2, 4), mul)
    idem = [e for e in mon if mul(e, e) == e]
    assert all(e[0] & 1 for e in mon) and all(sharp(e)[0] & 1 for e in idem)
    z, raw = mul(sharp(a), b), mul(a, b)
    assert mul(a, a) == a and mul(z, z) == z
    raw = mul(raw, raw)
    assert mul(raw, raw) == raw and raw[0] & 1 and not sharp(z)[0] & 1
    for n in range(1, 19):
        row = (1, 0, 0)
        for d in ([0] * n + [1]) * n:
            row = tuple(
                sum(x * edges.count(j) for x, edges in zip(row, probs[d]))
                for j in range(3)
            )
        t = F(1, 2**n)
        p = t / (F(1, 2) + t)
        assert F(row[0], sum(row)) == p + (1 - p) * (F(1, 2) - t) ** n > 0
    a_maps = list(product(*(set(x) for x in probs[0])))
    b_maps = list(product(*(set(x) for x in probs[1])))
    assert all(f[0] == 0 and f[2] == 2 for f in a_maps)
    assert any(
        len({g[f[i]] for i in range(3)}) == 1 for f in b_maps for g in b_maps
    )
    print(
        "ordinary control: flat pass, nested fail, monoid",
        len(mon),
        "idempotents",
        len(idem),
        "n=1..18",
    )


# Base-5 components of Proposition 4.73 (MSD-first; additive phase in Z/2Z).
T = (
    (
        ((2, 2, 3, 2, 1), (2, 0, 3, 2, 1), (2, 2, 3, 2, 0), (2, 0, 3, 2, 0)),
        ((0, 0, 0, 1, 1), (0, 0, 1, 0, 0), (0, 0, 0, 1, 1), (0, 0, 1, 0, 0)),
    ),
    (
        ((0, 0, 0, 0, 1), (0, 0, 1, 0, 1)),
        ((0, 0, 1, 1, 1), (0, 0, 1, 0, 0)),
    ),
)
starts = (2, 0)


def read(i, s, word):
    d, label = T[i]
    g = 0
    for x in word:
        g ^= label[s][x]
        s = d[s][x]
    return s, g


def bkm(i):
    base = starts[i]
    states = range(len(T[i][0]))
    change = 3 - i
    assert all(read(i, s, (0,)) == read(i, s, (0, 0)) == (base, 0) for s in states)
    assert [read(i, base, (d,)) for d in (0, 1, change)] == [
        (base, 0),
        (base, 0),
        (base, 1),
    ]
    tails = {}
    for length in range(3):
        for w in product(range(5), repeat=length):
            tails.setdefault(read(i, base, w)[0], w)
    assert set(tails) == set(states)
    witnesses = [(2,), (4, 2)] if not i else [(3,)]
    assert (
        len({tuple(read(i, s, w + (0,))[1] for w in witnesses) for s in states})
        == len(states)
    )
    cycle = (1, 4) if not i else (2,)
    assert [read(i, s, cycle)[0] for s in (0, 1)] == [0, 1]
    groups = set(product(states, range(2)))
    for l in range(5, 10):
        for s in states:
            reached = set()
            for _, v in tails.items():
                for j in (1, change):
                    w = (0, 0, j) + (1,) * (l - 3 - len(v)) + v
                    w2 = (0, 1) + w[2:]
                    assert len(w) == l and read(i, s, w) == read(i, s, w2)
                    assert value(w2, 5) - value(w, 5) == 5 ** (l - 2)
                    assert gcd(value(w, 5), value(w2, 5)) in {
                        5**a for a in range(l - 1)
                    }
                    reached.add(read(i, s, w))
            assert reached == groups
    print(
        "T" + str(i + 1),
        "synchronizer 0, root",
        base,
        "tails",
        list(tails.values()),
        "inequivalent",
        len(states),
        "cycle",
        cycle,
        "BKM T1-T3 lengths 5..9 OK",
    )


def reflected(s, gamma, d):
    a, u, v, h = s
    aa, g = read(0, a, (d,))
    if d == gamma:
        b, j = read(1, u, (0,))
        c, k = read(1, v, (4,))
        return (aa, b, c, h ^ j ^ k), g ^ j
    t = int(d > gamma)
    b, j = read(1, (u, v)[t], ((gamma - d) % 5,))
    c, k = read(1, (u, v)[t], ((gamma - d - 1) % 5,))
    return (aa, b, c, j ^ k), g ^ (t * h) ^ j


def block(s, target, raw):
    r = 0
    for gamma, d in zip(target, raw, strict=True):
        s, z = reflected(s, gamma, d)
        r ^= z
    return s, r


def reachable(initial, step):
    seen = {initial}
    todo = deque([initial])
    while todo:
        for s, _ in step[todo.popleft()]:
            if s not in seen:
                seen.add(s)
                todo.append(s)
    return seen


def linear(start, transitions):
    for theta, slope in product(range(2), repeat=2):
        beta = {start: 0}
        todo = deque([start])
        good = True
        while good and todo:
            s = todo.popleft()
            for d, (t, g) in enumerate(transitions[s]):
                b = beta[s] ^ g ^ theta ^ (slope * (d % 2))
                if t not in beta:
                    todo.append(t)
                    beta[t] = b
                elif beta[t] != b:
                    good = False
                    break
        if good:
            return True
    return False


def reflection_tests():
    all_states = list(product(range(4), range(2), range(2), range(2)))
    init = (2, 0, 0, 0)
    counter = 0
    for l in (1, 2):
        base = 5**l
        hits = []
        words = [digits(d, 5, l) for d in range(base)]
        for gamma, t in enumerate(words):
            rows = {s: [block(s, t, w) for w in words] for s in all_states}
            for (a, u, v, h), row in rows.items():
                for x, ((aa, b, c, z), g) in enumerate(row):
                    first, sign = read(0, a, words[x])
                    assert first == aa
                    for borrow in range(2):
                        out = int(x + borrow > gamma)
                        y = gamma - x - borrow + base * out
                        end, f = read(1, (u, v)[out], words[y])
                        assert (b, c)[borrow] == end and g ^ (borrow * z) == sign ^ f ^ (
                            out * h
                        )
                        counter += 1
            star = int(gamma == 0)
            sync = (0, (gamma - int(star > gamma)) % base, star)
            img = set(all_states)
            for d in sync:
                img = {rows[s][d][0] for s in img}
            assert len(img) == 1
            root = next(iter(img))
            if linear(root, rows):
                hits.append(gamma)
            if (l, gamma) == (2, 9):
                part = reachable(init, rows)
                assert len(part) == 6 and all(
                    g == 1 for s in part for _, g in rows[s]
                )
                print(
                    "25/9 reachable",
                    sorted(part),
                    "constant negative edges",
                    len(part) * base,
                )
        print("base", base, "linear reflected terminal products", hits)
        assert hits == ([] if l == 1 else [9, 21])
    print("reflection identities incl. both borrows", counter)
    for k in range(1, 4):
        n = 25**k
        c = 9 * (n - 1) // 24
        assert c % 2 == k % 2
        for x in range(n):
            y = (c - x) % n
            assert read(0, 2, digits(x, 5))[1] ^ read(1, 0, digits(y, 5))[1] == k % 2
    print("complete cyclic reflection K=1..3 checked independently")


def fixed_cylinders(i, l):
    ans = [[], []]
    for x in range(5**l - 2):
        tests = [
            (read(i, s, digits(x, 5, l)), read(i, s, digits(x + 2, 5, l)))
            for s in range(len(T[i][0]))
        ]
        values = {a ^ b for (_, a), (_, b) in tests}
        if len(values) == 1 and all(s == t for (s, _), (t, _) in tests):
            ans[next(iter(values))].append(x)
    return ans


def stabilizer_tests():
    zero, one = fixed_cylinders(1, 2)
    assert zero == [8, 21] and one == [0, 1, 3, 5, 6, 13, 15, 16, 18, 22]
    possible = []
    for h in range(1, 26):
        if gcd(h, 5) > 1:
            continue
        if not any(
            abs((y - x) * h - 25 * j) < h
            for x in zero
            for y in one
            for j in range(-h, h + 1)
        ):
            possible.append(h)
    print(
        "T2 increment +2, length-2 cylinders",
        zero,
        one,
        "possible stabilizer orders",
        possible,
    )
    assert possible == [1, 2]
    assert F(21, 24) - F(9, 24) == F(1, 2)


def local_windows():
    a, b = (fixed_cylinders(i, 3) for i in range(2))
    win = {}
    for left, right in zip(a, reversed(b)):
        for x, y in product(left, right):
            win[(x + y + 2) % 125] = x
    rem = sorted(set(range(125)) - win.keys())
    assert rem == [2, 27, 34, 45, 46, 52, 77, 102, 108, 109, 112, 120]
    print("3-place residuals", rem)
    counts = Counter()
    for c in range(5**6):
        for borrow in (0, 1):
            for j in range(4):
                p = 5**j
                for low in sorted({0, p - 1}):
                    segment = ((c - borrow - low) // p) % 125
                    if segment not in win:
                        continue
                    x = low + p * win[segment]
                    y = (c - borrow - x) % 5**6
                    assert x + 2 * p < 5**6 and y >= 2 * p
                    assert x // (125 * p) == (x + 2 * p) // (125 * p)
                    assert y // (125 * p) == (y - 2 * p) // (125 * p)
                    assert (x + borrow > c) == (x + 2 * p + borrow > c)
                    assert (y - 2 * p) == (c - borrow - x - 2 * p) % 5**6
                    changes = []
                    for i, (lo, hi) in enumerate(((x, x + 2 * p), (y - 2 * p, y))):
                        before, after = digits(lo, 5, 6), digits(hi, 5, 6)
                        ds = set()
                        for s in range(len(T[i][0])):
                            left_end, b0 = read(i, s, before)
                            right_end, b2 = read(i, s, after)
                            assert left_end == right_end
                            ds.add(b0 ^ b2)
                        assert len(ds) == 1
                        changes.append(ds.pop())
                    assert changes[0] ^ changes[1] == 1
                    counts[j] += 1
                    break
                else:
                    continue
                break
            else:
                counts["survivors"] += 1
                counts[digits(c, 5, 6)] += 1
                assert c // 625 == c // 25 % 25
    exceptions = sorted(value(k, 5) for k in counts if isinstance(k, tuple))
    assert exceptions == [5858, 5859, 5860, 13670, 13671, 13672]
    assert [counts[i] for i in range(4)] + [counts["survivors"]] == [
        28250,
        2800,
        160,
        32,
        8,
    ]
    print(
        "6 digits both borrows, certificates by j",
        [counts[i] for i in range(4)],
        "surviving (C,beta)",
        counts["survivors"],
        "C",
        [digits(x, 5, 6) for x in exceptions],
    )
    for c, b in product(range(25), range(2)):
        x = (c - b) % 5
        y = (c - b - x) % 25
        for i, w in enumerate((x, y)):
            assert len({read(i, s, digits(w, 5, 2))[0] for s in range(len(T[i][0]))}) == 1
    for k in range(2, 129):
        d = 2 ** (k - 1).bit_length()
        r = 0
        while 25**r < d:
            r += 1
        assert gcd(d, 5**8) == 1 and 25 ** (r + 1) // 2 >= d
        assert len({(5**8 * v) % d for v in range(d)}) == d
    print("all 50 sync pads, length bound arithmetic k=2..128 OK")


def main():
    mp_tests()
    ordinary_control()
    bkm(0)
    bkm(1)
    reflection_tests()
    stabilizer_tests()
    local_windows()
    print("ALL FINITE CHECKS PASSED")


if __name__ == "__main__":
    main()
