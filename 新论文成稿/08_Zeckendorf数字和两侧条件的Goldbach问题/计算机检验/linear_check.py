# linear_check.py -- computer check of the construction in the proof of the linear bound (Section 6):
#     Omega(N) := z(N) + sum over the ones of floor(gap/2) >= 4m + 18  ==>  N not in E_0(m).
# The construction is implemented literally: parity source (case i: a site with tau >= 4 put first, window [4, m+3]; case ii:
# two reserved ones of different weights; case iii: a type-P device), order of the units (tau >= 2 sites by decreasing tau, level by
# level; tau = 1 sites; triples from runs of gap-1 ones), windows W1 = [k0, k0+m-1] or W2 = [Z+m+1, Z+2m], pool choice X of size
# s in [1, m] and one exchange (or the device switch). Every (x, y) is checked from scratch: Zeckendorf words, val x + val y = N,
# n odd, z(n) = a, kappa = r (mod m).
# Usage: python -I linear_check.py [samples_per_m] [omega_offset] [width]
#   omega_offset (default 18): words with Omega >= 4m + offset are tested; with a smaller offset the construction may fail, and
#   the failures are counted separately (they are not counterexamples, they only show how far the proof is from tight).
#   width: if given, only words with 4m + offset <= Omega <= 4m + offset + width are tested (runs at the boundary).
import random
import sys

F = [1, 2]
while len(F) < 600:
    F.append(F[-1] + F[-2])


def w(j):
    return 0 if j % 3 == 1 else 1


class Fail(Exception):
    pass


def check(N, X, Y, a, r, m, Z):
    xs, ys = sorted(X), sorted(Y)
    for s in (xs, ys):
        if len(set(s)) != len(s):
            return "repeated"
        if any(s[i + 1] - s[i] < 2 for i in range(len(s) - 1)):
            return "adjacent"
        if s and s[0] < 0:
            return "negative"
    n, n2 = sum(F[j] for j in xs), sum(F[j] for j in ys)
    if n + n2 != N:
        return "value"
    if n % 2 == 0:
        return "parity"
    if len(xs) % m != a % m:
        return "z"
    if (len(xs) + len(ys) - Z) % m != r % m:
        return "kappa"
    return None


def construct(P, m):
    """P: positions of the ones of N (descending). Returns {(a, r): (X, Y)}; raises Fail(reason)."""
    Z0 = len(P)
    g = [P[i] - P[i + 1] - 1 for i in range(Z0 - 1)] + [P[-1]]
    tau = [x // 2 for x in g]
    tight = [(i < Z0 - 1 and g[i] % 2 == 0 and g[i] >= 2) for i in range(Z0)]   # full level t = g/2 touches the next one
    excluded = set()          # indices removed from the resource part (reserved ones, device ones)
    reserved = []             # always split, never tied
    device = None             # (configs, delta): configs = [(xs, ys)], two of them, same z-contribution, parities differ
    dev_fixed = None          # extra fixed sites belonging to the device: list of (index, level) with free orientation
    case = None
    if max(tau) >= 4:
        case = "i"
    elif len({w(p) for p in P}) == 2:
        case = "ii"
        u = min((i for i in range(Z0) if w(P[i]) == 0), key=lambda i: tau[i])
        v = min((i for i in range(Z0) if w(P[i]) == 1), key=lambda i: tau[i])
        for i in (u, v):
            excluded.add(i)
            reserved.append(i)
            if i > 0 and tight[i - 1] and tau[i - 1] == g[i - 1] // 2:
                tau[i - 1] -= 1                       # cap: the one above never reaches the tight level
                tight[i - 1] = False
    else:
        case = "iii"
        wt = w(P[0])
        if wt == 0:                                   # all ones at positions = 1 (mod 3); gaps = 2 (mod 3)
            p = P[0]
            if Z0 >= 2 and g[0] == 2:
                device = ([({p}, {P[1]}), ({p - 1}, {p - 1})], 0)
                excluded |= {0, 1}
            elif g[0] >= 5:
                device = ([({p - 3}, {p - 1, p - 4}), ({p - 4}, {p - 1, p - 3})], 2)
                excluded |= {0}
            else:
                raise Fail("iii-0 no device")
        else:                                         # all ones at positions != 1 (mod 3)
            q = next((i for i in range(Z0 - 1) if g[i] >= 3), None)
            if q is not None:
                p = P[q]
                device = ([({p - 1}, {p - 2}), ({p - 2}, {p - 1})], 1)
                excluded |= {q}
            else:
                q = next((i for i in range(Z0 - 2) if g[i] == 2 and g[i + 1] == 2), None)
                if q is None:
                    raise Fail("iii-1 no device")
                p = P[q]
                device = ([({p - 1}, {p - 2}), ({p - 2}, {p - 1})], 2)
                excluded |= {q, q + 1}
                dev_fixed = [(q + 1, 1)]               # S_1 at the next one, kept active (it is tight: tied below if split)
    # resource part
    idx = [i for i in range(Z0) if i not in excluded]
    Q2 = sorted((i for i in idx if tau[i] >= 2), key=lambda i: -tau[i])
    Q1 = [i for i in idx if tau[i] == 1]
    G = [i for i in idx if g[i] <= 1]                  # ones of gap 0 or 1 (a capped one of gap >= 2 is only split)
    Gs = set(G)
    triples = []
    i = 0
    while i < Z0:
        if i in Gs:
            j = i
            while j + 1 < Z0 and (j + 1) in Gs:
                j += 1
            run = list(range(i, j + 1))               # consecutive G-ones: gaps 1 inside (G-ones have gap <= 1)
            for t in range(len(run) // 3):
                triples.append(tuple(run[3 * t: 3 * t + 3]))
            i = j + 1
        else:
            i += 1
    units = []
    for i in Q2:
        units += [("S", i)] * tau[i]
    units += [("S", i) for i in Q1]
    units += [("T", tr) for tr in triples]
    Z = len(idx)
    A = sum(tau[i] for i in idx)
    k0 = 4 if case == "i" else 0
    if Z >= m + 2:
        window = list(range(k0, k0 + m))
    else:
        if case != "i":
            raise Fail("W2 outside case i")
        window = list(range(Z + m + 1, Z + 2 * m + 1))
    if window[-1] > len(units):
        raise Fail("not enough units (%d needed, %d available)" % (window[-1], len(units)))
    delta = device[1] if device else 0
    out = {}
    for k in window:
        level = {}
        trip = []
        for (typ, obj) in units[:k]:
            if typ == "S":
                level[obj] = level.get(obj, 0) + 1
            else:
                trip.append(obj)
        if dev_fixed:
            for (i, t) in dev_fixed:
                level[i] = t
        active = set(level) | {x for tr in trip for x in tr}
        fx, fy = set(), set()          # fixed parts
        pool = []                      # elements: ("free", pos) / ("split", idx) / ("tied", idx, site_idx)
        pairs = {}                     # site idx -> (top, bottom) of its last pair
        for i, t in level.items():
            p = P[i]
            for f in range(1, t):
                pool.append(("free", p - 2 * f + 1))
            pairs[i] = (p - 2 * t + 1, p - 2 * t)
        for tr in trip:
            p = P[tr[0]]
            fx |= {p - 1, p - 4}
            fy |= {p - 1, p - 4}
        dev_ones = set(excluded) - set(reserved)
        for i in range(Z0):
            if i in active or i in dev_ones:
                continue
            up = i - 1
            if up >= 0 and up in level and tight[up] and level[up] == g[up] // 2 and g[up] == 2 * level[up]:
                pool.append(("tied", i, up))
            else:
                pool.append(("split", i))
        if len(pool) < m + 1:
            raise Fail("pool %d < m+1 at k=%d" % (len(pool), k))
        tied_sites = {e[2] for e in pool if e[0] == "tied"}

        def eff_w(e):
            if e[0] == "free":
                return w(e[1])
            if e[0] == "split":
                return w(P[e[1]])
            return 0

        def realise(Xel, dconf):
            X, Y = set(fx), set(fy)
            inx = set()
            for e in pool:
                pos = e[1] if e[0] == "free" else P[e[1]]
                if e in Xel:
                    X.add(pos); inx.add(e)
                else:
                    Y.add(pos)
            for i, (top, bot) in pairs.items():
                if i in tied_sites:
                    e = next(e for e in pool if e[0] == "tied" and e[2] == i)
                    if e in inx:              # tied one in x: the bottom of the pair goes to y
                        X.add(top); Y.add(bot)
                    else:
                        X.add(bot); Y.add(top)
                else:
                    X.add(top); Y.add(bot)
            if device:
                dx, dy = device[0][dconf]
                X |= dx; Y |= dy
            return X, Y

        c0 = len(fx) // 2 * 0 + 2 * len(trip) + len(level) + (1 if device else 0)
        for a in range(m):
            r = (k + delta) % m
            s = next(s for s in range(1, m + 1) if (c0 + s) % m == a)
            Xel = set(pool[:s])
            X, Y = realise(Xel, 0)
            n = sum(F[j] for j in X)
            if n % 2 == 0:
                if device:
                    X, Y = realise(Xel, 1)
                else:
                    ins = [e for e in pool if e in Xel]
                    outs = [e for e in pool if e not in Xel]
                    sw = next(((e1, e2) for e1 in ins for e2 in outs if eff_w(e1) != eff_w(e2)), None)
                    if sw is None:
                        raise Fail("no exchange at k=%d (case %s)" % (k, case))
                    Xel = (Xel - {sw[0]}) | {sw[1]}
                    X, Y = realise(Xel, 0)
            out[(a, r)] = (X, Y)
    return out, case, Z0 + sum(tau), (Z, A)


def omega(P):
    g = [P[i] - P[i + 1] - 1 for i in range(len(P) - 1)] + [P[-1]]
    return len(P) + sum(x // 2 for x in g)


def random_word(rng, m, style):
    """random set of positions (descending) with gap profile depending on style."""
    P = []
    pos = rng.randrange(0, 4)
    Zt = rng.randrange(2, 5 * m + 6)
    for _ in range(Zt):
        P.append(pos)
        if style == 0:
            gap = 1
        elif style == 1:
            gap = rng.choice([1, 1, 1, 2, 3])
        elif style == 2:
            gap = rng.choice([2, 3, 4, 5])
        elif style == 3:
            gap = rng.choice([1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 12, 15])
        elif style == 4:                         # all ones at positions = 1 mod 3
            gap = rng.choice([2, 5])
        else:                                     # positions != 1 mod 3 with small gaps
            gap = rng.choice([1, 2, 2, 2, 3, 4])
        pos += gap + 1
    P = sorted(P, reverse=True)
    if style == 4:
        P = [p - (p % 3) + 1 for p in P]
        P = sorted(set(P), reverse=True)
        P = [p for i, p in enumerate(P) if i == 0 or P[i - 1] - p >= 2]
    if style == 5:
        P2 = []
        for p in sorted(P, reverse=True):
            if p % 3 == 1:
                p += 1
            if not P2 or P2[-1] - p >= 2:
                P2.append(p)
        P = P2
    return P


if __name__ == "__main__":
    samples = int(sys.argv[1]) if len(sys.argv) > 1 else 300
    off = int(sys.argv[2]) if len(sys.argv) > 2 else 18
    width = int(sys.argv[3]) if len(sys.argv) > 3 else 10 ** 9     # only Omega <= 4m + off + width (boundary runs)
    rng = random.Random(20261130)
    tot = bad = constr_fail = 0
    by_case = {}
    for m in range(2, 13):
        for it in range(samples * 6):
            P = random_word(rng, m, it % 6)
            if not P:
                continue
            N = sum(F[p] for p in P)
            if N % 2:
                continue
            if omega(P) < 4 * m + off or omega(P) > 4 * m + off + width:
                continue
            tot += 1
            try:
                res, case, Om, ZA = construct(P, m)
            except Fail as e:
                constr_fail += 1
                if constr_fail <= 5:
                    print("construction failed: m=%d Omega-4m=%d %s word=%s" % (m, omega(P) - 4 * m, e, P[:8]))
                continue
            by_case[case] = by_case.get(case, 0) + 1
            if len(res) != m * m:
                bad += 1
                print("not all pairs", m, P)
                continue
            for (a, r), (X, Y) in res.items():
                e = check(N, X, Y, a, r, m, len(P))
                if e:
                    bad += 1
                    print("FAIL m=%d (a,r)=(%d,%d) %s word=%s" % (m, a, r, e, P))
                    break
    print("Omega >= 4m + %d%s: %d random even N (m = 2..12), by case %s; construction failures %d; invalid assignments %d"
          % (off, "" if width >= 10 ** 9 else " and <= 4m + %d" % (off + width), tot, by_case, constr_fail, bad))
