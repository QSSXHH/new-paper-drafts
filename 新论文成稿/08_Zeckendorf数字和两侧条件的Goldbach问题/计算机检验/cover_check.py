# cover_check.py -- computer check of the finiteness proof (the long-gap lemma and the theorem on many ones).
#  (A) The construction of the theorem (z(N) >= 4m+1 => N not in E_0(m)) is run on random even N: greedy sites (S_1)/(L)/(T),
#      bottom block, decoupler, pool. For every (a, r) in (Z/m)^2 it builds (x, y) as in the proof and checks: x, y Zeckendorf words,
#      val x + val y = N, n = val x odd, z(n) = a, kappa = r (mod m).
#  (B) The construction of the long-gap lemma (a gap >= 4m+3) on random even N, the same checks (for some of them the long gap
#      is exactly 4m+3; their number is printed).
#  (C) Consistency with the exact lists of E_0(m), m <= 7: every element has z(N) <= 4m and all gaps (internal and bottom) <= 4m+2.
# Reads e0_m2.log ... e0_m5.log, e0_quotient_m6.log, e0_quotient_m7.log from this folder.  Run: python -I cover_check.py
import ast
import random

rng = random.Random(2026)
F = [1, 2]
while len(F) < 400:
    F.append(F[-1] + F[-2])


def w(j):                       # F_j mod 2
    return 0 if j % 3 == 1 else 1


def check(N, X, Y, a, r, m, Z):
    xs, ys = sorted(X), sorted(Y)
    if any(xs[i + 1] - xs[i] < 2 for i in range(len(xs) - 1)):
        return "x not Zeckendorf"
    if any(ys[i + 1] - ys[i] < 2 for i in range(len(ys) - 1)):
        return "y not Zeckendorf"
    if len(set(xs)) != len(xs) or len(set(ys)) != len(ys):
        return "repeated digit"
    if min(xs + ys) < 0:
        return "negative position"
    n = sum(F[j] for j in xs)
    n2 = sum(F[j] for j in ys)
    if n + n2 != N:
        return "value"
    if n % 2 == 0 or n2 < 1:
        return "parity/size"
    if len(xs) % m != a % m:
        return "z"
    if (len(xs) + len(ys) - Z) % m != r % m:
        return "kappa"
    return None


def pick_pool(pool, s, par):
    """X subset of pool with |X| = s and sum of w over X = par (mod 2), leaving pool \\ X non-empty; or None."""
    o = [j for j in pool if w(j) == 1]
    e = [j for j in pool if w(j) == 0]
    if s >= len(pool):
        return None
    for t1 in range(0, min(s, len(o)) + 1):
        t0 = s - t1
        if t0 <= len(e) and t1 % 2 == par:
            return set(o[:t1] + e[:t0])
    return None


def cover(b_ones, m):
    """b_ones: positions of ones (any order). Returns dict (a,r)->(X,Y) or raises."""
    P = sorted(b_ones, reverse=True)
    Z = len(P)
    g = [P[i] - P[i + 1] - 1 for i in range(Z - 1)]
    sites, skipped = [], []
    i = 0
    while len(sites) < m - 1:
        if g[i] >= 3:
            sites.append(("G", P[i])); i += 1
        elif g[i] == 2:
            sites.append(("L", P[i], P[i + 1])); i += 2
        elif g[i + 1] == 1:
            sites.append(("T", P[i], P[i + 1], P[i + 2])); i += 3
        else:
            skipped.append(P[i]); i += 1
    Rb = P[i:]
    assert len(Rb) >= m + 4, "bottom block too small"
    ws = {w(j) for j in Rb}
    D = None
    used = set()
    if ws == {1}:
        q = Rb
        h = [q[0] - q[1] - 1, q[1] - q[2] - 1]
        i0 = 0 if h[0] >= 2 else 1
        assert h[i0] >= 2
        if h[i0] >= 3:
            p = q[i0]
            D = ("G", p, [({p - 1}, {p - 2}), ({p - 2}, {p - 1})], 1)     # options (x-part, y-part), delta
            used = {p}
        else:
            p, p3 = q[i0], q[i0 + 1]
            D = ("L", p, [({p - 2}, {p - 1, p - 3}), ({p - 1, p - 3}, {p - 2})], 1)
            used = {p, p3}
    elif ws == {0}:
        q = Rb
        h1 = q[0] - q[1] - 1
        assert h1 % 3 == 2
        p = q[0]
        if h1 == 2:
            D = ("Dpair", p, [({p}, {p - 3}), ({p - 1}, {p - 1})], 0)
            used = {p, p - 3}
        else:
            assert h1 >= 5
            D = ("S2", p, [({p - 3}, {p - 1, p - 4}), ({p - 4}, {p - 1, p - 3})], 2)
            used = {p}
    pool0 = [j for j in Rb if j not in used] + skipped
    out = {}
    for a in range(m):
        for r in range(m):
            delta = D[3] if D else 0
            k = (r - delta) % m
            X, Y = set(), set()
            for s_ in sites[:k]:
                if s_[0] == "G":
                    X.add(s_[1] - 1); Y.add(s_[1] - 2)
                elif s_[0] == "L":
                    p = s_[1]; X |= {p - 1, p - 3}; Y.add(p - 2)
                else:
                    p = s_[1]; X |= {p - 1, p - 4}; Y |= {p - 1, p - 4}
            pool = pool0 + [j for s_ in sites[k:] for j in s_[1:]]
            opts = D[2] if D else [(set(), set())]
            found = None
            for (dx, dy) in opts:
                base_z = len(X) + len(dx)
                base_par = (sum(F[j] for j in X) + sum(F[j] for j in dx)) % 2
                for s in range(1, m + 2):
                    if (base_z + s) % m != a % m:
                        continue
                    Xp = pick_pool(pool, s, (1 - base_par) % 2)
                    if Xp is not None:
                        found = (X | dx | Xp, Y | dy | (set(pool) - Xp))
                        break
                if found:
                    break
            if not found:
                raise AssertionError("no assignment for (a,r)=(%d,%d)" % (a, r))
            out[(a, r)] = found
    return out, Z


def random_word(L, dens):
    ones, j = [], L - 1
    while j >= 0:
        if rng.random() < dens:
            ones.append(j)
            j -= 2 + (rng.randrange(0, 4) if rng.random() < 0.4 else 0)
        else:
            j -= 1
    return ones


# (A)
tests = fails = 0
special = []
for m in range(2, 8):
    for it in range(1500):
        mode = it % 4
        if mode == 0:            # all ones at positions = 1 mod 3 (F even), gaps 2 or 5
            L = 3 * (4 * m + 6) + 2
            ones, j = [], 3 * rng.randrange(6 * m + 6, 6 * m + 12) + 1
            while j >= 1:
                ones.append(j); j -= 3 * rng.choice([1, 1, 2])
        elif mode == 1:          # all ones at positions != 1 mod 3
            ones, j = [], 3 * (6 * m) + rng.choice([0, 2])
            while j >= 0:
                ones.append(j)
                nxt = [d for d in (2, 3, 4, 6) if (j - d) >= 0 and (j - d) % 3 != 1]
                if not nxt:
                    break
                j -= rng.choice(nxt)
        elif mode == 2:          # alternating with defects
            ones = list(range(rng.randrange(8 * m + 2, 10 * m + 4), -1, -2))
            for _ in range(rng.randrange(0, 3)):
                if len(ones) > 3:
                    ones.pop(rng.randrange(1, len(ones) - 1))
        else:
            ones = random_word(rng.randrange(10 * m, 16 * m), 0.6)
        N = sum(F[j] for j in ones)
        if N % 2 or len(ones) < 4 * m + 1:
            continue
        tests += 1
        try:
            res, Z = cover(ones, m)
            for (a, r), (X, Y) in res.items():
                e = check(N, X, Y, a, r, m, Z)
                if e:
                    fails += 1
                    special.append((m, N, a, r, e))
                    break
        except AssertionError as ex:
            fails += 1
            special.append((m, N, str(ex)))
print("(A) covering construction: %d random even N with z(N) >= 4m+1 (m = 2..7), failures %d" % (tests, fails), special[:3])

# (B) long gap
tests = fails = exact = 0
for m in range(2, 8):
    for it in range(800):
        c = 4 * m + 3 + rng.randrange(0, 5)
        p = c + rng.randrange(0, 20)
        low = random_word(p - c, 0.5) if p - c > 0 else []
        high = [j + p + 2 for j in random_word(rng.randrange(0, 30), 0.5)]
        ones = sorted(set(low + [p] + high), reverse=True)
        if any(0 < ones[i] - ones[i + 1] < 2 for i in range(len(ones) - 1)):
            continue
        N = sum(F[j] for j in ones)
        if N % 2:
            continue
        tests += 1
        ip = ones.index(p)
        g = p - ones[ip + 1] - 1 if ip + 1 < len(ones) else p
        assert g >= 4 * m + 3
        exact += (g == 4 * m + 3)
        Z = len(ones)
        ok = True
        for a in range(m):
            for r in range(m):
                t = next(t for t in range(m + 2, 2 * m + 2) if t % m == r % m)
                outs = [p - 2 * i + 1 for i in range(1, t + 1)] + [p - 2 * t]
                free = outs[:-2]
                done = False
                for side in (0, 1):
                    lastx = {outs[-2]} if side == 0 else {outs[-1]}
                    lasty = {outs[-1]} if side == 0 else {outs[-2]}
                    for s in range(1, m + 1):
                        if (1 + s) % m != a % m:
                            continue
                        base_par = sum(F[j] for j in lastx) % 2
                        Xp = pick_pool(free, s, (1 - base_par) % 2)
                        if Xp is None:
                            continue
                        X = lastx | Xp
                        Y = lasty | (set(free) - Xp) | (set(ones) - {p})
                        if check(N, X, Y, a, r, m, Z) is None:
                            done = True
                            break
                    if done:
                        break
                if not done:
                    ok = False
        if not ok:
            fails += 1
print("(B) long-gap construction: %d random even N with a gap >= 4m+3 (m = 2..7; %d with the gap exactly 4m+3), failures %d"
      % (tests, exact, fails))

# (C) consistency with the exact lists
for m, path in ((2, "e0_m2.log"), (3, "e0_m3.log"), (4, "e0_m4.log"),
                (5, "e0_m5.log"), (6, "e0_quotient_m6.log"), (7, "e0_quotient_m7.log")):
    line = [l for l in open(path) if l.startswith("elements:")][0]
    E = ast.literal_eval(line.split(":", 1)[1].strip())
    maxz = maxgap = 0
    for N in E:
        ones, x = [], N
        for j in range(len(F) - 1, -1, -1):
            if F[j] <= x:
                ones.append(j); x -= F[j]
        maxz = max(maxz, len(ones))
        gaps = [ones[i] - ones[i + 1] - 1 for i in range(len(ones) - 1)] + [ones[-1]]
        maxgap = max(maxgap, max(gaps))
    print("(C) m=%d: |E_0|=%d, max z(N) = %d (bound 4m = %d), max gap = %d (bound 4m+2 = %d), largest element has %d digits"
          " (bound 4m(4m+3) = %d)" % (m, len(E), maxz, 4 * m, maxgap, 4 * m + 2, next(j for j in range(len(F)) if F[j] > E[-1]),
                                      4 * m * (4 * m + 3)))
