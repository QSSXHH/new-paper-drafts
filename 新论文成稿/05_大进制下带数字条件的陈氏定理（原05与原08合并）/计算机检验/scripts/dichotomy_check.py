# X1 task 40: checks for dichotomy.tex (integer arithmetic only).
#  (1) the reachable set of kappa is the interval [lo, hi] given by the explicit formulas;
#  (2) zero counts of (n = a mod g, kappa = kappa0 mod M) occur exactly when kappa0 is outside [lo, hi] mod M (K >= K0);
#  (3) the zero lists for N < 10^6 (b = 5, 7) agree with the prediction.
import os, random
from math import gcd
import importlib.util
HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('automaton', os.path.join(HERE, 'automaton.py'))
aut = importlib.util.module_from_spec(spec); spec.loader.exec_module(aut)
lines = []
def say(s=''):
    print(s); lines.append(s)

def Rset(N0, b, rule):
    if rule == 'p':
        return [r for r in range(b) if gcd(r, b) == 1]
    return [r for r in range(b) if gcd(r, b) == 1 and gcd((N0 - r) % b, b) == 1]

def lo_hi(N, b, rule):
    d = aut.digits(N, b); K = len(d)
    R = Rset(d[0], b, rule)
    R0 = [r for r in R if r <= d[0]]; R1 = [r for r in R if r > d[0]]
    if not R:
        return None
    if R0:
        lo = 0
    else:
        nu0 = next((i for i in range(1, K - 1) if d[i] != 0), K - 1)
        lo = nu0
    if R1:
        hi = K - 1
    else:
        nub = next((i for i in range(1, K - 1) if d[i] != b - 1), K - 1)
        hi = K - 1 - nub
    return lo, hi

def joint_counts(N, b, m, rule):
    """counts[(n mod g, kappa mod M)] over 1 <= n <= N-1 with the rule (automaton)."""
    g = gcd(m, b - 1); M = m // g
    Nd = aut.digits(N, b)
    cur = {(0, 0, 0): 1}
    for i, Ni in enumerate(Nd):
        nxt = {}
        for (beta, k, s), c in cur.items():
            for dd in range(b):
                bp = 1 if dd + beta > Ni else 0
                e = Ni - dd - beta + b * bp
                if i == 0:
                    if gcd(dd, b) != 1: continue
                    if rule == 'pp' and gcd(e, b) != 1: continue
                key = (bp, (k + bp) % M, (s + dd) % g)
                nxt[key] = nxt.get(key, 0) + c
        cur = nxt
    out = {}
    for (beta, k, s), c in cur.items():
        if beta == 0:
            out[(s, k)] = out.get((s, k), 0) + c
    # n = N is excluded under rule pp automatically; under rule p remove it if counted
    if rule == 'p' and gcd(N % b, b) == 1:
        key = (sum(aut.digits(N, b)) % g, 0)
        out[key] -= 1
    return out, g, M

# (1) interval and formula
random.seed(40)
bad = 0; tot = 0
for b in (3, 5, 7, 10, 11, 31):
    for rule in ('p', 'pp'):
        for trial in range(300):
            K = random.randrange(2, 14)
            mode = trial % 4
            if mode == 0:
                N = random.randrange(b ** (K - 1), b ** K)
            elif mode == 1:
                N = sum(random.choice((0, b - 1)) * b ** i for i in range(K - 1)) + random.randrange(1, b) * b ** (K - 1)
            elif mode == 2:
                N = sum(random.choice((0, 0, 0, 1, b - 1, b - 2)) * b ** i for i in range(K - 1)) + random.randrange(1, b) * b ** (K - 1)
            else:
                j = random.randrange(1, K)
                N = random.randrange(1, b) * b ** (K - 1) + random.randrange(0, b) + (random.randrange(0, b ** (K - 1 - j) if K - 1 - j > 0 else 1) * b ** j if j < K - 1 else 0)
            if N < 2: continue
            if not Rset(N % b, b, rule): continue
            kc = aut.kappa_counts(N, b, rule)
            if not kc: continue
            ks = sorted(kc)
            tot += 1
            lh = lo_hi(N, b, rule)
            if ks != list(range(ks[0], ks[-1] + 1)) or (ks[0], ks[-1]) != lh:
                bad += 1
                if bad < 5:
                    say('  mismatch b=%d rule=%s N=%d digits=%s kappa=%s formula=%s' % (b, rule, N, list(reversed(aut.digits(N, b))), ks, lh))
say('(1) reachable kappa = full interval [lo, hi] with the explicit lo, hi: %d cases, %d mismatches' % (tot, bad))

# (2) zeros of the joint counts vs prediction, K >= K0
bad = 0; tot = 0; zeros = 0
for (b, m) in ((5, 3), (7, 5), (11, 4), (13, 6), (31, 7)):
    for rule in ('p', 'pp'):
        for trial in range(120):
            K = random.randrange(12, 26)
            mode = trial % 4
            top = random.randrange(1, b) * b ** (K - 1)
            if mode == 0:
                N = random.randrange(b ** (K - 1), b ** K)
            elif mode == 1:
                T = random.randrange(1, 9)
                N = top + random.randrange(0, b ** T) * b ** (K - 1 - T) + random.choice((0, 1, b - 1))
            elif mode == 2:
                T = random.randrange(1, 9)
                N = top + (b ** (K - 1) - b ** (K - 1 - T)) * 0 + sum((b - 1) * b ** i for i in range(1, K - 1 - T)) + random.randrange(0, b ** T) * b ** (K - 1 - T) + random.choice((b - 1, b - 2, 0))
            else:
                N = sum(random.choice((0, b - 1, 1, b - 2)) * b ** i for i in range(K - 1)) + top
            if N % 2: N += 1
            if not Rset(N % b, b, rule): continue
            cnt, g, M = joint_counts(N, b, m, rule)
            lo, hi = lo_hi(N, b, rule)
            reach = set(k % M for k in range(lo, hi + 1))
            for a in range(g):
                if gcd(a, g) != 1: continue
                for k0 in range(M):
                    tot += 1
                    c = cnt.get((a, k0), 0)
                    pred_zero = (k0 not in reach)
                    if (c == 0) != pred_zero:
                        bad += 1
                    if c == 0: zeros += 1
say('(2) joint counts (n = a mod g, kappa = kappa0 mod M), K = 12..25, 5 (b, m) pairs, both rules: %d classes, %d exact zeros, '
    '%d disagreements with "zero iff kappa0 outside [lo, hi] mod M"' % (tot, zeros, bad))

# (3) the zero lists for N < 10^6
for (b, m) in ((5, 3), (7, 4), (7, 5)):
    g = gcd(m, b - 1); M = m // g
    fn = os.path.join(HERE, '..', 'zeroD_b%d_m%d.txt' % (b, m))
    zl = set(int(x) for x in open(fn).read().split())
    pred = set()
    for N in range(10 ** 5, 10 ** 6, 2):
        lo, hi = lo_hi(N, b, 'p')
        if hi - lo + 1 < M:
            pred.add(N)
    say('(3) b = %d, m = %d (rule p, M = %d): N in [10^5, 10^6) even with a zero digital count: %d; predicted by W = hi - lo + 1 < M: %d; '
        'symmetric difference: %d' % (b, m, M, len(zl), len(pred), len(zl ^ pred)))
# (4) K = 40: delta = D(a, kappa0)/T over the reachable classes, against W and the bound of the theorem
def total_adm(N, b, rule):
    cnt, g, M = joint_counts(N, b, 2, rule)  # m = 2 only to get the total; recomputed below
    return None

say('(4) K = 40, delta_N(a, kappa0) = D/T (uniform value 1/m); reported: W, #zero classes, '
    'e = floor(log_b(1/(m delta_min))), and delta_min * b^(M-1) / c(m) with c(m) = 1/(4 g 3^(M+1))')
worst = {}
for (b, m) in ((5, 3), (7, 5), (11, 4), (13, 6), (31, 7)):
    g = gcd(m, b - 1); M = m // g
    K = 40
    fams = []
    random.seed(1000 + b)
    for _ in range(3):
        fams.append(('random', random.randrange(b ** (K - 1), b ** K)))
    c = 2 if b > 2 else 1
    fams += [('c b^L', c * b ** (K - 1)), ('(c+1) b^L - 1', (c + 1) * b ** (K - 1) - 1), ('c b^L + 1', c * b ** (K - 1) + 1),
             ('c b^L + 2', c * b ** (K - 1) + 2), ('(c+1) b^L - 2', (c + 1) * b ** (K - 1) - 2)]
    for T in (1, 2, 3, 5, 8):
        fams.append(('top %d digits, zeros below' % T, random.randrange(b ** (T - 1), b ** T) * b ** (K - T)))
        fams.append(('top %d digits, b-1 below' % T, (random.randrange(b ** (T - 1), b ** T) + 1) * b ** (K - T) - 1))
    fams.append(('c b^L + 2 b^20', c * b ** (K - 1) + 2 * b ** 20))
    fams.append(('digits in {0,b-1}', sum(random.choice((0, b - 1)) * b ** i for i in range(K - 1)) + c * b ** (K - 1)))
    for rule in ('p', 'pp'):
        for name, N in fams:
            if not Rset(N % b, b, rule):
                continue
            cnt, g_, M_ = joint_counts(N, b, m, rule)
            T = sum(cnt.values())
            lo, hi = lo_hi(N, b, rule)
            W = hi - lo + 1
            reach = set(k % M for k in range(lo, hi + 1))
            zc = 0; dmin = None
            for a in range(g):
                for k0 in range(M):
                    cc = cnt.get((a, k0), 0)
                    if k0 not in reach:
                        assert cc == 0
                        zc += 1
                        continue
                    assert cc > 0
                    if dmin is None or cc * dmin[1] < dmin[0] * T:
                        dmin = (cc, T)
            # e = floor(log_b(1/(m delta_min))) with delta_min = cc/T
            num, den = dmin
            e = 0
            while num * m * b ** (e + 1) <= den:
                e += 1
            # ratio delta_min * b^(M-1) / c(m), c(m) = 1/(4 g 3^(M+1)), printed x 1 (integer part)
            ratio_int = (num * b ** (M - 1) * 4 * g * 3 ** (M + 1)) // den
            key = (b, m)
            if key not in worst or ratio_int < worst[key][0]:
                worst[key] = (ratio_int, name, rule)
            say('  b=%2d m=%d rule %-2s %-28s W=%2d zero classes %2d of %2d   e=%d   delta_min b^(M-1)/c(m) >= %d'
                % (b, m, rule, name, W, zc, g * M, e, ratio_int))
for key, (r, name, rule) in sorted(worst.items()):
    say('  smallest delta_min b^(M-1)/c(m) for (b,m)=%s: %d (%s, rule %s)  -- the theorem asserts >= 1' % (key, r, name, rule))

# (5) the sets of last digits N0 with R0 or R1 empty (rule pp); rule p: R0 empty iff N0 = 0, R1 empty iff N0 = b-1
say('(5) rule pp: last digits N0 (with R nonempty) for which R0 = {r <= N0} or R1 = {r > N0} is empty')
for b in (3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 15, 30):
    z0 = []; z1 = []; zr = []
    for N0 in range(b):
        R = Rset(N0, b, 'pp')
        if not R:
            zr.append(N0); continue
        if not [r for r in R if r <= N0]: z0.append(N0)
        if not [r for r in R if r > N0]: z1.append(N0)
    say('  b=%2d: R empty for N0 in %s; R0 empty for N0 in %s; R1 empty for N0 in %s' % (b, zr, z0, z1))
open(os.path.join(HERE, '..', 'numerics_dichotomy.txt'), 'w', encoding='utf-8', newline='\n').write('\n'.join(lines) + '\n')
