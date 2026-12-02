# X1 task 28: which carry-form window corresponds to X1's borrow form G_{w,c} on the window w of N?
# Lemma 1.1 (L2N v2.1) uses H = w (same word) at the reflected point -1-x.  V8's window is that of h = 2^K-1-N, i.e. the complement wbar.
# Test: is G_{w,c}(x) * f(x) constant in x, for f = ut_{wbar,c'} and f = u_{wbar,c'} at the point x (no reflection)?
import itertools
def s2(n): return bin(n).count('1')
def t(n): return -1 if s2(n) & 1 else 1
def G(w, c, x):
    b, cnt = c, 0
    for i, wi in enumerate(w):
        nb = 1 if wi - ((x >> i) & 1) - b < 0 else 0
        cnt += nb; b = nb
    return -1 if cnt & 1 else 1
res = {}
for rho in range(1, 9):
    P = 1 << rho
    for w in itertools.product((0, 1), repeat=rho):
        Hbar = sum((1 - d) << i for i, d in enumerate(w))
        for c in (0, 1):
            for cp in (0, 1):
                for name, f in (('ut', lambda y: t(y) * t(y + Hbar + cp)), ('u', lambda y: t(y) * t((y + Hbar + cp) % P))):
                    vals = {G(w, c, x) * f(x) for x in range(P)}
                    key = (name, 'c\'=c' if cp == c else 'c\'=1-c')
                    res.setdefault(key, [0, 0]); res[key][0] += 1; res[key][1] += (len(vals) == 1)
for k, (n, ok) in sorted(res.items()): print(k, 'constant ratio in', ok, 'of', n, 'cases')
