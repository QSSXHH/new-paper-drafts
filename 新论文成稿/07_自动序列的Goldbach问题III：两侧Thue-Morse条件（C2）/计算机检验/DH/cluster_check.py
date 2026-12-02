# V15 task 4: numerical check of the cluster bound (V15 DH notes, Theorem C):
#   sum_{q in [2^m,2^{m+1}) odd} (1/q) sum_{(a,q)=1} |ghat(a/q)|  <=  8 * 2^K * 2^m * prod_{i in U} E_i,
#   E_i = 2^{-l}(2l(l+1)+1), U = constant stretches [s_i, s_i+l_i) of h inside a window of length J <= 2m+2,
# and of the pointwise multi-run splitting bound |ghat(theta)| <= 2^K prod_i Phi_i(theta).
# ghat(theta) = sum_{n<2^K} t(n) t(n+h) e(n theta), computed exactly by the carry automaton (O(K) per theta).
# Standard library only.  python -I cluster_check.py
import cmath, math, random, sys
from math import gcd

def ghat(h, K, theta):
    v = [1 + 0j, 0j]                      # amplitude by carry
    for i in range(K):
        hi = (h >> i) & 1
        w = [0j, 0j]
        for c in (0, 1):
            if v[c] == 0: continue
            for ni in (0, 1):
                s = ni + hi + c
                ob, nc = s & 1, s >> 1
                sign = -1 if (ni + ob) & 1 else 1
                w[nc] += v[c] * sign * (cmath.exp(2j * math.pi * ni * (1 << i) * theta) if ni else 1)
        v = w
    return v[0] - v[1]                    # final carry c_K is bit K of n+h

def brute(h, K, theta):
    t = lambda n: -1 if bin(n).count("1") & 1 else 1
    return sum(t(n) * t(n + h) * cmath.exp(2j * math.pi * n * theta) for n in range(1 << K))

def stretches(h, K):
    out, i = [], 0
    while i < K:
        b = (h >> i) & 1; j = i
        while j < K and ((h >> j) & 1) == b: j += 1
        out.append((i, j - i, b)); i = j
    return out

def phi_bound(theta, runs):
    p = 1.0
    for (s, l, _) in runs:
        tot = 2.0 ** -l
        for j in range(l):
            x = (2 ** (s + j + 1) * theta) % 1.0
            d = min(x, 1 - x)
            L = l - j - 1
            tot += 2.0 ** (-j - 1) * min(1.0, 2.0 ** (-L) / (2 * d) if d > 0 else 1.0)
        p *= tot
    return p

if __name__ == "__main__":
    rnd = random.Random(7)
    K = 12
    for _ in range(3):                    # automaton vs brute force
        h = rnd.randrange(1 << (K - 1)); th = rnd.random()
        assert abs(ghat(h, K, th) - brute(h, K, th)) < 1e-8
    print("carry automaton agrees with brute force (K=12)")
    K = 24
    for m in (7, 8, 9):
        J = 2 * m + 2
        for trial in range(3):
            # h: inside a window [w0, w0+J) put a few long constant stretches; elsewhere random digits
            w0 = rnd.randrange(0, K - J)
            bits = [rnd.randrange(2) for _ in range(K - 1)] + [0]
            pos, b = w0, rnd.randrange(2)
            while pos < w0 + J:
                l = rnd.randint(4, 9)
                for p in range(pos, min(pos + l, w0 + J)): bits[p] = b
                pos += l; b ^= 1
            h = sum(bits[i] << i for i in range(K - 1))
            runs = [(s, l, bb) for (s, l, bb) in stretches(h, K) if s >= w0 and s + l <= w0 + J and l >= 2]
            lhs, viol = 0.0, 0
            for q in range(2 ** m + 1, 2 ** (m + 1), 2):
                acc = 0.0
                for a in range(1, q):
                    if gcd(a, q) != 1: continue
                    gv = abs(ghat(h, K, a / q))
                    if gv > 2 ** K * phi_bound(a / q, runs) * (1 + 1e-9): viol += 1
                    acc += gv
                lhs += acc / q
            E = math.prod(2.0 ** -l * (2 * l * (l + 1) + 1) for (_, l, _) in runs)
            rhs = 8 * 2 ** K * 2 ** m * E
            print("K=%d m=%d window=[%d,%d) runs(l)=%s  LHS/2^K=%.4e  RHS/2^K=%.4e  ratio=%.3f  pointwise violations=%d"
                  % (K, m, w0, w0 + J, [l for (_, l, _) in runs], lhs / 2 ** K, rhs / 2 ** K, lhs / rhs, viol))
            sys.stdout.flush()
