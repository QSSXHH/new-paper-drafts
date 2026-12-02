# The carry count kappa(a, n-a), a uniform in [0, n], as an inhomogeneous Markov chain (local density, digit sums modulo m).
#  State c_i = carry into position i (c_0 = 0).  With u_i = floor(n / 2^(i+1)) and q_i = u_i/(2u_i+1):
#    digit 0: c=0 -> 1 w.p. q_i, -> 0 w.p. 1-q_i;   c=1 -> 1 w.p. 1.
#    digit 1: c=0 -> 0 w.p. 1;                       c=1 -> 1 w.p. q_i, -> 0 w.p. 1-q_i.
#  kappa = number of i >= 1 with c_i = 1.  (1) check against the recursion V(2J)=V(J)+S^2V(J-1), V(2J+1)=2SV(J).
#  (2) "good bottom words": beta = bottom B digits (beta_0 = 0); good if for some end state sigma every residue mod m is
#      reached by a path from c_0=0 along beta ending in sigma.  Then P(kappa = r mod m) >= 3^{-B} for every r, for every even n
#      with more than B digits (each coin outcome has probability >= 1/3; the rest of the chain is independent given sigma).
#  (3) B_m: least B such that every word of length B has a good prefix; small n checked directly -> O_m.
import sys, itertools
from fractions import Fraction
def s2(x): return bin(x).count('1')
def V_rec(LIM, m):
    V = [None]*(LIM+1); V[0] = [1]+[0]*(m-1)
    sh = lambda v, k: [v[(r-k) % m] for r in range(m)]
    for n in range(1, LIM+1):
        J, r = divmod(n, 2)
        if r: V[n] = [2*x for x in sh(V[J], 1)]
        else:
            a = V[J]; b = sh(V[J-1], 2); V[n] = [a[i]+b[i] for i in range(m)]
    return V
def kappa_dist_chain(n, m):
    k = n.bit_length()
    dist = {0: [Fraction(1)]+[Fraction(0)]*(m-1)}   # state -> distribution of kappa mod m
    for i in range(k):
        d = (n >> i) & 1; u = n >> (i+1); q = Fraction(u, 2*u+1)
        new = {0: [Fraction(0)]*m, 1: [Fraction(0)]*m}
        for c, v in dist.items():
            if d == 0 and c == 0: moves = [(0, 1-q), (1, q)]
            elif d == 0 and c == 1: moves = [(1, Fraction(1))]
            elif d == 1 and c == 0: moves = [(0, Fraction(1))]
            else: moves = [(1, q), (0, 1-q)]
            for c2, p in moves:
                if p == 0: continue
                for r in range(m):
                    new[c2][(r + c2) % m] += p * v[r]
        dist = new
    return dist[0]   # must end with carry 0
def reach(beta, m):
    R = {0: {0}}
    for d in beta:
        new = {0: set(), 1: set()}
        for c, S in R.items():
            if d == 0 and c == 0: moves = [0, 1]
            elif d == 0 and c == 1: moves = [1]
            elif d == 1 and c == 0: moves = [0]
            else: moves = [1, 0]
            for c2 in moves:
                new[c2] |= {(x + c2) % m for x in S}
        R = new
    return R
def good(beta, m): return any(len(S) == m for S in reach(beta, m).values())
if __name__ == "__main__":
    for m in (3, 4, 5):
        V = V_rec(1 << 12, m)
        # (1) chain vs recursion for even and odd n < 2^12
        bad = 0
        for n in range(1, 1 << 12):
            dist = kappa_dist_chain(n, m)
            exp = [Fraction(V[n][(r + s2(n)) % m], n+1) for r in range(m)]
            if dist != exp: bad += 1
        # (2),(3) B_m
        Bm = None
        for B in range(2, 24):
            if all(any(good((0,)+w[:j], m) for j in range(0, B)) for w in itertools.product((0,1), repeat=B-1)):
                Bm = B; break
        # minimal good-prefix length needed (max over words of the least good prefix)
        # (4) O_m: even n < 2^(Bm+1) with a zero residue in V(n)
        Vbig = V_rec(1 << (Bm + 2), m)
        Om = []
        for n in range(0, 1 << (Bm + 1), 2):
            zeros = [r for r in range(m) if Vbig[n][r] == 0]
            if zeros: Om.append((n+1, zeros))
        print(f"m={m}: chain == recursion for all 1<=n<2^12: {bad == 0} (mismatches {bad});  B_m = {Bm};"
              f"  lower bound 3^-B_m = {3.0**-Bm:.3e}")
        print(f"   odd o = n+1 <= 2^{Bm+1} with V(o-1) having zero residues r (s2(a)+s2(b) = r mod m): {Om}", flush=True)
