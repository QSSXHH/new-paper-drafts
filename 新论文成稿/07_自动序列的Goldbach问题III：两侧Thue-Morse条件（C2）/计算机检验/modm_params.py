# Parameters, r(m), and the check of the interval lemma for the local density (digit sums modulo m).  python -I modm_params.py > modm_params.log
import math, itertools, sys
sys.path.insert(0, ".")
from carry_chain import reach
# (a) interval lemma: for every word beta of length j>=1 with beta_0 = 0, the reachable kappa-sets (integers) are intervals
#     A=[0,a], B=[b,j]; after a digit 0, B=[1,j]; after a digit 1, A=[0,j-1].  Check for j <= 12 and consequence for m <= 10.
def reach_int(beta):
    R = {0: {0}}
    for d in beta:
        new = {0: set(), 1: set()}
        for c, S in R.items():
            moves = {(0,0): [0, 1], (0,1): [1], (1,0): [0], (1,1): [1, 0]}[(d, c)]
            for c2 in moves: new[c2] |= {x + c2 for x in S}
        R = new
    return R
bad = 0
for j in range(1, 13):
    for w in itertools.product((0, 1), repeat=j - 1):
        beta = (0,) + w; R = reach_int(beta)
        A, B = R[0], R[1]
        isint = lambda S: (not S) or (max(S) - min(S) + 1 == len(S))
        if not (isint(A) and isint(B) and min(A) == 0 and (not B or max(B) == j)): bad += 1
        if beta[-1] == 0 and B != set(range(1, j + 1)): bad += 1
        if beta[-1] == 1 and A != set(range(0, j)): bad += 1
print(f"(a) interval lemma for all words of length <= 12: violations {bad}")
for m in range(3, 11):
    ok = all(any(len(S) == m for S in reach((0,) + w, m).values()) for w in itertools.product((0, 1), repeat=m - 1))
    print(f"    m={m}: every word of length m (beta_0=0) has an end state reaching all residues: {ok}")
# (b) sieve parameters (the weighted sieve with the fundamental lemma): E0 = 0.01, K = 3, kappa = 2
E0 = 0.01; K = 3; s0 = 9 * 2 + 1 + math.log(K ** 10 / E0)
def r_of(eta, v=None):
    if v is None: v = 1 + 2 * eta
    u = s0 * v / (v - 1); I = math.log(u / v) - 1 + v / u
    lam_min = (1 + E0) / (1 - E0) * 2 * I; lam = lam_min + 0.04
    return math.ceil(lam + v / eta + 0.02) - 1, u, I, lam, v
print(f"(b) s0 = {s0:.3f}")
r, u, I, lam, v = r_of(1.5e-4, 1.0003)
print(f"    eta = 1.5e-4 (m = 3, 4; c_2(3) = {math.log2(512/249)/12:.4f}, c_2(4) = {math.log2(512/251)/12:.4f} >= 442*eta = {442*1.5e-4:.4f}):"
      f" v = {v}, u = {u:.1f}, I = {I:.4f}, lambda = {lam:.3f}, r = {r}")
# (c) general m from the pair version: delta_m = (2-2cos(pi/m))/512 per change block (L=3), delta'_m = (2-2cos(pi/m))/4096 per block (L=4)
for m in range(5, 11):
    d = (2 - 2 * math.cos(math.pi / m)); c2 = math.log2(1 / (1 - d / 512)) / 12; sig = math.log2(1 / (1 - d / 4096)) / 16
    eta = c2 / 450; cW = min(0.15, math.sqrt(c2 / 4))
    best = min((r_of(eta, 1 + t * eta)[0], t) for t in (1.0, 1.5, 2.0, 2.5, 3.0))
    print(f"    m={m}: c_2 >= {c2:.4e}, sigma_m >= {sig:.4e} (> eta: {sig > eta}), eta_m = c_2/450 = {eta:.4e}, Theorem W c = {cW:.4f}, r(m) = {best[0]}")
