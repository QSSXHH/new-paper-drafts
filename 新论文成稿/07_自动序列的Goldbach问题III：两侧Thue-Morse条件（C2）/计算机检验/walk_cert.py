# Integer certificates for the U^2 walk with phases in Z/m (m=3,4), carry form, mixed corners, k=2.  python -I walk_cert.py > walk_cert.log
#   Rigorous: entries exact in Z[zeta_m]; |z| bounded above by ceil(sqrt(|z|^2)) with |z|^2 an exact integer; closed state set.
#   Carry phases (g=g2): bound for change blocks (u0 != u1), L=3,4.   Mixed / one-sided (g!=g2): bound for ALL blocks, L=4,5.
import sys, itertools, math
sys.path.insert(0, ".")
import u2walk as W
from fractions import Fraction
def closed(model):
    order, idx, T, starts = model
    return all(T[(s,d,e)][0] in idx for s in order for d in (0,1) for e in W.INP)
def cert(model, m, L, cond):
    order, idx, T, starts = model
    worst, wu, wv = 0, None, None
    for u in itertools.product((0,1), repeat=L):
        if not cond(u): continue
        for v in order:
            rs = W.rowsum_upper(W.row_after_word(v, u, order, idx, T, m), m)
            if rs > worst: worst, wu, wv = rs, u, v
    return Fraction(worst, 8**L), "".join(map(str, wu))
for m in (3, 4):
    for g in range(0, m):
        for g2 in range(0, m):
            if g == 0 and g2 == 0: continue
            model = W.build(g, g2, m)
            assert closed(model)
            if g == g2:
                for L in (3, 4):
                    b, u = cert(model, m, L, lambda u: u[0] != u[1])
                    rate = math.log2(1/float(b)) / (4*L)
                    print(f"m={m} carry phase g=g2={g}: |S|={len(model[0])} L={L} change blocks: ||Q_u||_inf <= {b} = {float(b):.5f} (u={u});"
                          f"  ||f||_U2 <= C 2^(-{rate:.4f} A)", flush=True)
            else:
                for L in (4, 5):
                    b, u = cert(model, m, L, lambda u: True)
                    rate = math.log2(1/float(b)) / (4*L)
                    print(f"m={m} mixed (g,g2)=({g},{g2}): |S|={len(model[0])} L={L} ALL blocks: ||Q_u||_inf <= {b} = {float(b):.5f} (u={u});"
                          f"  ||f||_U2 <= C 2^(-{rate:.4f} rho) uniformly in H", flush=True)
