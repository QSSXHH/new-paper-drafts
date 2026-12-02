# U^2 walk for the digit-sum cross term in base 2 with phases in Z/m (module, also a stand-alone check).
#   f_{H,c}(x) = e( (g*s2(x) - g2*s2((x+H+c) mod 2^rho)) / m ),  x in Z/2^rho   (carry form, truncated).
#   g == g2  : carry phase e(g*kappa/m) (Thue-Morse is m=2, g=g2=1).   g != g2 : mixed term.
#   ||f||_{U^2}^4 = E_{x,h1,h2} prod_eps C^{|eps|} f(x+eps.h)  computed digit by digit (Part III, l2n:prp:walk, with phases).
#   State per corner eps in {0,1}^2: carry a_eps in [0,|eps|] of x+eps.h, carry b_eps in {0,1} of (x+eps.h)+H+c_eps.
#   Exact entries in Z[zeta_m] (coefficient vectors), rigorous row-sum bounds via integer square roots (m = 3, 4).
import itertools, math, sys, random
EPS = [(0,0),(0,1),(1,0),(1,1)]
SG = [1, -1, -1, 1]            # (-1)^{|eps|}: conjugation
INP = list(itertools.product((0,1), repeat=3))
def step(state, e, d, g, g2, m):
    a, b = state
    na, nb = [], []; ph = 0
    for idx, ep in enumerate(EPS):
        s = a[idx] + e[0] + ep[0]*e[1] + ep[1]*e[2]
        y, a2 = s & 1, s >> 1
        t = b[idx] + y + d
        z, b2 = t & 1, t >> 1
        ph += SG[idx] * (g*y - g2*z)
        na.append(a2); nb.append(b2)
    return (tuple(na), tuple(nb)), ph % m
def build(g, g2, m):
    starts = [((0,0,0,0), cv) for cv in itertools.product((0,1), repeat=4)]
    idx = {s: i for i, s in enumerate(starts)}; order = list(starts); fr = list(starts); T = {}
    while fr:
        nx = []
        for s in fr:
            for d in (0,1):
                for e in INP:
                    s2, ph = step(s, e, d, g, g2, m); T[(s,d,e)] = (s2, ph)
                    if s2 not in idx: idx[s2] = len(order); order.append(s2); nx.append(s2)
        fr = nx
    return order, idx, T, starts
def zero(m): return [0]*m
def absq(z, m):
    if m == 3:
        a, b = z[0]-z[2], z[1]-z[2]; return a*a - a*b + b*b
    if m == 4:
        a, b = z[0]-z[2], z[1]-z[3]; return a*a + b*b
    if m == 2:
        a = z[0]-z[1]; return a*a
    raise ValueError
def row_after_word(v, word, order, idx, T, m):
    row = {v: [1]+[0]*(m-1)}
    for d in word:
        new = {}
        for s, z in row.items():
            for e in INP:
                s2, ph = T[(s,d,e)]
                w = new.get(s2)
                if w is None: w = [0]*m; new[s2] = w
                for k in range(m):
                    if z[k]: w[(k+ph) % m] += z[k]
        row = new
    return row
def rowsum_upper(row, m):   # rigorous upper bound for sum |z| (integers, before dividing by 8^L)
    tot = 0
    for z in row.values():
        q = absq(z, m); r = math.isqrt(q)
        tot += r if r*r == q else r+1
    return tot
def block_cert(model, m, L, only_change=True):
    order, idx, T, starts = model
    worst = 0; wu = None
    for u in itertools.product((0,1), repeat=L):
        if only_change and u[0] == u[1]: continue
        for v in order:
            rs = rowsum_upper(row_after_word(v, u, order, idx, T, m), m)
            if rs > worst: worst, wu = rs, u
    return worst, 8**L, wu
def norm4(model, m, H, rho, cv):
    order, idx, T, starts = model
    zeta = [complex(math.cos(2*math.pi*k/m), math.sin(2*math.pi*k/m)) for k in range(m)]
    vec = {s: 1.0+0j for s in order}
    for i in reversed(range(rho)):
        d = (H >> i) & 1
        nv = {}
        for s in order:
            acc = 0j
            for e in INP:
                s2, ph = T[(s,d,e)]
                acc += zeta[ph] * vec[s2]
            nv[s] = acc / 8
        vec = nv
    return vec[((0,0,0,0), cv)].real
def act(H, rho): return sum(1 for i in range(rho-1) if ((H>>i)&1) != ((H>>(i+1))&1))
if __name__ == "__main__":
    m = int(sys.argv[1]) if len(sys.argv) > 1 else 3
    cases = {3: [(1,1),(2,2),(1,2),(2,1),(1,0),(0,1)], 4: [(1,1),(2,2),(3,3),(1,3),(1,2),(2,1),(1,0)], 2: [(1,1)]}[m]
    random.seed(11)
    for g, g2 in cases:
        model = build(g, g2, m)
        print(f"m={m} (g,g2)=({g},{g2}): reachable states {len(model[0])}", flush=True)
        rho = 20
        Hs = {'zeros': 0, 'ones': 2**rho-1, 'alt': int('01'*(rho//2), 2), '0011': int('0011'*(rho//4), 2),
              'rand': random.getrandbits(rho), 'sparse': (1<<5)|(1<<13)}
        for nm, H in Hs.items():
            vals = [norm4(model, m, H, rho, cv) for cv in [(0,0,0,0),(1,1,1,1),(0,1,1,0)]]
            print(f"   H={nm:6s} A={act(H,rho):2d}  ||f||_U2^4 (rho=20, corners 0000/1111/0110) = " + " ".join(f"{x:.3e}" for x in vals), flush=True)
        for L in (3, 4):
            w, den, u = block_cert(model, m, L, True)
            wa, dena, ua = block_cert(model, m, L, False)
            print(f"   L={L}: change blocks max||Q_u||_inf <= {w}/{den} = {w/den:.4f} (u={''.join(map(str,u))});"
                  f"  all blocks max <= {wa/dena:.4f} (u={''.join(map(str,ua))})", flush=True)
