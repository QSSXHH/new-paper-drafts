# m-independent cancelling pairs in the U^2 walk (k=2) of Part III, carry form with two phase counters.
#   Phase of a path = gamma*A - gamma2*B, A = sum_eps (-1)^{|eps|} (digits of x+eps.h), B = same for (x+eps.h)+H+c.
#   For each state v (reachable, mixed corners) and word u of length L, look for two paths with the same endpoint and
#   (dA, dB) with dA - dB = +-1  [carry phase gamma=gamma2: cancels for every m]   and   (dA, dB) = +-(1,1)  [mixed gamma!=gamma2].
import itertools, sys
sys.path.insert(0, '.')
EPS = [(0,0),(0,1),(1,0),(1,1)]; SG = [1,-1,-1,1]; INP = list(itertools.product((0,1), repeat=3))
def step(state, e, d):
    a, b = state; na, nb = [], []; A = B = 0
    for idx, ep in enumerate(EPS):
        s = a[idx] + e[0] + ep[0]*e[1] + ep[1]*e[2]; y, a2 = s & 1, s >> 1
        t = b[idx] + y + d; z, b2 = t & 1, t >> 1
        A += SG[idx]*y; B += SG[idx]*z; na.append(a2); nb.append(b2)
    return (tuple(na), tuple(nb)), A, B
starts = [((0,0,0,0), cv) for cv in itertools.product((0,1), repeat=4)]
seen = set(starts); fr = list(starts); order = list(starts)
while fr:
    nx = []
    for s in fr:
        for d in (0,1):
            for e in INP:
                s2, _, _ = step(s, e, d)
                if s2 not in seen: seen.add(s2); order.append(s2); nx.append(s2)
    fr = nx
print("reachable states:", len(order))
def endpoints(v, u):
    paths = {v: {(0,0): 1}}   # state -> {(A,B): count}
    for d in u:
        new = {}
        for s, dist in paths.items():
            for e in INP:
                s2, A, B = step(s, e, d)
                tgt = new.setdefault(s2, {})
                for (a0, b0), c in dist.items():
                    key = (a0 + A, b0 + B); tgt[key] = tgt.get(key, 0) + c
        paths = new
    return paths
for L in (3, 4, 5):
    fail_carry = fail_mixed = 0; tot_change = tot_all = 0
    for u in itertools.product((0,1), repeat=L):
        change = any(u[i] != u[i+1] for i in range(L-1))
        for v in order:
            ep = endpoints(v, u)
            ok_c = ok_m = False
            for s, dist in ep.items():
                keys = list(dist.keys())
                ks = set(keys)
                for (a0, b0) in keys:
                    if not ok_c and ((a0+1, b0) in ks or (a0, b0-1) in ks or (a0+1, b0+2) in ks or (a0+2, b0+1) in ks):
                        # difference with dA-dB = +-1 present (several shapes)
                        ok_c = True
                    if not ok_c:
                        for (a1, b1) in keys:
                            if abs((a1-a0)-(b1-b0)) == 1: ok_c = True; break
                    if not ok_m and (a0+1, b0+1) in ks: ok_m = True
                    if ok_c and ok_m: break
                if ok_c and ok_m: break
            if change:
                tot_change += 1
                if not ok_c: fail_carry += 1
            tot_all += 1
            if not ok_m: fail_mixed += 1
    print(f"L={L}: carry-phase pairs (dA-dB=+-1, same endpoint) missing in {fail_carry}/{tot_change} (state, change-block) cases;"
          f"  mixed pairs (dA,dB)=(1,1) missing in {fail_mixed}/{tot_all} (state, any block) cases", flush=True)
