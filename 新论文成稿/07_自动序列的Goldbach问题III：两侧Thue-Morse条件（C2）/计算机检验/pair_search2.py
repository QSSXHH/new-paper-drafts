# Variant of pair_search.py: carry-phase pairs restricted to change blocks with u0 != u1 (Part III's definition), and
# with the change at position 2 (u2 != u3, the pair-lemma layout L_2 = 6).
import itertools, sys
sys.path.insert(0, '.')
from pair_search import step, order, endpoints
def has_carry_pair(ep):
    for s, dist in ep.items():
        keys = list(dist.keys())
        for i, (a0, b0) in enumerate(keys):
            for (a1, b1) in keys[i+1:]:
                if abs((a1-a0)-(b1-b0)) == 1: return True
    return False
for L, cond, name in [(3, lambda u: u[0] != u[1], "u0!=u1"), (4, lambda u: u[0] != u[1], "u0!=u1"),
                      (6, lambda u: u[2] != u[3], "u2!=u3 (pair-lemma layout)")]:
    fails = tot = 0; bad = []
    for u in itertools.product((0,1), repeat=L):
        if not cond(u): continue
        for v in order:
            tot += 1
            if not has_carry_pair(endpoints(v, u)): fails += 1; bad.append(("".join(map(str,u)), v))
    print(f"L={L} [{name}]: carry-phase pair with d(A-B)=+-1 missing in {fails}/{tot} cases {bad[:3]}", flush=True)
