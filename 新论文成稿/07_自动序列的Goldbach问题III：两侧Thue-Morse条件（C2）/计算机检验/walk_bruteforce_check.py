# Check u2walk.norm4 against brute force E_{x,h1,h2} prod_eps C^{|eps|} f_eps(x+eps.h) on Z/2^rho, f_eps = f_{H,c_eps}.
import itertools, cmath, math, random, sys
sys.argv = [sys.argv[0]]
sys.path.insert(0, "."); import u2walk as W
def s2(n): return bin(n).count('1')
def f(x, H, c, g, g2, m, rho):
    return cmath.exp(2j*math.pi*(g*s2(x) - g2*s2((x + H + c) % (1 << rho)))/m)
def brute(H, cv, g, g2, m, rho):
    P = 1 << rho; tot = 0
    for x in range(P):
        for h1 in range(P):
            for h2 in range(P):
                pr = 1
                for idx, (e1, e2) in enumerate(W.EPS):
                    v = f((x + e1*h1 + e2*h2) % P, H, cv[idx], g, g2, m, rho)
                    pr *= v if W.SG[idx] == 1 else v.conjugate()
                tot += pr
    return (tot / P**3).real
random.seed(2); worst = 0.0
for (g, g2, m) in [(1,1,3),(1,2,3),(1,3,4),(2,2,4),(1,0,3)]:
    model = W.build(g, g2, m)
    for rho in (3, 4, 5):
        for _ in range(3):
            H = random.getrandbits(rho); cv = tuple(random.getrandbits(1) for _ in range(4))
            a = W.norm4(model, m, H, rho, cv); b = brute(H, cv, g, g2, m, rho)
            worst = max(worst, abs(a - b))
    print(f"(g,g2,m)=({g},{g2},{m}) checked rho=3..5, running max |walk-brute| = {worst:.2e}", flush=True)
