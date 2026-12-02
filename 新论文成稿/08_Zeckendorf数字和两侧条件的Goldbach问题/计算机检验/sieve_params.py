# sieve_params.py -- sieve parameters for Proposition 9.6 at the level theta = eta < c_* = 0.052969 (Table 1).
#   kappa = 2, K = 3; s0 = 9*kappa+1+log(K^10/E0); u = s0*v/(v-1); I(u,v) = log(u/v)-1+v/u; lambda > (1+E0)/(1-E0)*2*I;
#   Omega(n), Omega(N-n) < lambda + v/eta + o(1);  r = ceil(lambda + v/eta + 0.02) - 1 with lambda = lambda_min + 0.04.
# Run: python -I sieve_params.py > sieve_params.log
import math
kap, K = 2, 3
def R(eta, E0, v):
    s0 = 9 * kap + 1 + math.log(K ** 10 / E0)
    u = s0 * v / (v - 1)
    I = math.log(u / v) - 1 + v / u
    lam_min = (1 + E0) / (1 - E0) * 2 * I
    return lam_min + 0.04 + v / eta, s0, u, I, lam_min
for eta in (0.0528, 0.05, 0.045, 0.04):
    best = None
    for E0 in [0.001, 0.002, 0.005, 0.01, 0.02, 0.03, 0.05, 0.07, 0.1, 0.15, 0.2, 0.3]:
        for k in range(1, 4000):
            v = 1 + k * 0.001
            val, s0, u, I, lam_min = R(eta, E0, v)
            if best is None or val < best[0]:
                best = (val, E0, v, s0, u, I, lam_min)
    val, E0, v, s0, u, I, lam_min = best
    r = math.ceil(val + 0.02) - 1
    print(f"eta={eta}: r = {r}; lambda+v/eta = {val:.3f}; E0={E0}, v={v:.3f}, s0={s0:.3f}, u={u:.2f}, I={I:.4f}, lambda_min={lam_min:.3f},"
          f" lambda={lam_min+0.04:.3f}, v/eta={v/eta:.3f}")
