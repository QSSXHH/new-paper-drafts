# X1 task 10, item 3: improving delta in Lemma 1 via the tree structure of F(K) = sum_{x in D_K} |R_K(b xbar)|^2.
#  |R_K(v)|^2 = prod_{m=1}^K w(v/3^m), w(phi) = 4cos^2(pi phi) = 2+2cos(2 pi phi).
#  Factor m depends on x_m = x mod 3^m; theta_m = b * inv(x_m mod 3^m)/3^m.  theta_{m+1} is a x3-preimage of theta_m,
#  and the two children (digit 0/1) are two distinct preimages.  Hence F(K) <= w(theta_1) * G_{K-1}(theta_1), where
#  G_n(theta) = max over "exclude one preimage" policies of the tree sum.  Rigorous upper bound for the growth rate Lambda:
#  interval dynamic programming on N = 3^s arcs (sup of w over each child arc), then Collatz-Wielandt: for v > 0,
#  Lambda <= max_k (T v)_k / v_k, and G_n <= (max v / min v) * Lambda^n.
#  Then |S|/|D_k| <= sqrt(2C/Lambda) (Lambda/8)^{K/2},  delta = (1/4) log_3(8/Lambda).
import numpy as np, sys, time
def exact_F(K, b):
    M = 3**K
    tot = 0.0
    for eps in range(2**(K - 1)):
        x = 1 + sum(3**(i + 1) for i in range(K - 1) if (eps >> i) & 1)
        v = (b * pow(x, -1, M)) % M
        prod = 1.0
        for m in range(1, K + 1):
            prod *= 2 + 2 * np.cos(2 * np.pi * (v % 3**m) / 3**m)
        tot += prod
    return tot
def wsup(a, b):
    # sup of 2+2cos(2 pi phi) over phi in [a, b] (b - a < 1)
    if np.floor(b) >= np.ceil(a): return 4.0
    return max(2 + 2 * np.cos(2 * np.pi * a), 2 + 2 * np.cos(2 * np.pi * b))
def tree_bound(s, iters=200):
    N = 3**s
    k = np.arange(N)
    child = np.zeros((N, 3), dtype=np.int64); W = np.zeros((N, 3))
    for i in range(3):
        lo = (k + i * N) / (3.0 * N); hi = (k + 1 + i * N) / (3.0 * N)
        child[:, i] = (k + i * N) // 3
        W[:, i] = [wsup(a, bb) for a, bb in zip(lo, hi)]
    def T(v):
        c = W * v[child]              # contributions of the three children
        return c.sum(axis=1) - c.min(axis=1)   # exclude the smallest one (the max over exclusion policies)
    v = np.ones(N)
    for _ in range(iters):
        u = T(v); v = u / u.max()
    u = T(v)
    rho = (u / v).max()
    C = v.max() / v.min()
    return rho, C
if __name__ == "__main__":
    print("exact F(K) (arithmetic tree) vs 6^K (v1 bound) and 4^K (target):")
    for K in range(4, 15, 2):
        t0 = time.time()
        Fs = [exact_F(K, b) for b in (1, 2)]
        print("K=%2d  F/4^K = %.3f, %.3f   F/6^K = %.4f, %.4f   growth F^(1/K) = %.3f  [%.0fs]"
              % (K, Fs[0] / 4**K, Fs[1] / 4**K, Fs[0] / 6**K, Fs[1] / 6**K, max(Fs)**(1 / K), time.time() - t0))
        sys.stdout.flush()
    print("\nrigorous adversarial growth rate (interval DP on 3^s arcs, Collatz-Wielandt):")
    d0 = 0.5 * np.log(2 / np.sqrt(3)) / np.log(3)
    for s in [4, 6, 8, 10, 11]:
        rho, C = tree_bound(s)
        delta = 0.25 * np.log(8 / rho) / np.log(3)
        print("s=%2d  Lambda <= %.5f   C = max v/min v = %.3f   delta = %.5f  (v1: %.5f)" % (s, rho, C, delta, d0))
        sys.stdout.flush()
