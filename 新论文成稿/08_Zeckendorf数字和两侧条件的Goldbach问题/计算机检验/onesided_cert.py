# onesided_cert.py -- certificate for the one-sided bound (Proposition 8.4): G_k(alpha) = sum_{0 <= n < F_k} (-1)^{z(n)} e(n alpha)
# satisfies (G_k, G_{k-1}) = A(u_{k-1}) (G_{k-1}, G_{k-2}), A(u) = [[1, -u], [1, 0]], u_j = e(F_j alpha), u_{j+2} = u_j u_{j+1}.
# Lambda_B = sup over (x, y) in T^2 of ||P||_2 for a block P of B consecutive factors. Since |det P| = 1,
# ||P||_2^2 = (s + sqrt(s^2 - 4))/2 with s = ||P||_F^2. Grid of spacing h = 1/Gn in (x, y); the Lipschitz bound is stated at (2).
# Also: (1) check of the recursion against the direct sum; (3) numerical size of max_alpha |G(N; alpha)|.
# Run (numpy): python -I onesided_cert.py > onesided_cert.log
import cmath, math, time
import numpy as np
t0 = time.time()
PHI = (1 + 5 ** 0.5) / 2
F = [1, 2]
while len(F) < 40:
    F.append(F[-1] + F[-2])
# (1) recursion check
NM = F[20]
z = [0] * (NM + 1); fi = 0
for n in range(1, NM + 1):
    while F[fi + 1] <= n:
        fi += 1
    z[n] = 1 + z[n - F[fi]]
for alpha in (0.0, 0.1234, 0.5, 1 / PHI, 0.3):
    G = {-1: 1.0 + 0j, 0: 1.0 + 0j}
    for k in range(1, 18):
        G[k] = G[k - 1] - cmath.exp(2j * math.pi * F[k - 1] * alpha) * G[k - 2]
    for k in (5, 10, 17):
        d = sum((-1) ** z[n] * cmath.exp(2j * math.pi * n * alpha) for n in range(F[k]))
        assert abs(d - G[k]) < 1e-7 * F[k], (alpha, k, d, G[k])
print('(1) recursion G_k = G_{k-1} - e(F_{k-1} alpha) G_{k-2} agrees with the direct sum (k = 5, 10, 17; 5 frequencies)')
# (2) grid.  Block length B: P = A(u_{s+B-1}) ... A(u_s), u_{s+i} = e(G_i x + H_i y), (x, y) = (F_s alpha, F_{s+1} alpha) mod 1,
#     G = 1, 0, 1, 1, 2, ..., H = 0, 1, 1, 2, 3, ...  (B = 3 fails: the sup equals phi^3 at (x, y) = (0, 1/2).)
#     ||d_x P|| <= 2 pi phi^(B-1) sum G_i, ||d_y P|| <= 2 pi phi^(B-1) sum H_i; a point is within h/2 of a grid point in each coordinate.
B = 6
GG, HH = [1, 0], [0, 1]
while len(GG) < B:
    GG.append(GG[-1] + GG[-2]); HH.append(HH[-1] + HH[-2])
GG, HH = GG[:B], HH[:B]
Gn = 8192
h = 1.0 / Gn
xs = np.arange(Gn) * h
best, arg = 0.0, None
for i0 in range(0, Gn, 256):
    X = xs[i0:i0 + 256][:, None] * np.ones((1, Gn)); Y = np.ones((min(256, Gn - i0), 1)) * xs[None, :]
    p11 = np.ones(X.shape, dtype=complex); p12 = np.zeros_like(p11); p21 = np.zeros_like(p11); p22 = np.ones_like(p11)
    for i in range(B):
        u = np.exp(2j * np.pi * (GG[i] * X + HH[i] * Y))
        p11, p12, p21, p22 = p11 - u * p21, p12 - u * p22, p11, p12     # A(u) @ P
    s = abs(p11) ** 2 + abs(p12) ** 2 + abs(p21) ** 2 + abs(p22) ** 2   # |det P| = 1
    nrm = np.sqrt((s + np.sqrt(np.maximum(s * s - 4, 0))) / 2)
    m = nrm.max()
    if m > best:
        k = np.unravel_index(nrm.argmax(), nrm.shape); best, arg = float(m), (float(xs[i0 + k[0]]), float(xs[k[1]]))
lip = (h / 2) * 2 * math.pi * PHI ** (B - 1) * (sum(GG) + sum(HH))
Lam = best + lip
print('(2) B = %d, grid %dx%d: max ||P||_2 = %.6f at (x, y) = (%.4f, %.4f); phi^B = %.6f; Lipschitz margin %.6f' % (B, Gn, Gn, best, arg[0], arg[1], PHI ** B, lip))
gam = (Lam / PHI ** B) ** (1 / B)
c1 = -math.log(gam) / math.log(PHI)
print('    Lambda_B <= %.6f, gamma = (Lambda_B/phi^B)^(1/B) <= %.5f, c1 = -log(gamma)/log(phi) >= %.4f' % (Lam, gam, c1))
# (3) numerical sanity: sup over alpha of |sum_{n<N} (-1)^{z(n)} e(n alpha)| for a few N, compared with N^{1 - c1}
for N in (F[15] + 7, F[17] - 1, F[19] + F[16] + 3):
    w = np.array([(-1) ** z[n] for n in range(N)], dtype=float)
    P = 1 << (N.bit_length() + 2)
    S = np.abs(np.fft.fft(w, P)).max()
    print('(3) N = %d: max_alpha |sum_{n<N} (-1)^{z(n)} e(n alpha)| ~ %.1f = N^%.3f   (bound exponent 1 - c1 = %.3f)' % (N, S, math.log(S) / math.log(N), 1 - c1))
print('elapsed %.0f s' % (time.time() - t0))
