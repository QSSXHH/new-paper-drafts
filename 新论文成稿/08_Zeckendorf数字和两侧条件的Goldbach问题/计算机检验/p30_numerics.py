# p30_numerics.py -- numerical illustration for Remark 9.7 (not used in any proof). For even N in [2^12, 2^14) and all
# (a,a') in {0,1}^2, count n < N with n, N-n odd, z(n) = a, z(N-n) = a' (mod 2), Omega(n) <= 2 and Omega(N-n) <= 2;
# report the minimum of count*log^2N/N.  Run: python -I p30_numerics.py > p30_numerics.log
import math
LIM = 1 << 14
F = [1, 2]
while F[-1] < LIM: F.append(F[-1] + F[-2])
z = [0] * LIM
for k in range(len(F) - 1):
    lo, hi = F[k], min(F[k + 1], LIM)
    if lo >= LIM: break
    for n in range(lo, hi): z[n] = 1 + z[n - F[k]]
Om = [0] * LIM
for p in range(2, LIM):
    if Om[p] == 0:                      # p prime
        q = p
        while q < LIM:
            for n in range(q, LIM, q): Om[n] += 1
            q *= p
small = [Om[n] <= 2 and n > 1 for n in range(LIM)]
worst = (10.0, None)
for N in range(1 << 12, LIM, 2):
    for a in (0, 1):
        for a2 in (0, 1):
            c = sum(1 for n in range(1, N, 2) if small[n] and small[N - n] and z[n] % 2 == a and z[N - n] % 2 == a2)
            v = c * math.log(N) ** 2 / N
            if v < worst[0]: worst = (v, (N, a, a2, c))
print(f"min over even N in [2^12,2^14) and (a,a') of #{{n: n,N-n odd, z-conditions, Omega<=2 both}} * log^2 N / N = {worst[0]:.3f} at (N,a,a',count) = {worst[1]}")
