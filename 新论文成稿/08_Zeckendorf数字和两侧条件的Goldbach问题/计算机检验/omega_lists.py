# omega_lists.py -- statistics of the exact lists E_0(m), m = 2..8 (Proposition 1.4), for the remarks in Sections 5 and 6:
# largest z(N), largest gap (internal or bottom), number of digits of the largest element, and the largest Omega(N) - 4m, where
# Omega(N) = z(N) + sum over the ones of floor(gap/2); it also checks L = 2 Omega - e (e = number of even gaps) on every element.
# Reads e0_m2.log ... e0_m5.log, e0_quotient_m6.log ... e0_quotient_m8.log from this folder.  Run: python -I omega_lists.py
import ast

F = [1, 2]
while len(F) < 200:
    F.append(F[-1] + F[-2])
PATHS = {2: "e0_m2.log", 3: "e0_m3.log", 4: "e0_m4.log", 5: "e0_m5.log",
         6: "e0_quotient_m6.log", 7: "e0_quotient_m7.log", 8: "e0_quotient_m8.log"}
for m in range(2, 9):
    E = ast.literal_eval([l for l in open(PATHS[m]) if l.startswith("elements:")][0].split(":", 1)[1].strip())
    maxz = maxgap = 0
    best, arg = -10 ** 9, []
    for N in E:
        ones, x = [], N
        for j in range(len(F) - 1, -1, -1):
            if F[j] <= x:
                ones.append(j); x -= F[j]
        g = [ones[i] - ones[i + 1] - 1 for i in range(len(ones) - 1)] + [ones[-1]]
        L = ones[0] + 1
        Om = len(ones) + sum(v // 2 for v in g)
        e = sum(1 for v in g if v % 2 == 0)
        assert L == 2 * Om - e
        maxz = max(maxz, len(ones))
        maxgap = max(maxgap, max(g))
        if Om - 4 * m > best:
            best, arg = Om - 4 * m, []
        if Om - 4 * m == best:
            arg.append(N)
    digits = next(j for j in range(len(F)) if F[j] > max(E))
    fam = [N for N in arg if N + 1 in F]
    print("m=%d: |E_0| = %d, max z(N) = %d (<= 4m = %d), max gap = %d (<= 4m+2 = %d), largest element %d digits (<= 8m+34 = %d), "
          "max Omega - 4m = %d (attained by %d elements, %d of the form F_K - 1)"
          % (m, len(E), maxz, 4 * m, maxgap, 4 * m + 2, digits, 8 * m + 34, best, len(arg), len(fam)))
print("L = 2 Omega - e checked on every element")
