# linnik_R0.py -- the constants of input (I2): C0 = prod_{p>2}(1-(p-1)^-2), R0 = average over d of prod_{p | 2^d-1, p>2} (p-1)/(p-2),
# and c_I = log 2 + C_sieve * 2 C0 R0 for the sieve constants 3.3907 and 4.  Run: python -I linnik_R0.py > linnik_R0.log
import math
P = 2_000_000
isp = bytearray([1]) * (P + 1); isp[0] = isp[1] = 0
for i in range(2, int(P**0.5) + 1):
    if isp[i]: isp[i*i::i] = bytearray(len(range(i*i, P + 1, i)))
def order2(p):
    # multiplicative order of 2 mod p
    n = p - 1; o = n
    m = n; f = 2; fac = []
    while f * f <= m:
        if m % f == 0:
            fac.append(f)
            while m % f == 0: m //= f
        f += 1
    if m > 1: fac.append(m)
    for q in fac:
        while o % q == 0 and pow(2, o // q, p) == 1: o //= q
    return o
D = 60000
w = [1.0] * (D + 1)
C0 = 1.0
for p in range(3, P + 1):
    if not isp[p]: continue
    C0 *= 1 - 1.0 / (p - 1) ** 2
    o = order2(p)
    if o <= D:
        f = (p - 1) / (p - 2)
        for d in range(o, D + 1, o): w[d] *= f
R0 = sum(w[1:]) / D
print(f"C0 (twin const, p<={P}) = {C0:.6f}, 2C0 = {2*C0:.6f}")
print(f"R0 = avg_d prod (p-1)/(p-2) over p|2^d-1 (d<={D}, p<={P}) = {R0:.5f};  C0*R0 = {C0*R0:.5f}")
for Cs, name in [(3.3907, "Wu/J-T (C1/2)"), (4.0, "Bombieri-Davenport")]:
    cI = math.log(2) + Cs * 2 * C0 * R0
    print(f"c_I with C_sieve={Cs} ({name}) = {cI:.4f}")
