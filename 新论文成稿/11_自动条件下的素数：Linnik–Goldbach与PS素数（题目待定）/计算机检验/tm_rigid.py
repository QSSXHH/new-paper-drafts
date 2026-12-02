# tm_rigid.py -- Thue--Morse on both primes at N = 2^M (the rigid case) and at N - 2^k: shares of the sign classes.
# Evidence only.  Run: python -I tm_rigid.py 20 > tm_rigid_M20.log
import math, sys
M = int(sys.argv[1]) if len(sys.argv) > 1 else 20
X = 1 << M
isp = bytearray([1]) * (X + 1)
isp[0] = isp[1] = 0
for i in range(2, int(X ** 0.5) + 1):
    if isp[i]:
        isp[i*i::i] = bytearray(len(range(i*i, X + 1, i)))
primes = [p for p in range(3, X + 1) if isp[p]]
t = lambda n: 1 - 2 * (n.bit_count() & 1)

def shares(n):
    # counts of ordered pairs p+p'=n, p,p' odd primes, by sign pattern (t(p),t(p'))
    c = {(1,1):0,(1,-1):0,(-1,1):0,(-1,-1):0}
    for p in primes:
        if p >= n: break
        q = n - p
        if q > 2 and isp[q]:
            c[(t(p), t(q))] += 1
    return c

out = []
out.append(f"# M={M}, X=2^M={X}, #odd primes={len(primes)}")
N = X
s = shares(N)
tot = sum(s.values())
out.append(f"N=2^{M}: total={tot} shares " + " ".join(f"{k}:{v/tot:.4f}" for k, v in s.items()))
out.append("rigid: pattern with e1*e2=(-1)^M must have share 0: " + str([(k, v) for k, v in s.items() if k[0]*k[1] == (-1)**M]))
out.append("one power of two: n = 2^M - 2^k ; share of the forbidden product class e1*e2=(-1)^M among all pairs")
for k in range(1, M):
    n = N - (1 << k)
    s = shares(n)
    tot = sum(s.values())
    forb = sum(v for kk, v in s.items() if kk[0]*kk[1] == (-1)**M)
    out.append(f"  k={k:2d}  total={tot:6d}  forbidden-class share={forb/tot:.4f}")
# generic comparison
import random
random.seed(1)
gen = []
for _ in range(6):
    n = random.randrange(X//2, X) & ~1
    s = shares(n); tot = sum(s.values())
    gen.append(sum(v for kk, v in s.items() if kk[0]*kk[1] == (-1)**M)/tot)
out.append("generic even n in [X/2,X): forbidden-class share " + " ".join(f"{g:.4f}" for g in gen))
print("\n".join(out))
