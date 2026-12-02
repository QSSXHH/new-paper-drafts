# X1 task 39: the borrow automaton driven by the digits of N (exact, Python integers).
# For 1 <= n <= N-1 the borrows of N - n are beta_{i+1} = [n_i + beta_i > N_i]; the digit of N - n at i is
# N_i - n_i - beta_i + b beta_{i+1}.  States: (beta, s_b(n) mod m, s_b(N-n) mod m).
from math import gcd

def digits(N, b):
    d = []
    while N:
        d.append(N % b); N //= b
    return d or [0]

def counts(N, b, m, rule='p', missing=None):
    """counts[a][a2] = #{1<=n<=N-1: last-digit rule, s_b(n)=a, s_b(N-n)=a2 (mod m)}.
    rule 'p': (n_0, b) = 1;  'pp': also ((N-n)_0, b) = 1;  'all': no condition.
    missing: if a digit a0 is given, n and N-n must both avoid it (then m may be 1)."""
    Nd = digits(N, b)
    K = len(Nd)
    # state -> count; state = (beta, s1, s2)
    cur = {(0, 0, 0): 1}
    for i in range(K):
        Ni = Nd[i]
        nxt = {}
        for (beta, s1, s2), c in cur.items():
            for d in range(b):
                bp = 1 if d + beta > Ni else 0
                e = Ni - d - beta + b * bp          # digit of N - n
                if i == 0:
                    if rule in ('p', 'pp') and gcd(d, b) != 1:
                        continue
                    if rule == 'pp' and gcd(e, b) != 1:
                        continue
                if missing is not None and (d == missing or e == missing):
                    # top positions of N-n above its length are 0: handled after the loop (see below)
                    if not (missing == 0):
                        continue
                    # missing digit 0 is not used in this study
                    continue
                key = (bp, (s1 + d) % m, (s2 + e) % m)
                nxt[key] = nxt.get(key, 0) + c
        cur = nxt
    out = [[0] * m for _ in range(m)]
    for (beta, s1, s2), c in cur.items():
        if beta == 0:
            out[s1][s2] += c
    # remove n = 0 and n = N (counted with final borrow 0 if they pass the digit rules)
    for n in (0, N):
        k = N - n
        dn, dk = digits(n, b) if n else [0], digits(k, b) if k else [0]
        ok = True
        if rule in ('p', 'pp') and gcd(n % b, b) != 1: ok = False
        if rule == 'pp' and gcd(k % b, b) != 1: ok = False
        if missing is not None:
            dn_full = dn + [0] * (K - len(dn)); dk_full = dk + [0] * (K - len(dk))
            if missing in dn_full or missing in dk_full: ok = False
        if ok:
            out[sum(dn) % m][sum(dk) % m] -= 1
    return out

def kappa_counts(N, b, rule='p'):
    """exact distribution {kappa: #n} over 1 <= n <= N-1 with the last-digit rule (borrows of N - n)."""
    Nd = digits(N, b)
    cur = {(0, 0): 1}
    for i, Ni in enumerate(Nd):
        nxt = {}
        for (beta, k), c in cur.items():
            for d in range(b):
                bp = 1 if d + beta > Ni else 0
                e = Ni - d - beta + b * bp
                if i == 0:
                    if rule in ('p', 'pp') and gcd(d, b) != 1: continue
                    if rule == 'pp' and gcd(e, b) != 1: continue
                key = (bp, k + bp)
                nxt[key] = nxt.get(key, 0) + c
        cur = nxt
    out = {}
    for (beta, k), c in cur.items():
        if beta == 0:
            out[k] = out.get(k, 0) + c
    for n in (0, N):                      # remove n = 0 and n = N
        ok = not (rule in ('p', 'pp') and gcd(n % b, b) != 1) and not (rule == 'pp' and gcd((N - n) % b, b) != 1)
        if ok:
            out[kappa(n, N, b)] -= 1
            if out[kappa(n, N, b)] == 0: del out[kappa(n, N, b)]
    return out

def kappa(n, N, b):
    """number of borrows in N - n (0 <= n <= N)"""
    Nd = digits(N, b); k = 0; beta = 0
    for i, Ni in enumerate(Nd):
        d = (n // b ** i) % b
        bp = 1 if d + beta > Ni else 0
        k += bp; beta = bp
    return k

if __name__ == '__main__':
    import random
    random.seed(3)
    def sb(x, b):
        return sum(digits(x, b)) if x else 0
    for b in (3, 5, 7, 10):
        for m in (2, 3, 4):
            for _ in range(20):
                N = random.randrange(2, 4000)
                for rule in ('all', 'p', 'pp'):
                    c = counts(N, b, m, rule)
                    d = [[0] * m for _ in range(m)]
                    for n in range(1, N):
                        if rule in ('p', 'pp') and gcd(n % b, b) != 1: continue
                        if rule == 'pp' and gcd((N - n) % b, b) != 1: continue
                        d[sb(n, b) % m][sb(N - n, b) % m] += 1
                    assert c == d, (b, m, N, rule)
            # carry identity
            for _ in range(200):
                N = random.randrange(1, 10 ** 6); n = random.randrange(0, N + 1)
                assert sb(n, b) + sb(N - n, b) == sb(N, b) + (b - 1) * kappa(n, N, b)
    print('automaton self-test ok (brute force, carry identity)')
