# X1 task8: tools for the (F_c) classification of signed (unitary-weighted) q-automata read from the least significant digit.
#   automaton = (S, q, trans) with trans a list of (s, b, s2, weight) ; M(phi)[s2][s] += weight * e(b*phi)
#   B_j(theta) = M(q^{j-1} theta) ... M(theta) ;  beta_L = sup_theta ||B_L(theta)||_1 (max column abs sum) <= q^L.
# Theorem A: (F_c) fails  <=>  beta_L = q^L for all L  <=>  rho(B_K(a/(q^K-1))) = q^K for some K, a.
import numpy as np, itertools, cmath
def e(x):
    return np.exp(2j * np.pi * x)
def M_of(aut, phi):
    S, q, trans = aut
    phi = np.atleast_1d(phi)
    M = np.zeros((len(phi), S, S), dtype=complex)
    for (s, b, s2, w) in trans:
        M[:, s2, s] += w * e(b * phi)
    return M
def B_of(aut, L, X):
    S, q, trans = aut
    P = np.zeros((len(X), S, S), dtype=complex)
    for i in range(S): P[:, i, i] = 1
    for l in range(L):
        P = np.einsum('xij,xjk->xik', M_of(aut, (q**l) * X % 1.0), P)
    return P
def beta_cert(aut, L, rel_err=0.004, chunk=1 << 14):
    S, q, trans = aut
    Lip = np.pi * q**L * (q**L - 1)
    M = 1 << int(np.ceil(np.log2(max(Lip / (rel_err * q**L), 16))))
    h = 1.0 / M; err = Lip * h / 2
    gm = 0.0
    for st in range(0, M, chunk):
        X = np.arange(st, min(M, st + chunk)) * h
        P = B_of(aut, L, X)
        gm = max(gm, np.abs(P).sum(axis=1).max())
    return gm, min(gm + err, float(q**L))
def periodic_rho(aut, Kmax):
    """max over K<=Kmax, a mod q^K-1 of rho(B_K(a/(q^K-1)))^(1/K) / q   (=1 iff an aligned periodic orbit of period K exists)"""
    S, q, trans = aut
    best = (0.0, None)
    for K in range(1, Kmax + 1):
        den = q**K - 1
        X = np.arange(den) / den
        P = B_of(aut, K, X)
        ev = np.abs(np.linalg.eigvals(P)).max(axis=1)
        i = int(np.argmax(ev))
        val = ev[i]**(1.0 / K) / q
        if val > best[0] + 1e-12:
            best = (val, (K, i, den))
    return best
# ---- examples ----
def pattern(w, q=2):
    r = len(w) - 1
    states = list(itertools.product(range(q), repeat=r))
    idx = {s: i for i, s in enumerate(states)}
    wt = tuple(int(ch) for ch in w)
    trans = []
    for s in states:
        for b in range(q):
            window = (b,) + s
            sg = -1 if window == wt else 1
            s2 = ((b,) + s)[:r] if r > 0 else ()
            trans.append((idx[s], b, idx[s2], sg))
    return (len(states), q, trans)
def period_doubling():
    # (-1)^{v2(n+1)}: state 0 = 'still in trailing ones', state 1 = 'a zero has been read'
    return (2, 2, [(0, 1, 0, -1), (0, 0, 1, 1), (1, 0, 1, 1), (1, 1, 1, 1)])
def gelfond(q, alpha):
    # e(alpha s_q(n)): one state, weight e(alpha b)
    return (1, q, [(0, b, 0, cmath.exp(2j * cmath.pi * alpha * b)) for b in range(q)])
