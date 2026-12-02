# X1 task 23: existence/size of the 2-level shifts needed by the free-window digit removal (Lemma FW):
#   for a block B=[b0,b1) ABOVE the window W=[w0,w0+rho), find K with
#   K*alpha mod 2^{b1} (centred) = 2^{w0} p + eta,  p odd, |p| <= 2^{b0-w0-sigma-rho}, |eta| <= 2^{w0-sigma-rho}.
#   Pigeonhole predicts K ~ 2^{(b1-b0)+2 sigma+2 rho+1}.  Python ints (exact).
import random
random.seed(2323)
def find(alpha, b0, b1, w0, sig, rho, Kmax):
    md = 1 << b1; P = 1 << (b0 - w0 - sig - rho); E = 1 << (w0 - sig - rho)
    for K in range(1, Kmax):
        v = (K * alpha) % md
        if v >= md // 2: v -= md
        p, eta = divmod(v + E, 1 << w0); eta -= E
        if abs(eta) <= E and p % 2 == 1 and abs(p) <= P and p != 0: return K
    return None
for (w0, rho, b0, mu, sig) in ((20, 3, 30, 6, 3), (24, 3, 36, 6, 3), (30, 4, 44, 6, 3)):
    b1 = b0 + mu; pred = 2 ** (mu + 2 * sig + 2 * rho + 1)
    Ks = []
    for _ in range(12):
        alpha = random.getrandbits(60) | 1
        K = find(alpha, b0, b1, w0, sig, rho, 64 * pred)
        Ks.append(K)
    found = [k for k in Ks if k is not None]
    print("window [%d,%d), block [%d,%d), sigma=%d: found %d/12, max K = %s, predicted scale %d" % (w0, w0 + rho, b0, b1, sig, len(found), max(found) if found else None, pred))
