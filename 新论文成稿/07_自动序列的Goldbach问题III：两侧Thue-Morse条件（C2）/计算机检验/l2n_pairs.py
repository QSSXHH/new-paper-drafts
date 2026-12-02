# X1 task 26: check of the structural "pair lemma" for arbitrary k.
#   For every state s (carries gamma_eps <= |eps|, arbitrary borrows) and every block u of length L_k = s0 + k + 2 with
#   u[s0] != u[s0+1] (s0 = ceil(log2(k+1))), the two explicit input paths P, P' below end in the SAME state with OPPOSITE signs.
#   Exhaustive for k=2 (all 192 states, all such u); random states/blocks for k = 3..8.
import itertools, random, math, sys
def step(k, state, inp, d):
    cs, bs = state; x, hs = inp[0], inp[1:]
    EPS = list(itertools.product((0, 1), repeat=k)); ncs = []; nbs = []; sgn = 1
    for idx, ep in enumerate(EPS):
        t = cs[idx] + x + sum(ep[j] * hs[j] for j in range(k))
        y, c2 = t & 1, t >> 1
        b2 = 1 if (d - y - bs[idx]) < 0 else 0
        if b2: sgn = -sgn
        ncs.append(c2); nbs.append(b2)
    return (tuple(ncs), tuple(nbs)), sgn
def run(k, s, u, inputs):
    sg = 1
    for d, inp in zip(u, inputs):
        s, g = step(k, s, inp, d); sg *= g
    return s, sg
def construct(k, s, u):
    """returns (inputs_P, inputs_P') following the proof: steer, reset borrows, flip h_1 at i, split along h_2..h_k, resync."""
    s0 = math.ceil(math.log2(k + 1)); p = s0; i = p + 1
    EPS = list(itertools.product((0, 1), repeat=k)); j = 0; others = list(range(1, k))
    zero = (0,) * (k + 1)
    P = [zero] * s0
    P.append(((0 if u[p] == 1 else 1),) + (0,) * k)          # borrow reset
    P.append(zero)                                         # flip position (P has h_1 = 0)
    # to choose the later x digits we need the carries of the survivors along path P (identical in P')
    state = run(k, s, u[:i + 1], P)[0]
    for t in range(1, k + 1):
        pos = i + t
        surv = [idx for idx, ep in enumerate(EPS) if ep[j] == 1 and all(ep[others[q]] == 1 for q in range(t - 1 if t <= k - 1 else k - 1))]
        g = state[0][surv[0]]
        assert all(state[0][v] == g for v in surv)
        if t <= k - 1:
            hs = [0] * k; hs[others[t - 1]] = 1
            x = (u[pos] - g - 1) % 2                         # survivors (with eps_{l_t}=1) match u[pos]; the others mismatch
        else:
            hs = [0] * k
            x = (1 - u[pos] - g) % 2                         # last survivor mismatches: resync
        inp = (x,) + tuple(hs); P.append(inp)
        state = step(k, state, inp, u[pos])[0]
    Pp = list(P); hs = [0] * (k + 1); hs[1 + j] = 1; Pp[i] = tuple(hs)
    return P, Pp, s0 + k + 2
def states_all(k):
    EPS = list(itertools.product((0, 1), repeat=k))
    for cs in itertools.product(*[range(sum(e) + 1) for e in EPS]):
        for bs in itertools.product((0, 1), repeat=len(EPS)):
            yield (tuple(cs), tuple(bs))
if __name__ == "__main__":
    ok = bad = 0
    k = 2; s0 = math.ceil(math.log2(k + 1)); L = s0 + k + 2
    for s in states_all(k):
        for u in itertools.product((0, 1), repeat=L):
            if u[s0] == u[s0 + 1]: continue
            P, Pp, _ = construct(k, s, u)
            e1, g1 = run(k, s, u, P); e2, g2 = run(k, s, u, Pp)
            if e1 == e2 and g1 == -g2: ok += 1
            else: bad += 1
    print("k=2 exhaustive (L=%d): %d (state, block) pairs, %d failures" % (L, ok + bad, bad)); sys.stdout.flush()
    random.seed(26)
    for k in range(1, 9):
        EPS = list(itertools.product((0, 1), repeat=k)); s0 = math.ceil(math.log2(k + 1)); L = s0 + k + 2
        ok = bad = 0
        for trial in range(300 if k <= 6 else 60):
            s = (tuple(random.randint(0, sum(e)) for e in EPS), tuple(random.randint(0, 1) for _ in EPS))
            u = [random.randint(0, 1) for _ in range(L)]; u[s0 + 1] = 1 - u[s0]
            P, Pp, _ = construct(k, s, u)
            e1, g1 = run(k, s, u, P); e2, g2 = run(k, s, u, Pp)
            if e1 == e2 and g1 == -g2: ok += 1
            else: bad += 1
        print("k=%d (L_k=%d, s0=%d): random states/blocks %d, failures %d; guaranteed contraction 1-2^(1-(k+1)L_k) = 1-2^-%d"
              % (k, L, s0, ok + bad, bad, (k + 1) * L - 1)); sys.stdout.flush()
