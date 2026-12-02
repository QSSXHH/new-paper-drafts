"""Exact arithmetic checks for the joint cap gcd zero and interior pairings."""

from collections import namedtuple
from math import comb, gcd


System = namedtuple("System", "caps q p e signed discriminant")
Window = namedtuple("Window", "mu P A L T Z u r endpoint star v B")


def plus(a, b):
    return a[0] + b[0], a[1] + b[1]


def scale(amount, a):
    return amount * a[0], amount * a[1]


def sum_pairs(terms):
    first, second = 0, 0
    for a, b in terms:
        first += a
        second += b
    return first, second


def scalar_sign(a):
    return (a > 0) - (a < 0)


def exact_sign(system, pair):
    a, b = pair
    if not a or not b or scalar_sign(a) == scalar_sign(b):
        return scalar_sign(a or b)
    heavier = scalar_sign(a * a - system.discriminant * b * b)
    assert heavier
    return scalar_sign(a if heavier > 0 else b)


def less(system, a, b):
    return exact_sign(system, plus(b, scale(-1, a))) > 0


def periodic_system(a, b, depth):
    caps = [(a, b)[i % 2] for i in range(depth)]
    q, p = [1], [0]
    q_previous, p_previous = 0, 1
    for cap in caps:
        q.append(cap * q[-1] + q_previous)
        p.append(cap * p[-1] + p_previous)
        q_previous, p_previous = q[-2], p[-2]
    ab = a * b
    signed = [(-ab * q_i - 2 * a * p_i, q_i) for p_i, q_i in zip(p, q)]
    errors = [scale((-1) ** i, value) for i, value in enumerate(signed)]
    system = System(caps, q, p, errors, signed, ab * ab + 4 * ab)
    assert all(exact_sign(system, value) > 0 for value in errors)
    return system


def make_window(s, A, L, mu):
    P = (4 * (s + 2) - 1).bit_length()
    P_A = (64 * (A + 1) - 1).bit_length()
    T, Z = 2 * P + 4 + 2 * P_A, 26 + 8 * P + L
    u = mu + 8 + 6 * P
    r = u + Z
    endpoint, star = r + 2, r + Z + 4
    v = star + L + 2
    B = v - mu + Z + T
    assert B == 96 + 32 * P + 4 * L + 2 * P_A
    return Window(mu, P, A, L, T, Z, u, r, endpoint, star, v, B)


def digits(value, system, cutoff):
    assert 0 <= value < system.q[cutoff]
    word = [0] * cutoff
    for i in reversed(range(cutoff)):
        word[i], value = divmod(value, system.q[i])
    assert value == 0 and 0 <= word[0] < system.caps[0]
    for i, digit in enumerate(word[1:], start=1):
        assert 0 <= digit <= system.caps[i]
        if digit == system.caps[i]:
            assert word[i - 1] == 0
    return word


def phase_pair(system, s, cutoff, layer_words, allowed_bottoms, expected):
    total = [0, 0]
    for j in range(s + 1):
        previous = None
        for bottom in allowed_bottoms(j):
            words = layer_words(j, bottom)
            count = [sum(digits(word, system, cutoff)) for word in words]
            layer = (count[0] - count[1], count[2] - count[3])
            if previous is not None:
                assert layer == previous
            previous = layer
        for axis, change in enumerate(previous):
            total[axis] += (-1) ** j * comb(s, j) * change
    assert tuple(total) == expected


def check_zero(system, window, s, t, ell):
    q, c, e = system.q, system.caps, system.e
    P, A, T, Z = window.P, window.A, window.T, window.Z
    D, g = ell + 4, t + 2 * P
    b, h, u = t + 3 + 2 * P, t + 7 + 4 * P, t + 8 + 6 * P
    d = q[h]
    assert s * d < q[u - 1]
    assert less(system, scale(s + 3, e[h]), e[b])
    xp, xm = q[ell], q[ell] + q[ell + 2]
    hp = c[ell + 3] * q[ell + 3] + c[ell + 1] * q[ell + 1]
    hm = ((c[ell + 3] - 1) * q[ell + 3] + c[ell + 2] * q[ell + 2]
          + (c[ell] - 1) * q[ell] + q[ell - 1])
    assert xp + hp == xm + hm == q[D]
    w, p = D + 1, D + 3 + 2 * P
    nu = w + T
    assert p <= t + Z - 8 and nu <= t + Z + T
    target_bound = scale(2, e[t + Z - 1])
    guard_error = scale(A + 1, e[nu - 1])
    assert less(system, scale(64, guard_error), e[p])
    assert less(system, scale(4, target_bound), e[p])
    max_y = scale(s + 1, plus(e[p], guard_error))
    min_y = plus(e[p], scale(-1, guard_error))
    assert less(system, target_bound, min_y)
    assert less(system, plus(target_bound, max_y), e[D])

    def allowed_bottoms(j):
        for incoming in (0, (j + 1) * (q[t] - 1)):
            common = q[g] + incoming
            for C0 in (-q[t], 0, q[t]):
                assert 0 < common < q[b - 1]
                assert 0 < common - C0 < q[b - 1] < d
                yield common, common - C0

    for x_plus, x_minus, h_plus, h_minus, vector in (
        (xp, xm, hp, hm, (0, (-1) ** s * c[ell])),
        (hp, hm, xp, xm, ((-1) ** (s + 1) * c[ell], 0)),
    ):
        for base in (x_plus - s * d, x_minus - s * d):
            assert not any(digits(base, system, D)[:b])

        def layer_words(j, bottom):
            B0, reflected_B0 = bottom
            Y = (s - j) * d
            return (x_plus - Y + B0, x_minus - Y + B0,
                    h_plus + Y - reflected_B0, h_minus + Y - reflected_B0)

        phase_pair(system, s, D, layer_words, allowed_bottoms, vector)


def check_interior(system, window, s):
    q, c, e, E = system.q, system.caps, system.e, system.signed
    mu, P, u, r, j_star, v = window.mu, window.P, window.u, window.r, window.star, window.v
    d = q[mu + 7 + 4 * P]
    b = mu + 3 + 2 * P
    C_L, C = q[u], q[u] + q[v]
    assert q[u - 1] <= C_L <= q[r] - 1 - q[u - 1]
    oriented_tail = scale((-1) ** (r + 1), E[v])
    assert less(system, scale(2, e[j_star]), plus(oriented_tail, e[r + 1]))
    assert less(system, scale(2, e[j_star]), plus(e[r], scale(-1, oriented_tail)))

    mirror_orientation = (-1) ** (mu + 1)
    base_tail = scale(mirror_orientation, plus(E[u], E[v]))
    left_dist = plus(base_tail, e[mu + 1])
    right_dist = plus(e[mu], scale(-1, base_tail))
    sign_of_shift = 1 if less(system, left_dist, right_dist) else -1
    g = next(k for k in (b, b + 1) if (-1) ** (k + 1) * mirror_orientation == sign_of_shift)
    G = q[g]
    assert (s + 1) * q[mu] < G < d

    for i in range(j_star, j_star + window.L):
        T_plus, T_minus = C - q[i + 1], C - q[i + 1] + q[i]
        true_low = digits(C_L, system, r + 1)
        for T in (T_plus, T_minus):
            assert digits(T, system, v + 1)[:r + 1] == true_low
            assert not any(digits(T - G, system, v + 1)[:mu + 1])

        def allowed_bottoms(j):
            return (0, (j + 1) * (q[mu] - 1))

        def forward(j, B1):
            W = q[i + 1] - (s - j) * d + B1
            return W, W - q[i], C - W, C - W + q[i]

        def mirror(j, B1):
            W = T_plus - G + j * d + B1
            return W, W + q[i], C - W, C - W - q[i]

        phase_pair(system, s, v + 1, forward, allowed_bottoms, ((-1) ** (s + 1) * c[i], 0))
        phase_pair(system, s, v + 1, mirror, allowed_bottoms, (0, -c[i]))


def check_endpoint_labels(system, window):
    q, c, e, E = system.q, system.caps, system.e, system.signed
    low_word, D = q[window.u], window.r + 1
    for begin, label in ((D, low_word - q[D - 1]), (D + 1, low_word - q[D])):
        m = window.v + (begin - window.v) % 2
        C = low_word + sum(c[i] * q[i] for i in range(begin, m + 1, 2))
        word = digits(C, system, m + 1)
        assert word[:D] == digits(low_word, system, D)
        assert abs(label) <= q[window.endpoint] and word[m] > 0
        tail = sum_pairs(scale(c[i], E[i]) for i in range(begin, m + 1, 2))
        endpoint_tail = E[D - 1] if begin == D else E[D]
        assert plus(tail, endpoint_tail) == E[m + 1]
        radius = scale(2, e[window.star])
        assert less(system, e[m + 1], radius)
        assert less(system, plus(radius, e[m]), scale(2, e[window.endpoint + window.Z - 1]))


def check_resonance(a, b):
    system = periodic_system(a, b, 5)
    divisor = gcd(a, b)
    checked = 0
    for j, Q in enumerate(system.q[2:], start=2):
        if Q % 2:
            continue
        N = Q - 2
        for n in range(N + 1):
            first = sum(digits(n, system, j))
            second = sum(digits(N - n, system, j))
            assert (first + second + 2) % divisor == 0
        checked += 1
        print(f"period ({a},{b}): exact even-target congruence mod {divisor} for N={N}")
    assert checked


def main():
    for a, b in ((1, 2), (2, 1), (2, 2), (2, 3)):
        for s in (2, 3, 8, 16, 74, 128):
            window = make_window(s, max(a, b), 2, 2)
            system = periodic_system(a, b, window.mu + window.B + 2)
            for t in (window.u, window.endpoint, window.v):
                first = t + 12 + 6 * window.P
                candidates = range(first, first + window.L)
                assert gcd(*(system.caps[i] for i in candidates)) == gcd(a, b)
                for ell in candidates:
                    check_zero(system, window, s, t, ell)
            check_interior(system, window, s)
            check_endpoint_labels(system, window)
        print(f"caps ({a},{b}): zero axes, both interior parities, and both endpoint branches")
    for a in (2, 3, 4, 5):
        check_resonance(a, a)
    for a, b in ((2, 4), (3, 6), (4, 6)):
        check_resonance(a, b)
    print("All checks passed in integer and quadratic arithmetic.")


if __name__ == "__main__":
    main()
