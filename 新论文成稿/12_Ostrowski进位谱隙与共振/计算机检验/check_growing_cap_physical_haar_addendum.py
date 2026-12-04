"""Exact low-word and reduced target replay for the physical Haar obstruction."""

from fractions import Fraction
from pathlib import Path
from runpy import run_path


ENGINE = run_path(str(Path(__file__).with_name("check_growing_cap_complement_obstruction.py")))
continuants, word = (ENGINE[name] for name in ("continuants", "word"))


def check(h, j):
    caps = (2, 3, 1) + (h,) * 16 + ((1,) * 7 + (h,) * 9) * 3 + (h,) * 20
    q, p = continuants(caps)
    alpha = Fraction(p[-1], q[-1])
    candidates = range(len(caps) - 5, len(caps) - 2)
    l, = (i for i in candidates if not (q[i] + q[i - 1]) % 2)
    n = q[l] + q[l - 1] - 2
    assert n % 2 == 0 and q[l] <= n < q[l + 1]
    error = [v * alpha - u for v, u in zip(q, p)]
    e, ep = abs(error[j]), abs(error[j - 1])
    v1, v2 = q[j] - 1, q[j - 1] - 1
    assert word(v1, q, caps)[j - 1] > 0 and word(v2, q, caps)[j - 1] == 0
    p1, p2 = ((v + 1) * alpha // 1 for v in (v1, v2))
    assert p1 + p2 == p[j] + p[j - 1] - 1

    orient = (-1) ** j
    reflected_tail = ep - e + orient * (error[l] + error[l - 1])
    lo = max(-e, reflected_tail - ep)
    hi = min(ep - e, reflected_tail + e)
    assert ep - 2 * abs(error[l - 1]) <= hi - lo <= ep
    tail1 = (lo + hi) / 2
    tail2 = reflected_tail - tail1
    x1 = v1 * alpha - p1 + orient * tail1
    x2 = v2 * alpha - p2 + orient * tail2
    p_total = p[l] + p[l - 1] - 1
    assert x1 + x2 == n * alpha - p_total
    for sheet in (0, 1, h - 1):
        y1 = (x1 + alpha + sheet) / h
        y2 = ((n + 2) * alpha / h - y1) % 1
        assert (h * y1) % 1 - alpha == x1
        assert (h * y2) % 1 - alpha == x2

    a, b = q[j - 1], q[j] - q[j - 1]
    c, d = p[j - 1], p[j] - p[j - 1]
    det = a * d - b * c
    assert abs(det) == 1
    m = det * (d * (n - v1 - v2) - b * (p_total - p1 - p2))
    reduced_caps = (1,) + caps[j:]
    qg, pg = continuants(reduced_caps)
    gamma = Fraction(pg[-1], qg[-1])
    depth = l - j + 1
    assert m == qg[depth] + qg[depth - 1] - 2
    assert abs((m + 2) * gamma - pg[depth] - pg[depth - 1]) < Fraction(2, qg[depth])
    reduced_length = (hi - lo) * gamma / ep
    assert 1 - Fraction(3, h) <= reduced_length <= 1


if __name__ == "__main__":
    cases = [(h, j) for h in (17, 33, 101) for j in (7, 8, 9)]
    for case in cases:
        check(*case)
    print(f"exact original locked arcs and reduced targets: {len(cases)}")
