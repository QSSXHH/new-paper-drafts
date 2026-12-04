from fractions import Fraction


def convergents(caps):
    q, p = [1], [0]
    q_prev, p_prev = 0, 1
    for cap in caps:
        q_prev, next_q = q[-1], cap * q[-1] + q_prev
        p_prev, next_p = p[-1], cap * p[-1] + p_prev
        q.append(next_q)
        p.append(next_p)
    return q, p


def append_cap(cap, caps, q, p):
    caps.append(cap)
    q.append(cap * q[-1] + q[-2])
    p.append(cap * p[-1] + p[-2])


def exact_horizon_exponents():
    q_depth = Fraction(2)
    detector_height = Fraction(1)
    carrier = q_depth + detector_height
    sample = Fraction(1)
    rational = Fraction(2)
    linear_dirichlet = (detector_height + carrier + 2 * sample) / 2
    rows = {
        "short-divisor ordinary step": 2 * sample + Fraction(1, 4),
        "pure linear ceiling": Fraction(2) + Fraction(2, 100_000),
        "deep mixed comparison": rational + 2 * detector_height + sample,
        "linear detector mean": linear_dirichlet + detector_height + carrier,
        "opposing spacing": 3 * sample + carrier,
        "quadratic comparison": rational + 2 * detector_height + sample + carrier,
        "tail horizon product": q_depth + detector_height,
    }
    assert max(rows.values()) == 8
    assert all(bound < 9 for bound in rows.values())
    eta = Fraction(99_981, 100_000)
    u = (1 - eta) / 100
    delta = u / 1000
    assert 1 + eta + u + 2 * delta / 100 < 2
    eps_nest = Fraction(8, 100_000)
    u_nest = eps_nest / 100
    delta_nest = u_nest / 1000
    assert 1 - eps_nest + u_nest + 2 * delta_nest / 100 < 1
    return rows


def rational_bracket(caps):
    q, p = convergents(caps)
    a, b = (p[-2], q[-2]), (p[-1], q[-1])
    return (a, b) if a[0] * b[1] < b[0] * a[1] else (b, a)


def real_integer_bracket(a, b, bracket):
    values = tuple((a * pn - b * qn, qn) for pn, qn in bracket)
    return values if a >= 0 else values[::-1]


def toy_fixed_stages():
    caps = [3, 4]
    q, p = convergents(caps)
    stages = []
    for h, length in ((7, 6), (9, 8), (15, 10)):
        start = len(caps)
        assert start % 2 == 0 and q[start] % 2 == 1
        assert h % 2 == 1 and h > max(caps)
        j = start if not stages else start + 2
        depth = j + length
        while len(caps) < depth:
            append_cap(h + len(caps) % 2, caps, q, p)
        assert q[depth] % 2 == 1
        target = q[depth] - 1
        horizon = target ** 10
        while len(caps) % 2 or q[-1] <= horizon:
            append_cap(h + len(caps) % 2, caps, q, p)
        end = len(caps)
        assert q[end - 2] <= horizon < q[end]
        crossing = end - 1 if q[end - 1] > horizon else end
        assert max(caps[:crossing]) == h + 1
        assert caps[j:depth] == [h, h + 1] * (length // 2)
        stages.append((h, j, depth, crossing, target))
    # Enlarge the first unused partial quotient by an amount
    # vastly above the last stage's cap bound.
    append_cap(q[-1] + 1, caps, q, p)
    for cap in (1, 2, 3, 1, 2, 1):
        append_cap(cap, caps, q, p)
    return caps, q, p, stages


def check_tail_scaling(caps, q, p, stages):
    bracket = rational_bracket(caps)
    real_tests = ordinary_tests = identities = locks = 0
    height = 7
    for h, j, depth, crossing, target in stages:
        horizon = target ** 9
        for i in range(crossing):
            if q[i] > horizon:
                break
            low, high = real_integer_bracket(q[i], p[i], bracket)
            assert low[0] * high[0] > 0
            assert all(abs(num) * (h + 3) * q[i] >= den
                       for num, den in (low, high))
            ordinary_tests += 1
        for i in (j - 1, j, j + 1, depth - 1, depth):
            tail_q, tail_p = convergents(caps[i:crossing])
            assert tail_q[-1] > height
            for r, (qr, pr) in enumerate(zip(tail_q, tail_p)):
                assert q[i + r] == q[i] * qr + q[i - 1] * pr
                identities += 1
            for a in range(-height, height + 1):
                for b in range(-height, height + 1):
                    if a == b == 0:
                        continue
                    low, high = real_integer_bracket(
                        a * q[i] + b * q[i - 1], a * p[i] + b * p[i - 1], bracket)
                    assert low[0] * high[0] > 0
                    for num, den in (low, high):
                        assert abs(num) * 2 * (h + 3) * height * q[i] >= den
                        assert abs(num) * q[i] <= 2 * height * den
                    real_tests += 1

        def floor_alpha(n):
            results = [n * pn // qn for pn, qn in bracket]
            assert results[0] == results[1]
            return results[0]

        # These three high paths use only F->G and G->G.
        # Their low prefixes are the specified two G words.
        head = q[j] - 1
        for extra in range(3):
            n = head + sum(q[i] for i in range(j, depth)) + extra * q[depth - 1]
            v = floor_alpha(n + 1)
            v_mirror = floor_alpha(target - n + 1)
            assert v + v_mirror == p[depth]
            start, _ = real_integer_bracket(n + 1 - q[j] - q[depth],
                                            v - p[j] - p[depth], bracket)
            finish, _ = real_integer_bracket(-q[j - 1] - n - 1,
                                             -p[j - 1] - v, bracket)
            assert start[0] > 0 and finish[0] > 0
            locks += 1
    return ordinary_tests, identities, real_tests, locks


def main():
    rows = exact_horizon_exponents()
    caps, q, p, stages = toy_fixed_stages()
    ordinary, identities, pure, locks = check_tail_scaling(caps, q, p, stages)
    print(f"exact finite-carrier exponent rows: {len(rows)}, maximum {max(rows.values())}")
    print(f"successive even toy stages with buffer N^10: {len(stages)}")
    print(f"exact convergent bounds below N^9: {ordinary}")
    print(f"exact shifted denominator identities: {identities}")
    print(f"exact pure error frequency tests: {pure}")
    print(f"exact two-leg floor and lock tests: {locks}")


if __name__ == "__main__":
    main()
