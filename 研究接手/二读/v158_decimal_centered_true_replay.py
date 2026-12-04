from collections import Counter, defaultdict
from fractions import Fraction
from math import gcd, isqrt


def is_prime(n):
    return n >= 2 and all(n % p for p in range(2, isqrt(n) + 1))


def mangoldt_labels(bound):
    labels = {}
    for p in range(2, bound):
        if is_prime(p):
            power = p
            while power < bound:
                labels[power] = p
                power *= p
    return labels


def conductor_cut(a, b):
    r = 2**a * 5**b
    ell = (max(a, b) + 1) // 2
    p = 10**ell
    w = r // gcd(r, p)
    j = 1
    while j < w:
        j *= 10
    return r, p, w, j


def replay_postnikov():
    checks = 0
    for a in range(6):
        for b in range(6):
            r, p, w, j = conductor_cut(a, b)
            h = 10 ** max(a, b)
            assert p % w == 0 and p**2 % r == 0 and h % (p * j) == 0
            assert j < 10 * w
            for digit in range(p):
                if gcd(digit, 10) > 1:
                    continue
                inv = pow(digit, -1, w) if w > 1 else 0
                for z in sorted({0, 1, j // 2, j - 1}):
                    for v in (0, 1, 2):
                        n = digit + p * (z + j * v)
                        phase = inv * (z + j * v) % w
                        assert (n - digit * (1 + p * phase)) % r == 0
                        checks += 1
            for prime in (2, 5):
                if w % prime == 0:
                    assert gcd(r, p * (w // prime)) == r // prime
    return checks


def digit_units(n):
    return gcd(n, 10) == 1


def replay_true_carrier():
    x, d, h, m = 10000, 1000, 10, 100
    labels = mangoldt_labels(x)
    target_cases, rectangles, residue_checks = 0, 0, 0
    for forbidden in map(str, range(10)):
        allowed = {
            n for n in range(x // 10, x)
            if digit_units(n) and forbidden not in str(n)
        }
        for n in range(x // 2, x, 208):
            genuine = {y for y in allowed if n - y in allowed}
            groups = defaultdict(set)
            for y in genuine:
                u = y % d
                carry = int(u > n % d)
                groups[y // m, carry].add(u % m)
            for tag, cell in groups.items():
                start = tag[0] * m
                # Test two resolved bottom cuts, with the upper word frozen.
                for p, j in ((10, 10), (10, 1)):
                    assert m % (p * j) == 0
                    fibers = defaultdict(set)
                    witness_full = [start + v for v in cell]
                    for y in witness_full:
                        xword = n - y
                        z = (y // p) % j
                        c1 = (y % p + xword % p) // p
                        c2 = (y % (p * j) + xword % (p * j)) // (p * j)
                        fibers[y // (p * j), c1, c2].add((y % p, z))
                    for fiber in fibers.values():
                        a_set, z_set = zip(*fiber)
                        assert fiber == {(a, z) for a in set(a_set) for z in set(z_set)}
                        rectangles += 1
            for modulus in (1, 3, 7, 9):
                true, coarse, center = Counter(), Counter(), Counter()
                for (interval, _), cell in groups.items():
                    weights = Counter(v % h for v in cell)
                    for a in range(h):
                        assert sum(m * int(v in cell) - h * weights[a] for v in range(a, m, h)) == 0
                    for v in range(m):
                        y = interval * m + v
                        if y not in labels or (n - y) % modulus:
                            continue
                        p = labels[y]
                        true[p] += m * int(v in cell)
                        coarse[p] += h * weights[v % h]
                        center[p] += m * int(v in cell) - h * weights[v % h]
                brute = Counter(labels[y] for y in genuine if y in labels and (n - y) % modulus == 0)
                for p in true.keys() | coarse.keys() | center.keys() | brute.keys():
                    assert m * brute[p] == true[p] == coarse[p] + center[p]
                target_cases += 1
            w = [int(digit_units(u)) * (1 - 10 * int(u // (d // 10) == int(forbidden))) for u in range(d)]
            assert all(sum(w[a::h]) == 0 for a in range(h))
            assert sum(w[y % d] for y in genuine) == len(genuine)
            for q in range(1, 28):
                sums = [sum(w[a::q]) for a in range(q)]
                assert max(map(abs, sums)) <= 40
                assert sum(v * v for v in sums) <= 1600 * d
                residue_checks += 1
    return target_cases, rectangles, residue_checks


def replay_margins():
    assert 9**10000 < 10**9543
    assert 8**9000 * 9**1000 > 10**9082
    assert 10**19084 < 81**10000 < 10**19085
    assert 2**10 > 10**3
    alpha = Fraction(9543, 10000)
    gamma = Fraction(9082, 10000)
    eta_lower = Fraction(9084, 10000)
    eta_gap = Fraction(3, 10000)
    lower_char_exponent = (eta_lower * Fraction(13, 10) - 1) / Fraction(26, 10)
    assert lower_char_exponent > Fraction(69, 1000)
    kappa, zeta, s = Fraction(16, 25), Fraction(1, 10), Fraction(89, 100)
    r_cut, c = Fraction(31, 100), Fraction(69, 1000)
    left_low = Fraction(5, 3) - (2 - alpha) - gamma + (1 - alpha + Fraction(2, 5)) * kappa
    left_high = 2 * s - (2 - alpha) - gamma + (1 - alpha + 2 * (1 - s)) * kappa
    right_low = max(0, (1 - s) * (2 * (r_cut + zeta) - 1)) - c * r_cut + eta_gap
    right_high = (1 - s) * (2 * kappa - 1) - c * (kappa - zeta) + eta_gap
    assert max(left_low, left_high) < -Fraction(19, 10000)
    assert max(right_low, right_high) < -Fraction(61, 10000)
    assert (Fraction(12, 5) + Fraction(1, 100)) * (r_cut + zeta) < 1
    return left_low, left_high, max(right_low, right_high)


if __name__ == "__main__":
    print("Exact Postnikov CRT identities:", replay_postnikov())
    print("Exact true Mangoldt projection, carry rectangles, residue-proxy checks:", *replay_true_carrier())
    print("Rational upper bounds for the final left and right exponents:", *replay_margins())
