from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product
from math import comb, gcd
from pathlib import Path
from runpy import run_path


FIELD = 65537
GENERATOR = 3


def root_of(order):
    assert (FIELD - 1) % order == 0
    root = pow(GENERATOR, (FIELD - 1) // order, FIELD)
    assert pow(root, order, FIELD) == 1
    if order > 1:
        assert pow(root, order // 2, FIELD) == FIELD - 1
    return root


def budgets():
    f = Fraction
    assert 99 * 99 > 2 * 70 * 70
    assert 239 ** 50 < 2 ** 89 * 70 ** 50
    assert 3 ** 500 < 2 ** 793
    assert f(110, 1000) < f(414, 1000) * f(94, 347)
    boxes = ((f(853, 1000), f(90, 1000)), (f(893, 1000), f(110, 1000)))
    margins = [f(2, 5) * scale - d - f(89, 100) * f(275, 1000) for scale, d in boxes]
    assert min(margins) > 0
    return margins


def prepare_weights(limit):
    helper = run_path(str(Path(__file__).with_name("v159_prime_high_anchor_replay.py")))
    divisors, is_prime, _ = helper["arithmetic"](limit)
    prime = {u: u for u in range(3, limit + 1, 2) if is_prime[u]}
    composite = {}
    for u in range(3, limit + 1, 2):
        if is_prime[u] or any(u % p == 0 for p in (3, 5, 7)):
            continue
        log_value = 0
        for p in divisors[u]:
            if is_prime[p]:
                quotient = u
                while quotient % p == 0:
                    quotient //= p
                    log_value += p
        composite[u] = log_value
    return prime, composite


def signed_carries(D, a, b, weights_a, weights_b):
    group = defaultdict(Counter)
    physical = defaultdict(Counter)
    for u, v in product(weights_a, weights_b):
        x, y = a * u, b * v
        j, r = divmod(x, D)
        k, s = divmod(y, D)
        n = j + k
        if not 160 <= D * (n + 1) <= 1600:
            continue
        if x > 5 * D * (n + 1) // 8:
            continue
        assert Fraction(u * a, D) // 1 == j and Fraction(v * b, D) // 1 == k
        sign = (-1) ** (j.bit_count() + k.bit_count())
        weight = sign * weights_a[u] * weights_b[v]
        group[n][(r + s) % D] += weight
        physical[x + y][n] += weight
        assert x + y in (D * n + (r + s) % D, D * (n + 1) + (r + s) % D)
    return group, physical


def check_packet(D, d, group, physical):
    root = root_of(D)
    inv_D = pow(D, -1, FIELD)
    q = D // d
    inv_q = pow(q, -1, FIELD)
    packets = 0
    differences = 0
    energy = 0
    for n, values in group.items():
        modes = [sum(w * pow(root, m * r, FIELD) for r, w in values.items()) % FIELD for m in range(D)]
        conjugates = [modes[-m % D] for m in range(D)]
        bins = [sum(modes[j + ell * q] for ell in range(d)) * inv_D % FIELD for j in range(q)]
        conjugate_bins = [
            sum(conjugates[j + ell * q] for ell in range(d)) * inv_D % FIELD for j in range(q)
        ]
        for j in range(q):
            expected = sum(w * pow(root, j * r, FIELD) for r, w in values.items() if r % d == 0)
            assert bins[j] == expected * inv_q % FIELD
            packets += 1
        assert sum(bins) % FIELD == values[0] % FIELD
        assert values[0] == physical[D * (n + 1)][n]
        parseval = sum(bins[j] * conjugate_bins[j] for j in range(q)) % FIELD
        assert parseval == inv_q * sum(w * w for r, w in values.items() if r % d == 0) % FIELD
        for shift in {0, 1 % q, (q // 2) % q}:
            direct = sum(bins[j] * conjugate_bins[(j + shift) % q] for j in range(q))
            expanded = sum(
                modes[m] * conjugates[m2]
                for m, m2 in product(range(D), repeat=2) if (m2 - m) % q == shift
            )
            assert direct % FIELD == expanded * inv_D * inv_D % FIELD
            differences += 1
        energy += sum(w * w for r, w in values.items() if r % d == 0)
    upper_carry = 0
    root8 = root_of(8)
    for n_physical, carry in physical.items():
        if n_physical % d:
            continue
        assert set(carry).issubset({n_physical // D, n_physical // D - 1})
        separate = sum(w * w for w in carry.values())
        average = 0
        for k in range(8):
            f = sum(w * pow(root8, k * n, FIELD) for n, w in carry.items())
            f_star = sum(w * pow(root8, -k * n, FIELD) for n, w in carry.items())
            average += f * f_star
        assert average * pow(8, -1, FIELD) % FIELD == separate % FIELD
        upper_carry += separate
    assert energy <= 2 * upper_carry
    return packets, differences, len(physical)


def periodicity_and_error_replay():
    permutations = 0
    error_checks = 0
    groups = ((3, 5, 7), (11, 13, 17))
    all_small = set(sum(groups, ()))
    for d, (a, b) in product((1, 2, 4, 8, 16), ((19, 23), (31, 37), (23 * 29, 31))):
        shifts = {(b * (ell * a + j * d)) % (a * d) for ell in range(d) for j in range(a)}
        assert shifts == set(range(a * d))
        permutations += 1
        for n in range(2000, 2305, 16):
            u0 = n * pow(a, -1, b) % b
            v0 = (n - a * u0) // b
            lb = (1 - u0 + b - 1) // b
            ub = (v0 - 1) // a
            for k in range(lb, ub + 1):
                u, v = u0 + b * k, v0 - a * k
                if u % 2 == 0 or any(v % p == 0 for p in all_small):
                    continue
                hit_single = [sum(u % p == 0 for p in group) for group in groups]
                hit_union = [sum(u % p == 0 or v % p == 0 for p in group) for group in groups]
                assert hit_single == hit_union
                parts = [sum((-1) ** j * comb(h, j) for j in range(3)) for h in hit_single]
                error = parts[0] * parts[1] - int(not any(hit_single))
                envelope = comb(hit_union[0], 3) * parts[1] + comb(hit_union[1], 3) * parts[0]
                assert 0 <= error <= envelope
                error_checks += 1
    return permutations, error_checks


if __name__ == "__main__":
    print(f"exact scaled exponent margins: {budgets()}")
    prime, composite = prepare_weights(256)
    totals = [0, 0, 0]
    cases = ((3, 5, prime, prime), (7, 11, composite, composite), (5, 7, prime, composite))
    for D, (a, b, weight_a, weight_b) in product((16, 32, 64), cases):
        group, physical = signed_carries(D, a, b, weight_a, weight_b)
        for d in (1, 2, 4, 8):
            metrics = check_packet(D, d, group, physical)
            totals = [previous + new for previous, new in zip(totals, metrics)]
    print(f"packet coefficients: {totals[0]}, translated difference checks: {totals[1]}")
    print(f"physical carry entries: {totals[2]}")
    permutations, checks = periodicity_and_error_replay()
    print(f"periodic mixed grids: {permutations}, single-to-joint positive envelope checks: {checks}")
    D, d, center = 128, 8, 43
    maximal = [(center + ell * D // d) % D for ell in range(d)]
    assert all(gcd(D, m) == 1 for m in maximal)
    print(f"complete maximal-conductor packet modulo {D}: {maximal}")
