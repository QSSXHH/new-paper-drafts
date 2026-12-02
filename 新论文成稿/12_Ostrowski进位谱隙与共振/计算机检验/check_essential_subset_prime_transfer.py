from fractions import Fraction as F
from functools import cache
from itertools import combinations_with_replacement, product
from math import comb, factorial, prod


def verify_exponents(beta, epsilon):
    u = beta + epsilon
    v = 1 - 2 * beta - epsilon
    ell = v - u
    h = beta + epsilon / 4
    p0 = (1 - beta) / 3 - epsilon
    p1 = beta + epsilon / 2
    tau = 1 + epsilon / 100
    margins = {
        "minimum essential size": ell - F(1, 8),
        "maximum number of essential slots": 8 * ell - 1,
        "minimum number of essential slots": 1 - 3 * u,
        "no all-high pair family at five slots": 5 * v / 2 - 1,
        "inactive HB truncation, four slots": F(1, 8) - (4 * u - 1) / 3,
        "inactive HB truncation, low pair": F(1, 8) - (3 * u - 2 * v),
        "ordinary Type II long variable": u - p1,
        "far Type II harmonic length": 1 - beta - (h + v),
        "far finite-type term": F(13, 20) - (1 + h) * tau / (tau + 1),
        "middle shifted arc count times supremum": p0 - (h + 3 * p1 - 1),
        "middle shifted plane condition": 1 - (p1 + tau * (h + p1)),
        "low multiplicity": 1 - (h + 3 * p0),
        "low witness repulsion": 1 - (tau * h + (tau + 2) * p0),
        "localized completion": 1 - (h + 2 * p1 + 2 * (tau - 1)),
        "power-square omission": 1 - tau * (h + 2 * u),
    }
    assert all(v > 0 for v in margins.values()), margins
    closest_label, closest_margin = min(margins.items(), key=lambda item: item[1])
    print(
        f"beta={beta}, epsilon={epsilon}: {len(margins)} strict margins; "
        f"minimum {closest_label}: {closest_margin}"
    )


def verify_endpoint_and_positive_band():
    beta = F(2, 7)
    epsilon = F(1, 1000)
    u = beta + epsilon
    v = 1 - 2 * beta - epsilon
    ell = v - u
    assert u - ell < 2 * ell
    assert (ell, u - ell) == (F(1, 7) - 2 * epsilon, F(1, 7) + 3 * epsilon)
    assert (1 + F(1, 10**5)) * (beta + F(1, 1000) + u + F(1, 10)) < 1
    delta = F(1, 6000)
    beta = F(1, 4) + delta
    tau = 1 + delta / 100
    p1 = beta + delta / 2
    h = beta + delta / 4
    assert F(4, 1) / (1 - 3 * beta) < 17
    assert tau * (F(99, 100) + 13 * delta / 4) < 1
    assert 2 * beta + F(6, 25) < 1
    assert (1 - delta) * (1 - 3 * beta) > F(3, 25)
    assert h + 2 * p1 + 2 * (tau - 1) == F(3, 4) + F(427, 100) * delta
    assert h + 2 * p1 + 2 * (tau - 1) < 1
    relative = 4 * 2 * 5000 * F(1, 2) * 6 * 17**2 * delta**2
    assert relative == F(289, 300)
    print(f"positive-band relative loss {relative}; margin {1-relative}")


def subset_values(values, operation, identity):
    products = [identity]
    for value in values:
        products += [operation(entry, value) for entry in products]
    return products


def is_essential(mask, high):
    return any(not high[subset] and high[subset | mask] for subset in range(len(high)))


def check_slots(exponents, lower, upper):
    if max(exponents) >= lower:
        return None
    values = subset_values(exponents, int.__add__, 0)
    if any(lower <= value <= upper for value in values):
        return None
    high = [value > upper for value in values]
    essential = tuple(value for i, value in enumerate(exponents) if is_essential(1 << i, high))
    rest = sum(exponents) - sum(essential)
    if not essential:
        return None
    assert min(essential) > upper - lower
    assert all(
        entry > upper or rest + entry < lower
        for entry in subset_values(essential, int.__add__, 0)
    )
    return len(essential), rest


def verify_slot_classification():
    count = 0
    types = set()
    examples = [
        [250, 250, 250, 250],
        [249, 249, 249, 249, 1, 1, 2],
        [285, 285, 142, 143, 145],
        [285, 142, 142, 143, 143, 145],
        [142, 142, 143, 143, 143, 143, 144],
    ]
    for base in examples:
        for changes in product(range(-2, 3), repeat=len(base) - 2):
            first = [value + offset for value, offset in zip(base, changes)]
            tail_size = 1000 - sum(first) - base[-2]
            if min(*first, tail_size) <= 0:
                continue
            sizes = first + [base[-2], tail_size]
            result = check_slots(sizes, 290, 420)
            if result is None:
                continue
            num_slots, rest = result
            assert 4 <= num_slots <= 7 and rest < 125
            types.add(num_slots)
            count += 1
    assert types == {4, 5, 6, 7}
    print(f"exact no-gap subset classifications: {count}, slot counts {sorted(types)}")


@cache
def factor_primes(n):
    factors = []
    for candidate in range(2, n + 1):
        if candidate * candidate > n:
            break
        if n % candidate == 0:
            factors.append(candidate)
            while n % candidate == 0:
                n //= candidate
    if n > 1:
        factors.append(n)
    return tuple(factors)


@cache
def squarefree_divisors(n):
    values = [(1, 1)]
    for p in factor_primes(n):
        values += [(d * p, -sign) for d, sign in values]
    return tuple(values)


def check_paired_gates(z, u, v):
    n = prod(z)
    z_products = subset_values(z, int.__mul__, 1)
    if any(u <= z_j <= v for z_j in z_products):
        return None
    high = [multiplication > v for multiplication in z_products]
    if not all(is_essential(1 << i, high) for i in range(len(z))):
        return None

    def failures(d):
        m = [value // part for value, part in zip(z, d)]
        d_product = prod(d)
        return [
            j for j, m_product in enumerate(subset_values(m, int.__mul__, 1))
            if (m_product <= v if high[j] else d_product * m_product >= u)
        ]

    allowed = []
    for entries in product(*(squarefree_divisors(value) for value in z)):
        d, signs = zip(*entries)
        if not failures(d):
            allowed.append((d, prod(signs)))

    p = factor_primes(n)[0]
    if p * u > v:
        return (0, 0, len(allowed))
    i = next(slot for slot, value in enumerate(z) if value % p == 0)
    mask = 1 << i
    signed_boundary = 0
    low_failures = 0
    high_failures = 0
    for d, sign in allowed:
        if d[i] % p == 0:
            continue
        successor = list(d)
        successor[i] *= p
        bad = failures(successor)
        if not bad:
            continue
        signed_boundary += sign
        m = [value // part for value, part in zip(z, d)]
        m_subset = subset_values(m, int.__mul__, 1)
        for j in bad:
            if high[j]:
                assert j & mask
                short = m_subset[j] // p
                high_failures += 1
            else:
                assert not j & mask
                short = p * prod(d) * m_subset[j]
                low_failures += 1
            assert u <= short <= v and n % short == 0, (z, d, p, j, short)
    assert signed_boundary == sum(sign for _, sign in allowed)
    return low_failures, high_failures, len(allowed)


def verify_pairing():
    fixtures = [
        (4, 60, 540, [19, 22, 23, 27, 28, 29, 31, 46, 47, 52, 53, 59]),
        (5, 130, 800, [10, 11, 12, 25, 26, 31, 35]),
        (6, 130, 800, [10, 11, 12, 25, 26, 31, 35]),
        (7, 130, 800, [10, 11]),
    ]
    for slots, u, v, inputs in fixtures:
        fibres = 0
        totals = (0, 0, 0)
        for z in combinations_with_replacement(inputs, slots):
            if max(z) >= u:
                continue
            result = check_paired_gates(z, u, v)
            if result:
                fibres += 1
                totals = tuple(x + y for x, y in zip(totals, result))
        assert fibres > 0 and all(t > 0 for t in totals), (slots, fibres, totals)
        print(
            f"integer {slots}-slot pairing: {fibres} fibres, {totals[2]} valid states, "
            f"{totals[0]} low and {totals[1]} high failures"
        )


def partitions(values):
    if not values:
        yield []
        return
    first, *rest = values
    for division in partitions(rest):
        yield [(first,), *division]
        for i in range(len(division)):
            yield division[:i] + [(first, *division[i])] + division[i+1:]


def verify_folded_coefficients():
    for k in range(4, 8):
        big = sum((-1)**(j-1) * comb(8, j) * comb(j-1, k-1) for j in range(k, 9))
        small = sum((-1)**(j-1) * comb(8, j) * comb(j-1, k) for j in range(k+1, 9))
        assert (big, small) == ((-1)**(k-1), (-1)**k)

    cases = [
        ([175] * 4, -6),
        ([200] * 2 + [100] * 3, 6),
        ([200] + [100] * 5, 30),
        ([100] * 7, 90),
    ]
    for weights, expected in cases:
        weights_by_k = {}
        for division in partitions(list(range(len(weights)))):
            sizes = [sum(weights[i] for i in block) for block in division]
            status = check_slots(sizes, 204, 293)
            if status is None or status[0] != len(division) or status[1] != 0:
                continue
            k = len(division)
            weights_by_k[k] = weights_by_k.get(k, 0) + (-1)**(k-1)*factorial(k-1)
        assert sum(weights_by_k.values()) == expected, (weights_by_k, expected)
        print(f"genuine {len(weights)}-prime region: {weights_by_k}, net {expected}")


if __name__ == "__main__":
    for beta in [F(1, 4) + F(1, 6000), F(2, 7), F(29, 100)]:
        verify_exponents(beta, F(1, 1000))
    verify_endpoint_and_positive_band()
    verify_slot_classification()
    verify_pairing()
    verify_folded_coefficients()

