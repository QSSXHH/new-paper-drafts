"""Exact arithmetic checks for the quotient-Gram and mirror calculations."""

from fractions import Fraction as Q
from functools import cache
from itertools import product
from math import gcd, isqrt, lcm


def tm(j):
    return (-1) ** j.bit_count()


def is_odd_prime(n):
    return n >= 3 and n % 2 == 1 and all(n % d for d in range(3, isqrt(n) + 1, 2))


def short_weight(x, coefficients):
    return sum(c for q, c in coefficients.items() if x % q == 0)


def exact_gram_check():
    coefficients = {1: -2, 3: 1, 5: 2, 7: -1, 9: 4, 15: -3, 21: 2}
    cycle = lcm(*coefficients)
    checked = 0
    for d in (32, 128, 512):
        for j, k in product(range(5, 15), repeat=2):
            direct = sum(
                short_weight(d * j + r, coefficients)
                * short_weight(d * k + r, coefficients)
                for r in range(1, d, 2)
            )
            reference = d * sum(
                Q(a * b, 2 * lcm(q, qq))
                for q, a in coefficients.items()
                for qq, b in coefficients.items()
                if (j - k) % gcd(q, qq) == 0
            )
            whole_cycle = Q(d, 2 * cycle) * sum(
                short_weight(d * j + r, coefficients)
                * short_weight(d * k + r, coefficients)
                for r in range(cycle)
            )
            assert whole_cycle == reference
            assert abs(direct - reference) <= sum(map(abs, coefficients.values())) ** 2
            checked += 1
    return checked


def polynomial_divide(dividend, divisor):
    remainder = list(dividend)
    quotient = [0] * max(0, len(remainder) - len(divisor) + 1)
    assert divisor[-1] == 1
    for offset in range(len(quotient) - 1, -1, -1):
        leading = remainder[offset + len(divisor) - 1]
        quotient[offset] = leading
        for i, coefficient in enumerate(divisor):
            remainder[offset + i] -= leading * coefficient
    return quotient, remainder[:len(divisor) - 1]


@cache
def cyclotomic(n):
    numerator = [-1] + [0] * (n - 1) + [1]
    for d in range(1, n):
        if n % d == 0:
            numerator, remainder = polynomial_divide(numerator, cyclotomic(d))
            assert not any(remainder)
    return tuple(numerator)


def exact_crt_frequency_check():
    checked = 0
    for q, qq in ((1, 1), (1, 7), (3, 5), (3, 9), (5, 7), (7, 21), (9, 15)):
        ell, common = lcm(q, qq), gcd(q, qq)
        pairs = [(ell // q * a, ell // qq * b)
                 for a, b in product(range(q), range(qq))]
        fibers = [0] * ell
        for a, b in pairs:
            fibers[(a - b) % ell] += 1
        assert fibers == [common] * ell
        for d in (16, 128):
            residues = tuple(range(1, d, 2))
            kernel = [tuple(r * h % ell for r in residues) for h in range(ell)]
            for j, k in product(range(5, 8), repeat=2):
                constant, other = [0] * ell, [0] * ell
                for a, b in pairs:
                    h = (a - b) % ell
                    shift = d * (j * a - k * b) % ell
                    polynomial = constant if h == 0 else other
                    for exponent in kernel[h]:
                        polynomial[(exponent + shift) % ell] += 1
                _, zero_remainder = polynomial_divide(constant, cyclotomic(ell))
                _, other_remainder = polynomial_divide(other, cyclotomic(ell))
                actual = sum(
                    (d * j + r) % q == 0 and (d * k + r) % qq == 0 for r in residues
                )
                main = Q(d, 2 * ell) * ((j - k) % common == 0)
                assert zero_remainder[0] == main * q * qq
                assert other_remainder[0] == (actual - main) * q * qq
                assert not any(zero_remainder[1:]) and not any(other_remainder[1:])
                checked += 1
    return checked


def prime_leg(d, indices, factors):
    return {
        d * j + r: sum(
            is_odd_prime((d * j + r) // a) for a in factors if (d * j + r) % a == 0
        )
        for j in indices
        for r in range(1, d, 2)
    }


def physical_pair(d, indices, left, right):
    coeffs = []
    for n in range(2 * indices.start, 2 * indices.stop - 1):
        two_coordinates = sum(
            tm(j) * tm(k) * left[d * j + r] * right[d * k + d - r]
            for j, k in product(indices, repeat=2)
            if j + k == n
            for r in range(1, d, 2)
        )
        target = d * (n + 1)
        directly = sum(
            tm(x // d) * tm((target - x) // d) * v * right.get(target - x, 0)
            for x, v in left.items()
            if target > x
        )
        assert directly == two_coordinates
        coeffs.append(directly)
    return tuple(coeffs)


def signed_add(vector, exponent, value, root_order):
    exponent %= root_order
    if exponent >= root_order // 2:
        exponent -= root_order // 2
        value = -value
    vector[exponent] += value


def phase_product(left, right, root_order, conjugate_right=False):
    result = [0] * (root_order // 2)
    for i, a in enumerate(left):
        if a:
            for j, b in enumerate(right):
                if b:
                    signed_add(result, i + (-j if conjugate_right else j), a * b, root_order)
    return tuple(result)


def exact_conjugation(values, root_order):
    result = [0] * (root_order // 2)
    for i, value in enumerate(values):
        signed_add(result, -i, value, root_order)
    return tuple(result)


def additive_characters(d, indices, left, right):
    order = d // 4
    phases = 2 * len(indices)
    root_order = max(order, phases)
    unit_coordinates = {
        (sign * pow(5, exponent, d)) % d: ((sign < 0), exponent)
        for sign in (1, -1)
        for exponent in range(order)
    }
    assert len(unit_coordinates) == d // 2

    def transform(data):
        result = {}
        for parity, frequency, beta in product(range(2), range(order), range(phases)):
            accum = [0] * (root_order // 2)
            for x, multiplicity in data.items():
                if multiplicity:
                    j, r = divmod(x, d)
                    negative, log5 = unit_coordinates[r]
                    exponent = (
                        parity * negative * (root_order // 2)
                        + frequency * log5 * (root_order // order)
                        + beta * j * (root_order // phases)
                    )
                    signed_add(accum, exponent, tm(j) * multiplicity, root_order)
            result[(parity, frequency, beta)] = tuple(accum)
        return result

    first, second = transform(left), transform(right)
    first_energy = [0] * (root_order // 2)
    cross_energy = [0] * (root_order // 2)
    for (parity, frequency, beta), values in first.items():
        mirror_key = parity, (-frequency) % order, (-beta) % phases
        mirror = first[mirror_key]
        assert mirror == exact_conjugation(values, root_order)
        xy = phase_product(values, second[mirror_key], root_order)
        xx = phase_product(values, mirror, root_order)
        for index, (a, b) in enumerate(zip(xx, xy)):
            first_energy[index] += a
            cross_energy[index] += b
    assert first_energy[0] == (d // 2) * phases * sum(value**2 for value in left.values())
    assert all(value == 0 for value in first_energy[1:])
    assert first_energy[0] > 0
    assert not any(cross_energy)  # Disjoint prime boxes share no physical integers here.
    return len(first)


def coherent_model(d, indices, outer_x, outer_y):
    left = {
        d * j + r: tm(j) * sum((d * j + r) % a == 0 for a in outer_x)
        for j in indices
        for r in range(1, d, 2)
    }
    right = {
        d * j + r: tm(j) * sum((d * j + r) % b == 0 for b in outer_y)
        for j in indices
        for r in range(1, d, 2)
    }
    coeffs = physical_pair(d, indices, left, right)
    baseline = (d // 2) * sum(Q(1, a * b) for a in outer_x for b in outer_y)
    for j, k in product(indices, repeat=2):
        value = sum(
            tm(j) * tm(k) * left[d * j + r] * right[d * k + d - r]
            for r in range(1, d, 2)
        )
        assert abs(value - baseline) <= len(outer_x) * len(outer_y)
    ideal = [baseline * min(i + 1, 2 * len(indices) - 1 - i)
             for i in range(2 * len(indices) - 1)]
    assert all(raw >= prediction / 2 for raw, prediction in zip(coeffs, ideal))
    return sum(v**2 for v in coeffs), sum(v**2 for v in ideal)


def main():
    gram = exact_gram_check()
    frequencies = exact_crt_frequency_check()
    indices = range(8, 16)
    outer_x, outer_y = (3, 5), (7, 11)
    d = 32
    left = prime_leg(d, indices, outer_x)
    right = prime_leg(d, indices, outer_y)
    actual = physical_pair(d, indices, left, right)
    spectral = additive_characters(d, indices, left, right)
    energy, ideal = coherent_model(1024, indices, outer_x, outer_y)
    assert 3**1000 < 4**793
    theta_lower, theta_upper = Q(29, 40), Q(253, 347)
    outer, cutoff = Q(147, 1000), Q(13, 100)
    enlarged_margin = theta_lower + Q(414, 1000) * (1 - theta_upper) - 2 * (outer + 2 * cutoff)
    assert enlarged_margin > Q(2, 100)
    print(f"Exact local quotient Gram comparisons: {gram}")
    print(f"Exact nonzero/zero CRT Fourier expansions and gcd fibers: {frequencies}")
    print(f"Enlarged Q^2 margin in the outer box: >{float(enlarged_margin):.8f}")
    print(f"Exact prime-character conjugations and Parseval: {spectral}")
    print(f"True prime cofactors, {len(actual)} targets: squared norm {sum(v*v for v in actual)}")
    print(f"Coherent CRT model / triangular main energy: {float(energy / ideal):.8f}")


if __name__ == "__main__":
    main()
