"""Exact checks for the relative physical-slice mass argument."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import gcd, isqrt


def divisors(n):
    result = []
    for d in range(1, isqrt(n) + 1):
        if n % d == 0:
            result.append(d)
            if d * d != n:
                result.append(n // d)
    return sorted(result)


def mobius(n):
    sign = 1
    for p in range(2, isqrt(n) + 1):
        if n % p == 0:
            n //= p
            if n % p == 0:
                return 0
            sign = -sign
    return -sign if n > 1 else sign


def primitive_kernel(r, a, n, phi):
    return sum(mobius(r // h) * phi[h] for h in divisors(r)
               if (a - n) % h == 0)


def conductor_replays():
    counts = Counter()
    units = {q: [a for a in range(q) if gcd(q, a) == 1] for q in range(1, 75)}
    phi = {q: len(values) for q, values in units.items()}
    for q in range(2, 75):
        for a, n in product(units[q], repeat=2):
            restored = sum(primitive_kernel(r, a, n, phi) for r in divisors(q) if r > 1)
            assert restored == phi[q] * int(a == n) - 1
            counts["primitive"] += 1
        for r in divisors(q):
            k = q // r
            assert phi[q] >= phi[r] * phi[k]
            for n in range(1, q + 7):
                restored = sum(mobius(d) for d in divisors(k) if n % d == 0)
                assert int(gcd(q, n) == 1) == int(gcd(r, n) == 1) * restored
                counts["extra_coprime"] += 1

    primes = (13, 17, 19, 23, 29, 31)
    coefficients = {m: (m % 5) - 2 for m in range(14, 39)}
    for q, (left, right) in product(range(2, 49), ((181, 293), (339, 617), (623, 1011))):
        source = [(m, t, weight) for m, weight in coefficients.items() for t in primes
                  if left < m * t <= right and gcd(m * t, q) == 1]
        divisor_slices = [r for r in divisors(q) if r > 1]
        for a in units[q]:
            expected = sum(weight * (phi[q] * int((m * t - a) % q == 0) - 1)
                           for m, t, weight in source)
            small = large = 0
            for m, t, weight in source:
                physical_target = a * pow(m, -1, q) % q
                for r in divisor_slices:
                    value = weight * primitive_kernel(r, physical_target, t, phi)
                    if r <= 7:
                        small += value
                    else:
                        large += value
            assert expected == small + large
            counts["sharp_products"] += 1
    return counts


def determinant(matrix):
    row0, row1, row2 = matrix
    result = 0
    for i in range(3):
        second, third = (i + 1) % 3, (i + 2) % 3
        result += row0[i] * (row1[second] * row2[third] - row1[third] * row2[second])
    return result


def composition_checks():
    gamma, split = F(".082"), F(".332")
    cells = [split + i * (1 - gamma - 2 * split) / 12000 for i in range(12001)]
    faces = [(1, 0, 0), (0, 1, 0), (0, 0, 1), (1, -1, 0), (0, 1, -1)]
    faces.extend((-edge, -edge, 1 - edge) for edge in cells)
    for c1, c2, c3 in faces:
        assert max(abs(c1 - c3), abs(c2 - c3)) >= 1
    checked = 0
    for x, y in combinations((F(i, 25) for i in range(2, 20)), 2):
        if x + y >= 1 - F(".08"):
            continue
        for log_v in (F(7), F(99, 2), F(1234)):
            matrix = ((x, log_v, 0), (y, 0, log_v), (1 - x - y, -log_v, -log_v))
            assert determinant(matrix) == log_v**2
            checked += 1
    return len(faces), checked


def power_margin():
    beta, gamma, eta = F(".4991"), F(".08"), F(".01")
    tagged, old_maximum = F(".000001"), F(".499")
    for omega in (F(".0001"), F(".0005"), F(".0008"), F(".000899")):
        physical_theta = (beta + F("0.5") + 1 - omega) / 2
        assert beta > old_maximum + tagged
        assert F(".6") < physical_theta < 1 - omega
        assert beta < physical_theta - F(".5")
        assert (1 - F(".98")) * gamma > omega
        assert eta / gamma < F(".98") - F(".5")
        assert 1 - omega > max(1 - eta, 1 - gamma / 2, beta + F(".5"), 1 - gamma + eta)
        assert (gamma - omega - tagged) / 2 > 0  # pooled weighted boundary
        assert F(".082") - omega - tagged > 0     # coprime principal replacement
    return F(".4995") - beta


def main():
    counts = conductor_replays()
    faces, jacobians = composition_checks()
    margin = power_margin()
    print(f'{counts["primitive"]} primitive-projector identities, '
          f'{counts["extra_coprime"]} imprimitive-coprimality checks, '
          f'{counts["sharp_products"]} signed sharp-product replays')
    print(f'{faces} nonparallel composition faces and {jacobians} exact log Jacobians')
    print(f'At omega=1/2000, the largest-conductor power margin is {margin}.')


if __name__ == "__main__":
    main()
