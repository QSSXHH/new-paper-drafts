from fractions import Fraction
from itertools import product
from math import gcd


def valuation(n, prime):
    exponent = 0
    while n % prime == 0:
        n //= prime
        exponent += 1
    return exponent


def phi_power(prime, exponent):
    return (prime - 1) * prime ** (exponent - 1) if exponent else 1


def ramanujan_power(prime, exponent, n):
    if exponent == 0:
        return 1
    modulus = prime**exponent
    if n % modulus == 0:
        return phi_power(prime, exponent)
    return -(modulus // prime) if n % (modulus // prime) == 0 else 0


def character(prime, kind, n):
    if kind == 0:
        return 1
    if n % prime == 0:
        return 0
    if prime != 2:
        return 1 if pow(n, (prime - 1) // 2, prime) == 1 else -1
    sign4 = (-1) ** ((n - 1) // 2)
    sign8 = (-1) ** ((n * n - 1) // 8)
    if kind == 2:
        return sign4
    return sign8 if kind == 3 else sign4 * sign8


def conductorial_exponent(kind):
    return min(kind, 3)


def local_vectors(prime, nu, k, Q, a, b, kind1, kind2):
    modulus = prime**k
    cond1, cond2 = map(conductorial_exponent, (kind1, kind2))
    if max(cond1, cond2) > nu + k:
        return [0] * modulus, [0] * modulus

    def vector(residue, kind):
        return [
            character(prime, kind, residue + Q * t)
            if nu + k == 0 or (residue + Q * t) % prime
            else 0
            for t in range(modulus)
        ]

    return vector(a, kind1), vector(b, kind2)


def check_case(prime, k, Q, a, b, kind1, kind2):
    nu = valuation(Q, prime)
    modulus = prime**k
    scale = Fraction(phi_power(prime, nu), phi_power(prime, nu + k)) ** 2
    cond1, cond2 = map(conductorial_exponent, (kind1, kind2))
    left, right = local_vectors(prime, nu, k, Q, a, b, kind1, kind2)
    paired = [
        sum(left[x] * right[(target - x) % modulus] for x in range(modulus))
        for target in range(modulus)
    ]
    for target in range(modulus):
        direct = scale * sum(
            paired[y] * ramanujan_power(prime, k, y - target)
            for y in range(modulus)
        )
        N = a + b + Q * target
        if max(cond1, cond2) > nu + k:
            predicted = 0
        elif k == 0:
            predicted = character(prime, kind1, a) * character(prime, kind2, b)
        elif nu:
            predicted = (
                Fraction(paired[target], modulus)
                if cond1 == cond2 == nu + k
                else 0
            )
        elif max(cond1, cond2):
            predicted = (
                Fraction(modulus * paired[target], phi_power(prime, k) ** 2)
                if k == max(cond1, cond2)
                else 0
            )
        else:
            predicted = (
                Fraction(ramanujan_power(prime, 1, N), (prime - 1) ** 2)
                if k == 1
                else 0
            )
        assert direct == predicted, (prime, k, Q, a, b, kind1, kind2, N)
    return modulus


def check_legendre_pairing(prime, N):
    support = [x for x in range(1, prime) if (N - x) % prime]
    signs = [character(prime, 1, x) for x in support]
    if prime >= 5:
        assert 3 * min(signs.count(1), signs.count(-1)) >= len(support)
    paired = sum(
        character(prime, 1, x) * character(prime, 1, N - x)
        for x in support
    )
    if N:
        assert sum(signs) == -character(prime, 1, N)
        assert paired == -character(prime, 1, -1)
    else:
        assert sum(signs) == 0
        assert paired == (prime - 1) * character(prime, 1, -1)


def main():
    configurations = 0
    targets = 0
    for prime in (2, 3, 5, 7):
        kinds = (0, 2, 3, 4) if prime == 2 else (0, 1)
        for Q in (1, 2, 3, 4, 6, 8, 12, 18, 25):
            residues = [a for a in range(1, Q + 1) if gcd(a, Q) == 1]
            representatives = sorted(set(residues[:2] + residues[-2:]))
            for a, b, kind1, kind2, k in product(
                representatives,
                representatives,
                kinds,
                kinds,
                range(5 if prime == 2 else 3),
            ):
                targets += check_case(prime, k, Q, a, b, kind1, kind2)
                configurations += 1

    pairing_cases = 0
    for prime in (3, 5, 7, 11, 13, 17, 19, 23):
        for N in range(prime):
            check_legendre_pairing(prime, N)
            pairing_cases += 1

    print(f"Local coefficient configurations: {configurations}")
    print(f"Exact local target checks: {targets}")
    print(f"Quadratic pair distributions: {pairing_cases}")


if __name__ == "__main__":
    main()
