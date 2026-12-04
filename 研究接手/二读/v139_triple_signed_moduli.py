"""Exact finite checks for the signed single-completion modulus pair reduction."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import gcd, lcm

from v136_triple_dense_crt import root_sum_remainder, unit_inverses
from v138_triple_single_completion import multiply


def equal_phases(first, second, modulus):
    return root_sum_remainder(first, modulus) == root_sum_remainder(second, modulus)


def scaled(histogram, factor):
    return Counter({exponent: factor * count for exponent, count in histogram.items()})


def add_terms(modulus, samples):
    out = Counter()
    for exponent, count in samples:
        out[exponent % modulus] += count
    return out


def roots_in_fibre(p, q, phase):
    residue = -p * phase % q
    return [z for z in range(residue, p * q, q) if z % p]


def check_p_projection():
    projections = rearrangements = centres = 0
    for p, q in ((2, 35), (3, 35), (2, 77), (3, 55), (2, 143), (3, 91)):
        modulus = p * q
        weights = [(7 * nu**2 + 5 * nu) % 13 - 6 for nu in range(modulus)]
        c = p**5
        for m, i, d in product((-11, -3, 0, 1, 3, 5), (-5, 0, 1, 2, 7), (-3, 1, 4)):
            phase = m * i * d
            literal = add_terms(modulus, (
                (p * phase * nu, count * (p * int(nu % p == 0) - 1))
                for nu, count in enumerate(weights)
            ))
            folded = Counter()
            for z in roots_in_fibre(p, q, phase):
                folded.update(add_terms(modulus, ((-z * nu, count) for nu, count in enumerate(weights))))
            assert equal_phases(literal, folded, modulus)
            projections += 1

        i_weights = {i: (2 * i**2 + 3 * i) % 7 - 3 for i in range(-6, 8)}
        for i, d, b in product((-3, 1, 2, 5), (-2, 1, 3), (1, 2, 3, 4, 7)):
            if gcd(i * d * b, q) != 1:
                continue
            left = Counter()
            right = Counter()
            for m, inverse in unit_inverses(q):
                for z in roots_in_fibre(p, q, m * i * d):
                    assert gcd(z, q) == 1
                    first_phase = p * c * inverse * pow(b, -1, q)
                    second_phase = -p**2 * c * i * d * pow(b * z, -1, q)
                    assert (first_phase - second_phase) % modulus == 0
                    for nu, count in enumerate(weights):
                        left[(first_phase - z * nu) % modulus] += count
                        right[(second_phase - z * nu) % modulus] += count
                    shift = p * c * d * pow(b * z, -1, q) % q
                    assert b * z * shift % q == p * c * d % q
                    centre = add_terms(q, ((-j * shift, w) for j, w in i_weights.items()))
                    centre[0] -= i_weights[0]
                    raw = add_terms(q, ((-j * shift, w) for j, w in i_weights.items() if j))
                    assert centre == raw
                    centres += 1
            assert left == right
            rearrangements += 1
    return projections, rearrangements, centres


def check_joint_reciprocity():
    cases = 0
    for q, other in ((35, 143), (55, 91), (77, 95), (85, 133)):
        assert gcd(q, other) == 1
        for m, b, bb in product((-19, -8, -3, 1, 2, 6, 17, 23), (1, 3, 4, 6, 8, 9), (2, 3, 6, 8, 12)):
            if gcd(m * b * bb, q * other) != 1:
                continue
            c, cc = 2**7, 3**5
            raw = (Fraction(c * other * pow(m * b, -1, q), q)
                   + Fraction(cc * q * pow(m * bb, -1, other), other))
            leg_lcm = lcm(b, bb)
            signed_modulus = m * leg_lcm
            exponent = (-c * (leg_lcm // b) * other * pow(q, -1, abs(signed_modulus))
                        - cc * (leg_lcm // bb) * q * pow(other, -1, abs(signed_modulus)))
            transformed = (Fraction(exponent, signed_modulus)
                           + Fraction(c * other, m * q * b)
                           + Fraction(cc * q, m * other * bb))
            assert (raw - transformed).denominator == 1
            cases += 1
    return cases


def check_sum_over_other_modulus():
    cases = 0
    for q in (35, 55, 77, 91):
        selected = [(b, b % 7 - 3) for b in range(2, 2 * q // 5) if gcd(b, q) == 1]
        for m in (-13, -9, 1, 2, 6, 11):
            if gcd(m, q) != 1:
                continue
            total = Counter()
            for other in range(2 * q, 3 * q):
                phases = add_terms(q, (
                    (16 * other * pow(m * b, -1, q), weight)
                    for b, weight in selected
                ))
                total.update(multiply(phases, phases, q, right_scale=-1))
            diagonal = q * sum(weight**2 for _, weight in selected)
            assert equal_phases(total, {0: diagonal}, q)
            cases += 1
    return cases


def local_four_shift(q, c, first, second, twist):
    out = Counter()
    for m in range(q):
        shifted = (m, m + first, m + second, m + first + second)
        if any(gcd(x, q) != 1 for x in shifted):
            continue
        phase = c * sum(sign * pow(x, -1, q) for x, sign in zip(shifted, (1, -1, -1, 1)))
        out[(phase + twist * m) % q] += 1
    return out


def check_four_shift_crt():
    complete = good = bad = 0
    for q1, q2, ell1, ell2 in ((5, 7, 11, 13), (5, 11, 7, 13), (7, 11, 5, 13)):
        other = ell1 * ell2
        for h1, h2, twist in product(range(1, 4), range(1, 4), (0, 1, 3)):
            first, second = q1 * h1, q2 * h2
            assert first < q1 * q2 and second < q1 * q2
            assert first != second
            discriminant = first * second * (first - second) * (first + second)
            direct = local_four_shift(other, 16, first, second, twist)
            pieces = []
            for ell in (ell1, ell2):
                separation = len({0, first % ell, second % ell, (first + second) % ell}) == 4
                assert separation == (discriminant % ell != 0)
                good += int(separation)
                bad += int(not separation)
                inv = pow(other // ell, -1, ell)
                pieces.append(local_four_shift(ell, 16 * inv, first, second, twist * inv))
            assembled = multiply(pieces[0], pieces[1], other, left_scale=ell2, right_scale=ell1)
            assert direct == assembled
            complete += 1
    return complete, good, bad


def check_budgets():
    h = Fraction(1, 100)
    delta = Fraction(1, 40)
    small = Fraction(1, 2) - delta - 2 * h
    p_divisor = h + Fraction(1, 2) + delta
    assert 1 - h - p_divisor == small
    partial = h + Fraction(5, 2) + small
    target = 3 - h
    assert partial - target == -delta
    double_bad = 3 + (h - Fraction(1, 2)) / 4
    assert double_bad - target == -Fraction(9, 80)
    return partial - target, double_bad - target


if __name__ == "__main__":
    print("p-projections, exact unit inversions, and i=0 counterterms:", check_p_projection())
    print("Signed reciprocal identities:", check_joint_reciprocity())
    print("Fourier Parseval along the other modulus:", check_sum_over_other_modulus())
    print("Four-shift CRT, good and bad local factors:", check_four_shift_crt())
    print("Partial Gram exponents relative to the budget:", check_budgets())
