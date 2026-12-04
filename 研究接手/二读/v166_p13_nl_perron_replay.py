"""Exact checks of the completed boxes, the cut identities, and the exponents."""

from fractions import Fraction
from itertools import product


def integer_ceiling_power(n, power):
    numerator, denominator = power.numerator, power.denominator
    target = n**numerator
    lo, hi = 1, n
    while lo < hi:
        trial = (lo + hi) // 2
        if trial**denominator >= target:
            hi = trial
        else:
            lo = trial + 1
    return lo


def primes_at_most(limit):
    candidates = bytearray(b"\1") * (limit + 1)
    candidates[0:2] = b"\0\0"
    for p in range(2, limit + 1):
        if candidates[p]:
            for multiple in range(p*p, limit + 1, p):
                candidates[multiple] = 0
    return [p for p in range(2, limit + 1) if candidates[p]]


def dyadic_lower(n):
    return 1 << (n.bit_length() - 1)


def sorted_products(primes, target, z, y0, second_switch):
    found = set()
    for i, p1 in enumerate(primes):
        if p1 < z or (p1 >= y0 and not second_switch):
            continue
        if second_switch and p1 < y0:
            continue
        for j in range(i, len(primes)):
            p2 = primes[j]
            if p2 < y0:
                continue
            for p3 in primes[j:]:
                value = p1*p2*p3
                if value >= target:
                    break
                assert value not in found
                found.add(value)
    return found


def completed_products(primes, target, z, y0, second_switch):
    pairs = {}
    for i, p1 in enumerate(primes):
        permitted = p1 >= y0 if second_switch else z <= p1 < y0
        if not permitted:
            continue
        for p2 in primes[i:]:
            if p2 < y0:
                continue
            a = p1*p2
            if a**3 > target**2:
                break
            assert a not in pairs
            pairs[a] = p2
    legs = [p for p in primes if y0 <= p <= target//(z*y0)]
    completed = []
    for a, p2 in pairs.items():
        for b in legs:
            if dyadic_lower(a)*dyadic_lower(b) <= target:
                assert a*b < 4*target
                completed.append((a*b, p2, b))
    return completed


def check_intervals(target):
    delta = Fraction(1, 200)
    z = integer_ceiling_power(target, Fraction(2, 21))
    y0 = integer_ceiling_power(target, Fraction(1, 3) - delta)
    # On the completed boxes p2 can extend beyond the supported p3 range.
    cutoff = integer_ceiling_power(target, Fraction(2, 3))
    primes = primes_at_most(max(target//(z*y0), cutoff//z))
    cuts = ((1, target - 1), (1, 1), (target - 1, target - 1),
            (target//7, target//7), (target//7, target//3),
            (target//2, target*5//6))
    tests = repeated = 0
    for second_switch in (False, True):
        original = sorted_products(primes, target, z, y0, second_switch)
        completed = completed_products(primes, target, z, y0, second_switch)
        for low, high in cuts:
            sharp = [m for m, p2, b in completed
                     if 2*p2 < 2*b + 1
                     and 2*m < 2*high + 1
                     and 2*m > 2*low - 1]
            assert len(sharp) == len(set(sharp))
            assert set(sharp) == {m for m in original if low <= m <= high}
            repeated += sum(p2 == b and low <= m <= high
                            for m, p2, b in completed)
            tests += len(completed)
    return tests, repeated


def check_exponents():
    delta = Fraction(1, 200)
    saving_target = 1 - 2*delta
    bounds = (
        1 - 4*delta,                       # both product cuts and sorting tails
        Fraction(2, 3) + delta,            # sorting diagonal
        Fraction(1, 2) - 2*delta,          # artificial exact target
        Fraction(5, 6) + 6*delta,          # small conductors and the derivative
        1 - 2*delta,                       # N/R0 and D*sqrt(N)
        Fraction(5, 6),                    # A*sqrt(B)
        (1 + Fraction(29, 50))/2,          # B*sqrt(A)
    )
    assert max(bounds) == saving_target
    worst_error_gap = min(saving_target - b for b in bounds[:-3])
    for t_fraction, e_fraction in product(range(1, 51), range(51)):
        eta = delta * Fraction(t_fraction, 200)
        e_over_k = 2*(delta - 2*eta)*Fraction(e_fraction, 50)
        high_over_k = delta - 2*eta - e_over_k/2
        switched = saving_target + (e_over_k + eta)/2 + high_over_k
        assert switched == 1 - delta - 3*eta/2
        assert switched < 1
    return worst_error_gap


def main():
    tests = repeated = 0
    for target in (1000, 2180, 5804, 15744, 30936, 65832):
        a, b = check_intervals(target)
        tests += a
        repeated += b
    assert repeated > 0
    print(f"{tests} completed product-cut checks including {repeated} repeated-prime hits")
    print(f"2550 exact NL exponent cases, smallest fixed tail/conductor gap {check_exponents()}")


if __name__ == "__main__":
    main()
