"""Exact checks of the two-track adjacent-digit identities and witnesses."""
from itertools import product
from math import comb, gcd


def digits(n, base, length=0):
    values = []
    while n:
        n, digit = divmod(n, base)
        values.append(digit)
    return values + [0] * max(0, length - len(values))


def phase_stats(n, base):
    ds = digits(n, base)
    return sum(ds), sum(a * b for a, b in zip(ds, ds[1:]))


def check_complement():
    checked = 0
    for base, modulus in ((3, 3), (4, 4), (5, 5), (6, 3), (6, 6), (9, 9)):
        for length in (1, 2, 3, 4):
            block = base**length
            for n in range(block):
                source = digits(n, base, length)
                ss, rr = phase_stats(n, base)
                cs, cr = phase_stats(block - 1 - n, base)
                assert cs + ss == length * (base - 1)
                assert (cr - rr - 2 * ss + source[0] + source[-1] - length + 1) % modulus == 0
                checked += 1
    return checked


def check_seams():
    checked = 0
    for base, modulus in ((3, 3), (4, 4), (5, 5), (6, 3), (6, 6)):
        block = base**2
        width = block // base
        old_phase = [phase_stats(n, base)[1] for n in range(base**4)]
        for shift in range(block):
            for a, b in product(range(modulus), repeat=2):
                if not (a or b):
                    continue
                rows = [{}, {}]
                seam = [set(), set()]
                for low in range(block):
                    carry, after = divmod(low + shift, block)
                    n = block * (base - 1) + low
                    shifted = n + shift
                    actual = a * (old_phase[n + block] - old_phase[n])
                    actual += b * (old_phase[shifted + block] - old_phase[shifted])
                    expected = a * (low // width) + b * (after // width)
                    residual = (actual - expected) % modulus
                    assert rows[carry].setdefault("constant", residual) == residual
                    seam[carry].add(expected % modulus)
                if shift % width or (a + b) % modulus:
                    assert any(len(phases) >= 2 for phases in seam)
                checked += 1
    return checked


def check_other_roots():
    checked = 0
    for base in range(3, 10):
        for prime, order in ((2, 4), (3, 3), (5, 5), (7, 7)):
            if gcd(order, base) != 1 or (base - 1) % order == 0:
                continue
            for degree in range(2, 7):
                step = order
                while step < degree or any(comb(step, j) % order for j in range(1, degree)):
                    step *= prime
                exponent = 1
                while base**exponent <= step + 1 or gcd(exponent, order) != 1:
                    exponent += 1
                n = base**exponent - 1 - step
                increment = lambda start: phase_stats(start + step, base)[0] - phase_stats(start, base)[0]
                assert increment(n + 1) - increment(n) == -(base - 1) * exponent
                assert (increment(n + 1) - increment(n)) % order != 0
                checked += 1
    return checked


def check_extension():
    checked = 0
    for base, modulus in ((3, 3), (5, 5), (6, 3), (9, 9)):
        for start, end, label in product(range(base), range(base), range(modulus)):
            word = [0, 0, 0, 0] + [1, 1, 0] * label + [0, end]
            modified = word[:]
            modified[1] = 1
            lhs = sum(a * b for a, b in zip([start] + word, word))
            rhs = sum(a * b for a, b in zip([start] + modified, modified))
            assert lhs % modulus == rhs % modulus == label
            lift = sum((b - a) * base**j for j, (a, b) in enumerate(zip(reversed(word), reversed(modified))))
            assert lift == base ** (len(word) - 2)
            checked += 1
    return checked


if __name__ == "__main__":
    print("Complement identities:", check_complement())
    print("Same-carry seam phase tests:", check_seams())
    print("Prime-to-base phase witnesses:", check_other_roots())
    print("Label-preserving q-power word pairs:", check_extension())
