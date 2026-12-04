"""Exact local checks for the four-form Q8 sieve transfer in base 3."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import prod
from random import Random


ONE = (1, 0, 0, 1)
I = (1j, 0, 0, -1j)
J = (0, 1, -1, 0)
ALPHABETS = ((ONE, I, J), (ONE, J, I))


def mul(left, right):
    a, b, c, d = left
    e, f, g, h = right
    return (a * e + b * g, a * f + b * h,
            c * e + d * g, c * f + d * h)


def word(value, width, alphabet):
    out = ONE
    for _ in range(width):
        value, digit = divmod(value, 3)
        out = mul(alphabet[digit], out)
    assert value == 0
    return out


def digits(value, width):
    return [(value // 3**i) % 3 for i in range(width)]


def sign2(value, width):
    return (-1)**digits(value, width).count(2)


def two_digit_certificates():
    odd = ((2, 3),) + ((0, 1),) * 7 + ((1, 3),)
    double = ((2, 5), (4, 5), (0, 1), (6, 7), (0, 2),
              (0, 2), (0, 1), None, (1, 6))
    checks = []
    chi = [sign2(r, 2) for r in range(9)]
    for z in range(9):
        weak = []
        strong = []
        for a in range(8):
            for aa in range(a + 1, 8):
                if chi[a] * chi[aa] == chi[a + 1] * chi[aa + 1]:
                    continue
                rows = [divmod(z + j - a, 9) for j in (0, 1)]
                twins = [divmod(z + j - aa, 9) for j in (0, 1)]
                if any(row[0] != twin[0] for row, twin in zip(rows, twins)):
                    continue
                weak.append((a, aa))
                if prod(chi[row[1]] * chi[twin[1]]
                        for row, twin in zip(rows, twins)) == 1:
                    strong.append((a, aa))
        assert odd[z] in weak
        if double[z] is None:
            assert not strong
        else:
            assert double[z] in strong
        checks.append(len(strong))

    driver = 0
    for s in range(1, 41):
        base = next(3**i for i in range(1, 8) if 3**i > s)
        for c_low, borrow, c_high in product(range(base), range(2), range(1, 8)):
            live = [(c_low - borrow - (base - s + j)) // base
                    for j in range(s + 1)]
            assert min(live) in (-2, -1) and max(live) - min(live) <= 1
            z = c_high + min(live)
            a, aa = double[z % 9]
            q0, bad = zip(*(divmod(c_high + k - a, 9) for k in live))
            q1, good = zip(*(divmod(c_high + k - aa, 9) for k in live))
            assert q0 == q1
            assert len({chi[x] * chi[y] for x, y in zip(bad, good)}) == 1
            driver += 1

    phase_before = sum(digits(2, 2)) - sum(digits(1, 2))
    phase_after = sum(digits(3, 2)) - sum(digits(2, 2))
    assert [(v * (phase_after - phase_before)) % 5 for v in range(1, 5)] == [3, 1, 4, 2]
    print("two-digit right-sign witnesses by z:", checks)
    print("full low-carry arrays driving those witnesses:", driver)


def five_digit_certificate():
    size = 3**5
    words = [word(x, 5, ALPHABETS[0]) for x in range(size)]
    pairs = ((71, 107), (80, 116), (125, 161), (20, 40),
             (7, 11), (8, 80), (1, 47))
    covered = set()
    counts = []
    for a, aa in pairs:
        added = 0
        for z in range(size):
            if z in covered:
                continue
            rows = [divmod(z + j - a, size) for j in (0, 1)]
            twins = [divmod(z + j - aa, size) for j in (0, 1)]
            if any(row[0] != twin[0] for row, twin in zip(rows, twins)):
                continue
            for sign in (1, -1):
                if all(words[twin[1]] == tuple(sign * entry for entry in words[row[1]])
                       for row, twin in zip(rows, twins)):
                    covered.add(z)
                    added += 1
                    break
        counts.append(added)
        for sign in (1, -1):
            if words[aa] == tuple(sign * entry for entry in words[a]):
                assert words[aa + 1] == tuple(-sign * entry for entry in words[a + 1])
                break
        else:
            raise AssertionError((a, aa))
    assert counts == [105, 73, 33, 16, 8, 7, 1]
    assert len(covered) == size
    print("five-digit quaternion certificate new residues:", counts)


def block_entry(value, left, right, a, b, alphabet, complement):
    size = 3**(right - left)
    digit_block = value // 3**left % size
    if complement:
        digit_block = size - 1 - digit_block
    return word(digit_block, right - left, alphabet)[2 * a + b]


def upper_check():
    rng = Random(20261203)
    cuts = (0, 2, 3, 6, 8)
    cut_len = 3**cuts[-2]
    period = 3**cuts[-1]
    checked = 0
    root_wraps = 0
    for _ in range(100):
        value = rng.randrange(8 * period)
        shift = rng.randrange(1, 3)
        for alphabet, complement in product(ALPHABETS, (False, True)):
            size = period // cut_len
            a = value % period
            b = (value + shift) % period
            assert (a // cut_len == b // cut_len) == (
                value // cut_len % size == (value + shift) // cut_len % size)
            for top, bottom in product(range(2), repeat=2):
                compressed = 0j
                for indices in product(range(2), repeat=3):
                    path = (bottom,) + indices + (top,)
                    entries = [block_entry(value, left, right, path[k+1], path[k],
                                           alphabet, complement)
                               for k, (left, right) in enumerate(zip(cuts, cuts[1:]))]
                    assert all(entry == 0 or abs(entry) == 1 for entry in entries)
                    compressed += prod(entries)
                full = period - 1 - a if complement else a
                assert compressed == word(full, cuts[-1], alphabet)[2 * top + bottom]
                checked += 1
    for k in range(1, 9):
        value = k * period - 1
        assert value // cut_len + 1 == (value + 1) // cut_len
        assert (value % period) // cut_len != ((value + 1) % period) // cut_len
        root_wraps += 1
    print("exact MSB block decompositions:", checked, "ring-seam crossings:", root_wraps)


def conjugate(value, parity):
    return value.conjugate() if parity else value


def unit_atom(entry, sign):
    return sign if entry == 0 else entry


def four_form_cubes():
    rng = Random(79)
    m, rho, padded = 3, 3, 8
    scale, size = 3**m, 3**rho
    checked = 0
    zero_removed_entry = 0
    carry_masks = set()
    vertices = list(product((0, 1), repeat=3))
    for _ in range(600):
        h = rng.randrange(2 * 3**padded)
        r0 = rng.randrange(1, 10)
        diff1, diff2 = rng.randrange(size), rng.randrange(size)
        slopes = (rng.randrange(1, 15), rng.randrange(1, 15))
        offsets = [rng.randrange(2 * 3**padded) for _ in range(2)]
        word_ids = [[rng.randrange(2) for _ in range(4)] for _ in range(4)]
        atom_signs = [[rng.choice((-1, 1)) for _ in range(2)] for _ in range(4)]
        h1, rem = divmod(h, scale)
        lhs = rhs = 1
        for row, (slope, offset) in enumerate(zip(slopes, offsets)):
            for e0, e1, e2 in vertices:
                x = offset + (e0 * r0 + scale * (e1 * diff1 + e2 * diff2)) * slope
                floor_y, fine = divmod(offset + e0 * r0 * slope, scale)
                kappa = int(fine + rem >= scale)
                carry_masks.add((row, e0, kappa))
                index = (floor_y + (e1 * diff1 + e2 * diff2) * slope) % size
                reflected = (size - 1 - h1 - kappa - index) % size
                for track, alphabet in enumerate(ALPHABETS):
                    path_id = 2 * row + track
                    a, b, c, d = word_ids[path_id]
                    value = x + track * h
                    old1 = block_entry(value, 0, 2, b, a, alphabet, track)
                    old2 = block_entry(value, 2, 3, c, b, alphabet, track)
                    u1 = unit_atom(old1, atom_signs[path_id][0])
                    u2 = unit_atom(old2, atom_signs[path_id][1])
                    zero_removed_entry += (old1 == 0) + (old2 == 0)
                    assert abs(u1) == abs(u2) == 1
                    assert (unit_atom(old1, -1) + unit_atom(old1, 1)) / 2 == old1
                    assert (unit_atom(old2, -1) + unit_atom(old2, 1)) / 2 == old2
                    old3 = block_entry(value, 3, 6, d, c, alphabet, track)
                    new3 = word(reflected if track else index, 3, alphabet)[2 * d + c]
                    assert old3 == new3
                    parity = (e0 + e1 + e2 + row) % 2
                    lhs *= conjugate(u1 * u2 * old3, parity)
                    rhs *= conjugate(new3, parity)
        assert lhs == rhs
        checked += 1
    assert len(carry_masks) == 8 and zero_removed_entry > 0
    print("exact four-path cubes:", checked,
          "zero entries needing unimodular splitting:", zero_removed_entry)


def beatty_and_fibres():
    good_boxes = 0
    whole_fibres = 0
    t = 7
    for scale in (3, 9, 27):
        for a, r0, h in product(range(1, 9), range(1, 9), range(scale)):
            step = Fraction(r0 * a, scale)
            threshold = 1 - Fraction(h, scale)
            bad = 0
            for j in range(t):
                start = Fraction(j, t)
                end = Fraction(j + 1, t)
                c = (start + step).__floor__()
                if start + step == c or c + 1 < end + step:
                    bad += 1
                    continue
                start1, end1 = start + step - c, end + step - c
                if start < threshold < end or start1 < threshold < end1:
                    bad += 1
                    continue
                for point in (start, (start + end) / 2):
                    assert (point + step).__floor__() == c
                    assert (point + h / Fraction(scale)).__floor__() == (start >= threshold)
                    assert (point + step + h / Fraction(scale)).__floor__() == c + (start1 >= threshold)
                good_boxes += 1
            assert bad <= 3
        for size in (3, 9, 27):
            for r0, j in product(range(1, scale + 1), range(t)):
                counts = Counter(((j * scale + t * r0 * d) // (t * scale)) % size
                                 for d in range(scale * size))
                assert max(counts.values()) <= 4 * scale
                whole_fibres += 1
        assert len({d // scale for d in range(scale)}) == 1
    print("carry-consistent Beatty cells:", good_boxes, "full-period fibre cases:", whole_fibres)


def mixed_gowers_normalization():
    rng = Random(3)
    trials = 0
    for size in (3, 9):
        for _ in range(8):
            faces = [[rng.choice((-1, 1, -1j, 1j)) for _ in range(size)]
                     for _ in range(2)]

            def cube(base, c, d):
                return prod(conjugate(faces[e0][(base + e0*c + e1*d) % size],
                                      (e0 + e1) % 2)
                            for e0, e1 in product((0, 1), repeat=2))

            quadratic = 0
            expanded = 0
            for c, d in product(range(size), repeat=2):
                gamma = sum(cube(base, c, d) for base in range(size))
                quadratic += gamma.real**2 + gamma.imag**2
                expanded += sum(cube(base, c, d) * cube(base + tau, c, d).conjugate()
                                for base, tau in product(range(size), repeat=2))
            assert expanded == quadratic
            assert quadratic > 0
            trials += 1
    print("mixed U^3 identities with four free residue coordinates:", trials)


if __name__ == "__main__":
    two_digit_certificates()
    five_digit_certificate()
    upper_check()
    four_form_cubes()
    beatty_and_fibres()
    mixed_gowers_normalization()
