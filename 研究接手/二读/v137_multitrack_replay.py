"""Integer checks of the two local witnesses and the prefix in the multitrack proof."""
from collections import Counter, defaultdict
from itertools import combinations, product
from math import comb, factorial, gcd
from pathlib import Path
from random import Random
from runpy import run_path


BASE = run_path(str(Path(__file__).with_name("v136_block_additive_replay.py")))
digits = BASE["digits"]
value = BASE["value"]
exponent = BASE["exponent"]
mixed_endpoint = BASE["mixed_endpoint"]
digit_increment = BASE["digit_increment"]


def reduced(table, q, memory, modulus):
    while memory:
        witness = mixed_endpoint(table, q, memory, modulus)
        if witness is not None:
            return table, memory, witness
        table = {
            word: (table[(*word, 0)] + table[(0, *word)] - table[(0, *word[1:], 0)]) % modulus
            for word in product(range(q), repeat=memory)
        }
        memory -= 1
    return table, 0, None


def digit_witness(table, q, modulus, stride):
    theta = [table[(a,)] - table[(0,)] for a in range(q)]
    lam = theta[1]
    if (q - 1) * lam % modulus == 0 and all(
        (weight - lam * a) % modulus == 0 for a, weight in enumerate(theta)
    ):
        return None
    for y in range(10_000):
        change = sum(digit_increment(y + stride, q, theta)) - sum(digit_increment(y, q, theta))
        if change % modulus:
            return y, change % modulus
    raise AssertionError((table, q, modulus, stride))


def longest_cell(shifts, q, depth, memory):
    length = q**depth
    mesh = q**(depth - memory)
    edges = {0, length}
    for shift in shifts:
        edges.update((k - shift) % length for k in range(0, length, mesh))
    edges = sorted(edges)
    return max(zip(edges, edges[1:]), key=lambda edge: edge[1] - edge[0])


def prepare(tables, q, modulus, order, memory):
    multiple = modulus * factorial(order - 1)
    coprime = multiple
    while (factor := gcd(coprime, q)) > 1:
        coprime //= factor
    first = memory + 2
    while q**first % (multiple // coprime):
        first += 1
    members = range(len(tables))
    details = {}
    height = 1
    for count in range(1, len(tables) + 1):
        for group in combinations(members, count):
            table = {word: sum(tables[i][word] for i in group) % modulus for word in tables[0]}
            table, residual, witness = reduced(table, q, memory, modulus)
            if residual == 0:
                witness = digit_witness(table, q, modulus, coprime)
                if witness is not None:
                    while q**height <= witness[0] + coprime + 1:
                        height += 1
            details[group] = residual, witness
    assert details[tuple(members)][1] is not None
    return coprime, first, height, details


def verify_local(tables, shifts, incoming, q, modulus, order, memory, settings, depth, totals):
    coprime, first, height, details = settings
    spacing = memory + height + 2
    for floor in range(first, first + spacing * (comb(len(shifts), 2) + 1), spacing):
        lower = q**floor
        upper = q**(floor + spacing)
        if len({a % lower for a in shifts}) == len({a % upper for a in shifts}):
            break
    else:
        raise AssertionError("digit-scale pigeonhole")
    groups = defaultdict(list)
    for index, shift in enumerate(shifts):
        groups[shift % lower].append(index)
    residual, match, member = max(
        ((details[tuple(group)][0], details[tuple(group)][1], group[0])
         for group in groups.values() if details[tuple(group)][1] is not None),
        key=lambda group: group[0],
    )
    if residual:
        a, middle, b, bp, expected = match
        cut = q**(floor + 1)
        high = q**residual
        wanted = (bp - b) * q**(residual - 1) % high
        stride = cut * coprime * (wanted * pow(coprime, -1, high) % high)
        period = cut * high
        residue = ((a + 1) * (cut // q) - 1
                   + cut * value((*middle, b), q) - shifts[member]) % period
    else:
        y, expected = match
        stride = lower * coprime
        period = q**(floor + height)
        residue = (lower * (y + 1) - 1 - shifts[member]) % period
    assert stride >= order and all(comb(stride, j) % modulus == 0 for j in range(1, order))
    lo, hi = longest_cell(shifts, q, depth, memory)
    n = lo + (residue - lo) % period
    assert n + stride + 1 < hi
    length = q**depth

    def joint(x):
        return sum(exponent(prefix + digits((x + shift) % length, q, depth), table, memory)
                   for prefix, shift, table in zip(incoming, shifts, tables)) % modulus

    first_jump = (joint(n + stride) - joint(n)) % modulus
    second_jump = (joint(n + 1 + stride) - joint(n + 1)) % modulus
    assert (second_jump - first_jump) % modulus == expected
    mesh = q**(depth - memory)
    assert all((n + a) // mesh == (n + 1 + stride + a) // mesh for a in shifts)
    totals["cross-cut" if residual else "unit-carry"] += 1
    totals["delayed-scale"] += floor > first
    totals["coalesced-but-distinct"] += any(len({shifts[i] for i in group}) > 1
                                          for group in groups.values())
    if stride <= 1024 and totals["actual-unit-s-difference"] < 96:
        x = n if first_jump else n + 1
        coefficients = [(-1)**(order-j)*comb(order,j) for j in range(order + 1)]
        assert any(sum(c * joint(y + j) for j, c in enumerate(coefficients)) % modulus
                   for y in range(x, x + stride - order + 1))
        totals["actual-unit-s-difference"] += 1


def check_prefix(generator, totals):
    for q, memory, order, count in product(range(2, 5), range(1, 4), range(2, 5), range(2, 6)):
        b = memory
        while q**(b-memory) <= (count+2)*(order+2):
            b += 1
        length = q**b
        mesh = q**(b-memory)
        for replay in range(10):
            if replay % 2:
                shifts = [generator.randrange(0, length, mesh) - generator.randrange(count*(order+2)+1)
                          for _ in range(count)]
                shifts = [a % length for a in shifts]
            else:
                shifts = [generator.randrange(length) for _ in range(count)]
            carries = [[generator.randrange(order+3) for _ in range(2**order)] for _ in shifts]
            assert any(all((a + u + min(row)) // mesh == (a + u + max(row)) // mesh
                           for a, row in zip(shifts, carries))
                       for u in range(count*(order+2)+1))
            totals["synchronizing-prefix"] += 1


def run():
    generator = Random(137)
    totals = Counter()
    for q, modulus, memory, order in product(range(2, 5), (2, 3, 4, 5, 6, 9), (1, 2, 3), (2, 3, 4)):
        words = tuple(product(range(q), repeat=memory+1))
        theta = {word: int(word[0] == q-1) for word in words}
        base = {word: generator.randrange(modulus) for word in words}
        second_base = {word: generator.randrange(modulus) for word in words}
        for digit_case in (False, True):
            if digit_case:
                slope = modulus // gcd(modulus, q-1)
                active = theta
                other = {word: slope * word[0] for word in words}
            elif memory == 1:
                active = {word: word[0] * word[-1] for word in words}
                other = theta
            else:
                active = {word: word[0] * word[-1] * (word[1] == 0) for word in words}
                other = {word: word[0] * word[-1] * (word[1] != 0) for word in words}
            tables = (base, {word: (active[word] - base[word]) % modulus for word in words},
                      second_base, {word: (other[word] - second_base[word]) % modulus for word in words})
            settings = prepare(tables, q, modulus, order, memory)
            coprime, first, height, _ = settings
            spacing = memory + height + 2
            depth = first + (comb(len(tables), 2)+2) * spacing + coprime.bit_length() + 7
            length = q**depth
            for test in range(5):
                high = q**(first+4*spacing)
                a = generator.randrange(length)
                b = (a % high + high * generator.randrange(length // high)) % length
                c = (a + (q**(first+test) if test % 2 else 1)) % length
                d = (c % high + high * generator.randrange(length // high)) % length
                incoming = [tuple(generator.randrange(q) for _ in range(memory)) for _ in tables]
                verify_local(tables, (a,b,c,d), incoming, q, modulus, order, memory,
                             settings, depth, totals)
    check_prefix(generator, totals)
    assert all(totals[key] > 0 for key in ("cross-cut", "unit-carry", "delayed-scale",
                                         "coalesced-but-distinct", "actual-unit-s-difference"))
    print(*sorted(totals.items()), sep="\n")


if __name__ == "__main__":
    run()

