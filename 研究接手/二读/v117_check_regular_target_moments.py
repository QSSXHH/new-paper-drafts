"""Finite exact checks for the sparse-target moment transfer.

The language has two deterministic cycles and a branching period-two
component. The test also checks the affine quotient used in the
weighted even-moment argument. All arithmetic below is integral.
"""
from collections import Counter
from itertools import product


def layer(size):
    """Words 0^a 1 ((0|2)1)^u 3 4^c, with no spelling collisions."""
    integers = set()
    for loop in range((size - 2) // 2 + 1):
        remaining = size - 2 - 2 * loop
        for left in range(remaining + 1):
            right = remaining - left
            for digits in product((0, 2), repeat=loop):
                word = "0" * left + "1" + "".join(f"{d}1" for d in digits)
                word += "3" + "4" * right
                integers.add(int(word, 5))
    return integers


def shape_count(size):
    return sum((size - 2 * loops - 1) * 2**loops
               for loops in range((size - 2) // 2 + 1))


def fourth_moment(weighted_family):
    collisions = Counter()
    for x, weight_x in weighted_family.items():
        for y, weight_y in weighted_family.items():
            collisions[x + y] += weight_x * weight_y
    return sum(multiplicity**2 for multiplicity in collisions.values())


def run():
    shapes = 0
    for size in range(2, 48):
        for a in range(size - 1):
            for c in range(size - a - 1):
                remainder = size - a - c - 2
                if remainder % 2:
                    continue
                u = remainder // 2
                added = a // 2 + c // 2
                assert (a % 2) + (c % 2) + 2 * (u + added) + 2 == size
                assert 2**u * 2**added == 2**(u + added)
                assert 2**(u + added) <= shape_count(size)
                shapes += 1

    moment_cases = 0
    for size in range(3, 15):
        values = layer(size)
        assert len(values) == shape_count(size)
        unweighted = fourth_moment(dict.fromkeys(values, 1))
        for modulus in (2, 3, 4, 5, 7, 11):
            for residue in range(modulus):
                weights = {n: (-1)**(n // modulus) for n in values
                           if n % modulus == residue}
                quotient = {(n - residue) // modulus: sign
                            for n, sign in weights.items()}
                original = fourth_moment(weights)
                assert fourth_moment(quotient) == original <= unweighted
                moment_cases += 1
    print(f"Periodic branch redistribution: {shapes} shapes")
    print(f"Affine signed fourth moments: {moment_cases} cases")


if __name__ == "__main__":
    run()
