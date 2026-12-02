"""Formal [1,2] Ostrowski reflection-cube certificates, orders 3 through 8.

Use --certificate PATH to export the short, singleton and zero witnesses
as JSON Lines. Each word identity is verified in two integer coefficients.
Use --integer-samples to also test independent full-integer cube sums.
"""

from argparse import ArgumentParser
from fractions import Fraction
from itertools import combinations
import json
from math import comb, gcd
from pathlib import Path
from typing import NamedTuple


MAX_OFFSET = 17
SINGLE_OFFSET = {
    3: (7, 5, 9), 4: (7, 6, 9), 5: (8, 7, 9),
    6: (8, 8, 9), 7: (9, 8, 9), 8: (9, 9, 9),
}
TREE = {
    (3, 0): ((3, 73, 157, 88), (8, 15, 8, 0)),
    (3, 1): ((3, 63, 146, 88), (7, 14, 8, 0)),
    (4, 0): ((3, 71, 178, 99), (8, 17, 9, 0)),
    (4, 1): ((2, 72, 167, 99), (8, 16, 9, 0)),
    (5, 0): ((2, 80, 196, 142, 11), (9, 19, 13, 1, 0)),
    (5, 1): ((1, 81, 184, 153, 11), (9, 18, 14, 1, 0)),
    (6, 0): ((2, 77, 226, 174, 22), (9, 22, 16, 2, 0)),
    (6, 1): ((0, 89, 214, 185, 22), (10, 21, 17, 2, 0)),
    (7, 0): ((1, 81, 297, 237, 55), (10, 29, 22, 5, 0)),
    (7, 1): ((0, 84, 264, 237, 55), (10, 26, 22, 5, 0)),
    (8, 0): ((0, 86, 357, 300, 88), (11, 35, 28, 8, 0)),
    (8, 1): ((0, 83, 271, 278, 88), (10, 27, 26, 8, 0)),
}


class Witness(NamedTuple):
    base: tuple
    step: tuple
    vector: tuple


def cap(phase, index):
    return 2 - ((phase + index) & 1)


def actual_weights(last):
    weights = [1, 3]
    for index in range(2, last + 1):
        weights.append(cap(0, index - 1) * weights[-1] + weights[-2])
    return weights


def add(first, second):
    return first[0] + second[0], first[1] + second[1]


def subtract(first, second):
    return first[0] - second[0], first[1] - second[1]


def scale(digit, pair):
    return digit * pair[0], digit * pair[1]


def legal(word, phase, last):
    if any(not (2 <= i <= last and 1 <= x <= cap(phase, i)) for i, x in word):
        return False
    return all(
        i < j and (j != i + 1 or y < cap(phase, j))
        for (i, _), (j, y) in zip(word, word[1:])
    )


def weight_sum(word):
    return sum(value for _, value in word)


def determinant(first, second):
    return first[0] * second[1] - first[1] * second[0]


def lattice_index(witnesses):
    index = 0
    for first, second in combinations(witnesses, 2):
        index = gcd(index, determinant(first.vector, second.vector))
        if index == 1:
            break
    return index


def compact(witnesses):
    kept = list(witnesses)
    for index in range(len(kept) - 1, -1, -1):
        smaller = kept[:index] + kept[index + 1:]
        if lattice_index(smaller) == 1:
            kept = smaller
    return tuple(kept)


class Geometry:
    def __init__(self, phase):
        self.phase = phase
        self.coefficients = [(1, 0), (0, 1)]
        for index in range(2, MAX_OFFSET + 2):
            self.coefficients.append(add(
                self.coefficients[-2], scale(cap(phase, index - 1), self.coefficients[-1])
            ))
        projected = actual_weights(12)
        self.projection_basis = projected[10 + phase:12 + phase]
        self.projected = tuple(map(self.projection, self.coefficients))
        self.decoded = {}

    def coordinates(self, word):
        value = (0, 0)
        for index, digit in word:
            value = add(value, scale(digit, self.coefficients[index]))
        return value

    def projection(self, coefficients):
        left, right = self.projection_basis
        return left * coefficients[0] + right * coefficients[1]

    def decode(self, projected):
        if projected not in self.decoded:
            if projected < 0:
                return None
            remaining = projected
            entries = []
            for i in range(len(self.projected) - 1, 1, -1):
                digit, remaining = divmod(remaining, self.projected[i])
                if digit:
                    entries.append((i, digit))
            word = tuple(reversed(entries))
            self.decoded[projected] = (
                (word, self.coordinates(word), weight_sum(word))
                if remaining == 0 and legal(word, self.phase, MAX_OFFSET + 1)
                else None
            )
        return self.decoded[projected]

    def exact_word(self, coefficients, last):
        result = self.decode(self.projection(coefficients))
        if result is None:
            return None
        digits, check, _ = result
        if check != coefficients or (digits and digits[-1][0] > last):
            return None
        return result

    def bases(self, last, forced=False):
        if last < 2:
            yield (), (0, 0)
            return
        ceiling = cap(self.phase, last)
        for digit in range(1 if forced else ceiling + 1):
            for smaller, coeff in self.bases(last - 1, digit == ceiling):
                if digit:
                    yield (*smaller, (last, digit)), add(coeff, scale(digit, self.coefficients[last]))
                else:
                    yield smaller, coeff

    def vector(self, order, target, base, step, last, zero=False):
        delta = self.coordinates((step,))
        values = [0, 0]
        parity = None
        for j in range(order + 1):
            direct = add(base, scale(j, delta))
            reflected = subtract(target, direct)
            left = self.exact_word(direct, last)
            right = self.exact_word(reflected, last)
            if left is None or right is None:
                return None
            reflected_count = right[2]
            if zero:
                if not right[0]:
                    return None
                first = right[0][0][0]
                if parity is None:
                    parity = first % 2
                if first % 2 != parity:
                    return None
                reflected_count += cap(self.phase, first - 1) * (first // 2)
            weight = (-1) ** j * comb(order, j)
            values[0] += weight * left[2]
            values[1] += weight * reflected_count
        return tuple(values)

    def search(self, order, target, last, zero=False, exhaustive=False):
        target_value = self.projection(target)
        images = {}
        lattice = 0
        steps = sorted(
            (self.projected[i] * digit, (i, digit))
            for i in range(2, last + 1) for digit in range(1, cap(self.phase, i) + 1)
        )
        for word, base in self.bases(last):
            base_value = self.projection(base)
            if base_value + order * self.projected[2] > target_value:
                break
            if self.exact_word(subtract(target, base), last) is None:
                continue
            for step_value, step in steps:
                if base_value + order * step_value > target_value:
                    break
                vector = self.vector(order, target, base, step, last, zero)
                if vector is None or vector == (0, 0) or vector in images:
                    continue
                witness = Witness(word, step, vector)
                for other in images.values():
                    minor = determinant(vector, other.vector)
                    if abs(minor) == 1 and not exhaustive:
                        return other, witness
                    lattice = gcd(lattice, minor)
                images[vector] = witness
                if lattice == 1 and not exhaustive:
                    return compact(images.values())
        return tuple(images.values()) if exhaustive else None

    def verify(self, order, target, upper_index, witnesses, zero=False):
        last = upper_index - int(zero)
        coefficients = self.coordinates(target)
        assert 2 <= len(witnesses) <= 4
        assert lattice_index(witnesses) == 1
        for witness in witnesses:
            assert legal(witness.base, self.phase, last)
            assert legal((witness.step,), self.phase, last)
            assert self.vector(order, coefficients, self.coordinates(witness.base),
                               witness.step, last, zero) == witness.vector
            assert max(map(abs, witness.vector)) <= 512


def guards():
    root3_lower = Fraction(1732, 1000)
    root3_upper = Fraction(1733, 1000)
    assert root3_lower**2 < 3 < root3_upper**2
    assert Fraction(36, 100) < (root3_lower - 1) / 2
    assert root3_upper - 1 < Fraction(3, 4)
    ratio = Fraction(27, 100)
    assert 2 - root3_lower < ratio
    assert 3 * ratio**4 < Fraction(36, 100)
    assert 9 * (ratio**4 + 3 * ratio**8) < Fraction(1, 3)
    assert 29 * ratio**4 < 1
    assert 9 * ratio**4 + 29 * ratio**8 < 1


def record(kind, order, phase, target, witnesses):
    return {
        "kind": kind, "s": order, "phase": phase, "target": target,
        "witnesses": [witness._asdict() for witness in witnesses],
    }


def short_tree(order, geometry):
    expected_yes, expected_no = TREE[order, geometry.phase]
    pending = [()]
    results = []
    largest_pending = 0
    for depth, (want_yes, want_no) in enumerate(zip(expected_yes, expected_no), 1):
        next_pending = []
        yes = 0
        for prefix in pending:
            offset = prefix[-1][0] if prefix else 0
            for gap in range(2 if not prefix else 1, 9):
                last = offset + gap
                assert last <= MAX_OFFSET
                ceiling = cap(geometry.phase, last) - int(gap == 1)
                for digit in range(1, ceiling + 1):
                    target = (*prefix, (last, digit))
                    assert legal(target, geometry.phase, last)
                    witnesses = geometry.search(order, geometry.coordinates(target), last)
                    if not witnesses:
                        next_pending.append(target)
                        continue
                    geometry.verify(order, target, last, witnesses)
                    results.append(record("short", order, geometry.phase, target, witnesses))
                    yes += 1
        pending = next_pending
        largest_pending = max(largest_pending, max((p[-1][0] for p in pending), default=0))
        assert (yes, len(pending)) == (want_yes, want_no)
        print(f"s={order} phase={geometry.phase} depth={depth}: accepted={yes}, pending={len(pending)}")
    assert not pending and largest_pending <= 9
    print(f"  leaves={len(results)}, final offset<={max(r['target'][-1][0] for r in results)}, "
          f"pending offset<={largest_pending}")
    return results


def check_boundaries(geometry):
    first, second = geometry.coefficients[6], scale(2, geometry.coefficients[6])
    third_order = geometry.search(3, first, 6, exhaustive=True)
    fourth_order = geometry.search(4, second, 6, exhaustive=True)
    assert len(third_order) == 2 and lattice_index(third_order) == 8
    assert len(fourth_order) == 5 and lattice_index(fourth_order) == 1
    assert min(abs(determinant(a.vector, b.vector))
               for a, b in combinations(fourth_order, 2)) == 3
    print("Order-3 restricted witness index is 8 at Q_6 in phase 0.")
    print("Order-4 restricted image spans Z^2 at 2Q_6 in phase 0, with no unit minor.")


def integer_samples(records):
    weights = actual_weights(126)

    def placed(word, shift):
        return sum(weights[shift + i] * digit for i, digit in word)

    def z(number):
        assert number >= 0
        count = 0
        for q in reversed(weights):
            digit, number = divmod(number, q)
            count += digit
        assert number == 0
        return count

    def difference(order, N, active, reference):
        forward = backward = 0
        for mask in range(1 << order):
            sign = (-1) ** mask.bit_count()
            indices = [i + 1 for i in range(order) if mask & (1 << i)]
            left = active[0] + sum(active[i] for i in indices)
            right = reference[0] + sum(reference[i] for i in indices)
            forward += sign * (z(left) - z(right))
            backward += sign * (z(N - left) - z(N - right))
        return forward, backward

    checks = 0
    for order in range(3, 9):
        for phase in (0, 1):
            mu = 8 + phase
            outgoing = [r for r in records if r["s"] == order and r["phase"] == phase]
            short = [r for r in outgoing if r["kind"] == "short"]
            high_offset = max(short, key=lambda row: row["target"][-1][0])
            adjacent = next(row for row in short if any(
                right[0] == left[0] + 1 for left, right in zip(row["target"], row["target"][1:])
            ))
            samples = [r for r in outgoing if r["kind"] != "short"] + [short[0], high_offset, adjacent]
            for row in samples:
                zero = row["kind"] == "zero"
                h = mu + (16 if zero else 8)
                m = h + row["target"][-1][0]
                w = m + 1
                nu = w + 18
                terminal_cap = cap(0, nu - 1)
                for terminal in range(terminal_cap + 1):
                    for J in (nu + 12, nu + 13, nu + 14):
                        adjacent_target = J == nu + 14
                        if adjacent_target and (zero or cap(0, w) != 2):
                            continue
                        guard = w + 8 + (0 if zero or adjacent_target else ((J - w) & 1))
                        common = [
                            weights[mu - (i & 1)] - 1 + weights[guard]
                            + terminal * weights[nu - 1] + weights[nu + 4 + (i & 1)]
                            for i in range(order + 1)
                        ]
                        if zero:
                            common[0] += weights[mu + 6]
                            targets = [weights[J] + d * weights[mu] for d in (-1, 0, 1)]
                        else:
                            middle = placed(row["target"], h)
                            anchor = cap(0, h)
                            target = weights[J] + weights[h - 1] - 1 + anchor * weights[h] + middle
                            if adjacent_target:
                                target += weights[w]
                            targets = [target]
                        for witness in row["witnesses"]:
                            base = placed(witness["base"], h)
                            step = placed((witness["step"],), h)
                            reference = common[:]
                            if zero:
                                reference[0] += base
                            active = [common[0] + base, *(value + step for value in common[1:])]
                            for N in targets:
                                assert difference(order, N, active, reference) == witness["vector"]
                                checks += 1
    print(f"{checks} independent full-integer cube comparisons passed.")


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--certificate", type=Path)
    parser.add_argument("--integer-samples", action="store_true")
    args = parser.parse_args()
    guards()
    geometry = [Geometry(0), Geometry(1)]
    check_boundaries(geometry[0])
    records = []
    short_total = 0
    endpoint_types = ((0, 1), (0, 2), (1, 1))
    for order in range(3, 9):
        for (end_phase, digit), want_offset in zip(endpoint_types, SINGLE_OFFSET[order]):
            for last in range(2, 10):
                phase = (end_phase - last) & 1
                engine = geometry[phase]
                target = ((last, digit),)
                witnesses = engine.search(order, engine.coordinates(target), last)
                if witnesses:
                    break
            assert witnesses and last == want_offset
            engine.verify(order, target, last, witnesses)
            records.append(record("single", order, phase, target, witnesses))
        for engine in geometry:
            last = 8 if order == 3 else 9
            target = ((last, 1),)
            witnesses = engine.search(order, engine.coordinates(target), last - 1, zero=True)
            assert witnesses
            engine.verify(order, target, last, witnesses, zero=True)
            records.append(record("zero", order, engine.phase, target, witnesses))
            short = short_tree(order, engine)
            short_total += len(short)
            records.extend(short)
    assert short_total == 6046 and len(records) == 6076
    if args.integer_samples:
        integer_samples(records)
    if args.certificate:
        with args.certificate.open("w", encoding="utf-8", newline="\n") as handle:
            for row in records:
                print(json.dumps(row, separators=(",", ":")), file=handle)
        print(f"Wrote {len(records)} records to {args.certificate.name}.")
    print(f"Checked {short_total} short leaves, 18 single targets and 12 zero tables.")


if __name__ == "__main__":
    main()
