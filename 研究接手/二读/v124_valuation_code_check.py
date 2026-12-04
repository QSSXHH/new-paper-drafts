"""Integer replay for injective switched recurrence targets and their fibers."""

from collections import Counter
from itertools import product
from math import comb, isqrt


def valuation(value, prime):
    assert value
    value = abs(value)
    exponent = 0
    while value % prime == 0:
        value //= prime
        exponent += 1
    return exponent


def isolating_polynomial(bases, excluded):
    coefficients = [1]
    for j, base in enumerate(bases):
        if j == excluded:
            continue
        new = [0] * (len(coefficients) + 1)
        for i, coefficient in enumerate(coefficients):
            new[i] -= base * coefficient
            new[i + 1] += coefficient
        coefficients = new
    return coefficients


def is_prime(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n) + 1))


def setup(bases, weights, stages, prime):
    exponents = [valuation(b, prime) for b in bases]
    block_length = 1 + max(2 * len(bases) + len(stages), *exponents)
    while not is_prime(block_length):
        block_length += 1
    polynomials = [isolating_polynomial(bases, j) for j in range(len(bases))]
    occupied = set()
    tags = []
    for j in tuple(range(len(bases))) + (0,) * len(stages):
        base = bases[j]
        coeffs = polynomials[j]
        factor = weights[j] * sum(a * base**i for i, a in enumerate(coeffs))
        for shift in range(block_length - len(bases) + 1):
            initial_exponent = valuation(factor, prime) + exponents[j] * shift
            residue = initial_exponent % block_length
            if residue not in occupied:
                occupied.add(residue)
                tags.append((base, factor * base**shift, initial_exponent, exponents[j], shift, coeffs))
                break
        else:
            raise AssertionError("No valuation residue is available")
    baseline = 1 + max(abs(c) for coeffs in polynomials for c in coeffs)
    return block_length, baseline, tags


def compositions(total, parts):
    if parts == 1:
        yield (total,)
        return
    for first in range(total + 1):
        for tail in compositions(total - first, parts - 1):
            yield (first, *tail)


def decode(residual, block_count, length, prime, tags):
    by_residue = {
        initial % length: (j, base, value, initial, exponent)
        for j, (base, value, initial, exponent, _, _) in enumerate(tags)
    }
    found = [-1] * block_count
    while residual:
        degree = valuation(residual, prime)
        j, base, value, initial, exponent = by_residue[degree % length]
        block, remainder = divmod(degree - initial, exponent * length)
        assert remainder == 0 and 0 <= block < block_count and found[block] == -1
        found[block] = j
        residual -= value * base**(block * length)
    return found


def layer(bases, weights, stages, prime, branching_blocks):
    length, baseline, tags = setup(bases, weights, stages, prime)
    block_count = branching_blocks + len(stages)
    width = block_count * length
    position_weights = [sum(c * b**i for b, c in zip(bases, weights)) for i in range(width)]
    base_value = sum(position_weights) * baseline
    layer_values = set()
    occupied_checks = 0
    for shape in compositions(branching_blocks, len(stages)):
        profile_values = []
        branch_types = []
        block_j = 0
        for stage, count in enumerate(shape):
            for _ in range(count):
                branch_types.append((block_j, stages[stage]))
                block_j += 1
            block_j += 1
        for selected in product((False, True), repeat=branching_blocks):
            block_tags = []
            start = 0
            for stage, count in enumerate(shape):
                block_tags.extend(stages[stage] if b else -1 for b in selected[start:start+count])
                block_tags.append(len(bases) + stage)
                start += count
            value_direct = base_value
            residual = 0
            for j, t in enumerate(block_tags):
                if t < 0:
                    continue
                b, term, _, _, shift, coeffs = tags[t]
                residual += term * b**(j * length)
                value_direct += sum(c * position_weights[j * length + shift + l]
                                    for l, c in enumerate(coeffs))
            assert base_value + residual == value_direct
            assert decode(residual, block_count, length, prime, tags) == block_tags
            assert value_direct not in layer_values, (bases, shape, block_tags)
            layer_values.add(value_direct)
            profile_values.append(value_direct)

        exponents = [tags[t][2] + tags[t][3] * j * length for j, t in branch_types]
        heights = {1, *(max(1, e) for e in exponents), *(e + 1 for e in exponents)}
        for h in sorted(heights):
            expected = 2**sum(e >= h for e in exponents)
            bucket = Counter(v % prime**h for v in profile_values)
            assert set(bucket.values()) == {expected}
            occupied_checks += len(bucket)
    total = 2**branching_blocks * comb(branching_blocks + len(stages) - 1, len(stages) - 1)
    assert len(layer_values) == total
    return length, total, occupied_checks


def main():
    cases = [
        ((2, 6), (2, 2), (0, 1, 0), 2),
        ((2, 12), (2, 2), (0, 1, 0), 2),
        ((8, 48), (2, 2), (0, 1, 0), 2),
        ((6, 10, 14), (3, -2, 1), (0, 2, 1, 0), 2),
        ((6, 9, 12), (1, 2, -3), (2, 0, 1, 2), 3),
    ]
    decoded = residues = 0
    for bases, weights, stages, prime in cases:
        for n in range(6):
            length, count, tested = layer(bases, weights, stages, prime, n)
            decoded += count
            residues += tested
        print(f"bases {bases}, prime {prime}, block length {length}, final layer {count}")
    print(f"Globally injective decoder: {decoded} words; {residues} occupied profile-residue checks")


if __name__ == "__main__":
    main()
