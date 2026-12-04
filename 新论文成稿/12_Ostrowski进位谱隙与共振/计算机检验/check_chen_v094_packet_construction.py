"""Exact checks for one fixed numeration with several growing-modulus shells."""

from random import Random


def numeration():
    specs = ((100, 4, 8), (1200, 8, 20), (14500, 32, 52))
    caps = [i + 2 for i in range(specs[-1][0] + 2)]
    q = [1]
    for i, cap in enumerate(caps):
        for depth, modulus, length in specs:
            start = depth // 10
            if not start <= i <= depth:
                continue
            packet = range(depth // 3, depth // 3 + length)
            if i == start:
                both_odd = (q[-1] % 2 == 1 and q[-2] % 2 == 1)
                cap += (int(both_odd) - cap) % 2
            else:
                cap = modulus * ((i + 2) // modulus)
                cap += int(i in packet or i >= depth - 3)
            caps[i] = cap
            break
        prev_q = q[-2] if i else 0
        q.append((cap * q[-1] + prev_q) % 2)
    return specs, caps, q


def greedy(value, weights, depth):
    digits = [0] * depth
    for i in range(depth - 1, -1, -1):
        digits[i], value = divmod(value, weights[i])
    assert value == 0
    return digits


def carry(i, low_value, high_numerator, q, p):
    determinant = q[i] * p[i - 1] - q[i - 1] * p[i]
    assert abs(determinant) == 1
    return ((low_value * p[i - 1] - high_numerator * q[i - 1]) // determinant,
            (high_numerator * q[i] - low_value * p[i]) // determinant)


def verify_packet(rng):
    # Use modest exact depths for actual pairs. Each run uses the true complementary word.
    cases = ((19, 2, 4), (27, 4, 5), (35, 8, 7), (44, 8, 9))
    comparisons = 0
    for depth, modulus, length in cases:
        low = 2
        start = depth // 3
        end = start + length
        high = depth - 3
        caps = [max(modulus, modulus * ((i + 2) // modulus))
                + int(start <= i < end or high <= i)
                for i in range(depth)]
        q, p = [1], [0]
        for i, cap in enumerate(caps):
            q.append(cap * q[-1] + (q[-2] if i else 0))
            p.append(cap * p[-1] + (p[-2] if i else 1))
        for _ in range(8):
            target = q[depth - 1] + rng.randrange(q[depth] - q[depth - 1] - 2)
            target += target % 2
            comp = greedy(q[depth] - 1 - target, q, depth)
            for _ in range(128):
                n = rng.randrange(target + 1)
                left = greedy(n, q, depth)
                right = greedy(target - n, q, depth)
                combined = [l + r + d for l, r, d in zip(left, right, comp)]
                low_value = 1
                high_numerator = p[depth] - sum(a * b for a, b in zip(combined, p))
                A = {}
                B = {}
                for i in range(depth):
                    low_value += q[i] * combined[i]
                    high_numerator += p[i] * combined[i]
                    step = i + 1
                    if step >= low:
                        A[step], B[step] = carry(step, low_value, high_numerator, q, p)
                assert (A[depth], B[depth]) == (1, 0)
                packet = sum(B[i] for i in range(start, end))
                top = sum(caps[i] * B[i] for i in range(high, depth))
                constant = (sum(left[:low]) + sum(right[:low]) + 1
                            - A[low] - B[low] - sum(comp[low:]) + top)
                assert (sum(left) + sum(right) - constant - packet) % modulus == 0
                comparisons += 1
    return comparisons


def main():
    specs, caps, q = numeration()
    for depth, modulus, length in specs:
        start = depth // 10 + 1
        end = depth // 3
        assert all(caps[i] % modulus == 0 for i in range(start, end))
        assert all((q[i] - q[i - 1]) % 2 for i in range(start + 1, end))
        assert all(caps[i] % modulus == 1 for i in range(end, end + length))
    count = verify_packet(Random(94019))
    # Each nonzero character of a power of two is caught by one dyadic level.
    separated = 0
    for exponent in range(2, 12):
        modulus = 1 << exponent
        for u in range(1, modulus):
            assert any(2 * (u * (1 << j) % modulus) == modulus
                       for j in range(exponent))
            separated += 1
    print(f"{len(specs)} disjoint shells in one continuant; {count} exact reflected packet carries")
    print(f"{separated} nonzero dyadic characters caught at their own level")


if __name__ == "__main__":
    main()
