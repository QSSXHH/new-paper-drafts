from itertools import product
from random import Random


def convergents(caps):
    q, p = [1], [0]
    q_old, p_old = 0, 1
    for cap in caps:
        next_q, next_p = cap * q[-1] + q_old, cap * p[-1] + p_old
        q_old, p_old = q[-1], p[-1]
        q.append(next_q)
        p.append(next_p)
    return q, p


def digits(value, q):
    word = [0] * len(q)
    for i in reversed(range(len(q))):
        word[i], value = divmod(value, q[i])
    assert value == 0
    return word


def label(word, carriers):
    return sum(a * q for a, q in zip(word, carriers))


def kernel_coefficients(delta, caps, j):
    depth = len(caps)
    remaining = delta.copy()
    k = [0] * (depth + 1)
    for i in range(depth - 2, j, -1):
        k[i] = -remaining[i + 1]
        remaining[i + 1] += k[i]
        remaining[i] -= caps[i] * k[i]
        remaining[i - 1] -= k[i]
    assert not any(remaining)
    assert max(map(abs, k)) <= 3
    return k


def sector_pair(a, b, q, cut):
    va, vb = label(a[:cut], q), label(b[:cut], q)
    if va + vb == q[cut] - 1:
        return "F"
    if va + vb == q[cut] + q[cut - 1] - 1:
        assert min(va, vb) >= q[cut - 1]
        return "G"
    assert va + vb == q[cut - 1] - 1
    assert max(va, vb) < q[cut - 1]
    return "C"


def check_integer_cases(caps, rng):
    depth = len(caps)
    j, b = 2, depth - 4
    t = b + 2
    q, p = convergents(caps)
    target0 = q[-1] - 1
    wj = q[j] - q[j - 1] - 1
    upper_offsets = []
    for head in product(*(range(a) for a in caps[t:])):
        v = label(head, q[t:])
        if v <= target0 // 2:
            upper_offsets.append(v)
    assert len(set(upper_offsets)) == len(upper_offsets)
    upper_offsets.sort()
    assert min(y - x for x, y in zip(upper_offsets, upper_offsets[1:])) >= q[t - 1]
    sampled_offsets = sorted({0, upper_offsets[-1], *rng.sample(upper_offsets, min(5, len(upper_offsets)))})
    records, sector_counts, saturated = 0, {"F": 0, "G": 0, "C": 0}, 0
    target_count = 0
    for upper_offset in sampled_offsets:
        for u in (-wj, 0, wj, rng.randint(-wj, wj)):
            n_target = target0 - upper_offset + u
            va = q[j] - 1 + min(0, u)
            vb = q[j - 1] + max(0, u)
            reference = None
            reference_skip = None
            cached_upper = {}
            local_count = 0
            for _ in range(1000):
                n_pick = rng.randrange(n_target - q[j])
                pick = digits(n_pick, q[:-1])
                if pick[j] == caps[j]:
                    continue
                n = n_pick - label(pick[:j], q) + va
                a, z = digits(n, q[:-1]), digits(n_target - n, q[:-1])
                if label(z[:j], q) != vb:
                    continue
                old_a = digits(n - min(0, u), q[:-1])
                old_z = digits(n_target - n - max(0, u), q[:-1])
                assert old_a[j:] == a[j:] and old_z[j:] == z[j:]
                state = sector_pair(old_a, old_z, q, b)
                if a[b] == caps[b] or z[b] == caps[b]:
                    assert state != "G"
                    if state == "F":
                        assert (a[b] == caps[b]) != (z[b] == caps[b])
                        assert (a[b] != caps[b] or a[b - 1] == 0)
                        assert (z[b] != caps[b] or z[b - 1] == 0)
                        saturated += 1
                sums = [x + y for x, y in zip(a, z)]
                skip = [int(i < b and i >= j and sums[i] == 0) for i in range(depth + 1)]
                skip[b] = int(state == "F")
                assert skip[j] == skip[j - 1] == 0
                if reference is None:
                    reference, reference_skip = sums, skip
                delta = [x - y for x, y in zip(sums, reference)]
                assert label(delta, q) == label(delta, p) == 0
                k = kernel_coefficients(delta, caps, j)
                assert all(k[i] == reference_skip[i] - skip[i] for i in range(j, b + 1))
                assert sum(delta) == sum(cap * carry for cap, carry in zip(caps, k))
                upper_label = tuple(a[b:]), tuple(z[b:])
                signature = tuple(k[b:])
                assert cached_upper.setdefault(upper_label, signature) == signature
                records += 1
                local_count += 1
                sector_counts[state] += 1
            assert local_count > 0
            target_count += 1
    return target_count, len(upper_offsets), records, sector_counts, saturated


def main():
    rng = Random(860217)
    cases = (
        (6, 7, 6, 7, 6, 7, 6, 7, 6),
        (7, 8, 9, 7, 8, 9, 7, 8, 9),
        (9, 10, 9, 10, 9, 10, 9, 10, 9, 10),
    )
    tested = [check_integer_cases(caps, rng) for caps in cases]
    total_targets = sum(x[0] for x in tested)
    total_offsets = sum(x[1] for x in tested)
    pairs = sum(x[2] for x in tested)
    sectors = {key: sum(x[3][key] for x in tested) for key in "FGC"}
    saturated = sum(x[4] for x in tested)
    assert all(count > 0 for count in sectors.values())
    print(f"exact upper-label offsets: {total_offsets}")
    print(f"target locks: {total_targets}")
    print(f"exact paired carry and skip identities: {pairs}")
    print(f"lower sector counts: {sectors}")
    print(f"one-sided saturated F joins: {saturated}")


if __name__ == "__main__":
    main()
