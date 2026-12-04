"""Exact two-word tail and physical-residue checks for caps 1 and 1,2."""

from collections import Counter, defaultdict
from pathlib import Path
from runpy import run_path


previous = run_path(str(Path(__file__).with_name("check_arbitrary_word_pointwise.py")))
Parameter = previous["Parameter"]
RelaxedTail = previous["RelaxedTail"]
check_arbitrary_subarc = previous["check_arbitrary_subarc"]
depth_for = previous["depth_for"]
inverse = previous["inverse"]
multiply = previous["multiply"]
plus = previous["plus"]
rotate = previous["rotate"]
scale = previous["scale"]


class CoprimeTail(RelaxedTail):
    def __init__(self, alpha, cut):
        self.alpha, self.cut, self.g = alpha, cut, 1
        beta = Parameter(rotate(alpha.period, cut), len(alpha.q) - 1)
        assert beta.rad == alpha.rad
        self.gamma = inverse(plus((1, 0), beta.multiple_fraction(0)), alpha.rad)
        self.q = [1] + [q + p for q, p in zip(beta.q, beta.p)]
        self.p = [0] + beta.q
        self.kappa = scale(alpha.error(cut - 1), (-1) ** (cut - 1))
        self.lift_scale = multiply(self.kappa, inverse(self.gamma, alpha.rad), alpha.rad)
        self.a, self.b = alpha.q[cut - 1], alpha.q[cut] - alpha.q[cut - 1]
        self.c, self.d = alpha.p[cut - 1], alpha.p[cut] - alpha.p[cut - 1]
        self.det = self.a * self.d - self.b * self.c
        assert self.det == (-1) ** (cut + 1)
        assert scale(self.kappa, (-1) ** (cut - 1)) == alpha.error(cut - 1)
        for i in range(1, len(self.q)):
            # Suffix denominator and numerator in the original basis.
            assert self.a * self.q[i] + self.b * self.p[i] == alpha.q[cut + i - 1]
            assert self.c * self.q[i] + self.d * self.p[i] == alpha.p[cut + i - 1]
            if cut + i >= len(alpha.q):
                break


def check_target(alpha, target, totals, examples):
    depth = depth_for(alpha.q, target)
    words = [alpha.digits(n, depth) for n in range(target + 1)]
    floors = [alpha.floor_label(n) for n in range(target + 1)]
    for cut in range(1, depth):
        tail = CoprimeTail(alpha, cut)
        forward = [tail.forward(n, floors[n], words[n]) for n in range(target + 1)]
        groups = defaultdict(dict)
        for n, (m, fm, left, w) in enumerate(forward):
            other = target - n
            key = left, forward[other][2], floors[n] + floors[other]
            groups[key][n] = (m, fm, w)
        for (left, right, floor_sum), source in groups.items():
            v, p, _, positive = left
            vv, pp, _, positive_other = right
            M, F = tail.labels(target - v - vv, floor_sum - p - pp)
            assert M >= 0
            image = {}
            for m in range(M + 1):
                fm, fo = tail.floor(m), tail.floor(M - m)
                if fm + fo != F:
                    continue
                w, wo = tail.angle(m, fm), tail.angle(M - m, fo)
                if (positive and not tail.regular(w)) or (positive_other and not tail.regular(wo)):
                    continue
                n = v + tail.a * m + tail.b * fm
                other = vv + tail.a * (M - m) + tail.b * fo
                assert n + other == target
                assert alpha.floor_label(n) == p + tail.c * m + tail.d * fm
                image[n] = (m, fm, w)
            assert image == source

            for modulus in (2, 3, 5):
                for residue in range(modulus):
                    actual = {n for n in source if n % modulus == residue}
                    predicted = {
                        n for n, (m, fm, _) in image.items()
                        if (tail.a * m + tail.b * fm + v - residue) % modulus == 0
                    }
                    assert actual == predicted
                    totals["physical residue tests"] += 1
                totals["nonempty residue tests"] += min(
                    modulus, len({n % modulus for n in source})
                )

            if len(source) >= 3:
                check_arbitrary_subarc(
                    tail, left, 0, 0, list(source),
                    {n: value[2] for n, value in image.items()},
                )
                totals["exact affine proper arcs"] += 1
            if target % 2 == 0 and M % 2:
                totals["even targets, odd lifted target"] += 1
            odd = [(n, m, fm) for n, (m, fm, _) in source.items() if n % 2]
            if len({m % 2 for _, m, _ in odd}) == 2 and target % 2 == 0:
                totals["odd physical leg has both lifted parities"] += 1
                examples.setdefault(alpha.period, (target, cut, v, vv, floor_sum, M, odd))
            totals["true reflected pieces"] += 1
            totals["paired integer samples"] += len(source)


def main():
    totals = Counter()
    examples = {}
    for caps in ((1,), (1, 2), (2, 1)):
        alpha = Parameter(caps, 28)
        for target in range(12, 73, 4):
            check_target(alpha, target, totals, examples)
        assert caps in examples
    for label, count in totals.items():
        assert count > 0
        print(f"{label}: {count}")
    for caps, (target, cut, v, vv, floor_sum, M, odd) in examples.items():
        print(f"caps {caps}: N={target}, j={cut}, V={v},{vv}, Fsum={floor_sum}, M={M}")
        print(f"  odd physical samples (n, m, F_gamma): {odd[:8]}")


if __name__ == "__main__":
    main()
