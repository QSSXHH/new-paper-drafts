"""Exact finite checks for the periodized restoration in Section 17."""

from fractions import Fraction
from itertools import product


def wrapped(value: Fraction) -> Fraction:
    return (value + Fraction(1, 2)) % 1 - Fraction(1, 2)


def check_peak_lifts() -> int:
    checks = 0
    for resonance in (2, 3, 4, 6):
        for multiplier in (1, 3, 8, 13, 21):
            modulus = resonance * multiplier
            radius = Fraction(1, 12 * resonance)
            representatives = {
                wrapped(Fraction(index, modulus)) for index in range(modulus)
            }
            middle = {
                (first, second)
                for first, second in product(representatives, repeat=2)
                if max(abs(first), abs(second)) < 2 * radius
            }
            seen = set()
            for horizontal, vertical in product(range(resonance), repeat=2):
                peak = Fraction(horizontal, resonance), Fraction(vertical, resonance)
                lift = (resonance + 1, 2 * resonance + 1)
                colour = (1, 1)
                turn = (
                    peak[0] * (lift[0] - colour[0])
                    + peak[1] * (lift[1] - colour[1])
                )
                assert turn.denominator == 1
                translated = {
                    (wrapped(x + peak[0]), wrapped(y + peak[1]))
                    for x, y in middle
                }
                assert seen.isdisjoint(translated)
                assert all(x in representatives and y in representatives for x, y in translated)
                seen.update(translated)
                checks += len(translated)
            assert len(seen) == resonance**2 * len(middle)
    return checks


def check_periodic_boxes() -> int:
    checks = 0
    for scale in (
        Fraction(1, 8), Fraction(1, 3), Fraction(1, 2),
        Fraction(3, 4), Fraction(1), Fraction(7, 4), Fraction(9, 2)
    ):
        # Periodic squared-sinc coefficients after rescaling by R.
        def coefficient(index: int) -> Fraction:
            return (2 / scale) * max(Fraction(0), 1 - 2 * abs(index) / scale)

        active = [index for index in range(-12, 13) if coefficient(index)]
        assert all(abs(index) < scale / 2 for index in active)
        assert coefficient(0) == 2 / scale
        if scale < Fraction(1, 2):
            kernel_indices = [index for index in range(-12, 13) if abs(index) < 2 * scale]
            assert kernel_indices == [0]
            continue
        for numerator in range(16):
            basepoint = scale * Fraction(numerator, 16)
            for box in range(-6, 7):
                hits = sum(
                    box <= basepoint + scale * shift < box + 1
                    for shift in range(-25, 26)
                )
                assert hits <= 2
                checks += 1
    return checks


def main() -> None:
    lifts = check_peak_lifts()
    boxes = check_periodic_boxes()
    eta = Fraction(1, 4)
    saving = min(Fraction(1, 4), (1 - 3 * eta) / 2)
    assert saving == Fraction(1, 8)
    assert 3 * saving / 4 == Fraction(3, 32)
    print(f"Periodic peak lift and cancellation: {lifts} frequency instances")
    print(f"Periodic sinc support and lattice multiplicity: {boxes} boxes")
    print(f"eta={eta}: restoration saving={saving}, relative Gaussian saving={3 * saving / 4}")


if __name__ == "__main__":
    main()

