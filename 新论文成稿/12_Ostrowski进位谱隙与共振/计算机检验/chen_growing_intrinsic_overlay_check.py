"""Independent exact tile overlays at the four- and seven-one centres."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path


def check():
    path = Path(__file__).with_name("chen_critical_colour_heat_check.py")
    heat = run_path(str(path))
    periodic = heat["EventuallyPeriodic"]
    tile = heat["DefectTiles"]
    law = heat["exact_sum_law"]
    add, subtract, scale = (heat[name] for name in ("plus", "minus", "scale"))
    integer, multiply = heat["integer"], heat["multiply"]
    start = 5
    tested_four = tested_seven = 0

    for cap in (4, 11, 31, 101):
        for count in (4, 7):
            alpha = periodic((cap,) * start + (1,) * count + (cap,) * 2, (cap,))
            tiles = [tile(alpha, start + i, 1) for i in range(count)]
            last = tiles[-1]
            centre = -last.q - last.qp - 1
            if count == 4:
                positive = sorted((x, weight) for x, weight in law(tiles, centre).items()
                                  if last.compare(weight, integer(0)) > 0)
                assert len(positive) == 2 and positive[1][0] - positive[0][0] == 1
                expected = scale(last.eq, last.det * alpha.q[start - 1])
                assert positive[1][1] == expected
                assert last.compare(expected, integer(Q(1, cap))) < 0
                tested_four += 1
                continue

            for perturbation in (-1, 0, 1):
                mean = square = integer(0)
                distribution = law(tiles, centre + perturbation)
                for value, weight in distribution.items():
                    mean = add(mean, scale(weight, value))
                    square = add(square, scale(weight, value**2))
                variance = subtract(square, multiply(mean, mean, alpha.rad))
                assert last.compare(variance, integer(Q(1, 5))) > 0
                tested_seven += 1

    print(f"{tested_four} exact four-one Bernoulli masses equal q_(a-1) |E_b|.")
    print(f"{tested_seven} exact seven-one overlays at the corresponding centres and adjacent integers have variance > 1/5.")


if __name__ == "__main__":
    check()
