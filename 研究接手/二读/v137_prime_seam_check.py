"""Exact digit identities in the prime-weighted multitrack transfer."""
from collections import Counter
from itertools import product
from pathlib import Path
from random import Random
from runpy import run_path

base = run_path(str(Path(__file__).with_name("v136_block_additive_replay.py")))
digits = base["digits"]
exponent = base["exponent"]


def run():
    generator = Random(20261204)
    checks = Counter()
    for q, memory, modulus in product((2, 3, 4), (1, 2, 3), (2, 6, 7)):
        words = tuple(product(range(q), repeat=memory+1))
        tables = [{word: generator.randrange(modulus) for word in words} for _ in range(3)]
        half_length = memory + 2
        period = q**(2*half_length)
        half = q**half_length
        for _ in range(120):
            a0, m0, n0 = [generator.randrange(half) for _ in range(3)]
            a1, m1, n1 = [generator.randrange(half) for _ in range(3)]
            a = a0 + half*a1
            n = n0 + half*n1
            m = m0 + half*m1
            low_int = (n0*m0+a0) % half
            high_int = (n0*m1+n1*m0+a1+(n0*m0+a0)//half) % half
            low, high = digits(low_int,q,half_length), digits(high_int,q,half_length)
            assert (n*m+a) % period == low_int + half*high_int
            for table in tables:
                crossing = exponent(low[-memory:]+high[:memory],table,memory)
                assert (exponent(low+high,table,memory) ==
                        exponent(low,table,memory) + exponent(high,table,memory) + crossing)
            checks["half-word product splits"] += 1

            depth = 2*half_length + 2
            full_period = q**depth
            threshold = period // q**memory
            offset = generator.randrange(full_period)
            n = generator.randrange(full_period)
            stride = generator.randint(1, threshold//2)
            u, v = n+offset, n+offset+stride
            if u//threshold == v//threshold:
                for table in tables:
                    complete = (exponent(digits(v%full_period,q,depth),table,memory)
                                - exponent(digits(u%full_period,q,depth),table,memory))
                    truncated = (exponent(digits(v%period,q,2*half_length),table,memory)
                                 - exponent(digits(u%period,q,2*half_length),table,memory))
                    assert complete == truncated
                checks["unchanged high windows"] += 1
            if u//full_period != v//full_period:
                assert u//threshold != v//threshold
                checks["wrap included"] += 1
        assert (full_period-1)//threshold != full_period//threshold

    for n, patterns in ((83, {"200","001","000"}), (85, {"110","100","001"})):
        word = digits(n,3,5)
        counts = Counter("".join(map(str,word[j:j+3])) for j in range(3))
        assert {w for w,v in counts.items() if v%2} == patterns
    assert all(83%d for d in range(2,10)) and 85 == 5*17
    checks["twisted Chen pair"] = 1
    print(*sorted(checks.items()), sep="\n")


if __name__ == "__main__":
    run()

