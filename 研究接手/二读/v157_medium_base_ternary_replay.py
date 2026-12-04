"""Exact carry, prefix and exponent checks for the pointwise ternary transfer."""

from fractions import Fraction
from itertools import product
from math import lcm
from random import Random

import numpy as np


def allowed(b, f, positive=False):
    return [a for a in range(int(positive), b) if a != f]


def test_exponents(b):
    # beta + 1/4 - alpha - log_b(11/4) > 1/1000.
    assert (4 * (b-2))**1000 * b**249 > (11 * (b-1))**1000
    # gamma_2 - beta + (1-alpha)/2 < 3/1000.
    l_b = (b-1)**2 + (b-1)*(b-2)**2
    assert l_b**500 < b**3 * ((b-1)*(b-2)**2)**500
    # The shifted third-leg Farey shell saves a power.
    assert (15*b)**200 < (2*(b-1))**200 * b**99
    assert 15**200 < 2**200 * b**98
    assert ((b-1)*(b-2))**2 > b**3


def prefix_witness(b, target, f):
    tens = [0] + allowed(b, f[0], True)
    d = [allowed(b, a, True) for a in f]
    for a in tens:
        s = target - a*b
        if not 6 <= s <= 3*b-6:
            continue
        for last in (d[2][0], d[2][-1]):
            remaining = s-last
            if not 4 <= remaining <= 2*b-4:
                continue
            for x in d[0]:
                y = remaining-x
                if y in d[1]:
                    return a*b+x, y, last
    raise AssertionError((b, target, f))


def test_prefix(b):
    tests = 0
    rnd = Random(78+b)
    selected = [0, 1, 2, b//3, b//2, b-2, b-1]
    for f in product(selected, repeat=3):
        for target in {b-1, b, b+1, 2*b-1, 2*b, 3*b-1, 3*b,
                       b*b-3, b*b-2,
                       *(rnd.randrange(b-1, b*b-1) for _ in range(6))}:
            u = prefix_witness(b, target, f)
            assert sum(u)==target
            for value, omitted in zip(u, f):
                high, low = divmod(value,b)
                assert low and low!=omitted
                assert high==0 or high!=omitted
            tests += 1
    return tests


def test_rows(b):
    tests = 0
    rng = Random(157+b)
    targets = [0, 1, b//2, b-2, b-1]
    choices = [(a, a, a) for a in targets]
    choices += [tuple(rng.randrange(b) for _ in range(3)) for _ in range(120)]
    B = (b-1)*(b-2)
    assert Fraction(b*(b-7), 2*(B+1)) >= Fraction(2, 5)
    for f,g,j in choices:
        a,p,c = (np.arange(b)!=digit for digit in (f,g,j))
        pair = np.convolve(a.astype(np.int64), p.astype(np.int64))
        three = np.convolve(pair,c.astype(np.int64))
        for n,inc in product(range(b),range(3)):
            s = [n+b*q-inc for q in range(3)]
            assert sum(int(three[m]) for m in s if 0<=m<len(three)) in (B,B+1)
            middle = s[1]
            assert three[middle] >= b*(b-7)//2
            candidates = [z for z in range(b) if z!=j
                          and 2<=middle-z<=2*b-4 and pair[middle-z]>0]
            assert any(v==u+1 for u,v in zip(candidates,candidates[1:]))
            guard = next(dig for dig in (b//3,b//3+1) if dig!=j)
            assert pair[n+b-inc-guard]>0
            tests += 1
    return tests


def c_r(r, n):
    # The small replay moduli are squarefree.
    value, rest = 1, r
    for p in range(2,r+1):
        if rest%p==0:
            rest //= p
            assert rest%p!=0
            value *= p-1 if n%p==0 else -1
    return value


def test_euler():
    mods = (1,3,5,7,15,21)
    tests = 0
    for s in mods:
        for t in mods:
            for u in mods:
                period = lcm(s,t,u)
                a = np.array([c_r(s,q) for q in range(period)], dtype=np.int64)
                b = np.array([c_r(t,q) for q in range(period)], dtype=np.int64)
                c = np.array([c_r(u,q) for q in range(period)], dtype=np.int64)
                for target in (0,1,2,3,15,21):
                    n = np.arange(period)
                    value = ((a[:,None]*b[None,:])*c[(target-n[:,None]-n[None,:])%period]).sum()
                    expected = period*period*c_r(s,target) if s==t==u else 0
                    assert int(value)==expected, (s,t,u,target)
                    tests += 1
    return tests


def main():
    for b in (64,100):
        test_exponents(b)
        print(f"base={b}: exact exponents, {test_prefix(b)} prefix placements, "
              f"{test_rows(b)} ternary carry rows")
    print(f"Independent physical-period Euler identities: {test_euler()}")


if __name__ == "__main__":
    main()
