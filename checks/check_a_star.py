#!/usr/bin/env python3
"""Check 1 of the only computed number in PROOF.md.

A* is the solution of A = 4 cos(A/2) in [0, pi].  Exact rational arithmetic
(fractions.Fraction), alternating series of the cosine, no floating point.

Claim:  2.0597 < A* < 2.0598,  and  sqrt(3) < 2.0597  (so the Moebius case is
the weaker one and the common bound is sqrt(3)).
"""
from fractions import Fraction as F
import sys


def cos_bounds(x, terms=12):
    """lower and upper bound of cos x for 0 <= x <= 1.5.

    cos x = sum (-1)^k x^(2k)/(2k)!; for 0 <= x^2 <= 2 the absolute values of the
    terms decrease, so consecutive partial sums enclose the value (Leibniz).
    """
    assert 0 <= x and x * x <= 2
    term, total, sums = F(1), F(0), []
    for k in range(terms):
        total += term if k % 2 == 0 else -term
        sums.append(total)
        term = term * x * x / ((2 * k + 1) * (2 * k + 2))
    # from k = 1 on the ratio x^2/((2k+1)(2k+2)) is below 1, so the last two
    # partial sums enclose cos x
    lo, hi = sorted(sums[-2:])
    return lo, hi


def main(lower="2.0597", upper="2.0598"):
    ok = True
    a, b = F(lower), F(upper)
    lo_a = 4 * cos_bounds(a / 2)[0] - a      # lower bound of 4cos(a/2) - a
    hi_b = 4 * cos_bounds(b / 2)[1] - b      # upper bound of 4cos(b/2) - b
    print(f"4cos(A/2) - A at A = {lower}: > {float(lo_a):.3e}")
    print(f"4cos(A/2) - A at A = {upper}: < {float(hi_b):.3e}")
    ok &= lo_a > 0 and hi_b < 0
    # A - 4cos(A/2) is increasing on [0, 2 pi], so A* is unique and lies between
    ok &= a * a > 3                          # sqrt(3) < lower end
    ok &= b < 3                              # A* < pi
    print("PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(*sys.argv[1:3]))
