#!/usr/bin/env python3
"""Checks the numerical constants of Sections 0 to 8 of the proof.
Run:  python3 constants.py        (standard library only)
All numbers are enclosed in intervals with rational end points; every line prints PASS or FAIL."""
from fractions import Fraction as Q
from math import isqrt, factorial
import sys

# ---------- exact rational enclosures ----------
D = 10**40
def down(x): return Q((x * D).__floor__(), D)
def up(x): return Q((x * D).__ceil__(), D)
def sincos(x, n=90):
    """intervals for sin x and cos x, x rational (Taylor polynomial, Lagrange remainder)"""
    s = sum(Q((-1)**k) * x**(2*k+1) / factorial(2*k+1) for k in range(n))
    c = sum(Q((-1)**k) * x**(2*k) / factorial(2*k) for k in range(n))
    e = abs(x)**(2*n) / factorial(2*n)
    return (down(s-e), up(s+e)), (down(c-e), up(c+e))
def sqrt_iv(a):
    return Q(isqrt((a[0]*D*D).__floor__()), D), Q(isqrt((a[1]*D*D).__ceil__()) + 1, D)
def add(a, b): return a[0]+b[0], a[1]+b[1]
def neg(a): return -a[1], -a[0]
def mul(a, b):
    p = [x*y for x in a for y in b]; return down(min(p)), up(max(p))
def con(x): return Q(x), Q(x)
def inv(a):
    assert a[0] > 0
    return down(1/a[1]), up(1/a[0])
def arctan_inv(m):
    s = sum(Q((-1)**k, (2*k+1) * m**(2*k+1)) for k in range(60)); e = Q(1, m**121)
    return s-e, s+e
PI = add(mul(con(16), arctan_inv(5)), neg(mul(con(4), arctan_inv(239))))
fails = 0; count = 0
def check(text, ok, value=None):
    global fails, count
    count += 1; fails += (not ok)
    v = "" if value is None else "   [%.8f, %.8f]" % (float(value[0]), float(value[1]))
    print(("PASS  " if ok else "FAIL  ") + text + v)
def digits(a, text):
    """the decimal text, cut off after its last digit, agrees with the interval a (positive numbers)"""
    t = Q(text); return t <= a[0] and a[1] < t + Q(1, 10**len(text.split(".")[1]))
def rounded(a, text):
    """the rounded decimal text agrees with the interval a"""
    t = Q(text); u = Q(1, 2 * 10**len(text.split(".")[1])); return t - u <= a[0] and a[1] <= t + u
def finish():
    print("ALL %d CHECKS PASS" % count if fails == 0 else "%d OF %d CHECKS FAIL" % (fails, count))
    sys.exit(fails > 0)

K = Q(3, 5); mu = Q(3, 5); al = Q(5, 3); gam = Q(13, 100); kap = Q(61, 100); cb = Q(25, 22)
check("3.14159265358979 < pi < 3.14159265358980", Q("3.14159265358979") < PI[0] and PI[1] < Q("3.14159265358980"), PI)
S, C = sincos(K)
k0 = 2 * (K - al * K**3 / 3)
check("k0 = integral of k = 24/25", k0 == Q(24, 25))
check("sin K = 0.56464...", digits(S, "0.56464"), S)
check("K < pi/3", 3*K < PI[0])
g = add(add(mul(con(Q(1, 2)), C), con(-1)), sqrt_iv(add(con(1), neg(mul(con(Q(1, 4)), mul(S, S))))))
check("g = 0.37198...", digits(g, "0.37198"), g)
c2 = add(mul(con(2), C), con(-1))
check("Lemma 8: 2 cos K - 1 = 0.6506... > g", digits(c2, "0.6506") and c2[0] > g[1], c2)
check("k >= 0 on [-K,K]: k(K) = 2/5", 1 - al*K**2 == Q(2, 5))
# Lemma 7: coefficients of 1, y, y^2
left = (Q(9, 25), -2*Q(3, 5)*Q(5, 3) + Q(8, 5), Q(25, 9) - Q(5, 3)); right = (Q(9, 25), -Q(10, 9)*Q(9, 25), Q(10, 9))
check("Lemma 7: (3/5-5y/3)^2+(8/5-5y/3)y = 9/25-(10/9)y(9/25-y)", left == right)
check("Lemma 7: lambda >= 1 for s^2 <= 9/25", Q(8, 5) - Q(5, 3)*Q(9, 25) >= 1)
# Lemma 12
def kj(j):
    s, c = sincos(j*K)
    return mul(con(2/k0), add(add(mul(con((1-al*K**2)/j), s), mul(con(-2*al*K/j**2), c)), mul(con(2*al/j**3), s)))
check("Lemma 12: coefficients of k_j are 2/5, 2, 10/3", (1-al*K**2, 2*al*K, 2*al) == (Q(2, 5), Q(2), Q(10, 3)))
for j, t in {1: "0.95277", 3: "0.62617", 5: "0.19636", 7: "-0.07972", 9: "-0.11156", 11: "-0.00749"}.items():
    v = kj(j)
    check("Lemma 12: k_%d = %s (rounded) and -0.112 <= k_%d <= 0.96" % (j, t, j), rounded(v, t) and Q("-0.112") <= v[0] and v[1] <= Q("0.96"), v)
tail = 2/k0 * (Q(2, 5*13) + Q(2, 13**2) + Q(10, 3*13**3))
check("Lemma 12: |k_j| < 0.092 for j >= 13", tail < Q("0.092"), con(tail))
f = lambda k: k + gam - cb*k*k
check("Lemma 12: k+gamma-c k^2 = 0.0037... > 0 at k = -0.112", digits(con(f(Q("-0.112"))), "0.0037"), con(f(Q("-0.112"))))
check("Lemma 12: k+gamma-c k^2 = 0.0427... > 0 at k = 0.96", digits(con(f(Q("0.96"))), "0.0427"), con(f(Q("0.96"))))
check("Lemma 12: kappa - 1/2 = 11/100 = 1/(8c)", kap - Q(1, 2) == Q(11, 100) == 1/(8*cb))
# Conclusion
kk = kap*k0
check("kappa k0 = 0.5856 > sin K", kk == Q("0.5856") and kk > S[1], con(kk))
check("Proposition 10: 2 K mu = 18/25", 2*K*mu == Q(18, 25))
num = mul(con(k0*(1-gam)/2), PI); t1 = mul(con(kk), inv(S)); t3 = mul(con(kk), inv(g))
check("numerator k0 (pi/2)(1-gamma) = 1.31192...", digits(num, "1.31192"), num)
check("kappa k0 / sin K = 1.03711...", digits(t1, "1.03711"), t1)
check("kappa k0 / g = 1.57424...", digits(t3, "1.57424"), t3)
w = mul(num, inv(add(add(t1, con(Q(18, 25))), t3)))
check("w >= 0.39381... > 0.3938", digits(w, "0.39381") and w[0] > Q("0.3938"), w)
r3 = mul(con(2), sqrt_iv(con(3)))
check("2 sqrt 3 = 3.4641... < pi + 0.3938", digits(r3, "3.4641") and r3[1] < PI[0] + Q("0.3938"), r3)
check("(pi + 0.3938)/2 > 1.7676", (PI[0] + Q("0.3938"))/2 > Q("1.7676"))
check("case |W| >= 3: 3 pi > pi + 0.4489", 2*PI[0] > Q("0.4489"))
finish()
