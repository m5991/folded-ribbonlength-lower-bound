#!/usr/bin/env python3
"""Checks the numerical constants of Section 9 of the proof (better kernel), of the Theorem and of the Corollary.
Run:  python3 constants2.py       (standard library only)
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

K = Q(11, 20); mu = Q(7, 25); al = Q(19, 4); be = Q(15, 2); gam = Q(13, 400); kap = Q(309, 500); cb = Q(125, 118)
S, C = sincos(K)
k0 = 2 * (K - al*K**3/3 + be*K**5/5)
check("k0 = integral of k = 0.72413...", digits(con(k0), "0.72413"), con(k0))
check("sin K = 0.52268...", digits(S, "0.52268"), S)
check("K < pi/3", 3*K < PI[0])
g = add(add(mul(con(Q(1, 2)), C), con(-1)), sqrt_iv(add(con(1), neg(mul(con(Q(1, 4)), mul(S, S))))))
check("g = 0.39150...", digits(g, "0.39150"), g)
c2 = add(mul(con(2), C), con(-1))
check("Lemma 8: 2 cos K - 1 = 0.7050... > g", digits(c2, "0.7050") and c2[0] > g[1], c2)
check("k is decreasing on [0,K]: 30 K^2 < 19/2", 30*K**2 < Q(19, 2))
fK = 1 - al*K**2 + be*K**4; f1 = -2*al*K + 4*be*K**3; f2 = -2*al + 12*be*K**2; f3 = 24*be*K; f4 = 24*be
check("k(K) = f(K) = 0.249421875 > 0", fK == Q("0.249421875"))
check("f'(K) = -0.23375, f''(K) = 17.725, f'''(K) = 99, f'''' = 180", (f1, f2, f3, f4) == (Q("-0.23375"), Q("17.725"), 99, 180))
# Lemma 7', 0 <= s <= 1/4: (lam-1)^2 + lam y - mu^2 with lam = 1 + mu - al y + be y^2, coefficients in y
coef = [mu**2 - mu**2, -2*mu*al + 1 + mu, al**2 + 2*mu*be - al, -2*al*be + be, be**2]
check("Lemma 7': polynomial y(-1.38+22.0125y-63.75y^2+56.25y^3)", coef == [0, Q("-1.38"), Q("22.0125"), Q("-63.75"), Q("56.25")])
check("Lemma 7': it is <= 0 for 0 <= y <= 1/16", Q("-1.38") + Q("22.0125")/16 <= 0 and Q("-63.75") + Q("56.25")/16 <= 0)
# Lemma 7', 1/4 <= s <= K
lam = lambda s: 1 + mu - al*s**2 + be*s**4
c14 = mul(con(lam(Q(1, 4))), sincos(Q(1, 4))[1])
check("Lemma 7': lambda cos s = 0.980... < 1 at s = 1/4", digits(c14, "0.980") and c14[1] < 1, c14)
check("Lemma 7': lambda > 0 on [0,K]", lam(K) > 0)
# lambda is decreasing and sin is increasing, so lambda(s) sin s <= lambda(a) sin(b) for a <= s <= b
n = 4000; worst = Q(0); best = Q(0); where = None
for i in range(n):
    a = Q(1, 4) + (K - Q(1, 4))*i/n; b = Q(1, 4) + (K - Q(1, 4))*(i+1)/n
    sb = sincos(b, 12)[0]; worst = max(worst, lam(a)*sb[1])
    if lam(b)*sb[0] > best: best = lam(b)*sb[0]; where = b
check("Lemma 7': lambda sin s <= 0.27865 < 7/25 on [1/4, 11/20], 4000 subintervals", worst <= Q("0.27865") < mu, con(worst))
check("Lemma 7': largest value on the grid 0.27855 (rounded), near s = 0.37", rounded(con(best), "0.27855") and abs(where - Q("0.37")) < Q("0.005"), con(best))
# Lemma 12
def kj(j):
    s, c = sincos(j*K)
    a = add(add(mul(con(fK/j), s), mul(con(f1/j**2), c)), add(mul(con(-f2/j**3), s), mul(con(-f3/j**4), c)))
    return mul(con(2/k0), add(a, mul(con(f4/j**5), s)))
table = {1: "0.96732", 3: "0.73366", 5: "0.39207", 7: "0.10607", 9: "-0.02899", 11: "-0.03005", 13: "0.01576", 15: "0.03278",
         17: "0.00780", 19: "-0.02305", 21: "-0.02501", 23: "-0.00002", 25: "0.02201", 27: "0.01836", 29: "-0.00410"}
for j, t in table.items():
    v = kj(j)
    check("Lemma 12: k_%d = %s (rounded) and -0.0301 <= k_%d <= 0.968" % (j, t, j), rounded(v, t) and Q("-0.0301") <= v[0] and v[1] <= Q("0.968"), v)
tail = 2/k0 * (abs(fK)/31 + abs(f1)/Q(31)**2 + abs(f2)/Q(31)**3 + abs(f3)/Q(31)**4 + abs(f4)/Q(31)**5)
check("Lemma 12: |k_j| < 0.0249 for j >= 31", tail < Q("0.0249"), con(tail))
f = lambda k: k + gam - cb*k*k
check("Lemma 12: k+gamma-c k^2 > 0 at k = -0.0301", f(Q("-0.0301")) > 0, con(f(Q("-0.0301"))))
check("Lemma 12: k+gamma-c k^2 > 0 at k = 0.968", f(Q("0.968")) > 0, con(f(Q("0.968"))))
check("Lemma 12: kappa - 1/2 = 59/500 = 1/(8c)", kap - Q(1, 2) == Q(59, 500) == 1/(8*cb))
# Conclusion
kk = kap*k0
check("kappa k0 = 0.44751... < sin K", digits(con(kk), "0.44751") and kk < S[0], con(kk))
check("Proposition 10: 2 K mu = 0.308", 2*K*mu == Q("0.308"))
num = mul(con(k0*(1-gam)/2), PI); t3 = mul(con(kk), inv(g))
check("numerator k0 (pi/2)(1-gamma) = 1.10049...", digits(num, "1.10049"), num)
check("kappa k0 / g = 1.14304...", digits(t3, "1.14304"), t3)
w = mul(num, inv(add(con(1 + 2*K*mu), t3)))
check("w >= 0.44898... > 0.4489", digits(w, "0.44898") and w[0] > Q("0.4489"), w)
r3 = mul(con(2), sqrt_iv(con(3)))
check("Theorem: pi + 0.4489 > 3.59 > 2 sqrt 3", PI[0] + Q("0.4489") > Q("3.59") > r3[1])
check("Corollary: (pi + 0.4489)/2 > 1.795", (PI[0] + Q("0.4489"))/2 > Q("1.795"))
w0 = mul(num, inv(con(1 + 2*K*mu)))
check("Section 11: without short returns 0.841 (rounded)", rounded(w0, "0.841"), w0)
finish()
