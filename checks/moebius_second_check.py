# Second check of all constants of MOEBIUS.md, written by a referee from the text alone (it shares no code with moebius_constants*.py).
# mpmath interval arithmetic for every inequality that is asserted; quadrature and random search as additional tests. Needs mpmath.
from mpmath import iv, mp, mpf, mpi
import mpmath, random, math
mp.dps = 40; iv.dps = 40
def I(a,b=1): return iv.mpf(a)/iv.mpf(b)
def show(name, x): print("%-46s [%s, %s]" % (name, mpmath.nstr(mpf(x.a),14), mpmath.nstr(mpf(x.b),14)))
pi = iv.pi
def section(K, poly, mu, gam, kap, cbar, jmax, lo, hi, tailj, tailbound, final):
    """poly = coefficients [c0,c2,c4..] of k(s)=c0+c2 s^2+c4 s^4"""
    print("==== K =", K, "poly", poly)
    K = I(*K); mu = I(*mu); gam = I(*gam); kap = I(*kap); cbar = I(*cbar)
    c = [I(*x) for x in poly]
    k0 = 2*sum(ci*K**(2*i+1)/(2*i+1) for i,ci in enumerate(c)); show("k0", k0)
    S = iv.sin(K); C = iv.cos(K); show("sin K", S)
    g = C/2 - 1 + iv.sqrt(1 - S*S/4); show("g", g); show("2cosK-1", 2*C-1)
    assert (2*C-1).a > g.b and K.b < (pi/3).a
    kK = sum(ci*K**(2*i) for i,ci in enumerate(c)); show("k(K)", kK); assert kK.a > 0
    # derivatives of k at K : generic polynomial
    co = {2*i: ci for i,ci in enumerate(c)}
    ders = []
    cur = dict(co)
    while cur:
        ders.append(dict(cur))
        cur = {e-1: v*e for e,v in cur.items() if e > 0}
    def ev(d, x): return sum((v*x**e for e,v in d.items()), I(0))
    def kj(j):
        # int_{-K}^{K} k(s) cos(js) ds = 2 [ sum_r k^{(r)}(s) * (r-th iterated antiderivative of cos(js)) (-1)^r ]_0^K
        s, co_ = iv.sin(j*K), iv.cos(j*K)
        tot = I(0)
        for r,d in enumerate(ders):
            # antiderivatives of cos(js): sin/j, -cos/j^2, -sin/j^3, cos/j^4, sin/j^5 ...
            sign = [1,-1,-1,1][r%4]; trigK = s if r%2==0 else co_; trig0 = I(0) if r%2==0 else I(1)
            tot += (-1)**r*sign*(ev(d,K)*trigK - ev(d,I(0))*trig0)/I(j)**(r+1)
        return 2*tot/k0
    f = lambda k: k + gam - cbar*k*k
    mn, mx = 9, -9
    for j in range(1, jmax+1, 2):
        v = kj(j)
        # independent quadrature
        kk = lambda s: sum(mpf(ci.a)*s**(2*i) for i,ci in enumerate(c))
        q = mpmath.quad(lambda s: kk(s)*mp.cos(j*s), mpmath.linspace(-mpf(K.a), mpf(K.a), 2+j))/mpf(k0.a)
        assert abs(q - mpf(v.a)) < mpf(10)**(-12), (j, q, v)
        mg = f(v)
        print("   k_%d = %s   k+gamma-c k^2 = %s" % (j, mpmath.nstr(q,8), mpmath.nstr(mpf(mg.a),8)))
        assert mg.a > 0
        mn = min(mn, mpf(v.a)); mx = max(mx, mpf(v.b))
    print("   min k_j, max k_j (j<=%d): %s %s ; claimed range %s %s" % (jmax, mpmath.nstr(mn,8), mpmath.nstr(mx,8), lo, hi))
    assert mn >= mpf(lo) and mx <= mpf(hi)
    # tail: |k_j| <= 2/k0 * sum |k^{(r)}(K)|/j^{r+1} + contributions at 0 (odd derivatives at 0 vanish)
    for r,d in enumerate(ders):
        if r%2==1: assert ev(d,I(0)).a == 0 == ev(d,I(0)).b
    tail = 2/k0*sum(abs(ev(d,K))/I(tailj)**(r+1) for r,d in enumerate(ders)); show("tail bound j>=%d"%tailj, tail)
    assert tail.b < mpf(tailbound)
    show("f(lo)", f(iv.mpf(lo))); show("f(hi)", f(iv.mpf(hi)))
    assert f(iv.mpf(lo)).a > 0 and f(iv.mpf(hi)).a > 0
    show("kappa-1/2 - 1/(8 cbar)", kap - I(1,2) - 1/(8*cbar))
    show("2 K mu", 2*K*mu)
    kk0 = kap*k0; show("kappa k0", kk0)
    fac = iv.mpf([max(1, mpf((kk0/S).a)), max(1, mpf((kk0/S).b))]); show("max(1,kappa k0/sinK)", fac)
    num = k0*pi/2*(1-gam); show("numerator", num); show("kappa k0/g", kk0/g)
    w = num/(fac + 2*K*mu + kk0/g); show("w", w); show("C=pi+w", pi+w); show("C/2", (pi+w)/2)
    show("no short returns w", num/(fac+2*K*mu))
    assert w.a > mpf(final)
section((3,5), [(1,1),(-5,3)], (3,5), (13,100), (61,100), (25,22), 41, "-0.112", "0.96", 13, "0.092", "0.3938")
section((11,20), [(1,1),(-19,4),(15,2)], (7,25), (13,400), (309,500), (125,118), 61, "-0.0301", "0.968", 31, "0.0249", "0.4489")
print("2 sqrt3 =", 2*mp.sqrt(3), " (pi+0.4489)/2 =", (mp.pi+mpf("0.4489"))/2, " (pi+0.3938)/2 =", (mp.pi+mpf("0.3938"))/2)
# Lemma 7' one variable: exists theta in [0,1] with |lam n_m - theta n_x| <= mu ; interval subdivision of [0,K]
K = I(11,20); mu = I(7,25)
n = 3000; worst = mpf(0); worst1 = mpf(-1)
for i in range(n):
    a = mpf(11)/20*i/n; b = mpf(11)/20*(i+1)/n
    s = iv.mpf([a,b]); lam = 1+mu - I(19,4)*s**2 + I(15,2)*s**4
    # distance from lam*n_m to the segment [0,n_x]
    d1 = (lam*iv.cos(s)-1)**2 + (lam*iv.sin(s))**2     # theta = 1
    d2 = lam*iv.sin(s)                                  # theta = lam cos s, if <= 1
    ok1 = d1.b <= (mu*mu).a; ok2 = (lam*iv.cos(s)).b <= 1 and lam.a > 0 and d2.b <= mu.a
    if a > 0 and not (ok1 or ok2): print("   not certified by interval step:", float(a), float(b), float(d1.b)**.5, float(d2.b))
    if (lam*iv.cos(s)).b <= 1: worst = max(worst, mpf(d2.b))
print("max lam sin s (upper bound) =", mpmath.nstr(worst, 8))
# sharp numerical value of the constant mu needed for the two kernels
def need(kf, K, mu, theta1=False):
    best = 0
    for i in range(0, 20001):
        s = K*i/20000; lam = kf(s)+mu
        th = 1 if theta1 else min(1, max(0, lam*math.cos(s)))
        best = max(best, math.hypot(lam*math.cos(s)-th, lam*math.sin(s)))
    return best
print("Lemma 7 : max |lam n_m - n_x| =", need(lambda s: 1-5/3*s*s, .6, .6, True), "<= 0.6")
print("Lemma 7': max dist =", need(lambda s: 1-4.75*s*s+7.5*s**4, .55, .28), "<= 0.28")
# Lemma 8 by brute force
random.seed(1)
for K in (.6, .55):
    g = .5*math.cos(K)-1+math.sqrt(1-.25*math.sin(K)**2)
    worst8i = -9; worst8ii = 9
    for it in range(200000):
        i = random.randint(0,2); j = random.randint(0,2)
        pick = lambda: random.choice((0, K, K*random.random()))
        A = [pick() for _ in range(i)]; B = [pick() for _ in range(j)]
        N1 = .5*sum(map(math.cos, A+B)); N2 = .5*(sum(map(math.sin, A))-sum(map(math.sin, B)))
        worst8i = max(worst8i, math.hypot(1-N1, N2))
        if i+j: worst8ii = min(worst8ii, N1-1+math.sqrt(1-N2*N2)-g)
    print("Lemma 8, K=%.2f: max|e-N| = %.12f, min (ii) - g = %.3e" % (K, worst8i, worst8ii))
print("ALL ASSERTIONS HOLD")
