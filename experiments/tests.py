"""usage: python3 tests.py NAME   (each run stays below 60 seconds, one thread, little memory)

mobius   random Moebius bands with 3, 5, 7 folds: two perpendicular rods with disjoint images (Lemma 2)
anneal   direct attack on part (a): shortest folded Moebius band with / without a layer order
prop4    random ribbons with random layer orders: a direction without four alternating rods => unknot
knots    short knotted annuli (trefoil, figure-eight): 360 directions, and the inequalities (5), (6)
lattice  special positions (square and triangular lattice): (A), (B), knot type, Lemma 2, Proposition 4, controls
latknot  knotted ribbons in special positions
stacks   k rounds over an equilateral triangle: the short knotted ribbons of the literature
types    generic ribbons: the lift, its knot type; an explicit ribbon with a strip edge on a fold line
explicit  a trefoil Moebius band (ell=5.2013) and a figure-eight annulus (ell=6.9351) with written-out layer order
triangles  the lift when faces may be triangles (outside the class of the theorem)
numbers  A* exactly; Lemma 3 with c<0; the steps of the estimate (6)
lift     the same claims for the rods of the real lift (eta, delta > 0); the inequalities of Lemma 3
"""
import math
import random
import sys
import time
from math import pi, sqrt, cos, sin
from ribbon import Ribbon, Bad, knot_flat, knot_space, hypot

S3 = sqrt(3)
ASTAR = 2.05975


def tryrib(V, minside=1e-7):
    try:
        return Ribbon(V, minside)
    except (Bad, ZeroDivisionError):
        return None


def tryorders(R, limit, rng, prefer=None):
    try:
        return R.orders(limit, rng, prefer)
    except KeyError:            # an overlap of area < 1e-9: skip this ribbon
        return None


def randpoly(n, s, rng):
    return [(rng.gauss(0, s), rng.gauss(0, s)) for _ in range(n)]


def mobius(budget=50):
    rng = random.Random(11)
    print('n  with order  viol  min sep(with)  | no order  sep<0  min sep(without)')
    for n, share in ((3, 0.3), (5, 0.35), (7, 0.35)):
        t0 = time.time()
        yes = no = viol = cross = 0
        ms, mn, lmin = 9, 9, 9
        while time.time() - t0 < share * budget:
            if rng.random() < 0.6 and n > 3:
                # a triangle with extra zigzags, so that short ribbons occur
                L = rng.uniform(0.58, 1.1)
                T = [(L * cos(2 * pi * k / 3) / S3, L * sin(2 * pi * k / 3) / S3) for k in range(3)]
                V = T[:]
                while len(V) < n:
                    k = rng.randrange(len(V))
                    a, b = V[k - 1], V[k]
                    s, t = rng.random(), rng.random()
                    A = (a[0] + s * (b[0] - a[0]), a[1] + s * (b[1] - a[1]))
                    B = (a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1]))
                    V[k:k] = [A, B]
                q = rng.choice((0.02, 0.08, 0.2))
                V = [(x + rng.gauss(0, q), y + rng.gauss(0, q)) for x, y in V]
            else:
                V = randpoly(n, rng.choice((0.4, 0.7, 1.2)), rng)
            R = tryrib(V)
            if R is None:
                continue
            es = tryorders(R, 1, rng)
            if es is None:
                continue
            (sep, w), W = R.best_perpendicular(8)
            if sep <= 1e-9 and es:
                (sep, w), W = R.best_perpendicular(400)
            if es:
                yes += 1
                ms = min(ms, sep)
                lmin = min(lmin, R.ell)
                if sep <= 0:
                    viol += 1
                    print('  VIOLATION?', n, R.ell, sep, W, V)
            else:
                no += 1
                mn = min(mn, sep)
                cross += sep < 0
        print(f'{n}  {yes:9d} {viol:6d} {ms:12.5f}    | {no:7d} {cross:6d} {mn:10.4f}   shortest with order {lmin:.4f}')


def anneal(budget=52):
    rng = random.Random(5)
    print('target: a layer order must imply ell >= sqrt(3) = %.6f' % S3)
    runs = [(3, True), (5, True), (7, True), (5, False), (7, False)]
    for n, need in runs:
        t0 = time.time()
        best = (9e9, None)
        while time.time() - t0 < budget / len(runs):
            # start: random valid ribbon
            while True:
                R = tryrib(randpoly(n, rng.choice((0.5, 0.8, 1.2)), rng), 1e-5)
                if R and (not need or tryorders(R, 1, rng)):
                    break
                if time.time() - t0 > budget / len(runs):
                    break
            if R is None:
                break
            T, step, stall = 0.05, 0.1, 0
            for it in range(100000):
                if time.time() - t0 > budget / len(runs) or stall > 400:
                    break
                V = R.V[:]
                r = rng.random()
                if r < 0.15:
                    s = 1 - step * rng.random() * 0.3
                    V = [(s * x, s * y) for x, y in V]
                else:
                    for k in range(n):
                        if r > 0.6 or k == int(rng.random() * n):
                            V[k] = (V[k][0] + rng.gauss(0, step), V[k][1] + rng.gauss(0, step))
                Q = tryrib(V, 1e-5)
                if Q and Q.ell < R.ell + T * rng.expovariate(1) and (not need or tryorders(Q, 1, rng)):
                    if Q.ell < R.ell - 1e-6:
                        stall = 0
                    R = Q
                    step = min(0.2, step * 1.3)
                    if R.ell < best[0]:
                        best = (R.ell, R.V)
                else:
                    stall += 1
                    step = max(1e-5, step * 0.93)
                T *= 0.995
        R = Ribbon(best[1])
        (sep, w), W = R.best_perpendicular(60)
        print(f'n={n} order {"required" if need else "ignored "}: shortest ell {best[0]:.5f}  W={W}  '
              f'best separation {sep:.5f}  orders {len(tryorders(R, 1000, rng) or [])}')


def prop4(budget=50):
    rng = random.Random(3)
    t0 = time.time()
    stat = {}
    mk, viol, fails = 9, 0, 0
    tot = 0
    while time.time() - t0 < budget:
        n = rng.choice((5, 6, 6, 7, 8, 8, 9, 10))
        R = tryrib(randpoly(n, rng.choice((0.8, 1.2, 2.0, 4.0)), rng))
        if R is None:
            continue
        es = tryorders(R, 6, rng)
        if not es:
            continue
        o = rng.random() * pi
        g = min(R.gap((cos(o + k * pi / 60), sin(o + k * pi / 60))) for k in range(60))
        for e in es:
            k = knot_flat(R, e)
            if k is None:
                continue
            tot += 1
            stat[k] = stat.get(k, 0) + 1
            if g <= 0:
                fails += 1
            if k != (1, 1):
                mk = min(mk, g)
                if g <= 0:
                    viol += 1
                    print('  VIOLATION?', k, g, R.V)
    print('ribbon + order pairs:', tot, ' invariants (|D(-1)|, |D(5)|):',
          dict(sorted(stat.items(), key=lambda x: -x[1])[:9]))
    print('pairs with a direction without four alternating rods:', fails, ' knotted among them:', viol)
    print('smallest gap (over directions) of a knotted pair: %.4f' % mk)


def shorten(R, e, kind, rng, until, zero_turn):
    """make a knotted ribbon short, keeping the invariants `kind`"""
    n, T, step = R.n, 0.1, 0.1
    best = (R, e)
    while time.time() < until:
        V = R.V[:]
        r = rng.random()
        if r < 0.2:
            s = 1 - step * rng.random() * 0.3
            V = [(s * x, s * y) for x, y in V]
        else:
            j = int(rng.random() * n)
            for k in range(n):
                if r > 0.7 or k == j:
                    V[k] = (V[k][0] + rng.gauss(0, step), V[k][1] + rng.gauss(0, step))
        Q = tryrib(V, 1e-4)
        ok = False
        if Q and Q.ell < R.ell + T * rng.expovariate(1) and (not zero_turn or Q.turning()[1] == 0):
            for f in tryorders(Q, 3, rng, e) or []:
                if knot_flat(Q, f) == kind:
                    R, e, ok = Q, f, True
                    if R.ell < best[0].ell:
                        best = (R, e)
                    break
        step = min(0.5, step * 1.25) if ok else max(1e-4, step * 0.95)
        T *= 0.999
    return best


def knots(budget=54):
    rng = random.Random(8)
    names = {(3, 21): 'trefoil', (5, 11): 'figure-eight'}
    jobs = [((3, 21), 6, False), ((3, 21), 8, True), ((5, 11), 8, False), ((5, 11), 8, True), ((3, 21), 5, False)]
    for kind, n, zero in jobs:
        t0 = time.time()
        share = budget / len(jobs)
        found = None
        while time.time() - t0 < 0.6 * share and not found:
            R = tryrib(randpoly(n, 2.5, rng))
            if R is None or (zero and R.turning()[1] != 0):
                continue
            for e in tryorders(R, 12, rng) or []:
                if knot_flat(R, e) == kind:
                    found = (R, e)
                    break
        if not found:
            print(names[kind], n, 'not found')
            continue
        R, e = shorten(*found, kind, rng, t0 + share, zero)
        beta, W = R.turning()
        g = [R.gap((cos(k * pi / 180), sin(k * pi / 180))) for k in range(360)]
        bad = R.check_lift(e, 0.02, 1e-5)
        k3 = knot_space(R.core3d(e, 1e-4), rng)
        # W != 0: beta is not periodic; the range over one period is then only listed
        A = max(beta) - min(beta)
        line = (f'{names[kind]:12s} n={n} ({"annulus" if n % 2 == 0 else "Moebius"}) ell={R.ell:.4f} W={W} '
                f'directions without four alternating rods: {sum(x <= 0 for x in g)}/360, min gap {min(g):.2e}; '
                f'lift check {bad}, knot of the lifted core {k3}')
        if W == 0:
            k = max(0.0, cos(A / 2)) if A < pi else 0.0
            line += (f'; A={A:.4f}: 2ell={2 * R.ell:.3f} > 8cos(A/2)={8 * k:.3f} {2 * R.ell > 8 * k}, '
                     f'>= 2A={2 * A:.3f} {2 * R.ell >= 2 * A}')
        else:
            line += f'; |W| pi = {abs(W) * pi:.3f} <= 2 ell = {2 * R.ell:.3f}: {abs(W) * pi <= 2 * R.ell}'
        print(line)
        print('     V =', [(round(x, 4), round(y, 4)) for x, y in R.V])


def walk(n, tri, rng, big=0):
    """closed lattice polygon: 90 and 180 degree turns, or 60, 120 and 180 degree turns"""
    if tri:
        e, unit, turns, K = ((1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1)), 1 / (2 * S3), (2, -2, 2, -2, 1, -1, 3), 8
    else:
        e, unit, turns, K = ((1, 0), (0, 1), (-1, 0), (0, -1)), 0.5, (1, -1, 1, -1, 2), 7
    m = len(e)
    for _ in range(2000):        # (three axis-parallel edges never close)
        a = [0]
        for _ in range(n - 1):
            a.append((a[-1] + rng.choice(turns)) % m)
        if a[-1] == a[0]:
            continue
        i, j = rng.sample(range(n), 2)
        det = e[a[i]][0] * e[a[j]][1] - e[a[i]][1] * e[a[j]][0]
        if det == 0:
            continue
        l = [rng.randint(1, K + big) for _ in range(n)]
        X = -sum(l[k] * e[a[k]][0] for k in range(n) if k != i and k != j)
        Y = -sum(l[k] * e[a[k]][1] for k in range(n) if k != i and k != j)
        l[i] = (X * e[a[j]][1] - Y * e[a[j]][0]) * det
        l[j] = (e[a[i]][0] * Y - e[a[i]][1] * X) * det
        if not (0 < l[i] <= 10 + big and 0 < l[j] <= 10 + big):
            continue
        V, x, y = [], 0, 0
        for k in range(n):
            V.append((unit * (x + 0.5 * y), unit * y * S3 / 2) if tri else (unit * x, unit * y))
            x, y = x + l[k] * e[a[k]][0], y + l[k] * e[a[k]][1]
        return V
    return None


def lattice(budget=56):
    rng = random.Random(int(sys.argv[2]) if len(sys.argv) > 2 else 21)
    tot = {'ribbons': 0, 'with order': 0, 'orders': 0, 'collinear folds': 0, 'opposite sides': 0, 'face touches fold': 0,
           'nested depth 2': 0, 'nested depth >=3': 0, 'knot types computed': 0}
    viol = {'tau': 0, 'A': 0, 'B': 0, 'type depends on choices': 0, 'Lemma 2': 0, 'Prop 4': 0, 'height (2)': 0}
    ctrl = {'without L2': [0, 0], 'without L3': [0, 0], 'equal delta_i, nested': [0, 0], 'eta=0': [0, 0]}
    kn, minsep, mingap, short, nofour = {}, 9, 9, {}, 0
    t0 = time.time()
    while time.time() - t0 < budget:
        n = rng.choice((3, 4, 5, 5, 6, 6, 7, 7, 8, 8, 9, 10))
        V = walk(n, n == 3 or rng.random() < 0.5, rng)
        R = V and tryrib(V)
        if R is None:
            continue
        tot['ribbons'] += 1
        es = tryorders(R, 3, rng)
        special = R.count['L3'] or R.count['opposite'] or R.count['touch']
        if rng.random() < 0.3 and special:
            for name, drop in (('without L2', ('L2',)), ('without L3', ('L3',))):
                if R.count[name[-2:]]:
                    for e in R.orders(1, rng, None, drop):
                        ctrl[name][0] += 1
                        ctrl[name][1] += any(R.check_lift(e, 0.05, 1e-4, 15).values())
            for e in es[:1]:
                ctrl['eta=0'][0] += 1
                ctrl['eta=0'][1] += any(R.check_lift(e, 0.0, 1e-4, 15)[k] for k in 'AB')
        if not es:
            continue
        tot['with order'] += 1
        tot['collinear folds'] += R.count['L3'] > 0
        tot['opposite sides'] += R.count['opposite'] > 0
        tot['face touches fold'] += R.count['touch'] > 0
        g = None
        if n % 2:
            (sep, _), W = R.best_perpendicular(12)
            minsep = min(minsep, sep)
            if sep < -1e-9:
                viol['Lemma 2'] += 1
                print('  Lemma 2 violated?', sep, V)
        for e in es:
            tot['orders'] += 1
            c = max(R.nesting(e))
            tot['nested depth 2'] += c == 2
            tot['nested depth >=3'] += c > 2
            w = [rng.uniform(0.2, 5) for _ in range(n)]
            if special or rng.random() < 0.1:
                for eta, delta, ww in ((0.1, 1e-3, None), (0.02, 1e-4, w)):
                    b = R.check_lift(e, eta, delta, 15, ww)
                    for key in b:
                        if b[key]:
                            viol[key] += 1
                            print('  lift violated?', b, eta, delta, V)
                if c > 1:
                    ctrl['equal delta_i, nested'][0] += 1
                    ctrl['equal delta_i, nested'][1] += any(R.check_lift(e, 0.05, 1e-4, 15, None, True).values())
            for _ in range(5):
                i = rng.randrange(n)
                p = R.pt(i, rng.random(), rng.uniform(-0.5, 0.5))
                H = sorted((R.z(e, f, p), f) for f in range(n) if R.dist(f, p) > 1e-6)
                if any(e[H[q + 1][1]][H[q][1]] != 1 for q in range(len(H) - 1)):
                    viol['height (2)'] += 1
            if n >= 5 and special:
                if g is None:
                    g = min(R.gap((cos(k * pi / 36), sin(k * pi / 36))) for k in range(72))
                k1 = knot_space(R.core3d(e, 1e-3), rng)
                tot['knot types computed'] += 1
                kn[k1] = kn.get(k1, 0) + 1
                nofour += g <= 1e-9
                if k1 != (1, 1) or rng.random() < 0.05:
                    k2 = knot_space(R.core3d(e, 2e-4, w), rng)
                    if k1 != k2:
                        viol['type depends on choices'] += 1
                        print('  type differs', k1, k2, V)
                if k1 != (1, 1):
                    mingap = min(mingap, g)
                    key = (k1, 'annulus' if n % 2 == 0 else 'Moebius')
                    short[key] = min(short.get(key, 9e9), R.ell)
                    if g < -1e-9:
                        viol['Prop 4'] += 1
                        print('  Proposition 4 violated?', k1, g, V)
    print('counts', tot)
    print('violations', viol)
    print('controls [tested, lift broken]', ctrl)
    print('invariants', dict(sorted(kn.items(), key=lambda x: -x[1])[:8]), ' with a direction without four alternating rods:', nofour)
    print('Moebius bands with an order: smallest separation %.5f;  knotted: smallest gap %.5f' % (minsep, mingap))
    print('shortest knotted examples', {k: round(v, 3) for k, v in short.items()})


def lift(budget=52):
    """rods of the real lift (eta, delta > 0), and the two inequalities in the proof of Lemma 3"""
    rng = random.Random(77)
    t0 = time.time()
    cnt = {3: 0, 5: 0, 7: 0}
    ms, bad, neg, sl1, sl2, near = 9, 0, 0, 9, 9, 0
    while time.time() - t0 < 0.55 * budget:
        n = rng.choice((3, 5, 5, 7))
        L = rng.choice((0.578, 0.58, 0.6, 0.65, 0.8)) * rng.uniform(1, 1.03)
        V = [(L * cos(2 * pi * k / 3) / S3, L * sin(2 * pi * k / 3) / S3) for k in range(3)]
        while len(V) < n:            # insert a small pleat into an edge
            k = rng.randrange(len(V))
            a, b = V[k - 1], V[k]
            l = hypot(b[0] - a[0], b[1] - a[1])
            s = rng.random() * l
            q = rng.choice((0.01, 0.05, 0.3))
            t = s - q * rng.random()
            V[k:k] = [(a[0] + s / l * (b[0] - a[0]), a[1] + s / l * (b[1] - a[1])),
                      (a[0] + t / l * (b[0] - a[0]), a[1] + t / l * (b[1] - a[1]))]
        q = rng.choice((0.0005, 0.003, 0.02, 0.1))
        R = tryrib([(x + rng.gauss(0, q), y + rng.gauss(0, q)) for x, y in V], 1e-3)
        es = R and tryorders(R, 1, rng)
        if not es:
            continue
        cnt[n] += 1
        near += R.ell < 1.85
        eta = 0.005
        D = [1e-4 * c for c in R.nesting(es[0])]
        P = R.rods_lift(eta, D)
        (sep, w), W = R.best_perpendicular(8, R=P)
        if sep <= 0:
            (sep, w), W = R.best_perpendicular(300, R=P)
        ms = min(ms, sep)
        if sep <= 0 or R.ell < S3:
            bad += 1
            print('  VIOLATION?', n, R.ell, sep, V)
        # Lemma 3 on the strip itself (eta = delta = 0)
        (sep, (i, l, j, m)), W = R.best_perpendicular(12)
        if sep <= 0:
            continue
        S = [sum(R.L[:k]) for k in range(n + 1)]
        rods = []
        for f, lam in ((i, l), (j, m)):
            g, s = f % n, -1 if f >= n else 1
            sg = [S[g] + (R.ell if f >= n else 0) + (1 - lam) * t * R.ks[g] + lam * (R.L[g] + t * R.ke[g]) for t in (-.5 * s, .5 * s)]
            rods.append((sg, [R.pt(g, lam, -.5 * s), R.pt(g, lam, .5 * s)]))
        T, B = rods
        for _ in range(2):
            (sT, T2), (sB, B2) = T, B
            c = sT[1] - sT[0]
            r = (T2[1][0] - T2[0][0], T2[1][1] - T2[0][1])
            lt = hypot(*r)
            dist = [(r[0] * (x[1] - T2[0][1]) - r[1] * (x[0] - T2[0][0])) / lt for x in B2]
            if dist[0] * dist[1] > 0:
                break
            # the crossing point lies in B': exchange the names; the next copy of T is upside down
            T, B = B, ([sT[1] + R.ell, sT[0] + R.ell], [T2[1], T2[0]])
        k = 0 if abs(dist[0]) > abs(dist[1]) else 1
        h, cc = abs(dist[k]), c if k == 0 else -c
        neg += cc < 0
        # the end of B must lie on the side that it is claimed to lie on
        lo, hi = (sT[0], sT[1] + R.ell) if k == 0 else (sT[1], sT[0] + R.ell)
        if not (lo - 1e-9 <= sB[k] <= hi + 1e-9) or abs(lt - sqrt(1 + c * c)) > 1e-9 or h < 1:
            print('  geometry of Lemma 3?', sB, lo, hi, lt, c, h)
        sl1 = min(sl1, R.ell - cc - lt)
        sl2 = min(sl2, R.ell + cc - sqrt(lt * lt + 4 * h * h))
    print('Moebius bands with order', cnt, 'of them with ell < 1.85:', near, ' violations', bad, ' smallest separation of two perpendicular rods of the real lift %.6f' % ms)
    print('Lemma 3: smallest slack of (ell-c >= |T|) %.6f, of (ell+c >= sqrt(|T|^2+4h^2)) %.6f, cases with c<0: %d' % (sl1, sl2, neg))
    num, mg = {}, {}
    while time.time() - t0 < budget:
        n = rng.choice((5, 6, 7, 8, 8, 9))
        R = tryrib(randpoly(n, rng.choice((1.0, 1.5, 2.5)), rng), 1e-3)
        for e in (R and tryorders(R, 3, rng)) or []:
            k = knot_flat(R, e)
            if k and k != (1, 1):
                P = R.rods_lift(0.01, [1e-4 * c for c in R.nesting(e)])
                g = min(R.gap((cos(a * pi / 180), sin(a * pi / 180)), R=P) for a in range(360))
                num[k] = num.get(k, 0) + 1
                mg[k] = min(mg.get(k, 9), g)
                if g <= 0:
                    print('  VIOLATION of Proposition 4?', k, g, R.V)
                break
    print('knotted ribbons, 360 directions, rods of the real lift:', num)
    print('smallest gap', {k: round(v, 4) for k, v in mg.items()})


def latknot(budget=55):
    """knotted ribbons in special positions (collinear folds, overlapping edges): Proposition 4, bounds, Lemma 2"""
    rng = random.Random(int(sys.argv[2]) if len(sys.argv) > 2 else 4)
    t0 = time.time()
    kn, short, irregular, viol, mingap, looked, liftbad, seps = {}, {}, 0, 0, 9, 0, 0, 9
    while time.time() - t0 < budget:
        n = rng.choice((6, 7, 8, 8, 9, 10))
        V = walk(n, rng.random() < 0.6, rng, rng.choice((0, 4, 8)))
        R = V and tryrib(V)
        if R is None:
            continue
        g = min(R.gap((cos(k * pi / 12), sin(k * pi / 12))) for k in range(12))
        if g <= 1e-9:
            continue
        es = tryorders(R, 12, rng)
        if not (R.count['L3'] or R.count['touch'] or R.count['opposite']):
            continue
        for e in es or []:
            looked += 1
            k = knot_space(R.core3d(e, 1e-3), rng)
            if k == (1, 1):
                continue
            k2 = knot_space(R.core3d(e, 3e-4, [rng.uniform(0.3, 3) for _ in range(n)]), rng)
            g = min(R.gap((cos(a * pi / 180), sin(a * pi / 180))) for a in range(360))
            P = R.rods_lift(0.02, [1e-4 * c for c in R.nesting(e)])
            g2 = min(R.gap((cos(a * pi / 72), sin(a * pi / 72)), R=P) for a in range(72))
            liftbad += any(R.check_lift(e, 0.05, 1e-4, 21).values())
            name = k + ('annulus' if n % 2 == 0 else 'Moebius',)
            kn[name] = kn.get(name, 0) + 1
            irregular += knot_flat(R, e) is None
            mingap = min(mingap, g2)
            if n % 2:
                seps = min(seps, R.best_perpendicular(12, R=P)[0][0])
            if R.ell < short.get(name, (9e9,))[0]:
                short[name] = (round(R.ell, 4), round(g, 4), [(round(x, 3), round(y, 3)) for x, y in V])
            if k != k2 or g < -1e-9 or g2 <= 0:
                viol += 1
                print('  VIOLATION?', k, k2, g, g2, V)
            break
    print('orders looked at', looked, ' knotted:', kn, ' with irregular diagram:', irregular)
    print('violations', viol, ' lift broken', liftbad, ' smallest gap with rods of the real lift %.4f' % mingap,
          ' smallest separation (Moebius) %.4f' % seps)
    for k, v in short.items():
        print('  shortest', k, 'ell =', v[0], 'gap', v[1], 'V =', v[2])


def numbers(budget=50):
    """A* in exact arithmetic; Lemma 3 with c<0; every step of the estimate (6) on knotted annuli with W=0"""
    from fractions import Fraction as F

    def cosb(x, terms):          # partial sums of the alternating series: bounds for 0 < x < 1.1
        s, a = F(0), F(1)
        for k in range(terms):
            s += a
            a *= -x * x / ((2 * k + 1) * (2 * k + 2))
        return s
    for A in (F(20597, 10000), F(20598, 10000)):
        x = A / 2
        lo, hi = 4 * cosb(x, 10) - A, 4 * cosb(x, 11) - A
        print('A = %s: 4cos(A/2)-A in [%.3e, %.3e]' % (A, float(min(lo, hi)), float(max(lo, hi))))
    f = lambda c: max(c + sqrt(1 + c * c), sqrt(5 + c * c) - c)
    print('Lemma 3: min over c of max(c+sqrt(1+c^2), sqrt(5+c^2)-c) = %.6f' % min(f(k / 1e5) for k in range(-200000, 200001)))
    # long Moebius bands, so that c<0 (the far end of B on the short side) occurs
    rng = random.Random(5)
    t0, neg, tot, bad, s1, s2 = time.time(), 0, 0, 0, 9, 9
    while time.time() - t0 < 0.3 * budget:
        n = rng.choice((3, 5, 7))
        R = tryrib(randpoly(n, rng.choice((0.8, 1.5, 3)), rng))
        if R is None:
            continue
        S = [sum(R.L[:k]) for k in range(n + 1)]
        for _ in range(20):      # any two rods with disjoint perpendicular images: take the best one from random starts
            (sep, (i, l, j, m)), W = R.best_perpendicular(rng.randrange(2, 9))
            break
        if sep <= 0:
            continue
        for swap in (0, 1):      # both roles, whenever the crossing point is outside of B'
            rods = []
            for fc, lam in ((i, l), (j, m)):
                g, s = fc % n, -1 if fc >= n else 1
                sg = [S[g] + (R.ell if fc >= n else 0) + (1 - lam) * q * R.ks[g] + lam * (R.L[g] + q * R.ke[g]) for q in (-.5 * s, .5 * s)]
                rods.append((sg, [R.pt(g, lam, -.5 * s), R.pt(g, lam, .5 * s)]))
            T, B = rods
            if swap:
                T, B = B, ([T[0][1] + R.ell, T[0][0] + R.ell], [T[1][1], T[1][0]])
            (sT, T2), (sB, B2) = T, B
            c = sT[1] - sT[0]
            r = (T2[1][0] - T2[0][0], T2[1][1] - T2[0][1])
            lt = hypot(*r)
            dist = [(r[0] * (x[1] - T2[0][1]) - r[1] * (x[0] - T2[0][0])) / lt for x in B2]
            if dist[0] * dist[1] <= 0:
                continue
            k = 0 if abs(dist[0]) > abs(dist[1]) else 1
            h, cc = abs(dist[k]), c if k == 0 else -c
            lo, hi = (sT[0], sT[1] + R.ell) if k == 0 else (sT[1], sT[0] + R.ell)
            tot += 1
            neg += cc < 0
            s1, s2 = min(s1, R.ell - cc - lt), min(s2, R.ell + cc - sqrt(lt * lt + 4 * h * h))
            bad += not (lo - 1e-9 <= sB[k] <= hi + 1e-9) or h < 1 or R.ell - cc < lt - 1e-9 or R.ell + cc < sqrt(lt * lt + 4 * h * h) - 1e-9
    print('Lemma 3 on longer bands: %d pairs, c<0 in %d, violations %d, slacks %.4f %.4f' % (tot, neg, bad, s1, s2))
    cnt, bad, r6, r5, rr = 0, 0, 9e9, 9e9, 9e9
    while time.time() - t0 < budget:
        n = rng.choice((6, 8, 8, 10))
        R = tryrib(randpoly(n, rng.choice((0.8, 1.2, 2)), rng))
        if R is None:
            continue
        beta, W = R.turning()
        A = max(beta) - min(beta)
        if W != 0:
            continue
        for e in tryorders(R, 8, rng) or []:
            k = knot_flat(R, e)
            if k and k != (1, 1):
                cnt += 1
                r5 = min(r5, 2 * R.ell - 2 * A)
                if A < pi:
                    b0 = (max(beta) + min(beta)) / 2
                    v, kk = (cos(b0), sin(b0)), cos(A / 2)
                    Q = R.rods()
                    dmin = min(v[0] * (q[0] - p[0]) + v[1] * (q[1] - p[1]) for p0, p1, q0, q1 in Q for p, q in ((p0, q0), (p1, q1)))
                    if abs(dmin) < kk - 1e-9 or R.gap(v) <= 0:
                        bad += 1
                        print('  VIOLATION?', dmin, kk, R.gap(v), R.V)
                    # movement of the heights of p and q in the direction v: must exceed 8k
                    mv = sum(abs(v[0] * (p1[0] - p0[0]) + v[1] * (p1[1] - p0[1])) + abs(v[0] * (q1[0] - q0[0]) + v[1] * (q1[1] - q0[1])) for p0, p1, q0, q1 in Q)
                    r6 = min(r6, 2 * R.ell - 8 * kk)
                    rr = min(rr, mv - 8 * kk)
                    bad += mv <= 8 * kk
                bad += 2 * R.ell < 2 * A
                break
    print('knotted annuli with W=0: %d, violations %d; min of 2ell-2A %.3f, of 2ell-8cos(A/2) %.3f, of (movement in direction v) - 8cos(A/2) %.3f' % (cnt, bad, r5, r6, rr))


def stacks(budget=56):
    """k rounds over an equilateral triangle (n = 3k faces): many folds on each of three lines, irregular diagrams.
    side > 1/sqrt(3): faces are trapezoids, this is in the class of the theorem; side = 1/sqrt(3): triangles, the limit"""
    rng = random.Random(int(sys.argv[2]) if len(sys.argv) > 2 else 6)
    cases = [(2, 1 / S3 * 1.001), (3, 1 / S3 * 1.001), (3, 1 / S3), (4, 1 / S3 * 1.001), (4, 1 / S3)]
    for k, L in cases:
        t0 = time.time()
        T = [(L * cos(2 * pi * q / 3) / S3, L * sin(2 * pi * q / 3) / S3) for q in range(3)]
        R = Ribbon(T * k, -1e-9 if L == 1 / S3 else 1e-7)
        kn, lifts, bad, depth, n, first = {}, 0, 0, 0, R.n, {}
        eta, delta = 0.05, 1e-4
        gs = [R.gap((cos(a * pi / 180), sin(a * pi / 180))) for a in range(360)]
        gl = 9
        seen = set()
        while time.time() - t0 < budget / len(cases):
            es = tryorders(R, 1, rng)
            if not es:
                print('no order')
                break
            e = es[0]
            order = tuple(sorted(range(n), key=lambda f: -sum(e[f])))
            if order in seen:
                if len(seen) > 100 and k == 2:
                    break
                continue
            seen.add(order)
            c = R.nesting(e)
            depth = max(depth, max(c))
            if len(seen) <= 40:
                bad += any(R.check_lift(e, eta, delta, 21).values())
                lifts += 1
            K = knot_space(R.core3d(e, 1e-3), rng)
            kn[K] = kn.get(K, 0) + 1
            if K != (1, 1):
                first.setdefault(K, order)
                if kn[K] <= 6:
                    if K != knot_space(R.core3d(e, 2e-4, [rng.uniform(0.3, 3) for _ in range(n)]), rng):
                        print('  type depends on the choices?', K, order)
                    P = R.rods_lift(eta, [delta * x for x in c])
                    g = min(R.gap((cos(a * pi / 180), sin(a * pi / 180)), R=P) for a in range(360))
                    gl = min(gl, g)
                    if g <= 0:
                        print('  VIOLATION of Proposition 4?', K, order, g)
                    if n % 2 and R.best_perpendicular(12, R=P)[0][0] <= 0:
                        print('  VIOLATION of Lemma 2?', order)
        beta, W = R.turning()
        print(f'{k} rounds, n={n} ({"annulus" if n % 2 == 0 else "Moebius"}), {R.triangles} triangular faces, ell={R.ell:.4f}, W={W}: '
              f'{len(seen)} orders, nesting depth {depth}, lifts checked {lifts} broken {bad}')
        print('    invariants', dict(sorted(kn.items(), key=lambda x: -x[1])), ' smallest gap on S itself %.2e' % min(gs),
              ' of the knotted lifts (eta=%.2f) %s' % (eta, '%.4f' % gl if gl < 9 else '-'))
        for K, o in list(first.items())[:3]:
            print('    order (top to bottom) with invariants', K, o)


def types(budget=52):
    """generic ribbons: (A), (B), and the type of the lifted core against the plane diagram; the explicit example"""
    # face 4 has its strip edge exactly on the fold line of fold 2, on the same side, and lies between the faces 1 and 2
    V = [(0, 0), (S3 / 2, 0), (S3 / 12, -1.25), (11 * S3 / 12, -1.25), (2 / S3, -2)]
    R, rng = Ribbon(V), random.Random(2)
    n1 = [(V[k][0] - V[2][0]) * R.nu[2][0] + (V[k][1] - V[2][1]) * R.nu[2][1] for k in (4, 0)]
    for e in tryorders(R, 50, rng):
        if e[4][1] * e[4][2] < 0:
            print('example, ell=%.4f: core of face 4 at the distances %.4f, %.4f from the line of fold 2; order on (0,1,2,3,4):' % (R.ell, *n1),
                  sorted(range(5), key=lambda f: -sum(e[f])), 'from top to bottom;  lift broken on S (eta=0):', R.check_lift(e, 0.0, 1e-4), ' on S\' (eta=0.02):', R.check_lift(e, 0.02, 1e-4))
            break
    t0, cnt, bad, late, same, diff, knotted, eq3 = time.time(), 0, 0, 0, 0, 0, 0, 0
    while time.time() - t0 < budget:
        n = rng.choice((3, 4, 5, 6, 7, 8, 9))
        R = tryrib(randpoly(n, rng.choice((0.5, 1.0, 2.0)), rng), 1e-3)
        if R:                    # inequality (3), and W odd exactly for Moebius bands, on the real lift
            P = R.rods_lift(0.05, [1e-4 * rng.choice((1, 2, 3)) for _ in range(n)])
            mv = sum(hypot(p1[0] - p0[0], p1[1] - p0[1]) + hypot(q1[0] - q0[0], q1[1] - q0[1]) for p0, p1, q0, q1 in P)
            rod = min(hypot(q0[0] - p0[0], q0[1] - p0[1]) for p0, p1, q0, q1 in P)
            eq3 += mv > 2 * R.ell + 1e-9 or rod < 0.9 - 1e-9 or (R.turning(R=P)[1] - n) % 2 != 0
        for e in (R and tryorders(R, 2, rng)) or []:
            cnt += 1
            for delta in (1e-4, 1e-6, 1e-8):
                b = R.check_lift(e, 0.05, delta, 11)
                if not any(b.values()):
                    break
                late += 1
            else:
                bad += 1
                print('  lift broken?', b, R.V)
            if n >= 5:
                k = knot_flat(R, e)
                if k and (k != (1, 1) or rng.random() < 0.1):
                    q = knot_space(R.core3d(e, 1e-5), rng)
                    same += q == k
                    knotted += k != (1, 1)
                    if q != k:
                        diff += 1
                        print('  type of the lift differs?', k, q, R.V)
    print('generic ribbon + order pairs %d: lift broken %d (delta had to be made smaller %d times); '
          'type of the lifted core equals the type of the diagram %d, differs %d (knotted %d); inequality (3) or parity of W wrong %d'
          % (cnt, bad, late, same, diff, knotted, eq3))


def triangles(budget=50):
    """triangular lattice, folds may meet at a point of the edge (faces may be triangles): not in the class, a test of the extension"""
    rng = random.Random(31)
    t0, cnt, faces, bad, orders, viol, seps = time.time(), 0, 0, 0, 0, 0, 9
    while time.time() - t0 < budget:
        n = rng.choice((3, 4, 5, 6, 7, 8, 9))
        V = walk(n, True, rng)
        R = V and tryrib(V, -1e-9)
        if R is None or R.triangles == 0:
            continue
        cnt += 1
        faces += R.triangles
        for e in tryorders(R, 2, rng) or []:
            orders += 1
            bad += any(R.check_lift(e, 0.05, 1e-4, 15).values())
            P = R.rods_lift(0.05, [1e-4 * c for c in R.nesting(e)])
            if n % 2:
                s = R.best_perpendicular(12, R=P)[0][0]
                seps = min(seps, s)
                viol += s <= 0 or R.ell < S3 - 1e-9
            elif min(R.gap((cos(k * pi / 36), sin(k * pi / 36)), R=P) for k in range(36)) <= 0:
                viol += knot_space(R.core3d(e, 1e-3), rng) != (1, 1)
    print('ribbons with triangular faces %d (%d such faces), orders %d: lift broken %d, claims violated %d, smallest separation %.4f' % (cnt, faces, orders, bad, viol, seps))


def explicit(budget=50):
    """two explicit short knotted ribbons in the class: triangle side 1.001/sqrt(3), faces 0..n-1 ordered from top to bottom"""
    rng = random.Random(1)
    L = 1.001 / S3
    T = [(L * cos(2 * pi * q / 3) / S3, L * sin(2 * pi * q / 3) / S3) for q in range(3)]
    for name, kind, order in (('trefoil', (3, 21), (5, 0, 4, 8, 3, 7, 2, 6, 1)),
                              ('figure-eight', (5, 11), (6, 1, 9, 2, 10, 3, 8, 5, 4, 0, 7, 11))):
        n = len(order)
        R = Ribbon(T * (n // 3))
        cl = R.rules()
        pos = {f: k for k, f in enumerate(order)}
        val = {v: 1 if pos[f] < pos[g] else -1 for (f, g), v in R.var.items()}
        rules_ok = all(any(val[abs(x)] * x > 0 for x in c) for c in cl)
        e = [[0 if f == g or (min(f, g), max(f, g)) not in R.var else (1 if pos[f] < pos[g] else -1) for g in range(n)] for f in range(n)]
        c = R.nesting(e)
        inv = {knot_space(R.core3d(e, d, w), rng) for d in (1e-3, 1e-4) for w in (None, [rng.uniform(0.3, 3) for _ in range(n)]) for _ in range(5)}
        line = []
        for eta, delta in ((0.05, 1e-4), (0.01, 1e-5)):
            bad = R.check_lift(e, eta, delta, 41)
            P = R.rods_lift(eta, [delta * x for x in c])
            g = [R.gap((cos(a * pi / 180), sin(a * pi / 180)), R=P) for a in range(360)]
            line.append('eta=%.2f: lift %s, directions without four alternating rods %d/360, min gap %.4f' % (eta, 'ok' if not any(bad.values()) else bad, sum(x <= 0 for x in g), min(g)))
            if n % 2:
                line[-1] += ', separation of two perpendicular rods %.4f' % R.best_perpendicular(12, R=P)[0][0]
        W = R.turning()[1]
        print(f'{name}: n={n}, ell={R.ell:.4f}, W={W}, |W| pi={abs(W) * pi:.3f} <= 2 ell={2 * R.ell:.3f}, (L1)-(L3) hold: {rules_ok} '
              f'({len(cl)} clauses), nesting depth {max(c)}, invariants of the lifted core in 20 projections {inv} (expected {kind})')
        for x in line:
            print('    ' + x)


if __name__ == '__main__':
    t = time.time()
    {'mobius': mobius, 'anneal': anneal, 'prop4': prop4, 'knots': knots, 'lattice': lattice,
     'lift': lift, 'latknot': latknot, 'numbers': numbers, 'stacks': stacks,
     'types': types, 'triangles': triangles, 'explicit': explicit}[sys.argv[1]]()
    print('time %.1f s' % (time.time() - t))
