"""Independent tools for flat folded ribbons of width 1 (floating point, standard library only).

A ribbon is given by its closed polygonal centreline V[0..n-1].  The fold at V[i] lies between
face i-1 and face i and is parallel to d[i-1]+d[i] (so the reflection in it maps d[i-1] to d[i]).
Face i has the frame (d[i], m[i]) where m[i] is the image of the direction +t of the strip;
m changes its orientation at every fold, so n even gives an annulus and n odd a Moebius band.
"""
import math
import random
from math import hypot, pi

EPS = 1e-9


def dot(a, b):
    return a[0] * b[0] + a[1] * b[1]


def cross(a, b):
    return a[0] * b[1] - a[1] * b[0]


class Bad(Exception):
    pass


def area(P):
    return 0.5 * sum(cross(P[k - 1], P[k]) for k in range(len(P)))


def halfplanes(P):
    """P convex and counterclockwise; list of (nx, ny, off), distance = nx*x+ny*y-off > 0 inside."""
    H = []
    for k in range(len(P)):
        a, b = P[k - 1], P[k]
        e = (b[0] - a[0], b[1] - a[1])
        l = hypot(*e)
        nx, ny = -e[1] / l, e[0] / l
        H.append((nx, ny, nx * a[0] + ny * a[1]))
    return H


def clip(P, H):
    for (nx, ny, off) in H:
        Q = []
        for k in range(len(P)):
            a, b = P[k - 1], P[k]
            da = nx * a[0] + ny * a[1] - off
            db = nx * b[0] + ny * b[1] - off
            if da >= 0:
                Q.append(a)
            if (da > 0 and db < 0) or (da < 0 and db > 0):
                s = da / (da - db)
                Q.append((a[0] + s * (b[0] - a[0]), a[1] + s * (b[1] - a[1])))
        P = Q
        if len(P) < 3:
            return []
    return P


class Ribbon:
    def __init__(self, V, minside=1e-7):
        n = len(V)
        self.n, self.V = n, V
        d, L = [], []
        for i in range(n):
            e = (V[(i + 1) % n][0] - V[i][0], V[(i + 1) % n][1] - V[i][1])
            l = hypot(*e)
            if l < 1e-9:
                raise Bad
            d.append((e[0] / l, e[1] / l))
            L.append(l)
        self.d, self.L, self.ell = d, L, sum(L)
        self.m = m = [((-d[i][1], d[i][0]) if i % 2 == 0 else (d[i][1], -d[i][0])) for i in range(n)]
        u = []
        for i in range(n):
            a, b = d[i - 1], d[i]
            w = (a[0] + b[0], a[1] + b[1])
            l = hypot(*w)
            if l < 1e-9:
                w, l = (-b[1], b[0]), 1.0
            w = (w[0] / l, w[1] / l)
            if abs(cross(w, b)) < 1e-6:      # no turn here: this is not a fold
                raise Bad
            u.append(w)
        self.u = u
        self.ks = [dot(u[i], d[i]) / dot(u[i], m[i]) for i in range(n)]
        self.ke = [dot(u[(i + 1) % n], d[i]) / dot(u[(i + 1) % n], m[i]) for i in range(n)]
        for i in range(n):
            if L[i] - 0.5 * abs(self.ke[i] - self.ks[i]) < minside:
                raise Bad
        # unit normal of the fold line, on the side of its two faces
        self.nu = []
        for i in range(n):
            w = (-u[i][1], u[i][0])
            if dot(w, d[i]) < 0:
                w = (-w[0], -w[1])
            self.nu.append(w)
        self.T, self.H = [], []
        self.triangles = 0
        for i in range(n):
            P = self.trap(i, 0.5)
            if minside < 0:         # folds may meet at a point of the edge: drop the double corner
                P = [P[k] for k in range(4) if hypot(P[k][0] - P[k - 1][0], P[k][1] - P[k - 1][1]) > 1e-8]
                self.triangles += len(P) == 3
            if area(P) < 0:
                P = P[::-1]
            self.T.append(P)
            self.H.append(halfplanes(P))
        self.sigma = [(self.pt(i, 0, -0.5), self.pt(i, 0, 0.5)) for i in range(n)]

    def pt(self, i, lam, t):
        """image of the point of the strip in face i on the line t, dividing the side in the ratio lam"""
        s0, s1 = t * self.ks[i], self.L[i] + t * self.ke[i]
        s = s0 + lam * (s1 - s0)
        V, d, m = self.V[i], self.d[i], self.m[i]
        return (V[0] + s * d[0] + t * m[0], V[1] + s * d[1] + t * m[1])

    def trap(self, i, h):
        return [self.pt(i, 0, -h), self.pt(i, 1, -h), self.pt(i, 1, h), self.pt(i, 0, h)]

    def dist(self, g, x):
        return min(nx * x[0] + ny * x[1] - off for nx, ny, off in self.H[g])

    def mu(self, g, x):
        r = self.dist(g, x)
        return r if r > 0 else 0.0

    # ---------------------------------------------------------------- layer rules
    def rules(self, drop=()):
        """variables = overlapping pairs f<g (true: f above g); clauses for (L1), (L2), (L3)"""
        n = self.n
        var, inter = {}, {}
        for f in range(n):
            for g in range(f + 1, n):
                I = clip(self.T[f], self.H[g])
                if I and abs(area(I)) > EPS:
                    var[(f, g)] = len(var) + 1
                    inter[(f, g)] = I

        def lit(f, g):
            return var[(f, g)] if f < g else -var[(g, f)]
        cl = []
        self.count = {'L1': 0, 'L2': 0, 'L3': 0, 'opposite': 0, 'touch': 0}
        for (f, g), I in inter.items():
            for h in range(g + 1, n):
                if (f, h) in var and (g, h) in var:
                    J = clip(I, self.H[h])
                    if J and abs(area(J)) > EPS:
                        a, b, c = lit(f, g), lit(g, h), lit(h, f)
                        if 'L1' not in drop:
                            cl.append([a, b, c])
                            cl.append([-a, -b, -c])
                        self.count['L1'] += 1
        for i in range(n):
            f, f2 = (i - 1) % n, i
            for g in range(n):
                if g == f or g == f2:
                    continue
                w = self.cut(i, g)
                if w == 1:
                    a, b = lit(g, f), lit(g, f2)
                    if 'L2' not in drop:
                        cl.append([a, -b])
                        cl.append([-a, b])
                    self.count['L2'] += 1
                elif w == 2:
                    self.count['touch'] += 1
        self.col = []
        for i in range(n):
            for j in range(i + 1, n):
                c = self.collinear(i, j)
                if c == 1:
                    A, B, C, D = (i - 1) % n, i, (j - 1) % n, j
                    x = [lit(A, C), lit(B, C), lit(A, D), lit(B, D)]
                    for bits in range(16):
                        s = [1 if bits >> k & 1 else -1 for k in range(4)]
                        if s[0] * s[1] * s[2] * s[3] < 0 and 'L3' not in drop:   # interleaved: forbid
                            cl.append([-s[k] * x[k] for k in range(4)])
                    self.col.append((i, j))
                    self.count['L3'] += 1
                elif c == 2:
                    self.count['opposite'] += 1
        self.var = var
        return cl

    def cut(self, i, g):
        """1: int T_g meets the relative interior of sigma_i;  2: T_g only touches it (in a segment)"""
        a, b = self.sigma[i]
        lo, hi = 0.0, 1.0
        for nx, ny, off in self.H[g]:
            da = nx * a[0] + ny * a[1] - off
            db = nx * b[0] + ny * b[1] - off
            if abs(da) < EPS and abs(db) < EPS:
                continue
            if da <= EPS and db <= EPS:
                return 0
            if da < 0:
                lo = max(lo, da / (da - db))
            elif db < 0:
                hi = min(hi, da / (da - db))
        if hi - lo < 1e-8:
            return 0
        s = 0.5 * (lo + hi)
        x = (a[0] + s * (b[0] - a[0]), a[1] + s * (b[1] - a[1]))
        return 1 if self.dist(g, x) > EPS else 2

    def collinear(self, i, j):
        if abs(cross(self.u[i], self.u[j])) > 1e-8:
            return 0
        w = (self.V[j][0] - self.V[i][0], self.V[j][1] - self.V[i][1])
        if abs(dot(w, self.nu[i])) > 1e-8:
            return 0
        p = sorted(dot(x, self.u[i]) for x in self.sigma[i])
        q = sorted(dot(x, self.u[i]) for x in self.sigma[j])
        if min(p[1], q[1]) - max(p[0], q[0]) < 1e-8:
            return 0
        return 1 if dot(self.nu[i], self.nu[j]) > 0 else 2

    def orders(self, limit=1, rng=random, prefer=None, drop=()):
        """up to `limit` layer orders as matrices eps[f][g] (1: f above g)"""
        cl = self.rules(drop)
        out = []
        for a in solve(cl, len(self.var), rng, limit, prefer and
                       {v: prefer[f][g] for (f, g), v in self.var.items()}):
            e = [[0] * self.n for _ in range(self.n)]
            for (f, g), v in self.var.items():
                e[f][g], e[g][f] = a[v], -a[v]
            out.append(e)
        return out

    # ---------------------------------------------------------------- the lift
    def nesting(self, e):
        """c[i] = 1 + longest chain of folds around the fold i; raises if nesting has a cycle"""
        n = self.n
        up = [[] for _ in range(n)]
        for i, j in self.col:
            for a, b in ((i, j), (j, i)):
                A, B, C, D = (a - 1) % n, a, (b - 1) % n, b
                if e[A][C] * e[A][D] < 0 and e[B][C] * e[B][D] < 0:
                    up[a].append(b)
        state, c = [0] * n, [0] * n

        def go(i):
            if state[i] == 1:
                raise RuntimeError('cycle of nested folds')
            if state[i] == 0:
                state[i] = 1
                c[i] = 1 + max([go(j) for j in up[i]], default=0)
                state[i] = 2
            return c[i]
        for i in range(n):
            go(i)
        return c

    def z(self, e, f, x, w=None):
        return sum(e[f][g] * self.mu(g, x) * (w[g] if w else 1.0) for g in range(self.n) if e[f][g])

    def tau(self, i, eta, di):
        """end points of tau_i: the line at the distance di from the fold line"""
        om = 1 - 2 * eta
        un, nn = abs(dot(self.u[i], self.m[i])), abs(dot(self.nu[i], self.m[i]))
        b = (om / 2 + di * nn) / un
        V, u, nu = self.V[i], self.u[i], self.nu[i]
        return [(V[0] + di * nu[0] + s * b * u[0], V[1] + di * nu[1] + s * b * u[1]) for s in (-1, 1)]

    def in_P(self, g, x, eta, D):
        w = (x[0] - self.V[g][0], x[1] - self.V[g][1])
        if abs(dot(w, self.m[g])) > 0.5 - eta + 1e-12:
            return False
        if dot(w, self.nu[g]) < D[g] - 1e-12:
            return False
        j = (g + 1) % self.n
        w = (x[0] - self.V[j][0], x[1] - self.V[j][1])
        return dot(w, self.nu[j]) >= D[j] - 1e-12

    def check_lift(self, e, eta, delta, samples=41, w=None, equal=False):
        """violations of: tau_i in both interiors, (A), (B);  equal=True: all delta_i equal (a control)"""
        n = self.n
        c = [1] * n if equal else self.nesting(e)
        D = [delta * k for k in c]
        bad = {'tau': 0, 'A': 0, 'B': 0}
        tau = [self.tau(i, eta, D[i]) for i in range(n)]
        for i in range(n):
            f, f2 = (i - 1) % n, i
            a, b = tau[i]
            for k in range(samples):
                s = k / (samples - 1)
                y = (a[0] + s * (b[0] - a[0]), a[1] + s * (b[1] - a[1]))
                if self.dist(f, y) <= 0 or self.dist(f2, y) <= 0:
                    bad['tau'] += 1
                    continue
                z1, z2 = sorted((self.z(e, f, y, w), self.z(e, f2, y, w)))
                for g in range(n):
                    if g != f and g != f2 and self.in_P(g, y, eta, D):
                        if z1 - 1e-13 <= self.z(e, g, y, w) <= z2 + 1e-13:
                            bad['A'] += 1
            for j in range(i + 1, n):
                P, Q = tau[i], tau[j]
                r = (P[1][0] - P[0][0], P[1][1] - P[0][1])
                q = (Q[1][0] - Q[0][0], Q[1][1] - Q[0][1])
                o = (Q[0][0] - P[0][0], Q[0][1] - P[0][1])
                cr = cross(r, q)
                pts = []
                if abs(cr) > 1e-10:
                    s, t = cross(o, q) / cr, cross(o, r) / cr
                    if -1e-12 <= s <= 1 + 1e-12 and -1e-12 <= t <= 1 + 1e-12:
                        pts = [s]
                elif abs(cross(o, r)) < 1e-10:
                    rr = dot(r, r)
                    s0, s1 = sorted((dot(o, r) / rr, (dot(o, r) + dot(q, r)) / rr))
                    s0, s1 = max(0, s0), min(1, s1)
                    if s1 >= s0:
                        pts = [s0 + (s1 - s0) * k / 10 for k in range(11)]
                for s in pts:
                    y = (P[0][0] + s * r[0], P[0][1] + s * r[1])
                    I = sorted((self.z(e, (i - 1) % n, y, w), self.z(e, i, y, w)))
                    J = sorted((self.z(e, (j - 1) % n, y, w), self.z(e, j, y, w)))
                    if max(I[0], J[0]) <= min(I[1], J[1]) + 1e-13:
                        bad['B'] += 1
        return bad

    def core3d(self, e, delta, w=None, eta=0.05):
        """the polygon Psi(core), with all break points of the heights as vertices"""
        n = self.n
        c = self.nesting(e)
        D = [delta * k for k in c]
        pts = []
        for f in range(n):
            j = (f + 1) % n
            V, d = self.V[f], self.d[f]
            s0 = D[f] / abs(dot(d, self.nu[f]))
            s1 = self.L[f] - D[j] / abs(dot(d, self.nu[j]))
            brk = {s0, s1}
            for g in range(n):
                if not e[f][g]:
                    continue
                A = [(nx * d[0] + ny * d[1], nx * V[0] + ny * V[1] - off) for nx, ny, off in self.H[g]]
                A.append((0.0, 0.0))
                for a in range(len(A)):
                    for b in range(a):
                        k = A[a][0] - A[b][0]
                        if abs(k) > 1e-12:
                            s = (A[b][1] - A[a][1]) / k
                            if s0 < s < s1:
                                brk.add(s)
            last = -1.0
            for s in sorted(brk):
                if s - last < 1e-10 and s != s1:      # break points that agree up to rounding: keep one
                    continue
                last = s
                x = (V[0] + s * d[0], V[1] + s * d[1])
                pts.append((x[0], x[1], self.z(e, f, x, w)))
            # the wall at the fold j
            x0 = (V[0] + s1 * d[0], V[1] + s1 * d[1])
            t1 = D[j] / abs(dot(self.d[j], self.nu[j]))
            x1 = (self.V[j][0] + t1 * self.d[j][0], self.V[j][1] + t1 * self.d[j][1])
            for k in range(1, 8):
                s = k / 8
                x = (x0[0] + s * (x1[0] - x0[0]), x0[1] + s * (x1[1] - x0[1]))
                pts.append((x[0], x[1], (1 - s) * self.z(e, f, x, w) + s * self.z(e, j, x, w)))
        out = []
        for k in range(len(pts)):
            A, B, C = out[-1] if out else pts[-1], pts[k], pts[(k + 1) % len(pts)]
            p = [B[q] - A[q] for q in range(3)]
            r = [C[q] - B[q] for q in range(3)]
            if sum(t * t for t in p) < 1e-22:         # a double point would give false crossings
                continue
            x = (p[1] * r[2] - p[2] * r[1], p[2] * r[0] - p[0] * r[2], p[0] * r[1] - p[1] * r[0])
            if (sum(t * t for t in x) > 1e-22 * sum(t * t for t in p) * sum(t * t for t in r)
                    or sum(a * b for a, b in zip(p, r)) < 0):
                out.append(B)
        return out

    # ---------------------------------------------------------------- the moving rod (limit eta=delta=0)
    def rods(self, h=0.5):
        """for every face (p0, p1, q0, q1): p on t=-h, q on t=+h, affine in lam"""
        return [(self.pt(i, 0, -h), self.pt(i, 1, -h), self.pt(i, 0, h), self.pt(i, 1, h)) for i in range(self.n)]

    def rods_lift(self, eta, D):
        """the same list for the rods of the real lift Phi: collar 0, trapezoid 0, collar 1, trapezoid 1, ..."""
        h, out = 0.5 - eta, []

        def at(i, face, a, t):
            # point of the line t of the strip in `face` at the distance a from the fold line i, moved by Phi
            d, m, V, nu, u = self.d[face], self.m[face], self.V[i], self.nu[i], self.u[i]
            s = (a - t * dot(m, nu)) / dot(d, nu)
            b = s * dot(d, u) + t * dot(m, u)
            a = max(a, D[i])
            return (V[0] + a * nu[0] + b * u[0], V[1] + a * nu[1] + b * u[1])
        for i in range(self.n):
            j, f = (i + 1) % self.n, (i - 1) % self.n
            # t in the frame of the previous face: it changes its name at the fold 0 of a Moebius band
            q = -1 if i == 0 and self.n % 2 == 1 else 1
            out.append((at(i, f, D[i], -h * q), at(i, i, D[i], -h), at(i, f, D[i], h * q), at(i, i, D[i], h)))
            out.append((at(i, i, D[i], -h), at(j, i, D[j], -h), at(i, i, D[i], h), at(j, i, D[j], h)))
        return out

    def turning(self, h=0.5, R=None):
        """beta at the folds 0..n, continuous along the band, and W"""
        R = R or self.rods(h)
        beta = [None] * (len(R) + 1)
        r = (R[0][2][0] - R[0][0][0], R[0][2][1] - R[0][0][1])
        beta[0] = math.atan2(r[1], r[0])
        for i, (p0, p1, q0, q1) in enumerate(R):
            a = (q0[0] - p0[0], q0[1] - p0[1])
            b = (q1[0] - p1[0], q1[1] - p1[1])
            beta[i + 1] = beta[i] + math.atan2(cross(a, b), dot(a, b))
        W = (beta[-1] - beta[0]) / pi
        if abs(W - round(W)) > 1e-6:
            raise RuntimeError('turning is not a multiple of pi')
        return beta, round(W)

    def best_perpendicular(self, grid=16, h=0.5, R=None):
        """max over pairs (u,v), u<=v<=u+P, beta(v)-beta(u)=W pi/2, of the separation of the two images.
        separation > 0: disjoint;  < 0: they cross and this is how far the crossing point is from an end"""
        R = R or self.rods(h)
        n, odd = len(R), self.n % 2 == 1
        beta, W = self.turning(h, R)
        best = (-9e9, None)
        for i in range(n):
            p0, p1, q0, q1 = R[i]
            for k in range(grid + 1):
                l = k / grid
                p = (p0[0] + l * (p1[0] - p0[0]), p0[1] + l * (p1[1] - p0[1]))
                q = (q0[0] + l * (q1[0] - q0[0]), q0[1] + l * (q1[1] - q0[1]))
                r = (q[0] - p[0], q[1] - p[1])
                lr = hypot(*r)
                eu = (r[0] / lr, r[1] / lr)
                a = (q0[0] - p0[0], q0[1] - p0[1])
                bu = beta[i] + math.atan2(cross(a, r), dot(a, r))
                target = bu + W * pi / 2
                ev = (math.cos(target), math.sin(target))
                for j in range(i, i + n + 1):
                    jj = j % n
                    sh = W * pi if j >= n else 0.0
                    b0, b1 = beta[jj] + sh, beta[jj + 1] + sh
                    if not (min(b0, b1) - 1e-9 <= target <= max(b0, b1) + 1e-9):
                        continue
                    P0, P1, Q0, Q1 = R[jj]
                    if j >= n and odd:
                        P0, P1, Q0, Q1 = Q0, Q1, P0, P1
                    A = (Q0[0] - P0[0], Q0[1] - P0[1])
                    B = (Q1[0] - P1[0], Q1[1] - P1[1])
                    den = cross((B[0] - A[0], B[1] - A[1]), ev)
                    if abs(b1 - b0) < 1e-9 or abs(den) < 1e-12:
                        ls = [k2 / grid for k2 in range(grid + 1)]
                    else:
                        ls = [min(1.0, max(0.0, -cross(A, ev) / den))]
                    for m in ls:
                        if (j == i and m < l - 1e-12) or (j == i + n and m > l + 1e-12):
                            continue
                        P = (P0[0] + m * (P1[0] - P0[0]), P0[1] + m * (P1[1] - P0[1]))
                        Q = (Q0[0] + m * (Q1[0] - Q0[0]), Q0[1] + m * (Q1[1] - Q0[1]))
                        lv = hypot(Q[0] - P[0], Q[1] - P[1])
                        w = (P[0] - p[0], P[1] - p[1])
                        au, av = dot(w, eu), -dot(w, ev)
                        sep = max(-au, au - lr, -av, av - lv)
                        if sep > best[0]:
                            best = (sep, (i, l, j, m))
        return best, W

    def ab(self, v, h=0.5, R=None):
        """cyclic list of (a, b) = (min, max) of the height on the rods at all break points"""
        out = []
        for (p0, p1, q0, q1) in R or self.rods(h):
            x0, x1, y0, y1 = dot(v, p0), dot(v, p1), dot(v, q0), dot(v, q1)
            out.append((min(x0, y0), max(x0, y0)))
            D0, D1 = y0 - x0, y1 - x1
            if D0 * D1 < 0:
                s = D0 / (D0 - D1)
                x = x0 + s * (x1 - x0)
                out.append((x, x))
        return out

    def gap(self, v, h=0.5, R=None):
        """max over t1<t2<t3<t4<t1+P of min(a(t1),a(t3)) - max(b(t2),b(t4)); > 0 iff Proposition 4 holds for v"""
        S = self.ab(v, h, R)
        N = len(S)
        best = -9e9
        for i in range(N):
            m = 9e9
            for k in range(i + 1, N):
                if k > i + 1:
                    m = min(m, S[k - 1][1])
                    m2 = min([S[j][1] for j in range(k + 1, N)] + [S[j][1] for j in range(i)], default=9e9)
                    best = max(best, min(S[i][0], S[k][0]) - max(m, m2))
        return best


# -------------------------------------------------------------------- a small DPLL solver
def solve(clauses, nv, rng, limit, prefer=None):
    occ = [[] for _ in range(2 * nv + 1)]
    for c in clauses:
        for l in c:
            occ[l].append(c)            # negative indices count from the end: fine, 2*nv+1 slots
    val = [0] * (nv + 1)
    out = []
    order = list(range(1, nv + 1))
    rng.shuffle(order)

    def assign(l, trail):
        stack = [l]
        while stack:
            l = stack.pop()
            v, s = abs(l), (1 if l > 0 else -1)
            if val[v]:
                if val[v] != s:
                    return False
                continue
            val[v] = s
            trail.append(v)
            for c in occ[-l]:
                free, sat = None, False
                k = 0
                for x in c:
                    y = val[abs(x)]
                    if y == 0:
                        free = x
                        k += 1
                    elif (y > 0) == (x > 0):
                        sat = True
                        break
                if sat:
                    continue
                if k == 0:
                    return False
                if k == 1:
                    stack.append(free)
        return True

    def rec(pos):
        while pos < nv and val[order[pos]]:
            pos += 1
        if pos == nv:
            out.append(val[:])
            return len(out) >= limit
        v = order[pos]
        s = rng.choice((1, -1))
        if prefer and prefer.get(v):
            s = prefer[v]
        for l in (s * v, -s * v):
            trail = []
            if assign(l, trail) and rec(pos + 1):
                return True
            for x in trail:
                val[x] = 0
        return False
    rec(0)
    return out


# -------------------------------------------------------------------- knots
def bareiss(M):
    M = [r[:] for r in M]
    n, sign, prev = len(M), 1, 1
    for k in range(n - 1):
        if M[k][k] == 0:
            for i in range(k + 1, n):
                if M[i][k]:
                    M[k], M[i] = M[i], M[k]
                    sign = -sign
                    break
            else:
                return 0
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                M[i][j] = (M[i][j] * M[k][k] - M[i][k] * M[k][j]) // prev
        prev = M[k][k]
    return sign * M[-1][-1] if n else 1


def alexander(crossings, nseg):
    """crossings: list of (over position, under position, sign); positions = segment + fraction.
    returns (|Delta(-1)|, |Delta(5)| without factors 5);  unknot (1,1), trefoil (3,21), figure-eight (5,11)"""
    N = len(crossings)
    if N < 3:
        return (1, 1)
    und = sorted(range(N), key=lambda k: crossings[k][1])
    upos = [crossings[k][1] for k in und]
    import bisect

    def arc(p):         # arc k runs from under-passage k-1 to under-passage k
        return bisect.bisect_left(upos, p) % N
    res = []
    for t in (-1, 5):
        M = []
        for r, k in enumerate(und):
            row = [0] * N
            o, i, j = arc(crossings[k][0]), r, (r + 1) % N
            if crossings[k][2] < 0:
                i, j = j, i
            row[o] += 1 - t
            row[i] += t
            row[j] -= 1
            M.append(row[:-1])
        det = abs(bareiss(M[:-1]))
        if t == 5:
            while det and det % 5 == 0:
                det //= 5
        res.append(det)
    return tuple(res)


def knot_flat(R, e):
    """invariants from the plane diagram, None if the diagram is not regular (up to 1e-7)"""
    n, V, X = R.n, R.V, []
    for i in range(n):
        for j in range(i + 1, n):
            r, q = R.d[i], R.d[j]
            o = (V[j][0] - V[i][0], V[j][1] - V[i][1])
            cr = cross(r, q)
            adj = j == i + 1 or (i == 0 and j == n - 1)
            if abs(cr) < 1e-7:
                if abs(cross(o, r)) < 1e-7:
                    s0, s1 = sorted((dot(o, r), dot(o, r) + R.L[j] * dot(q, r)))
                    if min(s1, R.L[i]) - max(s0, 0) > -1e-7:
                        return None
                continue
            if adj:
                continue
            s, t = cross(o, q) / cr, cross(o, r) / cr
            if -1e-7 < s < R.L[i] + 1e-7 and -1e-7 < t < R.L[j] + 1e-7:
                if min(s, R.L[i] - s, t, R.L[j] - t) < 1e-7:
                    return None
                ps, pt = i + s / R.L[i], j + t / R.L[j]
                if e[i][j] > 0:
                    X.append((ps, pt, 1 if cr > 0 else -1))
                else:
                    X.append((pt, ps, 1 if cr < 0 else -1))
    return alexander(X, n)


def knot_space(pts, rng=random):
    """invariants of a closed polygon in space by a random projection"""
    a, b = rng.uniform(0, 2 * pi), math.acos(rng.uniform(-0.9, 0.9))
    w = (math.sin(b) * math.cos(a), math.sin(b) * math.sin(a), math.cos(b))
    e1 = (-math.sin(a), math.cos(a), 0.0)
    e2 = (w[1] * e1[2] - w[2] * e1[1], w[2] * e1[0] - w[0] * e1[2], w[0] * e1[1] - w[1] * e1[0])
    Q = [(sum(p[k] * e1[k] for k in range(3)), sum(p[k] * e2[k] for k in range(3)),
          sum(p[k] * w[k] for k in range(3))) for p in pts]
    N = len(Q)
    box = [(min(Q[i][0], Q[(i + 1) % N][0]), max(Q[i][0], Q[(i + 1) % N][0]),
            min(Q[i][1], Q[(i + 1) % N][1]), max(Q[i][1], Q[(i + 1) % N][1])) for i in range(N)]
    X = []
    for i in range(N):
        A, B = Q[i], Q[(i + 1) % N]
        x0, x1, y0, y1 = box[i]
        r = (B[0] - A[0], B[1] - A[1])
        for j in range(i + 2, N):
            c = box[j]
            if c[0] > x1 or c[1] < x0 or c[2] > y1 or c[3] < y0 or (i == 0 and j == N - 1):
                continue
            C, D = Q[j], Q[(j + 1) % N]
            q = (D[0] - C[0], D[1] - C[1])
            o = (C[0] - A[0], C[1] - A[1])
            cr = cross(r, q)
            if abs(cr) < 1e-18:
                continue
            s, t = cross(o, q) / cr, cross(o, r) / cr
            if 0 <= s < 1 and 0 <= t < 1:
                hi, hj = A[2] + s * (B[2] - A[2]), C[2] + t * (D[2] - C[2])
                if hi > hj:
                    X.append((i + s, j + t, 1 if cr > 0 else -1))
                else:
                    X.append((j + t, i + s, 1 if cr < 0 else -1))
    return alexander(X, N)
