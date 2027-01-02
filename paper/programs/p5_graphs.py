"""Part V: the points of the curves of six figures.

 1. Section 8.3: level lines of the rate function of a pair of functions on the full shift with two symbols.
 2. Section 10.3: the number of visits of the orbit of (sqrt 2, sqrt 3) mod 1 to R_0, one million steps of f_B.
 3. Section 10.3: the longest stay in R_0, for the orbits of three points.
 4. Section 11.2: exponents of the inequalities for the example, divided by eps^2/(2 sigma^2).
 5. Section 12.2: relative error of the asymptotic values (12.5), from the exact distribution of N_n.
 6. Section 13.2: asymptotic variance and rate function of cos(2 pi x_2) for the diffeomorphisms g_delta of Part IV, Section 6.2.
Run: python p5_graphs.py    (numpy, scipy, mpmath; about half a minute)
"""
import math
import os
import sys
from math import comb, isqrt

import mpmath as mp
import numpy as np
from scipy.linalg import toeplitz
from scipy.sparse import csr_matrix
from scipy.special import iv, jv

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from graphs import Figure, finish, ok, typed  # noqa: E402

gm = (1 + math.sqrt(5)) / 2
TWO = 2 * math.pi


def xlog(x, y):
    return 0.0 if x <= 0 else x * math.log(x / y)


# ---------------------------------------------------------------- 1. a rate function of two variables
def rate2(p, q):
    """log 2 - H(p,q): the shift-invariant measures with m([2]) = p and m([22]) = q; the largest entropy is that of the Markov measure."""
    r, s = p - q, 1 - 2 * p + q                              # m([12]) = m([21]) and m([11])
    return math.log(2) + xlog(q, p) + xlog(r, p) + xlog(r, 1 - p) + xlog(s, 1 - p)


def root(f, lo, hi):
    """Zero of a function which is negative at lo and positive at hi."""
    for _ in range(80):
        m = (lo + hi) / 2
        if f(m) < 0:
            lo = m
        else:
            hi = m
    return (lo + hi) / 2


C0 = (0.5, 0.25)                                            # the averages under the measure of maximal entropy


def ray(th, c):
    """Point of the level line {rate2 = c} on the ray from C0 with the angle th; the ray ends at the boundary of the triangle."""
    dx, dy = math.cos(th), math.sin(th)
    lim = [1e9]
    for (n1, n2, m) in ((0, -1, 0), (-1, 1, 0), (2, -1, 1)):    # q >= 0, q <= p, 2p - q <= 1 in the form n.x <= m
        v = n1 * dx + n2 * dy
        if v > 1e-15:
            lim.append((m - n1 * C0[0] - n2 * C0[1]) / v)
    R = min(lim)
    f = lambda r: rate2(C0[0] + r * dx, C0[1] + r * dy) - c
    r = R if f(R * (1 - 1e-12)) < 0 else root(f, 0, R)
    return (C0[0] + r * dx, C0[1] + r * dy)


def line(c, a0, a1, n):
    """n + 1 points of the level line between the angles a0 and a1, closer to each other where the line turns."""
    P = np.array([ray(a0 + (a1 - a0) * j / 3000, c) for j in range(3001)])
    d = np.diff(P, axis=0)
    ds = np.hypot(d[:, 0], d[:, 1])
    turn = np.abs(np.angle(np.exp(1j * np.diff(np.arctan2(d[:, 1], d[:, 0])))))
    w = np.concatenate([[0], np.cumsum(ds / ds.sum() + np.concatenate([[0], turn]) / turn.sum())])
    k = [int(np.searchsorted(w, w[-1] * j / n)) for j in range(n + 1)]
    return [tuple(P[min(i, 3000)]) for i in k]


edge = lambda p: rate2(p, 0.0)                              # on the side q = 0, the golden mean shift
pe = 1 - gm / math.sqrt(5)
ok('smallest value on the side q = 0: log 2 - log phi, at p = 1/(phi sqrt 5)', abs(edge(pe) - math.log(2 / gm)) < 1e-14 and edge(pe - 1e-3) > edge(pe) < edge(pe + 1e-3),
   f'{math.log(2 / gm):.4f} at {pe:.4f}')
ok('value log 2 on the side q = p', all(abs(rate2(p, p) - math.log(2)) < 1e-14 for p in (0.0, 0.3, 0.8, 1.0)))
for p, q in ((0.3, 0.05), (0.55, 0.2), (0.7, 0.5)):          # duality: the supremum over s of s.t - P(s) + P(0)
    P = lambda s1, s2: math.log(max(abs(np.linalg.eigvals(np.array([[1, 1], [math.exp(s1), math.exp(s1 + s2)]])))))
    s = np.zeros(2)
    for _ in range(60):                                      # Newton's method with difference quotients
        h = 1e-4
        g = np.array([p - (P(s[0] + h, s[1]) - P(s[0] - h, s[1])) / (2 * h), q - (P(s[0], s[1] + h) - P(s[0], s[1] - h)) / (2 * h)])
        H = np.array([[P(s[0] + h, s[1]) - 2 * P(*s) + P(s[0] - h, s[1]), 0], [0, P(s[0], s[1] + h) - 2 * P(*s) + P(s[0], s[1] - h)]]) / h ** 2
        H[0, 1] = H[1, 0] = (P(s[0] + h, s[1] + h) - P(s[0] + h, s[1] - h) - P(s[0] - h, s[1] + h) + P(s[0] - h, s[1] - h)) / (4 * h * h)
        d = np.linalg.solve(H, g)
        s = s + d * min(1, 1 / np.abs(d).max())
    ok(f'Legendre transform of the pressure at ({p},{q})', abs(s[0] * p + s[1] * q - P(*s) + math.log(2) - rate2(p, q)) < 1e-6)
fig = Figure(5, 'fig:vector_rate')
for name, c in (('c1', 0.01), ('c2', 0.05), ('c3', 0.1), ('c4', 0.2)):
    fig.add(name, line(c, 0, TWO, 70), 4, 4)
for name, c in (('c5', 0.3), ('c6', 0.5)):                   # two arcs, which end on the sides q = 0 and q = 2p - 1
    p1 = root(lambda p: c - edge(p), 0, pe)
    p2 = root(lambda p: edge(p) - c, pe, 0.5)
    E = [(p1, 0.0), (p2, 0.0), (1 - p2, 1 - 2 * p2), (1 - p1, 1 - 2 * p1)]
    assert all(abs(rate2(*e) - c) < 1e-9 for e in E)
    A = [math.atan2(e[1] - C0[1], e[0] - C0[0]) for e in E]
    A[3] += 0 if A[3] > 0 else TWO
    A[0] += TWO
    arcs = [E[3]] + line(c, A[3], A[0], 60)[1:-1] + [E[0]] + [E[1]] + line(c, A[1], A[2], 24)[1:-1] + [E[2]]
    fig.add(name, arcs, 4, 4)                                # one closed line: the arcs are joined along the sides of the triangle
fig.add('bernoulli', [(j / 40, (j / 40) ** 2) for j in range(41)], 4, 5)
fig.done()
ok('for a given p the smallest value is attained at q = p^2', all(min((rate2(p, q), q) for q in np.linspace(max(0, 2 * p - 1), p, 20001))[1] - p * p < 1e-4 for p in (0.2, 0.5, 0.8)))

# ---------------------------------------------------------------- 2., 3. orbits of f_B, computed with integers
ca, cb = gm / math.sqrt(gm ** 2 + 1), 1 / math.sqrt(gm ** 2 + 1)
MEAN, SIG = gm / math.sqrt(5), 5 ** -0.75
N = 10 ** 6


def orbit(p, q, n, block=2000):
    """First coordinates s_k of f_B^k(x), -1 <= k <= n, for x = (sqrt p, sqrt q) mod 1; f_B^k(x) = (s_k, s_{k-1}), s_{k+1} = s_k + s_{k-1} mod 1.
    The numbers are integers modulo 2^M; an error 2^(-M) of the initial point grows at most like the numbers of Fibonacci."""
    ld = math.log2(gm)
    M = int(n * ld) + 200
    s0, s1 = isqrt(p << (2 * M)) % (1 << M), isqrt(q << (2 * M)) % (1 << M)
    F = [0, 1]
    while len(F) < block + 2:
        F.append(F[-1] + F[-2])
    out = np.empty(n + 2)
    out[0] = (s1 >> (M - 60)) / 2 ** 60
    k = 0
    while k <= n:
        m = min(block, n + 1 - k)
        w = min(int(m * ld) + 90, M)                         # leading digits which are sufficient for m steps
        u, v, mask, sh = s0 >> (M - w), s1 >> (M - w), (1 << w) - 1, w - 60
        for j in range(k + 1, k + m + 1):
            out[j] = (u >> sh) / 2 ** 60
            u, v = (u + v) & mask, u
        if m == block:
            s0, s1 = (F[m + 1] * s0 + F[m] * s1) % (1 << M), (F[m] * s0 + F[m - 1] * s1) % (1 << M)
            d = int(m * ld) - 1
            s0, s1, M = s0 >> d, s1 >> d, M - d              # the last digits are no longer correct
        k += m
    return out


def symbols(x1, x2):
    """Symbols of the points (x1,x2) of the unit square for the squares Q_0 and Q_1 of Part III, Proposition 10.2; smallest distance to a side."""
    sym, count, dist = np.full(x1.shape, -1), np.zeros(x1.shape, int), 1.0
    for i in (0, 1):
        for j in (-1, 0):
            u, s = ca * (x1 + i) + cb * (x2 + j), cb * (x1 + i) - ca * (x2 + j)
            for c, (lo, hi) in enumerate(((0, ca), (ca, ca + cb))):
                d = np.minimum(np.minimum(u - lo, hi - u), np.minimum(s, hi - lo - s))
                sym[d > 0] = c
                count += d > 0
                dist = min(dist, np.abs(d[np.abs(d) < 1e-3]).min(initial=1.0))
    assert (count == 1).all()
    return sym, dist


runs, first = [], None
for p, q in ((2, 3), (2, 7), (3, 7)):
    S = orbit(p, q, N)
    if first is None:
        mp.mp.dps = 60
        x, y = mp.sqrt(2) % 1, mp.sqrt(3) % 1
        for k in range(200):
            assert abs(float(x) - S[k + 1]) < 1e-12
            x, y = (x + y) % 1, x
    a, dist = symbols(S[1:], S[:-1])
    ok(f'orbit of (sqrt {p}, sqrt {q}): one symbol for each point, no two consecutive symbols 1', not ((a[1:] == 1) & (a[:-1] == 1)).any() and dist > 1e-9, f'distance to the sides {dist:.0e}')
    if first is None:
        first = a
    z = np.diff(np.concatenate([[0], (a == 0).astype(int), [0]]))
    start, end = np.where(z == 1)[0], np.where(z == -1)[0]
    rec, best = [], -1                                       # the numbers L_j(x), j >= 1, and their maxima
    if a[1] == 1:
        rec, best = [(1, 0)], 0
    for s, e in zip(start, end):
        s = max(s, 1)                                        # a stay which began at the time 0 is counted from the time 1 on
        if e - s > best:
            best = e - s
            rec.append((int(s), int(best)))
    runs.append(rec)
Nn = np.concatenate([[0], np.cumsum(first[:N] == 0)])
dev = Nn - np.arange(N + 1) * MEAN
path = [(j / 800, dev[j * N // 800] / (SIG * math.sqrt(N))) for j in range(801)]
grid = sorted({int(round(10 ** (2 + 4 * j / 700))) for j in range(701)})
lil = [(n, dev[n] / math.sqrt(2 * n * math.log(math.log(n)))) for n in grid]
Figure(5, 'fig:golden_path').add('path', path, 5, 3).add('lil', lil, 0, 4).done()
n = np.arange(100, N + 1)
Qn = dev[100:] / np.sqrt(2 * n * np.log(np.log(n)))
ok('quotient of the law of the iterated logarithm for 100 <= n <= 10^6', -0.286 < Qn.min() and Qn.max() < 0.170, f'between {Qn.min():.3f} and {Qn.max():.3f}; sigma = {SIG:.4f}; N_n = {Nn[-1]} for n = 10^6')
fig = Figure(5, 'fig:golden_runs')
for j, rec in enumerate(runs, 1):
    pts = [(rec[0][0], rec[0][1])]
    for (s, v), (t, w) in zip(rec, rec[1:]):
        pts += [(t, v), (t, w)]
    pts.append((N, rec[-1][1]))
    fig.add(f'orbit{j}', pts, 0, 0)
fig.done()
ok('longest stays for n <= 10^6: 28, 25, 26; log(10^6)/log phi = 28.7', [r[-1][1] for r in runs] == [28, 25, 26] and [r[0][0] for r in runs] == [1, 1, 1], f'{[r[-1] for r in runs]}, {math.log(N) / math.log(gm):.4f}')

# ---------------------------------------------------------------- 4. exponents of the inequalities
VAR = 1 / (5 * math.sqrt(5))
HH = lambda t: xlog(t, 1) - xlog(1 - t, 1) - xlog(2 * t - 1, 1)
I1 = lambda t: math.log(gm) - HH(t)
H_psi = 1 / math.sqrt(5) + 1 / (10 * gm)
c_psi = 4 * H_psi ** 3 / (3 * VAR)
quad = lambda e: e * e / (2 * VAR)
upper = [(e, I1(MEAN + e) / quad(e)) for e in [0.004 * j for j in range(1, 66)]]
lo, hi = 0.22, MEAN - 0.5                                # the curve is drawn up to the height 1.65
for _ in range(60):
    m = (lo + hi) / 2
    lo, hi = (m, hi) if I1(MEAN - m) / quad(m) < 1.65 else (lo, m)
lower = [(e, I1(MEAN - e) / quad(e)) for e in [0.004 * j for j in range(1, 56)] + [lo]]
bern = [(0.004 * j, VAR / (VAR + c_psi * 0.004 * j)) for j in range(0, 66)]
Figure(5, 'fig:golden_tails').add('upper', [(0, 1)] + upper, 4, 4).add('lower', [(0, 1)] + lower, 4, 4).add('bernstein', bern, 4, 4).done()
k1, k2, k3 = 5 * VAR, 20 / gm ** 2 * VAR, 4 / gm ** 2 * VAR
ok('constant exponents 5/2, 10/phi^2 and 2/phi^2, divided by 1/(2 sigma^2)', True, f'{k1:.4f}, {k2:.4f}, {k3:.4f}')
ok('c_psi = 1.9660..., (11.4) is better than (10.3) for eps < 0.056 and than its improved form for eps < 0.021', abs(c_psi - 1.96606) < 1e-4,
   f'{c_psi:.5f}, {VAR * (1 / k1 - 1) / c_psi:.4f}, {VAR * (1 / k2 - 1) / c_psi:.4f}, {VAR * (1 / k3 - 1) / c_psi:.4f}')
ok('all exponents are at most the rate of the probability', all(min(u[1], l[1]) >= max(b[1], k2) for u, l, b in zip(upper, lower, bern[1:])))

# ---------------------------------------------------------------- 5. exact probabilities and asymptotic values
mp.mp.dps = 40
f5 = mp.sqrt(5)
ph = (1 + f5) / 2


def prob(n, k):
    """Leb{N_n = k}: the words with k symbols 0 and j = n - k symbols 1, no two of them adjacent, weighted by Proposition 10.2(e) of Part III."""
    j = n - k
    c = lambda i: comb(k - 1, i) if 0 <= i <= k - 1 else 0
    return (ph * c(j) + 2 * c(j - 1) + c(j - 2) / ph) / f5 / ph ** (n - 1)


ok('the probabilities have the sum 1', abs(mp.fsum(prob(100, k) for k in range(50, 101)) - 1) < mp.mpf(10) ** -30)


def constant(num, den):
    """Constants of (12.5): D(s) / ((2 pi p''(s))^(1/2) (1 - e^(-|s|)))."""
    t = mp.mpf(num) / den
    r = (2 * t - 1) / (1 - t)
    es = r * r / (r + 1)
    k0, ks = (ph ** 2 + 1) / (ph + 1), (r * r + es) / (r + 1)
    D = (ph * r + 1) / ((r + 1) * k0) * (r * ph + es) / ((ph + 1) * ks)
    q = min(es, 1 / es)
    rate = mp.log(ph) - (t * mp.log(t) - (1 - t) * mp.log(1 - t) - (2 * t - 1) * mp.log(2 * t - 1))
    return D / (mp.sqrt(2 * mp.pi * r * (r + 1) / (r + 2) ** 3) * (1 - q)), rate, D


c9, i9, d9 = constant(9, 10)
c6, i6, d6 = constant(6, 10)
ok('constants 1.8805 and 2.5584, D = 1.0869 and 1.1708', abs(c9 - 1.8805) < 5e-5 and abs(c6 - 2.5584) < 5e-5 and abs(d9 - 1.08692) < 5e-5 and abs(d6 - 1.17084) < 5e-5,
   f'{mp.nstr(c9, 6)}, {mp.nstr(c6, 6)}')


def error(n, num):
    """1 - (exact probability)/(asymptotic value)."""
    if num == 9:
        p, c, i = mp.fsum(prob(n, k) for k in range(9 * n // 10, n + 1)), c9, i9
    else:
        p, c, i = mp.fsum(prob(n, k) for k in range((n + 1) // 2, 6 * n // 10 + 1)), c6, i6
    return 1 - p * mp.sqrt(n) * mp.exp(n * i) / c


NS = (20, 30, 50, 100, 200, 400, 800, 1600, 3200, 6400)
e9, e6 = [(n, error(n, 9)) for n in NS], [(n, error(n, 6)) for n in NS]
Figure(5, 'fig:golden_exact_ratio').add('upper', e9, 0, 'e2').add('lower', e6, 0, 'e2').done()
ok('ratios of the table for n = 50, 100, 200, 400', [mp.nstr(1 - e[1], 4) for e in e9[2:6]] == ['0.9678', '0.9832', '0.9914', '0.9956'] and [mp.nstr(1 - e[1], 4) for e in e6[2:6]] == ['0.9309', '0.963', '0.9808', '0.9902'])
ok('n times the relative error', True, ', '.join(mp.nstr(n * e, 4) for n, e in e9) + '; ' + ', '.join(mp.nstr(n * e, 4) for n, e in e6))

# ---------------------------------------------------------------- 6. the diffeomorphisms g_delta
# g_delta(x) = C x + (delta/2 pi) sin(2 pi x_1) (1,1) and G = cos(2 pi x_2).  In the basis e_l = exp(2 pi i l.x) the operator
# h -> e^{sG} (h o g_delta) maps e_l to the sum of J_j(delta(l_1+l_2)) I_m(s) e_{C^T l + (j,m)}; it is truncated to |l_1|, |l_2| <= R.
RF = 24


def composition(d, R=RF):
    """Matrix of h -> h o g_delta."""
    L1, L2 = (x.ravel() for x in np.meshgrid(np.arange(-R, R + 1), np.arange(-R, R + 1), indexing='ij'))
    rows, cols, vals = [], [], []
    for j in range(-75, 76):
        k1, k2 = 2 * L1 + L2 + j, L1 + L2
        v = jv(j, d * (L1 + L2))
        good = (np.abs(k1) <= R) & (np.abs(k2) <= R) & (np.abs(v) > 1e-17)
        rows.append((k1[good] + R) * (2 * R + 1) + k2[good] + R)
        cols.append(np.where(good)[0])
        vals.append(v[good])
    return csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=((2 * R + 1) ** 2,) * 2)


def covariances(K, n):
    """Integrals of G (G o g^k) for the Lebesgue measure, 0 <= k <= n."""
    v = np.zeros(K.shape[0])
    o = K.shape[0] // 2                                      # the place of e_0; e_(0,1) and e_(0,-1) are its neighbours
    v[o + 1] = v[o - 1] = 0.5
    out = []
    for _ in range(n + 1):
        out.append((v[o + 1] + v[o - 1]) / 2)
        v = K @ v
    return np.array(out)


def pressure(K, s):
    """Logarithm of the largest eigenvalue of h -> e^{sG} (h o g), by iteration."""
    w, o = math.isqrt(K.shape[0]), K.shape[0] // 2
    T = toeplitz(iv(np.arange(w), s))                        # multiplication by e^{sG}: convolution in the second index
    v, old = np.zeros(w * w), 0.0
    v[o] = 1.0
    for _ in range(400):
        u = ((K @ v).reshape(w, w) @ T).ravel()
        new = u[o] / v[o]
        v = u / np.abs(u).max()
        if abs(new - old) < 1e-13 * abs(new):
            break
        old = new
    return math.log(new)


def grid_covariances(d, n, size=1024):
    """The same integrals from the values on a grid, with half of the iterates on each side."""
    t = np.arange(size) / size
    X, Y = np.meshgrid(t, t, indexing='ij')
    fw, bw, m = [np.cos(TWO * Y)], [np.cos(TWO * Y)], (n + 1) // 2
    x, y = X, Y
    for _ in range(m):
        s = y + d / TWO * np.sin(TWO * x)
        x, y = (2 * x + s) % 1.0, (x + s) % 1.0
        fw.append(np.cos(TWO * y))
    x, y = X, Y
    for _ in range(m):
        u, s = (x - y) % 1.0, 2 * y - x
        x, y = u, (s - d / TWO * np.sin(TWO * u)) % 1.0
        bw.append(np.cos(TWO * y))
    return np.array([(bw[k // 2] * fw[k - k // 2]).mean() for k in range(n + 1)])


KD = {j: composition(j / 10) for j in range(-8, 9)}
var = {}
for j, K in KD.items():
    c = covariances(K, 40)
    assert abs(c[0] - 0.5) < 1e-14 and abs(c[1] + jv(1, j / 10) / 2) < 1e-14 and abs(c[-1]) < 1e-7
    var[j] = c[0] + 2 * c[1:].sum()
ok('variance 1/2 for delta = 0, first covariance -J_1(delta)/2', abs(var[0] - 0.5) < 1e-12)
ok('asymptotic variances for delta = -0.8, -0.6, 0.6, 0.8', True, ', '.join(f'{var[j]:.4f}' for j in (-8, -6, 6, 8)))
for j in (-8, 6):
    e = np.abs(grid_covariances(j / 10, 9) - covariances(KD[j], 9)).max()
    ok(f'delta = {j / 10}: the first covariances from a grid of 1024 x 1024 points', e < 1e-6, f'{e:.1e}')
nodes = np.cos(math.pi * (np.arange(41) + 0.5) / 41)          # nodes of Chebyshev
cheb = np.polynomial.chebyshev
rate = {}
for j, (lo, hi) in ((-6, (-2.0, 2.2)), (0, (-2.4, 2.4)), (6, (-2.8, 1.9))):
    c, S = (lo + hi) / 2, (hi - lo) / 2
    P = np.array([pressure(KD[j], c + S * x) for x in nodes])
    K = composition(j / 10, 18)
    trunc = max(abs(pressure(K, s) - pressure(KD[j], s)) for s in (lo, hi))
    co = cheb.chebfit(nodes, P, 40)
    u = np.linspace(-1, 1, 61)
    s, p, dp = c + S * u, cheb.chebval(u, co), cheb.chebval(u, cheb.chebder(co)) / S
    rate[j] = [(a, b) for a, b in zip(dp, s * dp - p)]
    v2, p0 = cheb.chebval(-c / S, cheb.chebder(co, 2)) / S ** 2, cheb.chebval(-c / S, co)
    ok(f'delta = {j / 10}: second derivative of the pressure at 0 and variance', abs(v2 - var[j]) < 1e-5 and abs(p0) < 1e-8 and np.all(np.diff(dp) > 0) and trunc < 1e-8,
       f'{v2:.6f}, {var[j]:.6f}; truncation at 18 and 24: {trunc:.0e}; t from {dp[0]:.3f} to {dp[-1]:.3f}; I = {rate[j][0][1]:.3f}, {rate[j][-1][1]:.3f} there')
fig = Figure(5, 'fig:variance_family')
fig.add('variance', [(j / 10, var[j]) for j in range(-8, 9)], 1, 4)
for name, j in (('minus', -6), ('zero', 0), ('plus', 6)):
    fig.add(name, rate[j], 4, 4)
fig.done()
typed(5, [('0.2991', SIG), ('28.7098', math.log(N) / math.log(gm)), ('0.4472', k1), ('0.6833', k2), ('0.1367', k3), ('1.77', float(6400 * e9[-1][1])), ('4.01', float(6400 * e6[-1][1]))])
finish()
