"""Part V: the picture files of Figures 2, 6 and 10, and the coordinate list of Figure 4 (c).

python p5_figures.py [names]    writes them to ../Part5/figures and data  (numpy, scipy, Pillow, cairocffi, and gcc for Figures 2 and 6)"""
import ctypes
import math
import os
import re
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figtools as ft  # noqa: E402
from figtools import cmap, grey  # noqa: E402

F = ft.Part(5)
gm = (1 + math.sqrt(5)) / 2
MEAN, SIG = gm / math.sqrt(5), 5 ** -.75
LEVELS = [0, .01, .05, .1, .2, .3, .5, math.log(2)]
SHADES = [56, 46, 37, 28, 20, 12, 5]                                 # strength of the grey between two successive levels


def rate(p, q):
    """the rate function of the frequencies of the symbol 2 and of the word 22 on the full shift"""
    r, s = p - q, 1 - 2 * p + q
    L = lambda x, y: np.where(x > 1e-300, x * np.log(np.maximum(x, 1e-300) / np.maximum(y, 1e-300)), 0.)
    return math.log(2) + L(q, p) + L(r, p) + L(r, 1 - p) + L(s, 1 - p)


def level_line(c, m=181):
    """the line {I_G = c}: points on the rays from (1/2, 1/4), None where the ray leaves the triangle first"""
    out = []
    for a in np.linspace(0, 2 * math.pi, m):
        d = np.array([.5 * math.cos(a) + .5 * math.sin(a) * .5, .5 * math.sin(a)])
        o = np.array([.5, .25])
        ends = [v for v in ((0 - o[1]) / d[1] if d[1] else -1, (o[1] - o[0]) / (d[0] - d[1]) if abs(d[0] - d[1]) > 1e-12 else -1,
                            (1 - 2 * o[0] + o[1]) / (2 * d[0] - d[1]) if abs(2 * d[0] - d[1]) > 1e-12 else -1) if v > 1e-12]
        hi = min(ends)
        f = lambda t: float(rate(np.array(o[0] + t * d[0]), np.array(o[1] + t * d[1]))) - c
        if f(hi * (1 - 1e-9)) < 0:
            out.append(None)
            continue
        lo, up = 0., hi * (1 - 1e-9)
        for _ in range(60):
            mid = (lo + up) / 2
            lo, up = (mid, up) if f(mid) < 0 else (lo, mid)
        out.append((o[0] + lo * d[0], o[1] + lo * d[1]))
    return out


def vector_rate():
    """Figure 2 (b): the graph of the rate function over the triangle"""
    ft.check('figure 2: zero at (1/2, 1/4), log 2 on the upper side', abs(rate(np.array(.5), np.array(.25))) < 1e-12 and np.abs(rate(np.linspace(.01, .99, 50), np.linspace(.01, .99, 50)) - math.log(2)).max() < 1e-9)
    s = ft.Scene(az=-50, el=30, u=4.55, w=6.7, h=5.0, c=(.5, .5, 0), o=(3.35, 1.25), dpi=500, ss=3, light=(-.5, .35, .8), ao=.12, aorad=.3)
    m = s.material(amb=.70, dif=.38, spec=.06, shin=40, shadow=False)
    mt = s.material(amb=.75, dif=.3, spec=0, ao=False)
    u, w = np.meshgrid(np.linspace(0, 1, 420), np.linspace(0, 1, 420), indexing='ij')
    x, y = (1 - np.cos(np.pi * u)) / 2, (1 - np.cos(np.pi * w)) / 2
    P, Q = x * ((1 - y) * .5 + y), x * y
    zz = rate(P, Q)
    zs, base = .95, -.02
    col = np.array([grey(v) for v in SHADES])[np.clip(np.searchsorted(LEVELS, zz, 'right') - 1, 0, 6)]
    s.grid(P, Q, zz * zs, col, m)
    line = grey(100)
    for c in LEVELS[1:-1]:
        run = []
        for p in level_line(c, 361) + [None]:
            if p is None:
                if len(run) > 2:
                    s.tube([(a, b, c * zs + .001) for a, b in run], .015, line, mt, k=10)
                run = []
            else:
                run.append(p)
    V = [(0, 0), (.5, 0), (1, 1)]
    edge = lambda A, B: [(A[0] + (B[0] - A[0]) * t, A[1] + (B[1] - A[1]) * t) for t in (1 - np.cos(np.pi * np.linspace(0, 1, 200))) / 2]
    for A, B in zip(V, V[1:] + V[:1]):
        s.tube([(a, b, float(rate(np.array(a), np.array(b))) * zs) for a, b in edge(A, B)], .026, grey(100), mt)
        s.tube([(a, b, base) for a, b in (A, B)], .017, grey(100), mt)
    s.save(F.out, 'rate_surface.png')
    at = lambda x, y, z=0.: s.at((x, y, z * zs if z else base))
    print('     points of the picture (cm):', {k: at(*v) for k, v in dict(O=(0, 0), A=(.5, 0), B=(1, 1), top=(.5, .5, math.log(2)), O1=(0, 0, math.log(2)), A1=(.5, 0, math.log(2)), B1=(1, 1, math.log(2)), zero=(.5, .25, 1e-9)).items()})
    # the points of the level lines nearest to the right-hand side of the picture
    q = {c: max((p for p in level_line(c, 361) if p), key=lambda p: float(re.findall(r'[-\d.]+', str(s.at((p[0], p[1], c * zs))))[0])) for c in LEVELS[1:-1]}
    print('     right ends of the level lines:', {c: s.at((p[0], p[1], c * zs)) for c, p in q.items()})


def log_law(n):
    """log Leb{N_n = k}, 0 <= k <= n: words with k symbols 0 and n - k isolated symbols 1, for the Markov chain with the
    transition probabilities 1/phi (0 -> 0), 1/phi^2 (0 -> 1), 1 (1 -> 0) and the stationary vector (phi/sqrt 5, 1 - phi/sqrt 5)"""
    from scipy.special import gammaln
    k = np.arange(n + 1)
    j, l, out = n - k, math.log(gm), np.full(n + 1, -np.inf)
    for s in (0, 1):
        for e in (0, 1):
            B = j + 1 - s - e                                        # number of the blocks of symbols 0
            on = (j >= max(s, e)) & (B >= 0) & ((B == 0) == (k == 0)) & ((k == 0) | (B <= k))
            if s + e == 2 and n > 1:
                on &= j != 1
            c = np.where(k > 0, gammaln(np.maximum(k, 1)) - gammaln(np.maximum(B, 1)) - gammaln(np.maximum(k - B + 1, 1)), 0.)
            out = np.logaddexp(out, np.where(on, math.log(1 - MEAN if s else MEAN) + c - l * (k - B) - 2 * l * (j - s), -np.inf))
    return out


def kolmogorov():
    """Figure 4 (c): the graph of sqrt n (F_n - Phi) for n = 400, a list of coordinates"""
    from scipy.special import erf
    Phi = lambda x: .5 * (1 + erf(np.asarray(x) / math.sqrt(2)))
    n = 400
    p = np.exp(log_law(n))
    ft.check('figure 4: total mass 1', abs(p.sum() - 1) < 1e-9)
    c = np.cumsum(p)
    X = (np.arange(n + 1) - n * MEAN) / (SIG * math.sqrt(n))
    g, D = [], 0.
    for k in range(n):
        a, b = max(X[k], -4), min(X[k + 1], 4)
        if a < b:
            y = np.linspace(a, b, 5)
            z = math.sqrt(n) * (c[k] - Phi(y))
            D = max(D, np.abs(z).max())
            g += list(zip(y, z))
    ft.check('figure 4: the largest value for n = 400 is the entry 0.7106', abs(D - .7106) < 2e-4, f'{D:.5f}')
    with open(F.data('part5_figure4_difference.txt'), 'w') as f:
        f.write(' '.join('(%.4f,%.4f)' % q for q in g) + '\n')


def sample_paths():
    """Figure 6 (a): 40 paths of the rescaled counting process of the stationary Markov chain"""
    n, m = 10 ** 6, 40
    w, h = 5.6, 4.7
    ts = np.arange(1, 401).astype(np.int32) * (n // 400)
    fn = ft.compiled('fields', '-fopenmp').visits
    fn.argtypes = [ctypes.c_int, ctypes.c_double, ctypes.c_double, ft._pi, ctypes.c_int, ctypes.c_uint64, ft._pi]
    N = np.zeros((m, len(ts)), np.int32)
    fn(m, 1 / gm, MEAN, ts, len(ts), 20261226, N)
    Z = (N - ts * MEAN) / (SIG * math.sqrt(n))
    ft.check('figure 6: the standard deviation of the 40 values at t = 1 is near 1', .7 < Z[:, -1].std() < 1.3, '%.3f' % Z[:, -1].std())
    v = ft.Vector(F.out, 'sample_paths.pdf', w, h, 0, 1, -2.25, 2.25)
    for z in Z:
        P = np.stack([np.r_[0, ts / n], np.r_[0, z]], 1)
        v.poly([tuple(q) for q in P], None, grey(54), .5, 1, close=False)
    v.close()


def variance_rates():
    """Figure 10 (c): the rate functions of G = cos(2 pi x_2) for g_delta(x) = C x + (delta/2 pi) sin(2 pi x_1) (1,1), 33 values of delta; the
    pressure is the logarithm of the largest eigenvalue of h -> e^(sG) (h o g_delta) on the trigonometric polynomials of degree at most R"""
    from scipy.linalg import toeplitz
    from scipy.sparse import csr_matrix
    from scipy.special import iv, jv
    R = 18
    W = 2 * R + 1

    def composition(d):
        L1, L2 = (x.ravel() for x in np.meshgrid(np.arange(-R, R + 1), np.arange(-R, R + 1), indexing='ij'))
        r, c, v = [], [], []
        for j in range(-60, 61):
            k1, k2 = 2 * L1 + L2 + j, L1 + L2
            b = jv(j, d * (L1 + L2))
            g = (np.abs(k1) <= R) & (np.abs(k2) <= R) & (np.abs(b) > 1e-17)
            r.append((k1[g] + R) * W + k2[g] + R)
            c.append(np.where(g)[0])
            v.append(b[g])
        return csr_matrix((np.concatenate(v), (np.concatenate(r), np.concatenate(c))), shape=(W * W,) * 2)

    def pressure(K, S):
        """for all s in S"""
        T = np.array([toeplitz(iv(np.arange(W), s)) for s in S])
        v = np.zeros((W * W, len(S)))
        o = W * W // 2
        v[o] = 1.
        old = np.zeros(len(S))
        for _ in range(500):
            u = np.einsum('ijs,sjk->iks', (K @ v).reshape(W, W, len(S)), T).reshape(W * W, len(S))
            new = u[o] / v[o]
            v = u / np.abs(u).max(0)
            if np.abs(new / old - 1).max() < 1e-12 if old.all() else False:
                break
            old = new
        return np.log(new)
    cheb = np.polynomial.chebyshev
    x = np.cos(math.pi * (np.arange(41) + .5) / 41)
    D = np.linspace(-.8, .8, 33)
    fam, var = [], []
    for d in D:
        lo, hi = np.interp(d, [-.8, -.6, 0, .6, .8], [-1.9, -2.0, -2.4, -2.8, -2.9]), np.interp(d, [-.8, -.6, 0, .6, .8], [2.1, 2.2, 2.4, 1.9, 1.8])
        c, S = (lo + hi) / 2, (hi - lo) / 2
        co = cheb.chebfit(x, pressure(composition(d), c + S * x), 40)
        u = np.linspace(-1, 1, 121)
        s_, p, dp = c + S * u, cheb.chebval(u, co), cheb.chebval(u, cheb.chebder(co)) / S
        fam.append(np.stack([dp, s_ * dp - p], 1))
        var.append(float(cheb.chebval(-c / S, cheb.chebder(co, 2)) / S ** 2))
    ft.check('figure 10: the variances for delta = -0.8, 0, 0.8', max(abs(var[0] - 1.1483), abs(var[16] - .5), abs(var[32] - .2417)) < 6e-4, ' '.join('%.4f' % var[i] for i in (0, 16, 32)))
    w, h = 9.2, 4.2
    v = ft.Vector(F.out, 'variance_rates.pdf', w, h, -.88, .98, 0, .52)
    for i in np.argsort(-np.abs(D)):
        v.poly([tuple(q) for q in fam[i] if q[1] < .56], None, cmap('family', .5 + D[i] / 1.6), .8, 1, close=False)
    v.close()
    F.out.bar('bar_family_v.png', cmap('family', np.linspace(0, 1, 256)))


if __name__ == '__main__':
    ft.run({'vector_rate': vector_rate,
            'kolmogorov': kolmogorov,
            'sample_paths': sample_paths,
            'variance_rates': variance_rates})
