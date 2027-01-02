"""Part V, Sections 5, 11, 12 and 13: numerical checks of the results which are new in this Part.

 1. Main Theorem 5.1(b): the estimate of one gap, with the exact mixing coefficients of the golden mean shift.
 2. Theorem 11.1: the identity int F_n = 1, the bound (11.3) and the Bernstein inequality (11.4).
 3. Lemma 11.3: the maximal coupling.
 4. Theorem 11.4 and Corollary 11.5 for random Markov chains and random functions of eight symbols.
 5. Remarks 11.2(3) and 11.7(3): the constants of the example of Section 10.
 6. Theorem 12.1 for a function of three coordinates which is not arithmetic.
 7. Proposition 12.3, (12.5) and Table 3.
 8. Main Theorem 13.2: a dissipative Anosov map of the torus, with the Lebesgue measure as initial law.
 9. The inequality for the second derivative in the proof of Theorem 13.4.
Run: python p5_sharp.py   (numpy and mpmath; about ten seconds)
"""
import itertools
import math

import numpy as np
from mpmath import mp, mpf

mp.dps = 40
FAIL = []


def ok(name, cond, info=''):
    print(('ok   ' if cond else 'FAIL ') + name + ('   ' + str(info) if info != '' else ''))
    if not cond:
        FAIL.append(name)


ph = (1 + math.sqrt(5)) / 2
rng = np.random.default_rng(5)

# ------------------------------------------------------------------ 1. one gap
print('--- 1. multiple correlations')
P = np.array([[1 / ph, 1 / ph ** 2], [1.0, 0.0]])      # Parry measure of the golden mean shift
pi = np.array([ph / math.sqrt(5), 1 / (ph * math.sqrt(5))])


def words(n):
    return [w for w in itertools.product((0, 1), repeat=n) if all(not (a and b) for a, b in zip(w, w[1:]))]


def mu(w):
    p = pi[w[0]]
    for a, b in zip(w, w[1:]):
        p *= P[a, b]
    return p


def varpi(k):
    Q = np.linalg.matrix_power(P, k + 1)
    return max(abs(Q[a, b] / pi[b] - 1) for a in (0, 1) for b in (0, 1))


worst = 0
R = 3                                                   # the functions depend on the coordinates -3..3
for th in (0.3, 0.6):
    for trial in range(12):
        fs = [rng.uniform(-1, 1, (2 * R + 1, 2)) for _ in range(3)]
        for N1, N2 in ((1, 1), (2, 1), (1, 3), (3, 2)):
            L = N1 + N2 + 2 * R + 1
            W = words(L)
            M = np.array([mu(w) for w in W])
            A = np.array(W)
            cols = []
            for f, n0 in zip(fs, (0, N1, N1 + N2)):
                g = sum(th ** abs(k) * f[k + R][A[:, n0 + R + k]] for k in range(-R, R + 1))
                cols.append(g)
            # norms: sup and Hoelder seminorm for d_theta(a,b) = theta^min|k|
            norms = []
            for f in fs:
                sup = sum(th ** abs(k) * np.abs(f[k + R]).max() for k in range(-R, R + 1))
                osc = [abs(f[k + R][0] - f[k + R][1]) for k in range(-R, R + 1)]
                semi = max(sum(th ** abs(k) * osc[k + R] for k in range(-R, R + 1) if abs(k) >= j) / th ** j for j in range(0, R + 1))
                norms.append(sup + semi)
            e = [float(M @ c) for c in cols]
            lhs = abs(float(M @ (cols[0] * cols[1] * cols[2])) - e[0] * e[1] * e[2])
            bound = 0
            for i, N in enumerate((N1, N2)):
                s = sum((l + 1) * th ** l * (min(1.0, varpi(N - 1 - l)) if l < N else 1.0) for l in range(0, 80))
                bound += 4 / (1 - th) * s
            bound *= norms[0] * norms[1] * norms[2]
            worst = max(worst, lhs / bound)
ok('the sum over the gaps bounds the triple correlations (96 cases)', worst <= 1, f'largest quotient {worst:.2e}')

# ------------------------------------------------------------------ 2. Bernstein
print('--- 2. the Bernstein inequality')


def chain(P, g):
    """martingale decomposition for a function of one coordinate of a Markov chain (backward operator Q)"""
    n = len(g)
    w_, U = np.linalg.eig(P.T)
    p = np.abs(U[:, np.argmax(w_.real)].real)
    p = p / p.sum()
    Q = (p[:, None] * P).T / p[:, None]                 # Q[b,a] = P(x_0 = a | x_1 = b)
    gb = g - p @ g
    J = np.outer(np.ones(n), p)
    sol = lambda r: np.linalg.solve(np.eye(n) - Q + J, r)
    w = sol(Q @ gb)
    m = gb[:, None] + w[:, None] - w[None, :]           # m(a,b) on admissible pairs
    adm = P > 0
    v = np.array([sum(Q[b, a] * m[a, b] ** 2 for a in range(n) if adm[a, b]) for b in range(n)])
    s2 = p @ v
    w2 = sol(Q @ (v - s2))
    m2 = (v - s2)[:, None] + w2[:, None] - w2[None, :]
    K, K2 = np.abs(m[adm]).max(), np.abs(m2[adm]).max()
    H = K + K2 / (2 * K)
    B = 2 * (K2 + np.abs(w2).max())
    return dict(p=p, Q=Q, m=m, m2=m2, w=w, w2=w2, v=v, s2=s2, K=K, K2=K2, H=H, B=B, c=4 * H ** 3 / (3 * s2), adm=adm)


def mgf(P, p, F, n):
    """E exp(sum_{k<n} F(x_k, x_{k+1}))"""
    T = P * np.exp(F)
    return float(p @ np.linalg.matrix_power(T, n) @ np.ones(len(p)))


viol = 0
tight = 0
idn = 0
cases = [(P, np.array([1.0, 0.0]))]
for _ in range(40):
    k = rng.integers(2, 5)
    T = rng.dirichlet(np.ones(k) * 0.6, k) * (rng.random((k, k)) > 0.25) + 0.02
    cases.append((T / T.sum(1, keepdims=True), rng.uniform(-1, 1, k)))
for T, g in cases:
    d = chain(T, g)
    if d['s2'] < 1e-6:
        continue
    for s in np.linspace(-1 / d['H'], 1 / d['H'], 9):
        for n in (1, 2, 5, 20, 100):
            lhs = math.log(mgf(T, d['p'], np.where(d['adm'], s * d['m'], 0), n))
            rhs = s * s / 2 * (n * d['s2'] + d['B']) + 2 / 3 * n * d['H'] ** 3 * abs(s) ** 3
            viol += lhs > rhs + 1e-11
            if rhs > 0:
                tight = max(tight, lhs / rhs)
        # identity int F_n = 1 with y = s m + s^2 m'/2 and k = log L(e^y)
        y = np.where(d['adm'], s * d['m'] + s * s / 2 * d['m2'], 0)
        kk = np.log(np.array([sum(d['Q'][b, a] * math.exp(y[a, b]) for a in range(len(g)) if d['adm'][a, b]) for b in range(len(g))]))
        idn = max(idn, abs(mgf(T, d['p'], y - kk[None, :], 7) - 1))
        viol += np.any(kk > s * s / 2 * d['v'] + 2 / 3 * abs(s) ** 3 * d['H'] ** 3 + 1e-12)
ok('(11.3) and (11.5) hold for 41 chains, 9 values of s, n = 1, 2, 5, 20, 100', viol == 0, f'largest quotient of the exponents {tight:.4f}')
ok('int F_n = 1', idn < 1e-10, f'{idn:.1e}')


def logdist(n):
    l1 = np.full(n + 1, -np.inf)
    l2 = np.full(n + 1, -np.inf)
    l1[1], l2[0] = math.log(pi[0]), math.log(pi[1])
    for _ in range(n - 1):
        n1 = np.full(n + 1, -np.inf)
        n1[1:] = np.logaddexp(l1[:-1] + math.log(1 / ph), l2[:-1])
        l1, l2 = n1, l1 + math.log(1 / ph ** 2)
    return np.logaddexp(l1, l2)


d = chain(P, np.array([1.0, 0.0]))
bad = 0
best = 0
for n in (25, 100, 400, 1600):
    pr = np.exp(logdist(n))
    c = np.arange(n + 1)
    dev = np.abs(c - n * ph / math.sqrt(5))
    for t in np.linspace(0, 0.27 * n, 60):
        ex = pr[dev >= 0.4 + t].sum()
        bd = 2 * math.exp(-t * t / (2 * (n * d['s2'] + d['B'] + d['c'] * t)))
        bad += ex > bd
        if bd < 1:
            best = max(best, ex / bd)
ok('(11.4) for the example, n = 25, 100, 400, 1600', bad == 0, f'largest quotient {best:.3f}')

# ------------------------------------------------------------------ 3. maximal coupling
print('--- 3. the maximal coupling')


def couple(q, q1, k, m):
    marg = lambda r, s: r.reshape((m ** s, -1)).sum(1)
    Q = np.array([[1.0]])
    for s in range(1, k + 1):
        a, b = marg(q, s), marg(q1, s)
        a0, b0 = marg(q, s - 1), marg(q1, s - 1)
        ms, m0 = np.minimum(a, b), np.minimum(a0, b0)
        rho, rho1 = (a - ms).reshape(-1, m), (b - ms).reshape(-1, m)
        r = m0 - ms.reshape(-1, m).sum(1)
        kap = np.where(rho.sum(1, keepdims=True) > 1e-15, rho / np.maximum(rho.sum(1, keepdims=True), 1e-300), 1 / m)
        kap1 = np.where(rho1.sum(1, keepdims=True) > 1e-15, rho1 / np.maximum(rho1.sum(1, keepdims=True), 1e-300), 1 / m)
        n0 = m ** (s - 1)
        Qn = np.zeros((n0 * m, n0 * m))
        for v in range(n0):
            for v1 in range(n0):
                if v != v1:
                    Qn[v * m:(v + 1) * m, v1 * m:(v1 + 1) * m] = Q[v, v1] * np.outer(kap[v], kap1[v1])
            Qn[v * m:(v + 1) * m, v * m:(v + 1) * m] = np.diag(ms[v * m:(v + 1) * m]) + max(r[v], 0) * np.outer(kap[v], kap1[v])
        Q = Qn
    return Q


err = 0
for _ in range(30):
    m, k = 3, 4
    q, q1 = rng.dirichlet(np.ones(m ** k) * 0.3), rng.dirichlet(np.ones(m ** k) * 0.3)
    if rng.random() < 0.3:
        q1 = 0.7 * q + 0.3 * q1
    Q = couple(q, q1, k, m)
    err = max(err, np.abs(Q.sum(1) - q).max(), np.abs(Q.sum(0) - q1).max(), -Q.min())
    for s in range(k + 1):
        pre = np.arange(m ** k) // m ** (k - s)
        dis = Q[pre[:, None] != pre[None, :]].sum()
        tv = 0.5 * np.abs(q.reshape(m ** s, -1).sum(1) - q1.reshape(m ** s, -1).sum(1)).sum()
        err = max(err, abs(dis - tv))
ok('marginals, positivity and the probabilities of different initial words (30 pairs)', err < 1e-12, f'{err:.1e}')

# ------------------------------------------------------------------ 4. functions of many coordinates
print('--- 4. functions of many coordinates')


def tau(P, p, k):
    Q = (p[:, None] * P).T / p[:, None]
    Qk = np.linalg.matrix_power(Q, k + 1)
    return max(0.5 * np.abs(Qk[a] - Qk[b]).sum() for a in range(len(p)) for b in range(len(p)))


viol, tight, vd, tw = 0, 0, 0, 0
for T, g in cases[:25]:
    q = len(g)
    if q > 3:
        continue
    d = chain(T, g)
    p = d['p']
    taus = [tau(T, p, k) for k in range(200)]
    Om = 1 + sum(taus)
    # Corollary 11.5 for a function of one coordinate
    osc = d['w'].max() - d['w'].min()
    tw = max(tw, osc / ((Om - 1) * (g.max() - g.min())))
    n = 7
    W = [w for w in itertools.product(range(q), repeat=n)]
    A = np.array(W)
    M = p[A[:, 0]]
    for i in range(n - 1):
        M = M * T[A[:, i], A[:, i + 1]]
    de = rng.uniform(0, 1, n)
    # a random function with |Y(a) - Y(b)| <= sum of de_i over the places with a_i != b_i:
    # the minimum of functions c_j + sum_i de_i 1{a_i != u_j,i}
    U = [A[j] for j in rng.integers(0, len(W), 6)]
    Y = np.min([rng.uniform(0, 1) + (de * (A != u)).sum(1) for u in U], axis=0)
    Yb = M @ Y
    s2 = (de ** 2).sum()
    for s in (-3, -1, -0.3, 0.3, 1, 3):
        lhs = math.log(M @ np.exp(s * (Y - Yb)))
        rhs = s * s / 8 * Om ** 2 * s2
        viol += lhs > rhs
        tight = max(tight, lhs / rhs)
    # (11.10): conditional expectations given the coordinates from the place k on
    for k in range(n - 1):
        cond = {}
        for w, mm, yy in zip(W, M, Y):
            key = w[k:]
            a0, b0 = cond.get(key, (0.0, 0.0))
            cond[key] = (a0 + mm, b0 + mm * yy)
        om = de[k] + sum(taus[k - 1 - i] * de[i] for i in range(k))
        byc = {}
        for key, (a0, b0) in cond.items():
            if a0 > 0:
                byc.setdefault(key[1:], []).append(b0 / a0)
        vd += any(max(v) - min(v) > om + 1e-12 for v in byc.values())
ok('(11.9) for random functions of seven symbols', viol == 0, f'largest quotient of the exponents {tight:.3f}')
ok('(11.10)', vd == 0)
ok('Corollary 11.5: the oscillation of w is at most (Omega - 1) osc(g)', tw <= 1 + 1e-12, f'largest quotient {tw:.3f}')

# ------------------------------------------------------------------ 5. constants of the example
print('--- 5. constants of the example')
d = chain(P, np.array([1.0, 0.0]))
ok("L(m^2) - sigma^2 = (psi - mean)/(5 phi), m' = m/(5 phi), w' = w/(5 phi)",
   np.allclose(d['v'] - d['s2'], (np.array([1, 0]) - ph / math.sqrt(5)) / (5 * ph)) and np.allclose(d['m2'][d['adm']], d['m'][d['adm']] / (5 * ph)) and np.allclose(d['w2'], d['w'] / (5 * ph)))
ok('H = 1/sqrt5 + 1/(10 phi) = 0.5090..., B = 4/25, c = 1.9660...', abs(d['H'] - 1 / math.sqrt(5) - 1 / (10 * ph)) < 1e-14 and abs(d['B'] - 0.16) < 1e-14 and str(d['H'])[:6] == '0.5090' and str(d['c'])[:6] == '1.9660', (d['H'], d['B'], d['c']))
eps = (0.2 - d['s2']) / d['c']
ok('(11.4) is better than (10.3) for t < 0.056 n', 0.056 < eps < 0.057, f'{eps:.5f}')
Om = 1 + sum(tau(P, pi, k) for k in range(200))
ok('Omega_0 = phi', abs(Om - ph) < 1e-12, Om)
ok('fibre oscillation of m = phi/sqrt5 and the exponent 10/phi^2 = 3.819...', abs((d['m'][0, 0] - d['m'][1, 0]) - ph / math.sqrt(5)) < 1e-14 and str(10 / ph ** 2)[:5] == '3.819')


def omega_closed(th):
    a = 2 / (1 - th)
    D = 2 * mp.exp(th * a)
    De = 2 * mp.log(D) + 2 * mp.log((3 + th) / (1 - th))
    ka = mp.tanh(De / 4)
    ga = mp.sqrt(ka)
    cE = 4 * De * mp.exp(De) + 2 * D ** 5 * 4
    k0 = max(0, int(mp.ceil(mp.log(cE) / mp.log(1 / ga))))
    return ka, 1 + k0 + 1 / (1 - ga)


o1, o2 = omega_closed(mpf(1) / 2), omega_closed(mpf(10) ** -6)
ok('closed formula (11.7): 1.7e3 for theta = 1/2, less than 48 for small theta', 1650 < o1[1] < 1750 and o2[1] < 48 and o2[0] >= 0.5, (mp.nstr(o1[1], 6), mp.nstr(o2[1], 6)))

# ------------------------------------------------------------------ 6. exact asymptotics, not arithmetic
print('--- 6. exact asymptotics for a function which is not arithmetic')
vals = {(0, 0, 0): 0.9, (0, 0, 1): math.sqrt(2) - 1.6, (0, 1, 0): -math.sqrt(3) / 2, (1, 0, 0): 0.31, (1, 0, 1): math.pi / 4 - 0.5}
# G(a) = vals(a_{-1}, a_0, a_1); states = pairs (a_{k-1}, a_k); the sum over k = 0..n-1 needs a_{-1}, ..., a_n
st = [(0, 0), (0, 1), (1, 0)]
ip = {x: i for i, x in enumerate(st)}
pp = np.array([pi[a] * P[a, b] for a, b in st])


def tm(s):
    T = np.zeros((3, 3))
    for (a, b) in st:
        for c in (0, 1):
            if (b, c) in ip:
                T[ip[(a, b)], ip[(b, c)]] = P[b, c] * math.exp(s * vals[(a, b, c)])
    return T


def cumul(s):
    return math.log(max(np.linalg.eigvals(tm(s)).real))


def exact_law(n):
    """values and logarithms of the weights of S_n G.  For a given first and last pair the numbers of the five
    words are functions of n, N(010) and N(101), by counting the pairs entered and left."""
    m_ = n // 2 + 2
    W_ = np.zeros((3, 3, m_, m_))                        # first pair, present pair, N(010), N(101)
    for i in range(3):
        W_[i, i, 0, 0] = pp[i]
    for _ in range(n):
        V = np.zeros_like(W_)
        V[:, 0] += W_[:, 0] * P[0, 0]                    # 000
        V[:, 1] += W_[:, 0] * P[0, 1]                    # 001
        V[:, 2, 1:] += W_[:, 1, :-1] * P[1, 0]           # 010
        V[:, 0] += W_[:, 2] * P[0, 0]                    # 100
        V[:, 1, :, 1:] += W_[:, 2, :, :-1] * P[0, 1]     # 101
        W_ = V
    vs, ps = [], []
    n010 = np.arange(m_)[:, None]
    n101 = np.arange(m_)[None, :]
    for i in range(3):
        for j in range(3):
            n001 = n010 + (j == 1) - (i == 1) - n101
            n100 = n010 - n101 - (j == 2) + (i == 2)
            n000 = n - n001 - n010 - n100 - n101
            v = n000 * vals[(0, 0, 0)] + n001 * vals[(0, 0, 1)] + n010 * vals[(0, 1, 0)] + n100 * vals[(1, 0, 0)] + n101 * vals[(1, 0, 1)]
            sel = W_[i, j] > 0
            vs.append(v[sel])
            ps.append(W_[i, j][sel])
    vs, ps = np.concatenate(vs), np.concatenate(ps)
    o = np.argsort(vs)
    return vs[o], ps[o]


hh = 1e-4
laws = {n: exact_law(n) for n in (40, 160, 640)}
ok('the law of S_n G has total mass 1', all(abs(l[1].sum() - 1) < 1e-10 for l in laws.values()), [len(l[0]) for l in laws.values()])
# for larger s the tilted chain stays near the fixed point 0^infty, and few values of S_n G remain in a bounded interval
for s in (0.3, 0.6, -0.8):
    p0, p1, p2 = cumul(s), (cumul(s + hh) - cumul(s - hh)) / (2 * hh), (cumul(s + hh) - 2 * cumul(s) + cumul(s - hh)) / hh ** 2
    Dg = float(pp @ np.linalg.matrix_power(tm(s) / math.exp(p0), 400) @ np.ones(3))
    I = s * p1 - p0
    rows = {}
    for n, (vs, prs) in laws.items():
        asy0 = Dg / (abs(s) * math.sqrt(2 * math.pi * n * p2)) * math.exp(-n * I)
        q = []
        if s > 0:
            tail = np.concatenate([np.cumsum(prs[::-1])[::-1], [0.0]])
        else:
            tail = np.concatenate([[0.0], np.cumsum(prs)])
        for cst in np.linspace(0, 2, 81):
            if s > 0:
                ex = tail[np.searchsorted(vs, n * p1 + cst, side='left')]
            else:
                ex = tail[np.searchsorted(vs, n * p1 - cst, side='right')]
            q.append(ex / (asy0 * math.exp(-abs(s) * cst)))
        rows[n] = (np.mean(q), np.abs(np.array(q) - 1).max())
    ok(f's = {s}: exact/asymptotic for 81 values of c in [0, 2]', abs(rows[640][0] - 1) < 0.3 * abs(rows[160][0] - 1) and abs(rows[640][0] - 1) < 0.03 and rows[640][1] < rows[160][1] < rows[40][1] and rows[640][1] < 0.1,
       ' '.join(f'n={n}: mean {r[0]:.4f}, largest deviation {r[1]:.3f};' for n, r in rows.items()))

# ------------------------------------------------------------------ 7. the lattice case
print('--- 7. integer-valued functions: Table 3')
PH = (1 + mp.sqrt(5)) / 2


def eig(s):
    w = [mp.e ** s, mpf(1)]
    lam = (w[0] + mp.sqrt(w[0] ** 2 + 4 * w[0])) / 2
    h = [mpf(1), w[0] / lam]
    nu = [mpf(1), 1 / lam]
    S = nu[0] + nu[1]
    nu = [x / S for x in nu]
    c = h[0] * nu[0] + h[1] * nu[1]
    return lam, [x / c for x in h], nu


_, h0, nu0 = eig(mpf(0))


def consts(t):
    r = (2 * t - 1) / (1 - t)
    s = mp.log(r ** 2 / (r + 1))
    lam, h, nu = eig(s)
    D = (nu[0] * h0[0] + nu[1] * h0[1]) * (nu0[0] * h[0] + nu0[1] * h[1])
    return s, D, D / (mp.sqrt(2 * mp.pi * r * (r + 1) / (r + 2) ** 3) * (1 - mp.e ** (-abs(s))))


def Irate(t):
    H = lambda x: x * mp.log(x)
    return mp.log(PH) - (H(t) - H(1 - t) - H(2 * t - 1))


s9, D9, c9 = consts(mpf('0.9'))
s6, D6, c6 = consts(mpf('0.6'))
ok('s = log(64/9), D = 1.0869..., constant 1.8805; s = -log 6, D = 1.1708..., constant 2.5584',
   abs(s9 - mp.log(mpf(64) / 9)) < 1e-30 and abs(s6 + mp.log(6)) < 1e-30 and mp.nstr(D9, 5) in ('1.087', '1.0870') and str(D9).startswith('1.0869') and str(D6).startswith('1.1708')
   and abs(c9 - mpf('1.8805')) < 5e-5 and abs(c6 - mpf('2.5584')) < 5e-5, (mp.nstr(D9, 8), mp.nstr(c9, 8), mp.nstr(D6, 8), mp.nstr(c6, 8)))
ok('the negative logarithms are -0.6315... and -0.9393...', str(-mp.log(c9)).startswith('-0.6315') and str(-mp.log(c6)).startswith('-0.9393'))


def mpdist(n):
    a = [[mpf(0)] * (n + 1) for _ in range(2)]
    a[0][1], a[1][0] = PH / mp.sqrt(5), 1 / (PH * mp.sqrt(5))
    for _ in range(n - 1):
        b = [[mpf(0)] + [a[0][j - 1] / PH + a[1][j - 1] for j in range(1, n + 1)], [a[0][j] / PH ** 2 for j in range(n + 1)]]
        a = b
    return [a[0][j] + a[1][j] for j in range(n + 1)]


TAB = {50: ('6.005e-5', '0.9678', '2.350e-3', '0.9309'), 100: ('1.006e-8', '0.9832', '1.199e-5', '0.9630'),
       200: ('3.906e-16', '0.9914', '4.204e-10', '0.9808'), 400: ('8.219e-31', '0.9956', '7.110e-19', '0.9902')}
good = True
for n, row in TAB.items():
    dd = mpdist(n)
    p9 = sum(dd[(9 * n) // 10:])
    p6 = sum(dd[:(6 * n) // 10 + 1])
    q9 = p9 / (c9 * mp.e ** (-n * Irate(mpf('0.9'))) / mp.sqrt(n))
    q6 = p6 / (c6 * mp.e ** (-n * Irate(mpf('0.6'))) / mp.sqrt(n))
    good &= abs(p9 / mpf(row[0]) - 1) < 5e-4 and abs(q9 - mpf(row[1])) < 5.1e-5 and abs(p6 / mpf(row[2]) - 1) < 5e-4 and abs(q6 - mpf(row[3])) < 5.1e-5
    print('    ', n, mp.nstr(p9, 5), mp.nstr(q9, 5), mp.nstr(p6, 5), mp.nstr(q6, 5))
ok('Table 3', good)

# ------------------------------------------------------------------ 8. the volume
print('--- 8. a dissipative Anosov map, initial law = Lebesgue measure')


def fmap(x, y, e=0.25):
    t = e * np.sin(2 * np.pi * x) / (2 * np.pi)
    s = e * np.sin(2 * np.pi * y) / (4 * np.pi)
    return (2 * x + y + t) % 1.0, (x + y + s) % 1.0


def G(x, y):
    return np.cos(2 * np.pi * x) + 0.5 * np.sin(2 * np.pi * (x + 2 * y)) + 0.7 * np.cos(2 * np.pi * (x - y))


from math import erf  # noqa: E402
Phi = np.vectorize(lambda z: 0.5 * (1 + erf(z / math.sqrt(2))))
Nn = 60000
x, y = rng.random(Nn), rng.random(Nn)
xs, ys = x.copy(), y.copy()
for _ in range(60):
    xs, ys = fmap(xs, ys)
# mean and variance with respect to the SRB measure from the stationary orbits
tot, acc = 0.0, []
u, v = xs.copy(), ys.copy()
B = 50
bl = []
for b in range(20):
    s = np.zeros(Nn)
    for _ in range(B):
        s += G(u, v)
        u, v = fmap(u, v)
    bl.append(s)
bl = np.array(bl)
mean = bl.mean() / B
S = np.cumsum(bl - B * mean, axis=0)
var = (S[-1] ** 2).mean() / (20 * B)
jac = np.log(np.abs((2 + 0.25 * np.cos(2 * np.pi * u)) * (1 + 0.125 * np.cos(2 * np.pi * v)) - 1)).mean()
out = []
for n in (50, 400):
    s = np.zeros(Nn)
    u, v = x.copy(), y.copy()
    for _ in range(n):
        s += G(u, v)
        u, v = fmap(u, v)
    z = np.sort((s - n * mean) / math.sqrt(var * n))
    F = np.arange(1, Nn + 1) / Nn
    out.append((n, float(np.max(np.abs(F - Phi(z))))))
leb = float(G(x, y).mean())
ok('the mean of log|det Df| is negative and the Lebesgue mean of G differs from the mean for the SRB measure', jac < -0.005 and abs(leb - mean) > 0.02, f'{jac:.4f}; {leb:.4f}, {mean:.4f}')
ok('Kolmogorov distance of the normalized sums under the Lebesgue measure from the normal law', out[1][1] < 0.02 and out[1][1] < out[0][1] + 0.003, f'{out}, variance {var:.4f}')

# ------------------------------------------------------------------ 9. the second derivative
print('--- 9. the second derivative of a small bounded analytic function')
viol, big = 0, 0
for _ in range(400):
    s0 = rng.uniform(0.3, 2)
    M = 40
    cf = rng.uniform(-1, 1, M) * rng.random(M) ** 3
    cf = cf / max(1, np.abs(cf).sum())                  # |D| <= 1 on |s| <= s0
    a = cf * 10.0 ** -rng.uniform(0, 6)
    if rng.random() < 0.5:                              # large high-order terms, small on the real interval
        k = rng.integers(5, 30)
        T = np.polynomial.chebyshev.Chebyshev.basis(k).convert(kind=np.polynomial.Polynomial).coef
        a = np.zeros(M)
        a[:k + 1] = T / np.abs(T).sum()
    xs = np.linspace(-1, 1, 4001)
    e = np.abs(np.polyval(a[::-1], xs)).max()
    N = max(2, math.ceil(math.log2(1 / e)))
    lhs = abs(2 * a[2]) / s0 ** 2
    rhs = 16 * N ** 2 * e / s0 ** 2
    viol += lhs > rhs * (1 + 1e-9)
    big = max(big, lhs / rhs)
ok("|D''(0)| <= 16 N^2 e/s0^2 for 400 functions", viol == 0, f'largest quotient {big:.3f}')

print()
print('ALL CHECKS PASS' if not FAIL else f'FAILED: {FAIL}')
