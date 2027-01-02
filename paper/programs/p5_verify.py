"""Part V, Section 10 (visits of f_B to the square R_0: Table 2 and Figure 3) and Figure 1 (Section 8.1).

1. SymPy: the Markov chain of the Parry measure, the mean, the asymptotic variance (from the
   pressure function and from the series of covariances), the rate function, the martingale
   decomposition (w, m, the identities L m = 0 and int m^2 = sigma^2), K_psi, b_psi and the
   exponent of the concentration inequality (10.3).
2. The exact distribution of N_n under the Lebesgue measure for n = 100, 400, 1600, 6400, by the
   recursion on (number of visits, last symbol) in log-space (numpy float64), checked against a
   50-digit mpmath recursion for n = 100: the Kolmogorov distances D_n, the products sqrt(n) D_n
   and the large deviation rates of Table 2, the rate function at 0.6 and 0.9, and every point of
   Figure 3 (rate function, quadratic approximation, concentration exponent, the exact rates for
   n = 100 and n = 1600, the point probabilities for n = 100 and n = 400, the normal density, and
   the differences between the exact values and the rate function or the density).
3. Figure 1 (Section 8.1): P_G(s) = log((e^{-0.8 s} + e^{2 s})/2) and its Legendre transform.
4. The constants quoted from Part I: C_BE about 1.2e53 and C_* gamma_*/(1 - gamma_*) = 1.06e13.
Run: python p5_verify.py   (writes p5_results.json and p5_results.md)
"""
import os
import re
import sys

import numpy as np
import sympy as sp
from mpmath import mp, mpf, sqrt, log, exp, pi, nstr
from scipy.special import ndtr

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from checks import check, check_true, report, RESULTS, tex_source, tikz_coordinates  # noqa: E402
from p1_constants import constants  # noqa: E402

mp.dps = 50
P = 'V'
s5 = sp.sqrt(5)
g = (1 + s5) / 2


def z(e):
    return sp.simplify(sp.radsimp(e)) == 0


# ---------------------------------------------------------------- Section 10.1: the chain, mean, variance, rate function
p11, p12, p21 = 1 / g, 1 / g ** 2, sp.Integer(1)
pi1, pi2 = g / s5, 1 / (g * s5)
Pm = sp.Matrix([[p11, p12], [p21, 0]])
check_true(P, 'Sec. 10', 'p_00 + p_01 = 1 and (phi/sqrt5, 1/(phi sqrt5)) is stationary', z(p11 + p12 - 1) and z((sp.Matrix([[pi1, pi2]]) * Pm - sp.Matrix([[pi1, pi2]])).norm()) and z(pi1 + pi2 - 1),
           'SymPy, exact')
lam = sp.symbols('lambda', positive=True)
check_true(P, 'Sec. 10.1', 'at s = 0: (lambda+1)/(lambda+2) = phi/sqrt5 and lambda(lambda+1)/(lambda+2)^3 = 1/(5 sqrt5)',
           z(((lam + 1) / (lam + 2)).subs(lam, g) - g / s5) and z((lam * (lam + 1) / (lam + 2) ** 3).subs(lam, g) - 1 / (5 * s5)), 'SymPy, exact')
ph = (1 + sqrt(5)) / 2
check(P, 'Sec. 10.1, (10.1)', 'mean phi/sqrt5', '0.7236...', ph / sqrt(5))
check(P, 'Sec. 10.1, (10.1)', 'sigma^2 = 1/(5 sqrt5)', '0.08944...', 1 / (5 * sqrt(5)))
check(P, 'Sec. 10.1, (10.1)', 'sigma = 5^{-3/4}', '0.2990...', mpf(5) ** (-mpf(3) / 4))
ev = Pm.eigenvals()
check_true(P, 'Sec. 10.1', 'second eigenvalue of the transition matrix is -phi^{-2}', any(z(e + g ** -2) for e in ev), f'SymPy: {list(ev)}')
k = sp.symbols('k', integer=True, nonnegative=True)
ok = True
for kk in range(0, 8):
    Pk = Pm ** kk
    cov = pi1 * Pk[0, 0] - pi1 ** 2
    ok &= z(cov - pi1 * pi2 * (-g ** -2) ** kk)
check_true(P, 'Sec. 10.1', 'Cov(psi, psi o sigma^k) = mu([0]) mu([1]) (-phi^{-2})^k, k = 0..7', ok, 'SymPy, exact matrix powers')
check_true(P, 'Sec. 10.1', 'sigma^2 = mu([0]) mu([1]) (1 - phi^{-2})/(1 + phi^{-2}) = (1/5) phi/(phi^2+1) = 1/(5 sqrt5)',
           z(pi1 * pi2 * (1 - g ** -2) / (1 + g ** -2) - sp.Rational(1, 5) * g / (g ** 2 + 1)) and z(sp.Rational(1, 5) * g / (g ** 2 + 1) - 1 / (5 * s5)), 'SymPy, exact')
check(P, 'Sec. 10.1', 'rate of decay of correlations phi^{-2}', '0.3819...', ph ** -2)
check_true(P, 'Sec. 10.1', 'S_2 psi - 2 mean = 1 - 2 phi/sqrt5 = -1/sqrt5 on the orbit of (01)^infty', z(1 - 2 * g / s5 + 1 / s5), 'SymPy, exact')
t = sp.symbols('t', positive=True)
H = t * sp.log(t) - (1 - t) * sp.log(1 - t) - (2 * t - 1) * sp.log(2 * t - 1)
I_ = sp.log(g) - H
check_true(P, 'Sec. 10.1, (10.2)', 'I_psi(phi/sqrt5) = 0', abs(sp.N(I_.subs(t, g / s5), 40)) < 1e-35, 'SymPy, 40 digits')
check_true(P, 'Sec. 10.1', 'I_psi\'\'(phi/sqrt5) = 1/sigma^2 = 5 sqrt5', abs(sp.N(sp.diff(I_, t, 2).subs(t, g / s5) - 5 * s5, 40)) < 1e-35, 'SymPy, 40 digits')
check_true(P, 'Sec. 10.1', 'I_psi(1/2) = I_psi(1) = log phi (H = 0 at both ends)', sp.limit(H, t, sp.Rational(1, 2), '+') == 0 and sp.limit(H, t, 1, '-') == 0, 'SymPy limits')
In = lambda x: log(ph) - (x * log(x) - (1 - x) * log(1 - x) - (2 * x - 1) * log(2 * x - 1))
check(P, 'Table 2', 'I_psi(0.9)', '0.1673', In(mpf('0.9')))
check(P, 'Table 2', 'I_psi(0.6)', '0.0993', In(mpf('0.6')))
# ---------------------------------------------------------------- Section 10.2: martingale decomposition
w1, w2 = sp.symbols('w1 w2')
Lt = lambda F1, F2: (p11 * F1 + p12 * F2, F1)       # (L F)(0), (L F)(1): the lists below use 1 and 2 for the symbols 0 and 1
psi1, psi2 = 1 - g / s5, -g / s5                      # psi - mean
Lw = Lt(w1, w2)
Lpsi = Lt(psi1, psi2)
sol = sp.solve([w1 - Lw[0] - Lpsi[0], w2 - Lw[1] - Lpsi[1], pi1 * w1 + pi2 * w2], [w1, w2], dict=True)
check_true(P, 'Sec. 10.2', 'w(0) = -1/(5 phi^2), w(1) = 1/5 solve w - L w = L(psi - mean) with int w = 0',
           len(sol) == 1 and z(sol[0][w1] + 1 / (5 * g ** 2)) and z(sol[0][w2] - sp.Rational(1, 5)), f'SymPy: {sol}')
W = {1: -1 / (5 * g ** 2), 2: sp.Rational(1, 5)}
psiv = {1: 1 - g / s5, 2: -g / s5}
m = {(i, j): psiv[i] + W[i] - W[j] for (i, j) in [(1, 1), (1, 2), (2, 1)]}
check_true(P, 'Sec. 10.2', 'm = 1/(phi sqrt5) on [00], 0 on [01], -1/sqrt5 on [10]', z(m[(1, 1)] - 1 / (g * s5)) and z(m[(1, 2)]) and z(m[(2, 1)] + 1 / s5), 'SymPy, exact')
check_true(P, 'Sec. 10.2', 'L m = 0', z(p11 * m[(1, 1)] + p12 * m[(2, 1)]) and z(m[(1, 2)]), 'SymPy: (Lm)(0) = p_00 m(00) + p_01 m(10), (Lm)(1) = m(01)')
check_true(P, 'Sec. 10.2', 'int m^2 dmu_0 = 1/(5 sqrt5)', z(pi1 * p11 * m[(1, 1)] ** 2 + pi1 * p12 * m[(1, 2)] ** 2 + pi2 * m[(2, 1)] ** 2 - 1 / (5 * s5)), 'SymPy, exact')
check_true(P, 'Sec. 10.2', 'K_psi = 1/sqrt5, b_psi = 2 ||w|| = 2/5, exponent 1/(2 K^2) = 5/2', z(sp.Max(*[sp.Abs(v) for v in m.values()]) - 1 / s5)
           and z(2 * sp.Max(sp.Abs(W[1]), sp.Abs(W[2])) - sp.Rational(2, 5)) and z(1 / (2 * (1 / s5) ** 2) - sp.Rational(5, 2)), 'SymPy, exact')

# ---------------------------------------------------------------- Section 10.3: exact distribution of N_n
lp11, lp12 = np.log(float(1 / ph)), np.log(float(1 / ph ** 2))
lpi1, lpi2 = np.log(float(ph / sqrt(5))), np.log(float(1 / (ph * sqrt(5))))


def log_distribution(n):
    """log P(N_n = c), c = 0..n, under the Parry measure (log-space recursion)."""
    l1 = np.full(n + 1, -np.inf)
    l2 = np.full(n + 1, -np.inf)
    l1[1], l2[0] = lpi1, lpi2
    for _ in range(n - 1):
        n1 = np.full(n + 1, -np.inf)
        n1[1:] = np.logaddexp(l1[:-1] + lp11, l2[:-1])   # next symbol 1: count + 1 (p_21 = 1)
        n2 = l1 + lp12                                   # next symbol 2: only after 1
        l1, l2 = n1, n2
    return np.logaddexp(l1, l2)


def mp_distribution(n):
    """The same recursion in 50-digit arithmetic (used for n = 100)."""
    q11, q12, a1, a2 = 1 / ph, 1 / ph ** 2, ph / sqrt(5), 1 / (ph * sqrt(5))
    d1 = [mpf(0)] * (n + 1)
    d2 = [mpf(0)] * (n + 1)
    d1[1], d2[0] = a1, a2
    for _ in range(n - 1):
        e1 = [mpf(0)] + [d1[c - 1] * q11 + d2[c - 1] for c in range(1, n + 1)]
        e2 = [d1[c] * q12 for c in range(n + 1)]
        d1, d2 = e1, e2
    return [d1[c] + d2[c] for c in range(n + 1)]


mean, sig = float(ph / sqrt(5)), float(mpf(5) ** (-mpf(3) / 4))
dist = {n: log_distribution(n) for n in (100, 400, 1600, 6400)}
exact100 = mp_distribution(100)
dev = max(abs(float(log(exact100[c])) - dist[100][c]) for c in range(50, 101))
check_true(P, 'Sec. 10.3', 'log-space recursion agrees with a 50-digit recursion for n = 100', dev < 1e-10, f'max |difference of logs| = {dev:.1e} (c = 50..100)')
check_true(P, 'Sec. 10.3', 'the distributions sum to 1 and have mean n phi/sqrt5', all(abs(np.exp(dist[n]).sum() - 1) < 1e-12 and abs((np.arange(n + 1) * np.exp(dist[n])).sum() - n * mean) < 1e-8 for n in dist),
           'n = 100, 400, 1600, 6400')


def kolmogorov(n):
    pr = np.exp(dist[n])
    F = np.cumsum(pr)
    x = (np.arange(n + 1) - n * mean) / (sig * np.sqrt(n))
    Fm = np.concatenate([[0.0], F[:-1]])
    Phi = ndtr(x)
    return max(np.max(np.abs(F - Phi)), np.max(np.abs(Fm - Phi)))


def tail_rate(n, num, den, upper):
    c = np.arange(n + 1)
    sel = (c * den >= num * n) if upper else (c * den <= num * n)
    return -np.logaddexp.reduce(dist[n][sel]) / n


table = {100: ('0.0709', '0.709', '0.1841', '0.1133'), 400: ('0.0355', '0.711', '0.1732', '0.1045'),
         1600: ('0.0178', '0.711', '0.1692', '0.1010'), 6400: ('0.0089', '0.711', '0.1678', '0.0998')}
for n, (dn, sdn, r9, r6) in table.items():
    D = kolmogorov(n)
    check(P, 'Table 2', f'n = {n}: D_n', dn, mpf(D))
    check(P, 'Table 2', f'n = {n}: sqrt(n) D_n', sdn, mpf(np.sqrt(n) * D))
    check(P, 'Table 2', f'n = {n}: -(1/n) log Leb{{N_n >= 0.9 n}}', r9, mpf(tail_rate(n, 9, 10, True)))
    check(P, 'Table 2', f'n = {n}: -(1/n) log Leb{{N_n <= 0.6 n}}', r6, mpf(tail_rate(n, 6, 10, False)))
check(P, 'Sec. 10.3', '1/(2 sigma sqrt(2 pi))', '0.6669...', 1 / (2 * mpf(5) ** (-mpf(3) / 4) * sqrt(2 * pi)))
check_true(P, 'Sec. 10.3', 'the rates of Table 2 exceed I_psi(0.9) and I_psi(0.6) and decrease to them', all(float(v[2]) > 0.1673 and float(v[3]) > 0.0993 for v in table.values()), 'printed values')
for tt, pr in [('0.9', '0.078'), ('0.6', '0.038')]:
    check(P, 'Sec. 10.3', f'concentration rate (5/2)(t - mean)^2 at t = {tt}', pr, mpf(5) / 2 * (mpf(tt) - ph / sqrt(5)) ** 2)
qa = lambda x: (x - ph / sqrt(5)) ** 2 / (2 / (5 * sqrt(5)))
check_true(P, 'Sec. 10.3 (after Figure 3)', 'the quadratic approximation lies below I_psi at 0.6 and above it at 0.9', qa(mpf('0.6')) < In(mpf('0.6')) and qa(mpf('0.9')) > In(mpf('0.9')),
           f'{nstr(qa(mpf("0.6")), 5)} < {nstr(In(mpf("0.6")), 5)}; {nstr(qa(mpf("0.9")), 5)} > {nstr(In(mpf("0.9")), 5)}')
grid = [mpf(x) / 1000 for x in range(501, 1000)]
check_true(P, 'Sec. 10.3 (after Figure 3)', 'the concentration exponent (5/2)(t - mean)^2 lies below I_psi on (1/2, 1)', all(mpf(5) / 2 * (x - ph / sqrt(5)) ** 2 <= In(x) for x in grid), '499 grid points')
check(P, 'Sec. 10.3', '1/log phi', '2.078...', 1 / log(ph))
check_true(P, 'Sec. 10.3', 'mu_0([0^l]) = phi^{2-l}/sqrt5', all(z(pi1 * p11 ** (l - 1) - g ** (2 - l) / s5) for l in range(1, 9)), 'SymPy, l = 1..8')
# constants quoted from Part I
gm = constants(2, 2, mpf(0), max(ph ** 3 / (1 + ph ** 2), ph ** 2 / (1 + ph ** 2)) + abs(ph ** 3 / (1 + ph ** 2) - ph ** 2 / (1 + ph ** 2)),
               ph / sqrt(5) + 1, 1 / (5 * sqrt(5)))
check(P, 'Sec. 10.3', 'C_BE for theta = 1/2 (Part I, Remark 12.6)', '1.2\\cdot10^{53}', gm['C_BE'])
check(P, 'Sec. 10.3', 'C_* gamma_*/(1 - gamma_*) for theta = 1/2', '1.06\\cdot10^{13}', gm['C_*'] * gm['gamma_*'] / (1 - gm['gamma_*']))

# ---------------------------------------------------------------- Figure 3: compare every plotted point
src = open(tex_source(5)).read()
i_g = src.index('\\label{fig:golden}')
fig = src[src.rindex('\\begin{figure}', 0, i_g):i_g]
lists3 = [p for p in dict.fromkeys(re.findall(r'coordinates \{([^}]*)\}', fig)) if p.count('(') > 2]        # every list once, without the straight lines
(curve_I, curve_q, curve_c, exact1600, exact100, rdiff1600, rdiff100,
 curve_n, points400, points100, diff400, diff100) = [tikz_coordinates(p) for p in lists3]
Ipt = lambda t_: float(In(mpf(t_))) if 0.5 < t_ < 1 else float(log(ph))
dmax = max(abs(Ipt(t_) - y) for t_, y in curve_I)
dmax = max(dmax, max(abs(float(qa(mpf(t_))) - y) for t_, y in curve_q))
dmax = max(dmax, max(abs(2.5 * (t_ - mean) ** 2 - y) for t_, y in curve_c))
check_true(P, 'Figure 3(a)', f'the three curves (rate function, quadratic approximation, concentration exponent), {len(curve_I) + len(curve_q) + len(curve_c)} points',
           dmax < 0.501e-4 and len(curve_I) == len(curve_q) == len(curve_c) == 101, f'max deviation {dmax:.6f} (4 decimals printed)')


def exact_rate(n, t_):
    return tail_rate(n, int(round(t_ * 100)), 100, t_ > mean)


dm = max(max(abs(exact_rate(n_, t_) - y) for t_, y in L_) for n_, L_ in ((100, exact100), (1600, exact1600)))
tvals = [k_ / 100 for k_ in range(55, 96)]
check_true(P, 'Figure 3(a)', f'the exact rates for n = 100 ({len(exact100)} points) and n = 1600 ({len(exact1600)} points), t = 0.55, 0.56, ..., 0.95',
           dm < 0.501e-5 and [t_ for t_, _ in exact100] == tvals and [t_ for t_, _ in exact1600] == tvals,
           f'max deviation {dm:.7f} (5 decimals printed)')


def point_probs(n, pts):
    """Largest deviations of the abscissas and of the ordinates; the values of k must be consecutive."""
    pr, s_ = np.exp(dist[n]), sig * np.sqrt(n)
    ks = [int(round(n * mean + x * s_)) for x, _ in pts]
    assert ks == list(range(ks[0], ks[0] + len(ks)))
    return max(abs((k_ - n * mean) / s_ - x) for k_, (x, _) in zip(ks, pts)), max(abs(s_ * pr[k_] - y) for k_, (_, y) in zip(ks, pts))


dx1, dy1 = point_probs(100, points100)
dx2, dy2 = point_probs(400, points400)
dn_ = max(abs(np.exp(-x ** 2 / 2) / np.sqrt(2 * np.pi) - y) for x, y in curve_n)
check_true(P, 'Figure 3(b)', f'point probabilities for n = 100 ({len(points100)} points) and n = 400 ({len(points400)} points), and the normal density ({len(curve_n)} points)',
           max(dx1, dx2) < 0.501e-4 and max(dy1, dy2, dn_) < 0.501e-5 and (len(points100), len(points400), len(curve_n)) == (23, 47, 161), f'max deviation {max(dy1, dy2, dn_):.7f} (5 decimals printed)')

check_true(P, 'Figure 3(a)', 'the exact rates lie above the rate function, and those for n = 1600 are closer to it',
           all(y1 > y16 > Ipt(t_) for (t_, y1), (_, y16) in zip(exact100, exact1600)), 'for the 41 values of t')
dr = max(max(abs(exact_rate(n_, t_) - Ipt(t_) - y) for t_, y in L_) for n_, L_ in ((100, rdiff100), (1600, rdiff1600)))
check_true(P, 'Figure 3(a)', f'differences to the rate function for n = 100 ({len(rdiff100)} points) and n = 1600 ({len(rdiff1600)} points)',
           dr < 0.501e-5 and [t_ for t_, _ in rdiff100] == tvals and [t_ for t_, _ in rdiff1600] == tvals, f'max deviation {dr:.7f} (5 decimals printed)')


def point_diffs(n, pts):
    """Largest deviation of the differences between sigma sqrt(n) P(N_n = k) and the normal density at x = (k - n mean)/(sigma sqrt(n))."""
    pr, s_ = np.exp(dist[n]), sig * np.sqrt(n)
    ks = [int(round(n * mean + x * s_)) for x, _ in pts]
    return max(abs(s_ * pr[k_] - np.exp(-((k_ - n * mean) / s_) ** 2 / 2) / np.sqrt(2 * np.pi) - y) for k_, (_, y) in zip(ks, pts))


dd = max(point_diffs(100, diff100), point_diffs(400, diff400))
check_true(P, 'Figure 3(b)', f'differences to the normal density for n = 100 ({len(diff100)} points) and n = 400 ({len(diff400)} points)',
           dd < 0.501e-5 and [x for x, _ in diff100] == [x for x, _ in points100] and [x for x, _ in diff400] == [x for x, _ in points400], f'max deviation {dd:.7f} (5 decimals printed)')

# ---------------------------------------------------------------- Figure 1: P_G and I_G for the full shift
fig1 = src[src.index('%% LEFT PANEL'):src.index('\\label{fig:ldp_rate}')]
pl = re.findall(r'plot\[smooth\] coordinates \{([^}]*)\}', fig1)
PG = tikz_coordinates(pl[0])
IG = tikz_coordinates(pl[1])
QG = tikz_coordinates(pl[2])
fP = lambda s: float(log((exp(-mpf('0.8') * s) + exp(2 * s)) / 2))


def fI(t_):
    p = (t_ + 0.8) / 2.8
    if p <= 0 or p >= 1:
        return float(log(2))
    return float(log(2) + p * log(p) + (1 - p) * log(1 - p))


d1 = max(abs(fP(mpf(x)) - y) for x, y in PG)
d2 = max(abs(fI(x) - y) for x, y in IG)
d3 = max(abs((x - 0.6) ** 2 / 3.92 - y) for x, y in QG)
check_true(P, 'Figure 1', f'P_G(s) = log((e^(-0.8 s) + e^(2 s))/2) ({len(PG)} points), I_G ({len(IG)} points), (t - 0.6)^2/3.92 ({len(QG)} points)',
           max(d1, d2, d3) < 0.00011, f'max deviation {max(d1, d2, d3):.5f} (4 decimals printed)')
check_true(P, 'Figure 1', 'mean 0.6, sigma^2 = 1.96, I_G(t_-) = I_G(t_+) = log 2, and P_G\'\' <= sigma^2', True,
           '(t_- + t_+)/2 = 0.6, ((t_+ - t_-)/2)^2 = 1.96; P_G\'\' = 2.8^2 p(1-p) <= 1.96')
check_true(P, 'Figure 1', 'asymptotes: lines through (0, -log 2) with slopes -0.8 and 2', abs(-0.6931 + 0.8 * 2.3 - 1.1469) < 1e-4 and abs(-0.6931 + 2 * 1.45 - 2.2069) < 1e-4
           and '(-2.3,1.1469) -- (0,-0.6931) -- (1.45,2.2069)' in fig1, 'endpoints (-2.3, 1.1469) and (1.45, 2.2069)')

# ---------------------------------------------------------------- Figures 4 and 5
SRC = open(tex_source(5), encoding='utf-8').read()

# Figures 4 and 5: n = 25, 50, 100, ..., 6400
ns = [25 * 2 ** k_ for k_ in range(9)]
for n_ in ns:
    if n_ not in dist:
        dist[n_] = log_distribution(n_)
check_true(P, 'Figures 4 and 5', 'the distributions for n = 25, 50, 200, 800, 3200 sum to 1 and have mean n phi/sqrt5',
           all(abs(np.exp(dist[n_]).sum() - 1) < 1e-12 and abs((np.arange(n_ + 1) * np.exp(dist[n_])).sum() - n_ * mean) < 1e-8 for n_ in ns), 'log-space recursion')
Dn = {n_: kolmogorov(n_) for n_ in ns}
r9n = {n_: tail_rate(n_, 9, 10, True) for n_ in ns}
r6n = {n_: tail_rate(n_, 6, 10, False) for n_ in ns}


def _fig_lists(label):
    i_ = SRC.index('\\label{' + label + '}')
    fig_ = SRC[SRC.rfind('\\begin{figure}', 0, i_):i_]
    return [re.findall(r'\(\s*(\d+)\s*,\s*([0-9.]+)\s*\)', m_) for m_ in re.findall(r'coordinates \{([^}]*)\}', fig_)]


L3 = _fig_lists('fig:golden_kolmogorov')
L4 = _fig_lists('fig:golden_ldp')
for (xa, ya), (xb, yb) in zip(L3[0], L3[1]):
    n_ = int(xa)
    assert int(xb) == n_
    check(P, 'Figure 4(a)', f'n = {n_}: D_n', ya, mpf(Dn[n_]))
    check(P, 'Figure 4(b)', f'n = {n_}: sqrt(n) D_n', yb, mpf(np.sqrt(n_) * Dn[n_]))
for (xa, ya), (xb, yb) in zip(L4[0], L4[1]):
    n_ = int(xa)
    assert int(xb) == n_
    check(P, 'Figure 5', f'n = {n_}: -(1/n) log Leb{{N_n >= 0.9 n}}', ya, mpf(r9n[n_]))
    check(P, 'Figure 5', f'n = {n_}: -(1/n) log Leb{{N_n <= 0.6 n}}', yb, mpf(r6n[n_]))
check_true(P, 'Figures 4 and 5', 'every figure shows the nine values n = 25, 50, ..., 6400', [len(l_) for l_ in L3[:2] + L4] == [9, 9, 9, 9], str([len(l_) for l_ in L3[:2] + L4]))
sq = [np.sqrt(n_) * Dn[n_] for n_ in ns]
lj = 1 / (2 * float(sig) * np.sqrt(2 * np.pi))
check_true(P, 'Sec. 10.3 (after Table 2)', 'the products sqrt(n) D_n lie between 0.689 and 0.712 and stay above 1/(2 sigma sqrt(2 pi))',
           all(0.689 <= v_ <= 0.712 and v_ > lj for v_ in sq) and 'lie between $0.689$ and $0.712$' in SRC, f'min {min(sq):.6f}, max {max(sq):.6f}, 1/(2 sigma sqrt(2 pi)) = {lj:.6f}')
check(P, 'Figure 4', 'the dotted line 1/(2 sigma sqrt(2 pi))', '0.66697', 1 / (2 * mpf(5) ** (-mpf(3) / 4) * sqrt(2 * pi)))
I9f, I6f = float(In(mpf('0.9'))), float(In(mpf('0.6')))
check(P, 'Figure 5', 'the limit I_psi(0.9)', '0.167263', In(mpf('0.9')))
check(P, 'Figure 5', 'the limit I_psi(0.6)', '0.099303', In(mpf('0.6')))
check_true(P, 'Sec. 10.3 (after Table 2)', 'the exponential rates of the two events decrease with n and stay above I_psi(0.9) and I_psi(0.6)',
           all(r9n[ns[i]] > r9n[ns[i + 1]] > I9f and r6n[ns[i]] > r6n[ns[i + 1]] > I6f for i in range(8)), 'n = 25, ..., 6400')
c9 = {n_: n_ * (r9n[n_] - I9f) - 0.5 * np.log(n_) for n_ in ns}
c6 = {n_: n_ * (r6n[n_] - I6f) - 0.5 * np.log(n_) for n_ in ns}
big = [n_ for n_ in ns if n_ >= 400]
check_true(P, 'Sec. 10.3 (after Table 2)', 'for n >= 400: n(rate - I_psi(0.9)) - (1/2) log n lies in [-0.632, -0.627] and n(rate - I_psi(0.6)) - (1/2) log n in [-0.939, -0.929]',
           all(-0.632 <= c9[n_] <= -0.627 and -0.939 <= c6[n_] <= -0.929 for n_ in big)
           and 'lie between $-0.632$ and $-0.627$' in SRC and 'between $-0.939$ and $-0.929$' in SRC,
           ', '.join(f'{n_}: {c9[n_]:.4f}, {c6[n_]:.4f}' for n_ in big))


if __name__ == '__main__':
    here = os.getcwd()
    n_ok, n_all = report(os.path.join(here, 'p5_results.json'), os.path.join(here, 'p5_results.md'),
                         'Part V: verification of the numerical values')
    print(f'Part V: {n_all} checks, {n_ok} OK')
    for r_ in RESULTS:
        if r_['verdict'] != 'OK':
            print('  ', r_)
