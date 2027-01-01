"""Limit theorems for an automorphism of the torus: the computations of Sections 8, 10, 11, 12 and 13 of [1].

Let f be the map of the torus R^2/Z^2 with the matrix (1 1; 1 0), and let R0 and R1 be the two squares of
Adler and Weiss. N_n(x) is the number of the times 0 <= k < n at which the orbit of x is in R0. For a random
point x this number has the law of the number of symbols 0 among the first n symbols of the golden mean
shift with its measure of maximal entropy. All its probabilities are known exactly:

    P(N_n = z) = phi^(-n) / sqrt(5) ( phi^2 C(z-1, j) + 2 phi C(z-1, j-1) + C(z-1, j-2) ),   j = n - z .

[1] A. Thiam, Statistical Limit Theorems for Axiom A Diffeomorphisms, from Exponential Mixing to the Central
    Limit Theorem, Large Deviations, and Concentration Inequalities, 2026. Part V of a series.

Run:  python limit_theorems.py
"""

from math import isqrt

import numpy as np
from scipy.special import erf, gammaln, iv, jv, logsumexp

PHI = (1 + 5**0.5) / 2
MEAN = PHI / 5**0.5                                    # area of R0, 0.7236...
VAR = 1 / (5 * 5**0.5)                                 # asymptotic variance, 0.0894...
SD = VAR**0.5


# ------------------------------------------------------------- exact law of the number of visits
def log_choose(n, k):
    out = np.full(np.broadcast(n, k).shape, -np.inf)
    n, k = np.broadcast_arrays(np.asarray(n, float), np.asarray(k, float))
    i = (k >= 0) & (k <= n) & (n >= 0)
    out[i] = gammaln(n[i] + 1) - gammaln(k[i] + 1) - gammaln(n[i] - k[i] + 1)
    return out


def log_law(n):
    """log P(N_n = z) for z = 0, ..., n (n >= 2)."""
    z = np.arange(n + 1)
    j = n - z
    parts = np.stack([2 * np.log(PHI) + log_choose(z - 1, j), np.log(2 * PHI) + log_choose(z - 1, j - 1), log_choose(z - 1, j - 2)])
    return logsumexp(parts, axis=0) - n * np.log(PHI) - 0.5 * np.log(5)


def normal(x):
    return 0.5 * (1 + erf(x / 2**0.5))


def kolmogorov(n):
    """Largest distance between the distribution functions of (N_n - n MEAN) / (SD sqrt(n)) and of the normal law."""
    F = np.cumsum(np.exp(log_law(n)))
    G = normal((np.arange(n + 1) - n * MEAN) / (SD * n**0.5))
    return max(np.abs(F - G).max(), np.abs(np.r_[0, F[:-1]] - G).max())


def log_tail(n, t, side):
    """log P(N_n >= t n) for side = 1 and log P(N_n <= t n) for side = -1."""
    p, z = log_law(n), np.arange(n + 1)
    i = z >= t * n - 1e-9 if side > 0 else z <= t * n + 1e-9
    return logsumexp(p[i])


# ------------------------------------------------------------- large deviations
def entropy(t):
    """Largest entropy of an invariant measure which gives the mass t to the cylinder [0]."""
    x = lambda u: np.where(u > 0, u * np.log(np.where(u > 0, u, 1)), 0)
    return x(t) - x(1 - t) - x(2 * t - 1)


def rate(t):
    return np.log(PHI) - entropy(np.asarray(t, float))


def eigen(s):
    """Largest eigenvalue r of the operator of s 1_[0] on the functions of one symbol, with both eigenvectors."""
    M = np.array([[np.exp(s), 1.0], [np.exp(s), 0.0]])
    r = (np.exp(s) + (np.exp(2 * s) + 4 * np.exp(s)) ** 0.5) / 2
    h, v = np.array([r, np.exp(s)]), np.array([r, 1.0])
    v = v / v.sum()
    assert np.allclose(M @ h, r * h) and np.allclose(v @ M, r * v)
    return r, h / (v @ h), v


def sharp_constant(t):
    """c with P(N_n >= t n) ~ c n^(-1/2) exp(-n I(t)), and the same for P(N_n <= t n) if t is below the mean."""
    s = np.log((2 * t - 1) ** 2 / (t * (1 - t)))      # the derivative of the pressure at s is t
    (r, h, v), (_, h0, v0) = eigen(s), eigen(0.0)
    D = (v @ h0) * (v0 @ h)
    second = r * (r + 1) / (r + 2) ** 3
    return s, D, D / ((2 * np.pi * second) ** 0.5 * (1 - np.exp(-abs(s))))


def bernstein(e):
    """Exponent of the inequality (11.4) for deviations e n."""
    H = 1 / 5**0.5 + 1 / (10 * PHI)
    c = 4 * H**3 / (3 * VAR)
    return e**2 / (2 * (VAR + c * e))


# ------------------------------------------------------------- one orbit, with integers of many digits
def visits(a, b, n, spare=200):
    """The times 0 <= k < n at which the orbit of (sqrt(a), sqrt(b)) mod 1 is in R0.

    The orbit is (s_k, s_{k-1}) with s_{k+1} = s_k + s_{k-1} mod 1. An error grows like phi^k, so the
    numbers are kept with 0.6943 n + 200 binary digits; digits that are no longer needed are dropped."""
    bits = int(0.69425 * n) + spare
    s, old = (isqrt(v << (2 * bits)) & ((1 << bits) - 1) for v in (a, b))
    c = (PHI**2 + 1) ** 0.5
    side = PHI / c
    inside = np.empty(n, bool)
    block = 5000
    for start in range(0, n, block):
        mask, shift, scale = (1 << bits) - 1, bits - 60, 2.0**-60
        m = min(block, n - start)
        x = np.empty((m + 1, 1))
        x[0] = (old >> shift) * scale
        for k in range(m):
            x[k + 1] = (s >> shift) * scale
            s, old = (s + old) & mask, s
        p, q = x[1:, 0], x[:-1, 0]
        hit = np.zeros(m, bool)
        for i in range(-2, 3):
            for j in range(-2, 3):
                u, w = (PHI * (p - i) + (q - j)) / c, ((p - i) - PHI * (q - j)) / c
                hit |= (u >= 0) & (u < side) & (w >= 0) & (w < side)
        inside[start:start + m] = hit
        drop = min(int(0.69424 * m), bits - spare)
        s, old, bits = s >> drop, old >> drop, bits - drop
    return inside


def orbit(a, b, n):
    """The first n points of the orbit of (sqrt(a), sqrt(b)) mod 1, each correct to double precision."""
    bits = int(0.7 * n) + 200
    s, old = (isqrt(v << (2 * bits)) & ((1 << bits) - 1) for v in (a, b))
    x = np.empty((n, 2))
    for k in range(n):
        x[k] = (s >> (bits - 60)) * 2.0**-60, (old >> (bits - 60)) * 2.0**-60
        s, old = (s + old) & ((1 << bits) - 1), s
    return x


def chain(n, paths, rng):
    """Counting functions N_k, k = 0, ..., n, for random points: the symbols are 0...01 blocks."""
    out = np.empty((paths, n + 1), np.int32)
    for i in range(paths):
        gaps = rng.geometric(PHI**-2, int(n / 2.5))                  # zeros before the next symbol 1
        ones = np.cumsum(gaps + 1) - 1                                # places of the symbols 1, if the path starts with 0
        if rng.random() < 1 / (PHI * 5**0.5):                         # the path starts with 1
            ones = np.r_[0, ones + 1]
        a = np.ones(n, np.int32)
        a[ones[ones < n]] = 0
        out[i] = np.r_[0, np.cumsum(a)]
    return out


def longest_stays(inside):
    """max_{1 <= j <= n} L_j for n = 1, ..., where L_j is the length of the stay in R0 which begins at the time j."""
    n = len(inside)
    L = np.zeros(n + 1, int)
    for k in range(n - 1, -1, -1):
        L[k] = L[k + 1] + 1 if inside[k] else 0
    return np.maximum.accumulate(L[1:n])


# ------------------------------------------------------------- the perturbed maps of Section 13.2
class Perturbed:
    """The maps g(x1, x2) = f_C(x1, x2 + d sin(2 pi x1) / (2 pi)) with the matrix C = (2 1; 1 1), and G = cos(2 pi x2)."""
    def __init__(self, top=24):
        k = np.arange(-top, top + 1)
        self.top, self.k = top, k
        self.m1, self.m2 = (a.ravel() for a in np.meshgrid(k, k, indexing="ij"))

    def pressure(self, d, s_values, steps=4000):
        """log of the largest eigenvalue of h -> exp(s G) h(g) in the Fourier basis, for each s."""
        K, k, out, v = len(self.k), self.k, [], None
        row = self.m1 + self.m2
        # h -> h(g): the coefficient of (m1, m2) goes to the frequencies (2 m1 + m2 + j, m1 + m2) with the weight J_j
        J = jv(k[:, None] - (2 * self.m1 + self.m2), d * row)
        keep = np.abs(row) <= self.top + 12
        target = row + self.top + 12                     # rows m1 + m2, with a margin for the product with exp(s G)
        for s in s_values:
            shift = k[:, None] - np.arange(-self.top - 12, self.top + 13)
            E = iv(shift, s)
            v = np.zeros(K * K) if v is None else v
            if not v.any():
                v[(K * K) // 2] = 1.0
            old = 0.0
            for step in range(steps):
                B = np.zeros((K, 2 * self.top + 25))
                np.add.at(B.T, target[keep], (J[:, keep] * v[keep]).T)
                w = (B @ E.T).ravel()
                lam = w[(K * K) // 2] / v[(K * K) // 2]
                v = w / np.abs(w).max()
                if step > 60 and abs(lam - old) < 1e-13 * abs(lam):
                    break
                old = lam
            out.append(np.log(lam))
        return np.array(out)

    def variance(self, d, e=0.02):
        p = self.pressure(d, [-2 * e, -e, 0, e, 2 * e])
        return (-p[0] + 16 * p[1] - 30 * p[2] + 16 * p[3] - p[4]) / (12 * e * e)


def periodic_points(n, s):
    """(1/n) log of the sum of exp(s S_n G) / ((3 + sqrt 5) / 2)^n over the points with f_C^n(x) = x, for d = 0.

    It tends to the same limit as `Perturbed.pressure(0, [s])`, and it is computed in a different way."""
    M = np.linalg.matrix_power(np.array([[2, 1], [1, 1]], dtype=object), n) - np.array([[1, 0], [0, 1]], dtype=object)
    N = abs(M[0, 0] * M[1, 1] - M[0, 1] * M[1, 0])
    # the points are (p, q) / N with M (p, q) = 0 mod N; the columns of the adjugate matrix generate them
    a, b = (M[1, 1] % N, -M[1, 0] % N), (-M[0, 1] % N, M[0, 0] % N)
    k = np.arange(N // np.gcd.reduce([a[0], a[1], N]))
    x, j = np.array([(k * a[0]) % N, (k * a[1]) % N]), 1
    while x.shape[1] < N:
        new = np.array([(k * a[0] + j * b[0]) % N, (k * a[1] + j * b[1]) % N])
        x, j = np.unique(np.concatenate([x, new], axis=1), axis=1), j + 1
    S = np.zeros(N)
    for _ in range(n):
        S += np.cos(2 * np.pi * x[1] / N)
        x = np.array([(2 * x[0] + x[1]) % N, (x[0] + x[1]) % N])
    return logsumexp(s * S) / n - np.log((3 + 5**0.5) / 2)


def rate_two(t1, t2):
    """The rate function of the frequencies of the symbol 2 and of the word 22 on the full shift (Section 8.3)."""
    x = lambda a, b: np.where(a > 0, a * np.log(np.where(a > 0, a, 1) / np.where(a > 0, b, 1)), 0)
    with np.errstate(divide="ignore", invalid="ignore"):
        d = t1 - t2
        v = np.log(2) + x(t2, t1) + np.where(d > 0, d * np.log(np.where(d > 0, d * d, 1) / np.where(d > 0, t1 * (1 - t1), 1)), 0) + x(1 - 2 * t1 + t2, 1 - t1)
    return np.where((t2 >= -1e-12) & (t2 <= t1 + 1e-12) & (t2 >= 2 * t1 - 1 - 1e-12), v, np.nan)


if __name__ == "__main__":
    print(f"area of R0 {MEAN:.6f}, asymptotic variance {VAR:.6f}, standard deviation {SD:.6f}")
    print("\n     n      D_n   sqrt(n) D_n   -log P(N >= 0.9 n)/n   -log P(N <= 0.6 n)/n")
    for n in (100, 400, 1600, 6400):
        D = kolmogorov(n)
        print(f"  {n:5d}  {D:.4f}     {D * n**0.5:.3f}             {-log_tail(n, 0.9, 1) / n:.4f}                {-log_tail(n, 0.6, -1) / n:.4f}")
    print(f"  limit                                {rate(0.9):.4f}                {rate(0.6):.4f}")
    print("\nsharp asymptotics: P ~ c n^(-1/2) exp(-n I(t))")
    for t, side in ((0.9, 1), (0.6, -1)):
        s, D, c = sharp_constant(t)
        print(f"  t = {t}: s = {s:.6f}, D = {D:.4f}, c = {c:.4f}")
        for n in (50, 100, 200, 400, 6400):
            p = log_tail(n, t, side)
            q = np.log(c) - 0.5 * np.log(n) - n * rate(t)
            print(f"      n = {n:5d}   log10 P = {p / np.log(10):11.5f}   exact / asymptotic = {np.exp(p - q):.4f}   n (1 - ratio) = {n * (1 - np.exp(p - q)):.2f}")
    print("\nvariance of cos(2 pi x2) for the perturbed maps")
    g = Perturbed()
    for d in (-0.6, 0.0, 0.6):
        print(f"  d = {d:4.1f}   {g.variance(d):.4f}   1/2 - J_1(d) = {0.5 - jv(1, d):.4f}")
