"""Computes the tables of the folder data/. Run:  python make_data.py   (about four minutes)"""

import csv
import pathlib

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.special import jv

import limit_theorems as L

DATA = pathlib.Path(__file__).resolve().with_name("data")


def save(name, header, rows):
    DATA.mkdir(exist_ok=True)
    with open(DATA / name, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(header)
        w.writerows([[v if isinstance(v, (str, int, np.integer)) else f"{v:.10g}" for v in r] for r in rows])
    print(f"data/{name}: {len(rows)} rows")


def law():
    rows = []
    for n in (50, 200, 800):
        p = np.exp(L.log_law(n))
        rows += [(n, z, p[z], (z - n * L.MEAN) / (L.SD * n**0.5), L.SD * n**0.5 * p[z]) for z in range(n + 1) if p[z] > 1e-12]
    save("law_of_visits.csv", ["n", "k", "probability", "x", "sigma_sqrt_n_probability"], rows)


def rates():
    """Exact rates at the points t = k/n, which the numbers N_n / n can attain."""
    rows = []
    for n, step in ((25, 1), (100, 2), (400, 8), (1600, 32)):
        for k in range(n // 2 + step, n, step):
            t = k / n
            rows.append((n, k, t, -L.log_tail(n, t, 1 if t > L.MEAN else -1) / n, float(L.rate(t)), (t - L.MEAN) ** 2 / (2 * L.VAR), 2.5 * (t - L.MEAN) ** 2, 10 / L.PHI**2 * (t - L.MEAN) ** 2))
    save("exact_rates.csv", ["n", "k", "t", "exact", "rate", "quadratic_approximation", "exponent_10_3", "exponent_10_3_improved"], rows)


def distance():
    rows = []
    for n in 25 * 2 ** np.arange(9):
        D = L.kolmogorov(n)
        rows.append((int(n), D, n**0.5 * D, -L.log_tail(n, 0.9, 1) / n, -L.log_tail(n, 0.6, -1) / n))
    save("kolmogorov_distance.csv", ["n", "D", "sqrt_n_D", "rate_of_N_ge_0.9n", "rate_of_N_le_0.6n"], rows)


def sharp():
    rows = []
    for n in (20, 30, 50, 100, 200, 400, 800, 1600, 3200, 6400):
        row = [n]
        for t, side in ((0.9, 1), (0.6, -1)):
            p = L.log_tail(n, t, side)
            q = np.log(L.sharp_constant(t)[2]) - 0.5 * np.log(n) - n * L.rate(t)
            row += [p / np.log(10), q / np.log(10), np.exp(p - q)]
        rows.append(row)
    save("large_deviations.csv", ["n"] + [f"{a}_{b}" for b in ("N_ge_0.9n", "N_le_0.6n") for a in ("log10_exact", "log10_asymptotic", "ratio")], rows)


def orbits(n=10**6):
    names = ["sqrt2_sqrt3", "sqrt2_sqrt7", "sqrt3_sqrt7"]
    inside = [L.visits(a, b, n) for a, b in ((2, 3), (2, 7), (3, 7))]
    N = [np.r_[0, np.cumsum(v)] for v in inside]
    paths = L.chain(n, 40, np.random.default_rng(2026))
    k = np.arange(801) * (n // 800)
    save("orbit_counts.csv", ["n"] + names, list(zip(k, *(c[k] for c in N))))
    save("simulated_counts.csv", ["n"] + [f"path_{i + 1}" for i in range(40)], list(zip(k, *paths[:, k])))
    m = np.unique(np.round(np.geomspace(100, n, 700)).astype(int))
    quotient = [(c[m] - m * L.MEAN) / np.sqrt(2 * m * np.log(np.log(m))) for c in N]
    save("iterated_logarithm.csv", ["n"] + names, list(zip(m, *quotient)))
    m = np.unique(np.round(np.geomspace(2, n - 1, 500)).astype(int))
    stays = [L.longest_stays(v) for v in inside]
    save("longest_stays.csv", ["n"] + names + ["log_n_over_log_phi"], list(zip(m, *(s[m - 1] for s in stays), np.log(m) / np.log(L.PHI))))


def two_frequencies(m=80):
    t = np.arange(m + 1) / m
    save("rate_two_frequencies.csv", ["t1", "t2", "rate"], [(a, b, float(L.rate_two(a, b))) for a in t for b in t if 2 * a - 1 - 1e-12 <= b <= a + 1e-12])


def perturbed():
    g, s, rows, var = L.Perturbed(), np.linspace(-4.5, 4.5, 61), [], []
    for d in np.round(np.arange(-0.8, 0.801, 0.05), 2):
        p = g.pressure(d, s)
        t = CubicSpline(s, p)(s, 1)
        rows += [(d, a, b, c, a * c - b) for a, b, c in zip(s, p, t)]
        var.append((d, g.variance(d), 0.5 - jv(1, d)))
    save("rate_perturbed.csv", ["delta", "s", "pressure", "t", "rate"], rows)
    save("variance_perturbed.csv", ["delta", "variance", "half_minus_J1"], var)


if __name__ == "__main__":
    for job in (law, rates, distance, sharp, orbits, two_frequencies, perturbed):
        job()
