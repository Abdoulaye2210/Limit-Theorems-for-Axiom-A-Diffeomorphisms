"""Compares the numbers printed in the paper with the values computed here. Run:  python check_tables.py"""

import csv
import pathlib

import numpy as np
from scipy.special import jv

import limit_theorems as L

ROWS = []


def compare(place, quantity, printed, value):
    """`printed` is the number as in the paper; three dots at its end mean that the decimals are cut off, not rounded."""
    cut = printed.endswith("...")
    text = printed.removesuffix("...")
    mantissa, _, power = text.partition("e")
    unit = 10.0 ** (int(power or 0) - len(mantissa.partition(".")[2]))
    good = abs(value - float(text)) <= (1.0 if cut else 0.5) * unit * (1 + 1e-9)
    ROWS.append((place, quantity, printed, f"{value:.8g}", "yes" if good else "NO"))


def table_2():
    printed = {100: ("0.0709", "0.709", "0.1841", "0.1133"), 400: ("0.0355", "0.711", "0.1732", "0.1045"),
               1600: ("0.0178", "0.711", "0.1692", "0.1010"), 6400: ("0.0089", "0.711", "0.1678", "0.0998")}
    for n, (d, c, p, q) in printed.items():
        D = L.kolmogorov(n)
        compare("Table 2", f"D_n, n = {n}", d, D)
        compare("Table 2", f"sqrt(n) D_n, n = {n}", c, D * n**0.5)
        compare("Table 2", f"-log P(N_n >= 0.9 n) / n, n = {n}", p, -L.log_tail(n, 0.9, 1) / n)
        compare("Table 2", f"-log P(N_n <= 0.6 n) / n, n = {n}", q, -L.log_tail(n, 0.6, -1) / n)
    compare("Table 2", "I(0.9)", "0.1673", float(L.rate(0.9)))
    compare("Table 2", "I(0.6)", "0.0993", float(L.rate(0.6)))


def table_3():
    printed = {50: ("6.005e-5", "0.9678", "2.350e-3", "0.9309"), 100: ("1.006e-8", "0.9832", "1.199e-5", "0.9630"),
               200: ("3.906e-16", "0.9914", "4.204e-10", "0.9808"), 400: ("8.219e-31", "0.9956", "7.110e-19", "0.9902")}
    for n, row in printed.items():
        for (t, side, name), exact, ratio in zip(((0.9, 1, ">= 0.9 n"), (0.6, -1, "<= 0.6 n")), row[::2], row[1::2]):
            p = L.log_tail(n, t, side)
            q = np.log(L.sharp_constant(t)[2]) - 0.5 * np.log(n) - n * L.rate(t)
            compare("Table 3", f"P(N_n {name}), n = {n}", exact, np.exp(p))
            compare("Table 3", f"exact / asymptotic, N_n {name}, n = {n}", ratio, np.exp(p - q))


def constants():
    compare("Section 10.3", "1 / (2 sigma sqrt(2 pi))", "0.6669...", 1 / (2 * L.SD * (2 * np.pi) ** 0.5))
    compare("Section 12.2", "D for t = 0.9", "1.0869...", L.sharp_constant(0.9)[1])
    compare("Section 12.2", "D for t = 0.6", "1.1708...", L.sharp_constant(0.6)[1])
    compare("(12.5)", "constant for N_n >= 0.9 n", "1.8805", L.sharp_constant(0.9)[2])
    compare("(12.5)", "constant for N_n <= 0.6 n", "2.5584", L.sharp_constant(0.6)[2])
    g = L.Perturbed()
    compare("Section 13.2", "variance of cos(2 pi x2), delta = -0.6", "0.917", g.variance(-0.6))
    compare("Section 13.2", "variance of cos(2 pi x2), delta = 0", "0.5", g.variance(0.0))
    compare("Section 13.2", "variance of cos(2 pi x2), delta = 0.6", "0.281", g.variance(0.6))


if __name__ == "__main__":
    table_2()
    table_3()
    constants()
    with open(pathlib.Path(__file__).resolve().parent / "data" / "printed_and_computed.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["place in the paper", "quantity", "printed", "computed", "agrees"])
        w.writerows(ROWS)
    for r in ROWS:
        print(f"{r[0]:13s} {r[1]:45s} {r[2]:>11s} {r[3]:>15s}  {r[4]}")
    print(f"{sum(r[4] == 'yes' for r in ROWS)} of {len(ROWS)} printed numbers agree")
    g = L.Perturbed()
    print("\npressure for delta = 0, from the operator and from the periodic points of period 12")
    for s in (-1.0, 1.0, 2.0):
        print(f"  s = {s:4.1f}   {g.pressure(0.0, [s])[0]:.6f}   {L.periodic_points(12, s):.6f}")
