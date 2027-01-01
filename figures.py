"""Draws the figures of the folder figures/ from the tables of data/. Run:  python figures.py"""

import pathlib

import numpy as np
import pandas as pd
from scipy.interpolate import CubicSpline

import limit_theorems as L
from plotstyle import *

HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE / "figures"
C = (L.PHI**2 + 1) ** 0.5
A, B = L.PHI / C, 1 / C                                          # sides of the two squares


def table(name):
    return pd.read_csv(HERE / "data" / f"{name}.csv")


def finish(fig, name):
    OUT.mkdir(exist_ok=True)
    fig.savefig(OUT / f"{name}.png")
    plt.close(fig)


def corner(u, s):
    """The point of the plane with the coordinates u, s along the expanding and the contracting direction."""
    return np.array([(L.PHI * u + s) / C, (u - L.PHI * s) / C])


def rectangle(u0, u1, s0, s1):
    return corner(np.array([u0, u1, u1, u0]), np.array([s0, s0, s1, s1]))


SHIFT = np.array([2.05, -0.42])                                  # place of the images in the second panel
SQUARES = (rectangle(0, A, 0, A), rectangle(A, A + B, 0, B))


def partition():
    fig = plt.figure(figsize=(10.6, 4.72))
    left, right = axes(fig, 0.55, 0.95, 3.35, 3.35), axes(fig, 4.55, 0.95, 5.85, 3.35)
    tint = ("#D3EBF9", "#FBE3D9")
    for Q, color in zip(SQUARES, tint):
        for i in range(-2, 3):
            for j in range(-2, 3):
                left.fill(Q[0] + i, Q[1] + j, fc=color, ec="white", lw=1.2)
    x = L.orbit(2, 3, 1500)
    p = (x[:, None, :] - np.stack(np.meshgrid(range(-2, 3), range(-2, 3)), -1).reshape(-1, 2)).reshape(-1, 2)
    u, s = (L.PHI * p[:, 0] + p[:, 1]) / C, (p[:, 0] - L.PHI * p[:, 1]) / C
    hit = ((u >= 0) & (u < A) & (s >= 0) & (s < A)).reshape(1500, 25).any(1)
    for h, color in ((hit, SKY), (~hit, CORAL)):
        left.plot(*x[h].T, "o", ms=2.5, mew=0, color=color)
    left.set(xlim=(0, 1), ylim=(0, 1), aspect="equal", xticks=[0, 0.5, 1], yticks=[0, 0.5, 1], xlabel="$x_1$", ylabel="$x_2$")
    left.set_title("(a) 1500 points of an orbit on the torus")
    left.grid(False)
    f = np.array([[1, 1], [1, 0]])
    for Q, color, edge in zip(SQUARES, tint, (SKY, CORAL)):
        right.fill(*Q, fc=color, ec=edge, lw=1.6)
        image = f @ Q + SHIFT[:, None]
        right.fill(*image, fc=color, ec=edge, lw=1.6)
    for Q, name in zip(SQUARES, ("$R_0$", "$R_1$")):
        right.text(*Q.mean(1), name, ha="center", va="center", fontsize=14)
        right.text(*((f @ Q).mean(1) + SHIFT), "$f($" + name + "$)$", ha="center", va="center", fontsize=14)
    right.annotate("", (1.86, -0.25), (1.26, -0.25), arrowprops=dict(arrowstyle="-|>,head_length=0.5,head_width=0.2", lw=1.2, color=GRAY))
    right.text(1.56, -0.17, "$f$", ha="center", fontsize=14)
    right.set(xlim=(-0.1, 4.02), ylim=(-1.05, 1.31), aspect="equal")
    right.axis("off")
    right.set_title("(b) the two squares and their images in the plane")
    key(fig, [area(tint[0], "$R_0$, area 0.7236", edgecolor=SKY), area(tint[1], "$R_1$, area 0.2764", edgecolor=CORAL),
              dots(SKY, "times with $f^k(x)$ in $R_0$"), dots(CORAL, "times with $f^k(x)$ in $R_1$")], 4, 5.3, 0.38)
    finish(fig, "partition")


def law():
    d = table("law_of_visits")
    fig = plt.figure(figsize=(10.6, 4.3))
    a, b = axes(fig, 0.75, 1.15, 4.2, 2.75), axes(fig, 6.05, 1.15, 4.2, 2.75)
    e = d[d.n == 50]
    a.bar(e.k, e.probability, width=0.82, color="#BFE2F6", ec=SKY, lw=0.8)
    z = np.linspace(20, 50, 500)
    g = np.exp(-((z - 50 * L.MEAN) ** 2) / (2 * L.VAR * 50)) / (2 * np.pi * L.VAR * 50) ** 0.5
    a.plot(z, g, color=CORAL)
    a.set(xlim=(26.5, 46.5), ylim=(0, 0.205), xticks=range(28, 47, 2), yticks=[0, 0.05, 0.1, 0.15, 0.2], xlabel="$k$", ylabel="probability of $N_{50}=k$", title="(a) law of the number of visits, $n=50$")
    x = np.linspace(-4, 4, 400)
    b.fill_between(x, np.exp(-x * x / 2) / (2 * np.pi) ** 0.5, color="#FCE9E1", lw=0)
    b.plot(x, np.exp(-x * x / 2) / (2 * np.pi) ** 0.5, color=CORAL)
    for n, color, size in ((800, LEAF, 3.2), (200, SAND, 4.6), (50, SKY, 6.5)):
        e = d[d.n == n]
        b.plot(e.x, e.sigma_sqrt_n_probability, "o", color=color, ms=size, mew=0)
    b.set(xlim=(-4, 4), ylim=(0, 0.43), yticks=[0, 0.1, 0.2, 0.3, 0.4], xlabel=r"$x=(k-0.7236\,n)/(0.2991\,\sqrt{n})$", ylabel=r"$0.2991\,\sqrt{n}\;$ times the probability", title="(b) three values of $n$ on one scale")
    key(fig, [area("#BFE2F6", "exact law, $n=50$", edgecolor=SKY), line(CORAL, "normal density"), dots(SKY, "$n=50$", 6.5), dots(SAND, "$n=200$", 5), dots(LEAF, "$n=800$", 4)], 5, 5.3, 0.38)
    finish(fig, "law_of_visits")


def rate():
    d = table("exact_rates")
    fig = plt.figure(figsize=(10.6, 4.6))
    a, b = axes(fig, 0.75, 1.45, 5.2, 2.8), axes(fig, 7.05, 1.45, 3.2, 2.8)
    t = np.linspace(0.5, 1, 801)
    a.plot(t, L.rate(t), color=SKY, lw=5, alpha=0.55)
    a.plot(t, (t - L.MEAN) ** 2 / (2 * L.VAR), color=LILAC, ls=DASH)
    a.plot(t, 10 / L.PHI**2 * (t - L.MEAN) ** 2, color=AQUA)
    a.plot(t, 2.5 * (t - L.MEAN) ** 2, color=AQUA, ls=(0, (1.2, 1.8)))
    for n, color, size in ((25, SAND, 3.6), (100, CORAL, 3.6), (400, LEAF, 3.0)):
        e = d[d.n == n]
        a.plot(e.t, e.exact, "o", ms=size, mew=0, color=color)
        b.plot(e.t, e.exact - e.rate, "-o", ms=size, mew=0, lw=1.0, color=color)
    e = d[d.n == 1600]
    b.plot(e.t, e.exact - e.rate, "-", lw=1.5, color=SKY)
    a.set(xlim=(0.5, 1), ylim=(0, 0.48), xlabel="$t$", ylabel="exponential rate", title="(a) rate function and exact rates")
    b.set(xlim=(0.5, 1), ylim=(0, 0.072), xlabel="$t$", ylabel="exact rate minus $I(t)$", title="(b) the difference for finite $n$")
    key(fig, [line(SKY, "rate function $I(t)$", 5, alpha=0.55), line(LILAC, "quadratic approximation", style=DASH), line(AQUA, "exponent of (10.3), improved"), line(AQUA, "exponent of (10.3)", style=(0, (1.2, 1.8))),
              dots(SAND, "exact, $n=25$", 5), dots(CORAL, "exact, $n=100$", 5), dots(LEAF, "exact, $n=400$", 5), line(SKY, "exact, $n=1600$, in (b)", 1.3)], 4, 5.3, 0.72)
    finish(fig, "rate_function")


def distance():
    d = table("kolmogorov_distance")
    fig = plt.figure(figsize=(10.6, 4.2))
    a, b, c = axes(fig, 0.8, 1.15, 2.9, 2.7), axes(fig, 4.55, 1.15, 2.45, 2.7), axes(fig, 7.85, 1.15, 2.45, 2.7)
    n = np.geomspace(20, 8000, 50)
    a.loglog(n, 0.711 * n**-0.5, color=LIGHT, lw=5)
    a.loglog(d.n, d.D, "-o", color=SKY, ms=5.5, mew=0)
    slope(a, 120, 0.028, 6, -0.5, "", below=True)
    a.text(103, 0.0175, r"$-\frac{1}{2}$", ha="right", va="center", fontsize=13)
    a.set(xlim=(20, 8000), ylim=(0.006, 0.2), xlabel="$n$", ylabel="Kolmogorov distance $D_n$", title="(a) distance to the normal law")
    b.semilogx(d.n, d.sqrt_n_D, "-o", color=SKY, ms=5.5, mew=0)
    b.axhline(0.711, color=LIGHT, lw=3, zorder=1)
    b.axhline(1 / (2 * L.SD * (2 * np.pi) ** 0.5), color=CORAL, ls=DASH)
    b.set(xlim=(20, 8000), ylim=(0.655, 0.72), xlabel="$n$", ylabel=r"$\sqrt{n}\,D_n$", title="(b) the constant")
    for name, t, color in (("rate_of_N_ge_0.9n", 0.9, LEAF), ("rate_of_N_le_0.6n", 0.6, LILAC)):
        c.semilogx(d.n, d[name], "-o", color=color, ms=5.5, mew=0)
        c.axhline(L.rate(t), color=color, lw=4, alpha=0.3)
    c.set(xlim=(20, 8000), ylim=(0.08, 0.265), xlabel="$n$", ylabel="exponential rate", title="(c) two rare events")
    key(fig, [line(SKY, "exact values", marker="o", ms=5.5, mew=0), line(LIGHT, r"$0.711\,n^{-1/2}$", 5), line(CORAL, "half of the largest jump", style=DASH),
              line(LEAF, r"$N_n\geq 0.9\,n$", marker="o", ms=5.5, mew=0), line(LILAC, r"$N_n\leq 0.6\,n$", marker="o", ms=5.5, mew=0)], 5, 5.3, 0.38)
    finish(fig, "kolmogorov_distance")


def orbits():
    d, sim, q, stay = table("orbit_counts"), table("simulated_counts"), table("iterated_logarithm"), table("longest_stays")
    names, colors = ("sqrt2_sqrt3", "sqrt2_sqrt7", "sqrt3_sqrt7"), (SKY, CORAL, LEAF)
    fig = plt.figure(figsize=(10.6, 6.9))
    a, b, c = axes(fig, 0.8, 4.0, 9.45, 2.5), axes(fig, 0.8, 1.05, 4.5, 2.15), axes(fig, 6.35, 1.05, 3.9, 2.15)
    n = d.n.iloc[-1]
    t = d.n / n
    for k, color in ((2, "#FBF3E1"), (1, "#F8E8C6")):
        a.fill_between(t, -k * L.SD * t**0.5, k * L.SD * t**0.5, color=color, lw=0)
    for name in sim.columns[1:]:
        a.plot(t, (sim[name] - sim.n * L.MEAN) / n**0.5, color=LIGHT, lw=0.55)
    for name, color in zip(names, colors):
        a.plot(t, (d[name] - d.n * L.MEAN) / n**0.5, color=color, lw=1.5)
    a.set(xlim=(0, 1), ylim=(-0.78, 0.78), xlabel="$t=k/n$", ylabel=r"$(N_k-0.7236\,k)/\sqrt{n}$", title="(a) rescaled counting process, $n=10^6$")
    for name, color in zip(names, colors):
        b.semilogx(q.n, q[name], color=color, lw=1.4)
        c.step(stay.n, stay[name], where="post", color=color, lw=1.5)
    for s in (-1, 1):
        b.axhline(s * L.SD, color=LILAC, ls=DASH, lw=1.5)
    b.set(xlim=(100, n), ylim=(-0.38, 0.38), xlabel="$n$", ylabel="quotient", title="(b) law of the iterated logarithm")
    c.semilogx(stay.n, stay.log_n_over_log_phi, color=GRAY, ls=DASH, lw=1.4)
    c.set(xlim=(2, n), ylim=(0, 32), xlabel="$n$", ylabel="longest stay in $R_0$", title="(c) longest stay up to the time $n$")
    key(fig, [line(SKY, r"orbit of $(\sqrt{2},\sqrt{3})$"), line(CORAL, r"orbit of $(\sqrt{2},\sqrt{7})$"), line(LEAF, r"orbit of $(\sqrt{3},\sqrt{7})$"), line(LIGHT, "40 simulated paths", 1.2),
              area("#F8E8C6", "one standard deviation"), area("#FBF3E1", "two standard deviations"), line(LILAC, r"$\pm\,0.2991$", style=DASH), line(GRAY, r"$\log n/\log\varphi$", style=DASH)], 4, 5.3, 0.55)
    finish(fig, "orbits")


def sharp():
    d = table("large_deviations")
    fig = plt.figure(figsize=(10.6, 4.1))
    a, b = axes(fig, 0.8, 1.1, 4.3, 2.65), axes(fig, 6.15, 1.1, 4.1, 2.65)
    n = np.linspace(15, 420, 300)
    for name, t, color in (("N_ge_0.9n", 0.9, SKY), ("N_le_0.6n", 0.6, CORAL)):
        c = L.sharp_constant(t)[2]
        a.plot(n, (np.log(c) - 0.5 * np.log(n) - n * L.rate(t)) / np.log(10), color=color, alpha=0.55, lw=2.4)
        e = d[d.n <= 400]
        a.plot(e.n, e[f"log10_exact_{name}"], "o", color=color, ms=6.5, mew=0)
        b.loglog(d.n, 1 - d[f"ratio_{name}"], "-o", color=color, ms=5.5, mew=0)
        b.loglog(d.n, {0.9: 1.77, 0.6: 4.01}[t] / d.n, color=color, lw=6, alpha=0.25)
    a.set(xlim=(0, 420), ylim=(-33, 1), xlabel="$n$", ylabel="$\\log_{10}$ of the probability", title="(a) exact probabilities and sharp asymptotics")
    slope(b, 400, 0.02, 5, -1, "", below=False)
    b.text(2150, 0.0095, "$-1$", ha="left", va="center")
    b.set(xlim=(15, 9000), ylim=(1.5e-4, 0.4), xlabel="$n$", ylabel="relative error", title="(b) error of the asymptotic values")
    key(fig, [dots(SKY, r"$N_n\geq 0.9\,n$, exact", 6.5), line(SKY, "asymptotic value", 2.4, alpha=0.55), dots(CORAL, r"$N_n\leq 0.6\,n$, exact", 6.5), line(CORAL, "asymptotic value", 2.4, alpha=0.55)], 4, 5.3, 0.36)
    finish(fig, "large_deviations")


def two(view=(30, -65)):
    fig = plt.figure(figsize=(10.6, 4.9))
    a, b = axes(fig, 0.75, 1.15, 3.9, 3.3), axes(fig, 5.05, 0.55, 5.3, 4.4, projection="3d", computed_zorder=False)
    levels = [0, 0.01, 0.05, 0.1, 0.2, 0.3, 0.5, np.log(2)]
    g = np.linspace(0, 1, 801)
    X, Y = np.meshgrid(g, g)
    Z = L.rate_two(X, Y)
    shades = LIGHTMAP(np.linspace(0, 1, len(levels) - 1))
    a.contourf(X, Y, Z, levels=levels, colors=shades)
    a.contour(X, Y, Z, levels=levels[1:-1], colors="white", linewidths=1.1)
    a.plot([0, 0.5, 1, 0], [0, 0, 1, 0], color=GRAY, lw=1)
    a.plot(g, g * g, color=CORAL, ls=DASH)
    a.plot(0.5, 0.25, "o", color=CORAL, ms=8, mec="white", mew=1)
    a.set(xlim=(0, 1), ylim=(0, 1), xlabel="$t_1$, frequency of the symbol 2", ylabel="$t_2$, frequency of the word 22", title="(a) level lines")
    # the triangle with the vertices (0, 0), (1/2, 0), (1, 1), divided by lines from the side t2 = t1
    r, w = np.meshgrid(np.linspace(0, 1, 141), np.linspace(0, 1, 121), indexing="ij")
    low = np.maximum(2 * r - 1, 0)
    T2 = low + (r - low) * w
    Z = np.nan_to_num(L.rate_two(r, T2), nan=np.log(2))
    which = np.clip(np.digitize(Z, levels) - 1, 0, len(levels) - 2)
    floor = -0.55
    b.contourf(X, Y, L.rate_two(X, Y), levels=levels, colors=shades, offset=floor, zorder=0)
    b.contour(X, Y, L.rate_two(X, Y), levels=levels[1:-1], colors="white", linewidths=0.9, offset=floor, zorder=1)
    b.plot([0, 0.5, 1, 0], [0, 0, 1, 0], floor, color=GRAY, lw=0.8, zorder=1)
    b.plot([0.5, 0.5], [0.25, 0.25], [floor, 0], color=CORAL, lw=1.0, ls=(0, (2, 2)), zorder=2)
    b.plot_surface(r, T2, Z, facecolors=lit(shades[which], r, T2, Z, light=(0.2, -0.75, 0.6), dark=0.88), rstride=1, cstride=1, linewidth=0, antialiased=False, shade=False)
    for level in levels[1:-1]:
        for path in a.contour(X, Y, L.rate_two(X, Y), levels=[level], alpha=0).get_paths():
            for seg in path.to_polygons(closed_only=False):
                b.plot(*seg.T, L.rate_two(*seg.T), color="white", lw=1.1, zorder=5)
    b.plot(g, g * g, L.rate_two(g, g * g), color=CORAL, lw=1.9, ls=DASH, zorder=6)
    b.plot([0.5], [0.25], [0], "o", color=CORAL, ms=8, mec="white", mew=1, zorder=7)
    b.set(xlim=(0, 1), ylim=(0, 1), zlim=(floor, 0.7))
    space(b, (1, 1, 0.95), 0.98, view, ([0, 0.5, 1], [0.5, 1], [0, 0.2, 0.4, 0.6]), ("$t_1$", "$t_2$", "rate"), (2, 2, 4))
    fig.text(7.9 / 10.6, 4.57 / 4.9, "(b) graph of the rate function", ha="center", fontsize=12.5)
    names = ["0", "0.01", "0.05", "0.1", "0.2", "0.3", "0.5", "log 2"]
    key(fig, [area(c, f"{p} to {q}") for c, p, q in zip(shades, names[:-1], names[1:])] + [line(CORAL, "Bernoulli measures, $t_2=t_1^2$", style=DASH), dots(CORAL, "zero of the rate function, (1/2, 1/4)", 8)], 5, 5.3, 0.56)
    finish(fig, "two_frequencies")


def perturbed():
    v, r = table("variance_perturbed"), table("rate_perturbed")
    fig = plt.figure(figsize=(10.6, 4.55))
    a, b = axes(fig, 0.35, 1.0, 2.9, 2.9), axes(fig, 4.1, 1.0, 2.55, 2.9)
    c = axes(fig, 6.72, 0.50, 3.62, 3.9, projection="3d", computed_zorder=False)
    # image of a grid of the unit square under the shear x2 -> x2 + d sin(2 pi x1) / (2 pi)
    d, s = 0.6, np.linspace(0, 1, 200)
    for k in np.linspace(0, 1, 13):
        a.plot(np.full_like(s, k), s + d * np.sin(2 * np.pi * k) / (2 * np.pi), color=SAND, lw=1.1)
        a.plot(s, k + d * np.sin(2 * np.pi * s) / (2 * np.pi), color=SKY, lw=1.1)
    a.set(xlim=(-0.02, 1.02), ylim=(-0.12, 1.12), aspect="equal", xticks=[0, 0.5, 1], yticks=[0, 0.5, 1], title=r"(a) a grid after the shear, $\delta=0.6$")
    a.grid(False)
    b.plot(v.delta, v.half_minus_J1, color=LIGHT, lw=5)
    b.plot(v.delta, v.variance, "-o", color=SKY, ms=4.5, mew=0)
    b.set(xlim=(-0.85, 0.85), ylim=(0, 1.2), xlabel=r"$\delta$", ylabel=r"asymptotic variance of $\cos(2\pi x_2)$", title="(b) asymptotic variance")
    # for each delta the values t with rate <= 0.5, in 129 steps
    top, w, T, Z = 0.5, np.linspace(0, 1, 129), [], []
    for _, e in r.groupby("delta"):
        fine = np.linspace(e.t.min(), e.t.max(), 4001)
        I = CubicSpline(e.t, e.rate)(fine)
        good = fine[(I <= top) & (fine >= -0.62)]
        T.append(good[0] + w * (good[-1] - good[0]))
        Z.append(np.interp(T[-1], fine, I))
    T, Z = np.array(T), np.array(Z)
    D = np.repeat(np.sort(r.delta.unique())[:, None], len(w), 1)
    c.plot_surface(T, D, Z, facecolors=lit(LIGHTMAP(np.clip(Z / top, 0, 1)), T, D, Z, dark=0.84), rstride=1, cstride=1, linewidth=0, antialiased=False, shade=False)
    for value, color in ((-0.6, CORAL), (0.0, "#6F7C85"), (0.6, LILAC)):
        k = np.abs(D[:, 0] - value).argmin()
        c.plot(T[k], D[k], Z[k] + 0.004, color=color, lw=2.0, zorder=5)
    c.set(xlim=(-0.65, 0.85), ylim=(-0.8, 0.8), zlim=(0, top))
    space(c, (1, 1, 0.72), 0.93, (30, -58), ([-0.5, 0, 0.5], [-0.8, 0, 0.8], [0, 0.25, 0.5]), ("$t$", r"$\delta$", ""), (2, 2, 0))
    fig.text(8.75 / 10.6, 4.1 / 4.55, r"(c) rate function for each $\delta$", ha="center", fontsize=12.5)
    key(fig, [line(SKY, "computed variance", marker="o", ms=4.5, mew=0), line(LIGHT, r"$1/2-J_1(\delta)$", 5), line(CORAL, r"$\delta=-0.6$"), line("#6F7C85", r"$\delta=0$"), line(LILAC, r"$\delta=0.6$")], 5, 5.3, 0.36)
    finish(fig, "perturbed_maps")


if __name__ == "__main__":
    for picture in (partition, law, rate, distance, orbits, sharp, two, perturbed):
        picture()
        print("figures/" + picture.__name__)
