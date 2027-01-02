# Limit theorems for Axiom A diffeomorphisms

The paper with its programs, data, tables and figures

> Abdoulaye Thiam, **Statistical Limit Theorems for Axiom A Diffeomorphisms, from Exponential Mixing to the Central Limit Theorem, Large Deviations, and Concentration Inequalities**, preprint, January 2027. Part V of a six-part series on the thermodynamic formalism of hyperbolic dynamical systems.
>
> **[Open the paper (PDF, 85 pages)](paper/Thiam_2027_Part_V_Statistical_Limit_Theorems_for_Axiom_A_Diffeomorphisms.pdf)**

| | |
|:---|:---|
| **Comments** | 85 pages, 10 figures, 3 tables. Part V of a six-part series. This version of January 2027 is newer than the versions on arXiv |
| **Key words and phrases** | Axiom A diffeomorphisms, exponential mixing, central limit theorem, almost sure invariance principle, large deviations, concentration inequalities |
| **Subjects** | Dynamical Systems (math.DS); Mathematical Physics (math-ph); Probability (math.PR) |
| **MSC classes** | Primary 37D35; Secondary 37A25, 37D20, 60E15, 60F05, 60F10, 60F17 |
| **Cite as** | [arXiv:2604.18930](https://arxiv.org/abs/2604.18930) [math.DS] |
| **DOI** | [10.48550/arXiv.2604.18930](https://doi.org/10.48550/arXiv.2604.18930) |
| **ResearchGate** | [researchgate.net/publication/404059363](https://www.researchgate.net/publication/404059363) |
| **License** | [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) |

Author: Abdoulaye Thiam, School of Mathematics and Natural Sciences, Allen University, Columbia, SC 29204, USA, athiam@allenuniversity.edu

<p align="center"><img src="figures/partition.png" width="900" alt="The two squares of the Markov partition on the torus with 1500 points of an orbit, and their images under the map"></p>

**Figure 1.** The Markov partition of Adler and Weiss. (a) The squares $`R_{0}`$ and $`R_{1}`$ on the torus and the first 1500 points of the orbit of $`(\sqrt{2}, \sqrt{3})`$ modulo 1. (b) The squares in the plane and their images, which are stretched by $`\varphi`$ and contracted by $`1/\varphi`$.

## Abstract of the paper

We prove limit theorems for Birkhoff sums of Hölder functions with respect to equilibrium states of Hölder potentials on mixing basic sets of Axiom A diffeomorphisms and, on attractors, to the Riemannian volume. The classical theorems follow from the spectral gap of Part I and the Markov coding of Part III, with closed formulas for the constants: exponential decay of multiple correlations, ψ-mixing of Markov partitions, the central limit theorem with the Berry-Esseen bound and its local form, the almost sure invariance principle with any error exponent above one quarter, and large and moderate deviations for Birkhoff averages and empirical measures. We add the following results. Multiple correlations are bounded by a sum over the gaps between consecutive times, so that one short gap does not spoil the estimate. Birkhoff sums satisfy an inequality of Bernstein type with the asymptotic variance in the leading term, and every separately Hölder continuous function of an orbit segment satisfies one of Gaussian type; the constants are explicit, and the second inequality controls the Kantorovich distance of empirical measures to the equilibrium state. Large deviations have exact asymptotics of Bahadur-Rao type. If the initial point has an absolutely continuous distribution on the basin of an attractor, the central limit theorem, its functional form and the law of the iterated logarithm hold; the proof uses the Volume Lemma, not the absolute continuity of the stable foliation. The asymptotic variance and the rate function depend Hölder continuously on the diffeomorphism, up to a logarithmic factor for the variance. For the visits of an automorphism of the torus to a rectangle of a Markov partition all quantities are computed exactly; the closed formulas are far from sharp. This is Part V of a six-part series on the thermodynamic formalism of hyperbolic dynamical systems.

## What is computed here

The paper proves limit theorems for the sums $`S_{n} G = G + G\circ f + \dots + G\circ f^{n-1}`$ of a Hölder function along the orbits of an Axiom A diffeomorphism. In one example every quantity of these theorems can be computed: $`f`$ is the automorphism of the torus with the matrix $`\left(\begin{smallmatrix}1&1\\1&0\end{smallmatrix}\right)`$, and $`N_{n}(x)`$ is the number of visits of the orbit of $`x`$ to the square $`R_{0}`$ of the Markov partition of Adler and Weiss. For a random point $`x`$ all probabilities of $`N_{n}`$ are known exactly,

```math
P(N_n=z)=\varphi^{-n}\,5^{-1/2}\left[\varphi^2\binom{z-1}{j}+2\varphi\binom{z-1}{j-1}+\binom{z-1}{j-2}\right],\qquad j=n-z,\quad \varphi=\frac{1+\sqrt5}{2},
```

so that the central limit theorem, the Berry-Esseen bound, the large deviations and their sharp asymptotics can be compared with exact numbers up to $`n = 6400`$. The programs also follow three orbits for one million steps with exact arithmetic (integers of about 694 000 binary digits), and compute the variance and the rate function of $`\cos(2\pi x_{2})`$ for perturbed maps.

## Figures

*Figure 1 stands at the top of this page.*

<p align="center"><img src="figures/law_of_visits.png" width="900" alt="Exact law of the number of visits and the normal density"></p>

**Figure 2.** The central limit theorem. (a) The exact probabilities of $`N_{50}`$ and the normal density with mean $`0.7236\,n`$ and variance $`0.0894\,n`$. (b) The probabilities for $`n = 50, 200`$ and 800 after rescaling; the points lie on the normal density (lattice form of the local limit theorem).

<p align="center"><img src="figures/kolmogorov_distance.png" width="900" alt="Kolmogorov distance to the normal law on logarithmic scales and exponential rates of two rare events"></p>

**Figure 3.** The rate of convergence. (a) The Kolmogorov distance $`D_{n}`$ between the law of $`N_{n}`$ and the normal law decreases like $`n^{-1/2}`$. (b) The products $`\sqrt{n} D_{n}`$ tend to 0.711 and stay above 0.667, which is half of the largest jump of the distribution function. (c) The exponential rates of the events $`N_{n} \ge 0.9\,n`$ and $`N_{n} \le 0.6\,n`$, and their limits 0.1673 and 0.0993 (thick lines).

<p align="center"><img src="figures/rate_function.png" width="900" alt="Rate function of the large deviations with exact values for finite n"></p>

**Figure 4.** Large deviations. (a) The rate function $`I(t) = \log\,\varphi - H(t)`$, the exact values $`-\tfrac{1}{n}\,\log\,P(N_{n} \ge tn)`$ (on the left of the mean: $`N_{n} \le tn`$) for $`n = 25, 100`$ and 400, the quadratic approximation, and the exponents of the concentration inequality (10.3) of the paper and of its improved form. (b) The exact values minus $`I(t)`$.

<p align="center"><img src="figures/large_deviations.png" width="900" alt="Exact probabilities of rare events compared with their sharp asymptotics"></p>

**Figure 5.** Sharp asymptotics of Bahadur-Rao type. (a) Exact probabilities of two rare events (points), down to $`10^{-30}`$, and the asymptotic values $`c n^{-1/2} e^{-n I(t)}`$ with $`c = 1.8805`$ for $`t = 0.9`$ and $`c = 2.5584`$ for $`t = 0.6`$ (lines). (b) The relative error of the asymptotic values is of the order $`1/n`$.

<p align="center"><img src="figures/orbits.png" width="900" alt="Rescaled counting process of three orbits of one million steps, law of the iterated logarithm and longest stays"></p>

**Figure 6.** Three orbits of one million steps. (a) The rescaled counting process for the points $`(\sqrt{2}, \sqrt{3})`$, $`(\sqrt{2}, \sqrt{7})`$ and $`(\sqrt{3}, \sqrt{7})`$ and, for comparison, 40 simulated paths of the Markov chain with the same law. (b) The quotient of the law of the iterated logarithm, $`(N_{n} - 0.7236\,n)/(2n\,\log\,\log\,n)^{1/2}`$. (c) The longest stay in $`R_{0}`$ up to the time $`n`$ grows like $`\log\,n/\log\,\varphi`$.

<p align="center"><img src="figures/two_frequencies.png" width="900" alt="Rate function of two frequencies, as level lines and as a surface"></p>

**Figure 7.** Two frequencies together: the rate function of the frequency $`t_{1}`$ of the symbol 2 and the frequency $`t_{2}`$ of the word 22 under the measure of maximal entropy of the full shift. (a) Level lines. (b) The graph above its map. The function is zero only at (1/2, 1/4).

<p align="center"><img src="figures/perturbed_maps.png" width="900" alt="Deformed grid of a perturbed map, its asymptotic variance and its rate functions"></p>

**Figure 8.** Perturbed maps $`g_{\delta}(x_{1}, x_{2}) = f_{C}(x_{1}, x_{2} + \delta\,\sin(2\pi x_{1})/(2\pi))`$ with the matrix $`C=\left(\begin{smallmatrix}2&1\\1&1\end{smallmatrix}\right)`$. (a) The image of a grid under the shear. (b) The asymptotic variance of $`\cos(2\pi x_{2})`$ for 33 values of $`\delta`$. (c) The rate functions as a surface over the $`(t, \delta)`$ plane.

## Tables

The program `check_tables.py` compares 42 numbers that are printed in the paper with the values computed here; all agree (`data/printed_and_computed.csv`).

The distribution of the number $`N_{n}`$ of visits to $`R_{0}`$ (Table 2 of the paper):

| $`n`$ | $`D_{n}`$ | $`\sqrt{n} D_{n}`$ | $`-\tfrac{1}{n}\,\log\,P(N_{n} \ge 0.9\,n)`$ | $`-\tfrac{1}{n}\,\log\,P(N_{n} \le 0.6\,n)`$ |
|---:|---:|---:|---:|---:|
| 100 | 0.0709 | 0.709 | 0.1841 | 0.1133 |
| 400 | 0.0355 | 0.711 | 0.1732 | 0.1045 |
| 1600 | 0.0178 | 0.711 | 0.1692 | 0.1010 |
| 6400 | 0.0089 | 0.711 | 0.1678 | 0.0998 |
| limit | 0 |  | 0.1673 | 0.0993 |

Exact probabilities of large deviations and the quotient of the exact and the asymptotic value (Table 3 of the paper):

| $`n`$ | $`P(N_{n} \ge 0.9\,n)`$ | exact / asymptotic | $`P(N_{n} \le 0.6\,n)`$ | exact / asymptotic |
|---:|---:|---:|---:|---:|
| 50 | $`6.005 \cdot 10^{-5}`$ | 0.9678 | $`2.350 \cdot 10^{-3}`$ | 0.9309 |
| 100 | $`1.006 \cdot 10^{-8}`$ | 0.9832 | $`1.199 \cdot 10^{-5}`$ | 0.9630 |
| 200 | $`3.906 \cdot 10^{-16}`$ | 0.9914 | $`4.204 \cdot 10^{-10}`$ | 0.9808 |
| 400 | $`8.219 \cdot 10^{-31}`$ | 0.9956 | $`7.110 \cdot 10^{-19}`$ | 0.9902 |

## Contents

| File | Contents |
|:---|:---|
| **[The paper (PDF)](paper/Thiam_2027_Part_V_Statistical_Limit_Theorems_for_Axiom_A_Diffeomorphisms.pdf)** | Version of January 2027, 85 pages |
| [`paper/figures/`](paper/figures/) | The 10 figures and the 3 tables of the paper as pictures |
| [`paper/programs/`](paper/programs/) | The programs that are named in the paper |
| [`paper/data/`](paper/data/) | What these programs print, and the coordinates of the curves in the figures of the paper |
| **Programs** |  |
| [`limit_theorems.py`](limit_theorems.py) | All computations: exact law of $`N_{n}`$, rate functions, constants of the sharp asymptotics, orbits with exact arithmetic, perturbed maps |
| [`make_data.py`](make_data.py) | Writes the tables of `data/` |
| [`figures.py`](figures.py) | Draws the figures of `figures/` from the tables of `data/` |
| [`plotstyle.py`](plotstyle.py) | Colours and letters of the figures |
| [`check_tables.py`](check_tables.py) | Compares the numbers printed in the paper with the computed values, and the pressure of the map with $`\delta = 0`$ with sums over its 103 680 periodic points of period 12 |
| **Data**, in the folder [`data/`](data/) |  |
| [`law_of_visits.csv`](data/law_of_visits.csv) | $`P(N_{n} = k)`$ for $`n = 50, 200, 800`$ |
| [`kolmogorov_distance.csv`](data/kolmogorov_distance.csv) | $`D_{n}`$ and the exponential rates for $`n = 25, 50, \dots , 6400`$ |
| [`exact_rates.csv`](data/exact_rates.csv) | Exact rates, rate function, quadratic approximation and exponents of the inequalities |
| [`large_deviations.csv`](data/large_deviations.csv) | Exact and asymptotic probabilities for $`n = 20, \dots , 6400`$ |
| [`orbit_counts.csv`](data/orbit_counts.csv) | $`N_{k}`$ along three orbits of $`10^{6}`$ steps, at 801 times |
| [`simulated_counts.csv`](data/simulated_counts.csv) | The same for 40 simulated paths (seed 2026) |
| [`iterated_logarithm.csv`](data/iterated_logarithm.csv) | Quotient of the law of the iterated logarithm |
| [`longest_stays.csv`](data/longest_stays.csv) | Longest stay in $`R_{0}`$ up to the time $`n`$ |
| [`rate_two_frequencies.csv`](data/rate_two_frequencies.csv) | Rate function of two frequencies on a grid |
| [`variance_perturbed.csv`](data/variance_perturbed.csv) | Asymptotic variance of $`\cos(2\pi x_{2})`$ for $`g_{\delta}`$ |
| [`rate_perturbed.csv`](data/rate_perturbed.csv) | Pressure and rate function of $`\cos(2\pi x_{2})`$ for $`g_{\delta}`$ |
| [`printed_and_computed.csv`](data/printed_and_computed.csv) | The printed numbers beside the computed ones |

## How to repeat the computations

```
pip install -r requirements.txt
python limit_theorems.py      # prints the main numbers
python make_data.py           # writes data/ (about four minutes)
python figures.py             # draws figures/
python check_tables.py        # compares with the tables of the paper
```

## The six Parts

| Part | Title | Paper | Programs and data |
|---|---|---|---|
| I | Equivalent Characterizations, Limit Theorems, and Sharp Stability Estimates for Gibbs Measures on Subshifts of Finite Type with Explicit Constants | [PDF](https://github.com/Abdoulaye2210/Gibbs-Measures-Explicit-Constants/blob/main/paper/Thiam_2027_Part_I_Gibbs_Measures_on_Subshifts_of_Finite_Type.pdf) | [Gibbs-Measures-Explicit-Constants](https://github.com/Abdoulaye2210/Gibbs-Measures-Explicit-Constants) |
| II | The Convex-Analytic Structure of Topological Pressure, Variational Principles, Equilibrium States, and Phase Transitions in the Thermodynamic Formalism of Dynamical Systems | [PDF](https://github.com/Abdoulaye2210/Topological-Pressure-and-Phase-Transitions/blob/main/paper/Thiam_2027_Part_II_Topological_Pressure_Equilibrium_States_and_Phase_Transitions.pdf) | [Topological-Pressure-and-Phase-Transitions](https://github.com/Abdoulaye2210/Topological-Pressure-and-Phase-Transitions) |
| III | From Uniform Hyperbolicity to Symbolic Dynamics through Shadowing, Markov Partitions, and the Coding of Axiom A Diffeomorphisms with Explicit Constants | [PDF](https://github.com/Abdoulaye2210/Shadowing-and-Markov-Partitions/blob/main/paper/Thiam_2027_Part_III_Shadowing_Markov_Partitions_and_Coding_of_Axiom_A_Diffeomorphisms.pdf) | [Shadowing-and-Markov-Partitions](https://github.com/Abdoulaye2210/Shadowing-and-Markov-Partitions) |
| IV | Transfer Operators with Spectral Gap, SRB Measures, the Pesin Formula, Volume Lemmas, and Sharp Stability Estimates for Axiom A Diffeomorphisms | [PDF](https://github.com/Abdoulaye2210/SRB-Measures-and-Transfer-Operators/blob/main/paper/Thiam_2027_Part_IV_Transfer_Operators_and_SRB_Measures_for_Axiom_A_Diffeomorphisms.pdf) | [SRB-Measures-and-Transfer-Operators](https://github.com/Abdoulaye2210/SRB-Measures-and-Transfer-Operators) |
| V | Statistical Limit Theorems for Axiom A Diffeomorphisms, from Exponential Mixing to the Central Limit Theorem, Large Deviations, and Concentration Inequalities | [PDF](paper/Thiam_2027_Part_V_Statistical_Limit_Theorems_for_Axiom_A_Diffeomorphisms.pdf) | this repository |
| VI | Livšic Rigidity, Dimension and Multifractal Analysis, Conditional Measures, and Fluctuation Theorems with the Gallavotti-Cohen Symmetry for Axiom A Diffeomorphisms | [PDF](https://github.com/Abdoulaye2210/Multifractal-Analysis-and-Fluctuation-Theorems/blob/main/paper/Thiam_2027_Part_VI_Livsic_Rigidity_Multifractal_Analysis_and_Fluctuation_Theorems.pdf) | [Multifractal-Analysis-and-Fluctuation-Theorems](https://github.com/Abdoulaye2210/Multifractal-Analysis-and-Fluctuation-Theorems) |

## Citation

```bibtex
@misc{Thiam2026PartV,
  author = {Abdoulaye Thiam},
  title  = {Statistical Limit Theorems for Axiom A Diffeomorphisms, from Exponential Mixing
            to the Central Limit Theorem, Large Deviations, and Concentration Inequalities},
  year   = {2026},
  note   = {Part V of a six-part series on the thermodynamic formalism of hyperbolic
            dynamical systems. Preprint, version of January 2027},
  doi    = {10.48550/arXiv.2604.18930},
  eprint = {2604.18930},
  archivePrefix = {arXiv}
}
```

© 2026 Abdoulaye Thiam. The paper, the programs, the data, the tables and the figures of this repository are under the [Creative Commons Attribution 4.0 International license](https://creativecommons.org/licenses/by/4.0/) (CC BY 4.0), see the file `LICENSE`. Everybody may use, change and share them, on the condition that the author is named.
