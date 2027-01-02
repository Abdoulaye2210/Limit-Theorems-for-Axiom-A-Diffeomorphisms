# Part V: the paper

Abdoulaye Thiam, **Statistical Limit Theorems for Axiom A Diffeomorphisms, from Exponential Mixing to the Central Limit Theorem, Large Deviations, and Concentration Inequalities**, preprint, January 2027.

**[PDF, 85 pages](Thiam_2027_Part_V_Statistical_Limit_Theorems_for_Axiom_A_Diffeomorphisms.pdf)**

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

Back to the [main page of the repository](../README.md), with the abstract and with colour figures of the same examples.

## Figures of the paper

<p align="center"><img src="figures/figure_01.png" width="720" alt="Figure 1 of the paper with its caption"></p>

<p align="center"><img src="figures/figure_02.png" width="720" alt="Figure 2 of the paper with its caption"></p>

<p align="center"><sub>Coordinates of the curves: <a href="data/figure_02_vector_rate.csv">figure_02_vector_rate.csv</a></sub></p>

<p align="center"><img src="figures/figure_03.png" width="720" alt="Figure 3 of the paper with its caption"></p>

<p align="center"><img src="figures/figure_04.png" width="720" alt="Figure 4 of the paper with its caption"></p>

<p align="center"><img src="figures/figure_05.png" width="720" alt="Figure 5 of the paper with its caption"></p>

<p align="center"><img src="figures/figure_06.png" width="720" alt="Figure 6 of the paper with its caption"></p>

<p align="center"><sub>Coordinates of the curves: <a href="data/figure_06_golden_path.csv">figure_06_golden_path.csv</a></sub></p>

<p align="center"><img src="figures/figure_07.png" width="720" alt="Figure 7 of the paper with its caption"></p>

<p align="center"><sub>Coordinates of the curves: <a href="data/figure_07_golden_runs.csv">figure_07_golden_runs.csv</a></sub></p>

<p align="center"><img src="figures/figure_08.png" width="720" alt="Figure 8 of the paper with its caption"></p>

<p align="center"><sub>Coordinates of the curves: <a href="data/figure_08_golden_tails.csv">figure_08_golden_tails.csv</a></sub></p>

<p align="center"><img src="figures/figure_09.png" width="720" alt="Figure 9 of the paper with its caption"></p>

<p align="center"><sub>Coordinates of the curves: <a href="data/figure_09_golden_exact_ratio.csv">figure_09_golden_exact_ratio.csv</a></sub></p>

<p align="center"><img src="figures/figure_10.png" width="720" alt="Figure 10 of the paper with its caption"></p>

<p align="center"><sub>Coordinates of the curves: <a href="data/figure_10_variance_family.csv">figure_10_variance_family.csv</a></sub></p>

## Tables of the paper

<p align="center"><img src="figures/table_1.png" width="720" alt="Table 1 of the paper with its caption"></p>

<p align="center"><img src="figures/table_2.png" width="720" alt="Table 2 of the paper with its caption"></p>

<p align="center"><img src="figures/table_3.png" width="720" alt="Table 3 of the paper with its caption"></p>

## Programs

The programs are in the folder [`programs`](programs), and what they print is in the folder [`data`](data).

| Program | What it computes | Recorded run |
|---|---|---|
| `p5_verify.py`, `p5_golden.py`, `p5_golden_check.py` | Section 10, Figures 1 and 3 to 5 (101 comparisons) | 101 of 101 checks pass, 67 of 67 printed values found in the source; ran to its end |
| `p5_sharp.py` | Sections 5.1, 11, 12 and 13 | ran to its end |
| `p5_graphs.py` | the points of Figures 2 and 6 to 10 | ran to its end |
| `p5_figures.py` | the picture files of the figures, with `figtools.py`, `threads.c`, `fields.c` and `surface_render.c` | all picture files equal to those of the paper |

`checks.py`, `graphs.py` and `p1_constants.py` are helper files.

A printed decimal is compared at the precision printed: a value that ends in an ellipsis must be a truncation of the computed value, any other value must be its rounding.

### How to run

```
cd programs
pip install -r requirements.txt
python p5_sharp.py                         # one program, prints its results
python p5_graphs.py --write curves         # the points of the curves of the figures
FIGURES_OUT=pictures python p5_figures.py  # the picture files of the figures (needs GCC)
```

`p5_verify.py`, and `p5_graphs.py` without `--write`, compare their results with the numbers in the LaTeX source of the paper. They look for the file `Part_V.tex` in the folder that is named in the environment variable `SERIES_TEX_DIR`.

### Which function draws which figure

| Figure | Function | Picture files |
|---|---|---|
| 2 | `vector_rate` | `rate_surface.png` |
| 4 | `kolmogorov` | none; writes the graph of panel (c) to `data` |
| 6 | `sample_paths` | `sample_paths.pdf` |
| 10 | `variance_rates` | `variance_rates.pdf`, `bar_family_v.png` |

## Data

**Coordinates of the curves.** Each file has the columns `curve`, `x` and `y`, or the two end points `x1`, `y1`, `x2`, `y2` of segments and the two corners of rectangles, with the numbers of the LaTeX drawing of the figure. They are the values on its axes, up to a change of unit in some figures.

| File | Figure | Curves | Points |
|---|---|---|---:|
| [`figure_02_vector_rate.csv`](data/figure_02_vector_rate.csv) | 2 | 7 | 497 |
| [`figure_06_golden_path.csv`](data/figure_06_golden_path.csv) | 6 | 2 | 1502 |
| [`figure_07_golden_runs.csv`](data/figure_07_golden_runs.csv) | 7 | 3 | 74 |
| [`figure_08_golden_tails.csv`](data/figure_08_golden_tails.csv) | 8 | 3 | 189 |
| [`figure_09_golden_exact_ratio.csv`](data/figure_09_golden_exact_ratio.csv) | 9 | 2 | 20 |
| [`figure_10_variance_family.csv`](data/figure_10_variance_family.csv) | 10 | 4 | 200 |
| [`part5_figure4_difference.txt`](data/part5_figure4_difference.txt) | 4 | difference | |

**What the programs print.** [`p5_golden.txt`](data/p5_golden.txt), [`p5_golden_check.txt`](data/p5_golden_check.txt), [`p5_graphs.txt`](data/p5_graphs.txt), [`p5_results.md`](data/p5_results.md), [`p5_sharp.txt`](data/p5_sharp.txt), [`p5_verify.txt`](data/p5_verify.txt). The file `p5_results.md` has all comparisons one by one.

© 2027 Abdoulaye Thiam. The paper, the figures, the tables, the programs and the data are under the [Creative Commons Attribution 4.0 International license](https://creativecommons.org/licenses/by/4.0/) (CC BY 4.0). Everybody may use, change and share them, on the condition that the author is named.
