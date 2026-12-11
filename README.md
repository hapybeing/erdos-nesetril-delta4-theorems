# Fractional Stability, Minimal Counterexample Structure, and Local Barriers for the Erdős–Nešetřil Conjecture at Δ = 4

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25085051.svg)](https://doi.org/10.5281/zenodo.25085051)
[![Verify & Build Paper](https://github.com/hapybeing/erdos-nesetril-delta4-theorems/actions/workflows/verify.yml/badge.svg)](https://github.com/hapybeing/erdos-nesetril-delta4-theorems/actions/workflows/verify.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

**Author:** Gaurang Kumar (`gaurangk.inbox@gmail.com`)

## Overview

This repository contains the complete LaTeX manuscript (`paper.tex`) and standalone verification suite (`verify.py`) establishing a cohesive portfolio of unconditional theorems on the Erdős–Nešetřil Strong Edge-Coloring Conjecture at $\Delta = 4$ (Erdős Problem #149):

1. **Exact Strong-Clique Stability (Theorem 2.1):** For connected $\Delta(G) \le 4$ graphs, $\omega(L(G)^2) = 20 \iff G \cong C_5[2]$, $\omega = 19$ is impossible, $\omega = 18 \iff G \cong \overline{C_9^2}$, and $\omega \le 17$ otherwise.
2. **Fractional Erdős–Nešetřil & Sharp Stability (Theorem 3.2):** $\chi'_{s,f}(G) \le 20$ unconditionally for all $\Delta(G) \le 4$, and $\chi'_{s,f}(G) \le \frac{39}{2} = 19.5$ for every connected $G \not\cong C_5[2]$, plus an explicit 27-vertex triangle-free 4-regular counterexample showing Edwards–King Superlocal Fractional Reed stalls at $21.0$.
3. **Integer EN-4 for Class-1 Girth $\ge 7$ Graphs (Theorem 4.1):** Every Vizing Class-1 graph with $\Delta(G) \le 4$ and girth $\ge 7$ satisfies $\chi'_s(G) \le 20$.
4. **Minimal Counterexample Structural Theorem at $k = 20$ (Theorem 5.1 & Corollary 5.2):** Every minimal counterexample to $\chi'_{s,\ell}(G) \le 20$ (hence also $\chi'_s(G) \le 20$) satisfies $\delta(G) \ge 3$, $\mathrm{dist}(v_3, v'_3) \ge 3$, $\mathrm{dist}(T_1, T_2) \ge 3$, House-freeness, and $Q_3$-freeness, yielding the packing bounds $t(G) \le \lfloor n/9 \rfloor$ and $4n_3(G) + 3t(G) \le n$.
5. **Induced Matchings, Overfull-Free Residuals, and Bichromatic Shattering (Theorems 6.1, 6.2, 6.3):** $\nu_s(G) \ge n/8$ for all $\Delta(G) \le 4$, $\delta(G) \ge 1$, girth $\ge 6$ graphs (improving Joos–Nguyen's $n/9$); every maximal induced matching at girth $\ge 5$ leaves an overfull-free residual; and every 20-coloring of $L(G)^2 - e_0$ has bichromatic average degree $\le \frac{24}{19}$ and $\sum c(H_{a,b}) \ge 7n + 12$.
6. **Petersen 2-Factorization & $M_3$ Anatomy (Theorem 7.1) + Unified Local-vs.-Global Barrier Map (Section 8):** Exact conflict-graph and neighborhood lemmas at girth $\ge 7$ (with an explicit $n=14$ girth-4 counterexample showing girth $\ge 7$ is strictly necessary), plus the unified barrier map documenting why bounded-radius local partition methods stall on $L(T_4)^2$.

## Reproducing the Verification

```bash
pip install networkx ortools
python3 verify.py
```

All finite-case certificates, exact brute-force Alon–Tarsi orientations ($2^{16}$ and $2^{17}$), two-order Cube $Q_3$ polynomial eliminations ($\pm 720 = \pm 6!$), CP-SAT independent domination checks, and counterexample verifications execute in under 1 second.

## Repository Contents

- `paper.tex` — Self-contained LaTeX manuscript (compiles cleanly with `lualatex` or `pdflatex`; compiled PDF built automatically by CI and attached to the release)
- `verify.py` — Standalone Python 3 verification suite
- `CITATION.cff` & `.zenodo.json` — Citation and Zenodo archival metadata
- `.github/workflows/verify.yml` — Automated CI running `verify.py` and LaTeX PDF build
- `LICENSE` — MIT License
