# Uniform subfield-cone K\"ahler–Shannon decomposition and algebraic-number rigidity for $\log(xy)=\log x+\log y$ without regularity

**Tom Maciejewski** · Preprint, 2026 · [Read the paper (PDF)](paper.pdf) · [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25180785.svg)](https://doi.org/10.5281/zenodo.25180785)

## Abstract

Without regularity assumptions, Cauchy's logarithmic equation $f(xy) = f(x) + f(y)$ on $(0,\infty)$ admits $2^{|\mathbb{R}|}$ discontinuous Hamel solutions, whereas classical regularity hypotheses collapse the solution space directly to $\{c\ln x : c \in \mathbb{R}\}$. Working uniformly on the positive cone $D = F \cap (0,\infty)$ of an arbitrary subfield $F \subseteq \mathbb{R}$, we study the intermediate regime governed by the Gibbs–Shannon coboundary $\mathcal{G}_f(x,y) = (x+y)f(x+y) - xf(x) - yf(y)$. Assuming no continuity, monotonicity, measurability, or local boundedness on $f : D \to \mathbb{R}$, we prove in $\mathrm{ZF}$—via dyadic top-bit peeling on $\mathbb{Z}_{>0}$ and balanced binary-tree summation of $(x+y)^{2^m}$, without extending $f$ to $\mathbb{R}$ or invoking additive-number-theoretic distribution theorems—that $f(xy) = f(x) + f(y)$ for all $x,y \in D$ and $|\mathcal{G}_f(x,y)| \le M(x+y)$ for some $M \ge 0$ and all $x,y \in D$ hold if and only if $f(x) = c\ln x + d(x)/x$ for a unique constant $c = f(2)/\ln 2 \in [-M/\ln 2, M/\ln 2]$ and a unique additive field derivation $d : F \to \mathbb{R}$. While on $F = \mathbb{R}$ this decomposition also follows from Diderrich's bounded-cocycle theorem by a short kernel calculation (and admits dense-graph solutions in $\mathrm{ZFC}$), the direct subfield proof applies to proper subfields $F \subsetneq \mathbb{R}$ and unconditionally forces $f(\alpha) = c\ln\alpha$ on every real algebraic cone $D \subseteq \overline{\mathbb{Q}} \cap (0,\infty)$. On $(0,\infty)$, the discrete limit $L_f(x) = \lim_{n\to\infty} nx(f(nx+1)-f(nx)) = c - d(x)/x$ isolates $f(x) = c\ln x$ via $L_f(x) = L_f(1)$, while a second-order derivation lift $c\ln x + d(d(x))/x - d(x)^2/x^2$ shows one-sided nonnegativity $\mathcal{G}_f \ge 0$ cannot replace two-sided linear boundedness.

## What was done

- Uniform ZF subfield-cone Kahler-Shannon decomposition without regularity (Theorem 1 & Corollary 2): for any subfield F subseteq R with positive cone D = F cap (0, infty) and any function f : D -> R (with zero continuity, monotonicity, measurability, or local-boundedness assumptions), f(x y) = f(x) + f(y) and |(x + y) f(x + y) - x f(x) - y f(y)| <= M(x + y) (for some M >= 0) hold if and only if f(x) = c ln x + d(x)/x for a unique constant c = f(2)/ln 2 in [-M/ln 2, M/ln 2] and a unique additive field derivation d : F -> R, proved in ZF via dyadic top-bit peeling and balanced binary-tree binomial contraction (and compared explicitly with the short F = R deduction from Diderrich's bounded-cocycle theorem and the exact Daroczy-Maksa second-order derivation lift (d(d(x)) - d(x)^2/x)/x).
- Unconditional algebraic-number rigidity and discrete integer-dilation observable (Corollary 3 & Theorem 4): because every Q-derivation vanishes on algebraic numbers, (H1)-(H2) unconditionally force f(alpha) = c ln alpha on every real algebraic subfield cone D subseteq Q-bar cap (0, infty); on all of (0, infty), L_f(x) := lim_{n -> infty} n x (f(n x + 1) - f(n x)) = c - d(x)/x isolates f(x) = c ln x via L_f(x) = L_f(1).
- Theorem-specific sharpness and critical-exponent dichotomy (Proposition 5): separates hypothesis irredundancy for Theorem 1 versus Theorem 4 via f(x) = (x + 1)^(-1), the 3-adic valuation v_3 (showing (H2) is required in Theorem 1/Corollary 3 while also violating (H3)), and dense-graph Kahler derivations on Q(pi), and proves that every scaling exponent beta != 1 eliminates the Shannon logarithmic term (c = 0, leaving f(x) = d(x)/x).

## Contents

| File | What it is |
|---|---|
| [`paper.pdf`](paper.pdf) | The paper (9 pages) |
| [`paper.tex`](paper.tex) | Its LaTeX source |
| [`anc/verify.py`](anc/verify.py) | Standalone Python 3 verification suite (standard library only; RuntimeError guards) checking symbolic polynomial-ring 1-homogeneity, Grothendieck difference extension, and Daroczy-Maksa second-order derivation cancellation (d(d(x)) - d(x)^2/x)/x, dyadic top-bit peeling, balanced binary-tree polynomial contraction, Q(sqrt(2), sqrt(3)) and Q(t) field derivations, and sharpness examples. |
| [`anc/verification-output.txt`](anc/verification-output.txt) | What the scripts printed when this version was built |

## Checking the computations

```bash
python3 anc/verify.py
```

## Citing this paper

```bibtex
@misc{maciejewski2026kahlershannon,
  author = {Maciejewski, Tom},
  title  = {Uniform subfield-cone {K}\"ahler–Shannon decomposition and algebraic-number rigidity for $\log(xy)=\log x+\log y$ without regularity},
  year   = {2026},
  note   = {Preprint},
  doi    = {10.5281/zenodo.25180785},
}
```

## Status

This is a preprint and has not been peer reviewed. If you find an error, please open an issue.

## License

The paper is licensed under [CC BY 4.0](LICENSE). The code in `anc/` is under the [MIT License](LICENSE-CODE).
