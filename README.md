# Uniform subfield-cone K\"ahler–Shannon decomposition and algebraic-number rigidity for $\log(xy)=\log x+\log y$ under bounded Gibbs defect

**Tom Maciejewski** · Preprint, 2026 · [Read the paper (PDF)](paper.pdf) · [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25206451.svg)](https://doi.org/10.5281/zenodo.25206451)

## Abstract

In $\mathrm{ZFC}$, Cauchy's logarithmic equation $f(xy) = f(x) + f(y)$ on $(0,\infty)$ without regularity hypotheses admits $2^{|\mathbb{R}|}$ discontinuous Hamel solutions, whereas classical topological or measure-theoretic regularity collapses the solution space to $\{c\ln x : c \in \mathbb{R}\}$. Working uniformly on the positive cone $D = F \cap (0,\infty)$ of an arbitrary subfield $F \subseteq \mathbb{R}$, we study the intermediate regime governed by a linear bound on the Gibbs–Shannon coboundary $\mathcal{G}_f(x,y) = (x+y)f(x+y) - xf(x) - yf(y)$. Assuming no continuity, monotonicity, measurability, or local boundedness on $f : D \to \mathbb{R}$, we prove in $\mathrm{ZF}$—via dyadic top-bit peeling on $\mathbb{Z}_{>0}$ and balanced binary-tree summation of $(x+y)^{2^m}$—that $f(xy) = f(x) + f(y)$ on $D$ and $|\mathcal{G}_f(x,y)| \le M(x+y)$ on $D$ (for some $M \ge 0$) hold if and only if $f(x) = c\ln x + d(x)/x$ for a unique constant $c = f(2)/\ln 2$ (satisfying $|c| \le M/\ln 2$ for every witness $M$) and a unique additive field derivation $d : F \to \mathbb{R}$. While on $F = \mathbb{R}$ this decomposition also follows from Diderrich's bounded information-function theorem on $(0, 1)$ (and in $\mathrm{ZFC}$ admits $2^{|\mathbb{R}|}$ dense-graph solutions), the uniform subfield proof applies directly to proper subfields $F \subsetneq \mathbb{R}$ and forces $f(\alpha) = c\ln\alpha$ under these two hypotheses on every real algebraic cone $D \subseteq \overline{\mathbb{Q}} \cap (0,\infty)$. On $(0,\infty)$, the discrete limit $L_f(x) = \lim_{n\to\infty} nx(f(nx+1)-f(nx)) = c - d(x)/x$ isolates $f(x) = c\ln x$ via $L_f(x) = L_f(1)$, while in $\mathrm{ZFC}$ explicit second-order derivation lifts $c\ln x + d(d(x))/x - d(x)^2/x^2$ (and multi-derivation sums not representable by a single derivation square) show that one-sided nonnegativity $\mathcal{G}_f \ge 0$ cannot replace two-sided linear boundedness.

## What was done

- Uniform ZF subfield-cone Kahler-Shannon decomposition under bounded Gibbs defect (Theorem 1 & Corollary 1): for any subfield F subseteq R with positive cone D = F cap (0, infty) and any function f : D -> R (with no continuity, monotonicity, measurability, or local-boundedness assumptions), f(x y) = f(x) + f(y) and |(x + y) f(x + y) - x f(x) - y f(y)| <= M(x + y) (for some M >= 0) hold if and only if f(x) = c ln x + d(x)/x for a unique constant c = f(2)/ln 2 (with |c| <= M/ln 2 for every witness M) and a unique additive field derivation d : F -> R (canonically dual to the module of Kahler differentials Omega^1_{F/Q}), proved in ZF via dyadic top-bit peeling and balanced binary-tree binomial contraction and compared with Diderrich's bounded information-function theorems on (0, 1).
- Algebraic-number rigidity under (H1)-(H2) and discrete integer-dilation observable (Corollary 2 & Theorem 2): because every Q-derivation vanishes on algebraic numbers, (H1)-(H2) force f(alpha) = c ln alpha on every real algebraic subfield cone D subseteq Q-bar cap (0, infty); on all of (0, infty), L_f(x) := lim_{n -> infty} n x (f(n x + 1) - f(n x)) = c - d(x)/x isolates f(x) = c ln x via L_f(x) = L_f(1).
- Sharpness, critical exponent, and explicit second-order near-derivation lifts (Proposition 1): establishes hypothesis sharpness via f(x) = (x + 1)^(-1), the 3-adic valuation v_3 on Q^+, and general nonzero real derivations in ZFC (proving dense graphs and 2^|R| cardinality without fixing d(pi)), eliminates c for every scaling exponent beta != 1, and proves via the explicit second-order lift c ln x + d(d(x))/x - d(x)^2/x^2 (and two-derivation sums disproving single-square representations) that one-sided nonnegativity G_f >= 0 cannot replace two-sided linear boundedness.

## Contents

| File | What it is |
|---|---|
| [`paper.pdf`](paper.pdf) | The paper (10 pages) |
| [`paper.tex`](paper.tex) | Its LaTeX source |
| [`anc/verify.py`](anc/verify.py) | Standalone Python 3 verification suite (standard library only; RuntimeError guards) checking symbolic polynomial-ring 1-homogeneity, 8-variable Grothendieck difference extension, cleared polynomial identities for the second-order derivation lift and two-derivation midpoint obstruction, finite dyadic peeling (m < 10,000, including K = 0), balanced binary-tree polynomial contraction (m <= 6), concrete separability examples in Q(sqrt(2), sqrt(3)) and Q(2^(1/3)), sample rational-function derivation checks in Q(pi) ~= Q(T), and exact 3-adic valuation v_3 Gibbs-defect and dilation sequences. |
| [`anc/verification-output.txt`](anc/verification-output.txt) | What the scripts printed when this version was built |

## Checking the computations

```bash
python3 anc/verify.py
```

## Citing this paper

```bibtex
@misc{maciejewski2026kahlershannon,
  author = {Maciejewski, Tom},
  title  = {Uniform subfield-cone {K}\"ahler–Shannon decomposition and algebraic-number rigidity for $\log(xy)=\log x+\log y$ under bounded {Gibbs} defect},
  year   = {2026},
  note   = {Preprint},
  doi    = {10.5281/zenodo.25206451},
}
```

## Status

This is a preprint and has not been peer reviewed. If you find an error, please open an issue.

## License

The paper is licensed under [CC BY 4.0](LICENSE). The code in `anc/` is under the [MIT License](LICENSE-CODE).
