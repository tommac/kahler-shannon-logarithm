# The K\"ahler–Shannon phase transition for $\log(xy)=\log x+\log y$: algebraic-number rigidity and field-derivation decomposition without regularity

**Tom Maciejewski** · Preprint, 2026 · [Read the paper (PDF)](paper.pdf) · [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24911639.svg)](https://doi.org/10.5281/zenodo.24911639)

## Abstract

Without regularity assumptions, Cauchy's logarithmic equation $f(xy) = f(x) + f(y)$ on $(0,\infty)$ admits $2^{|\mathbb{R}|}$ pathological Hamel solutions, whereas classical regularity conditions (continuity, monotonicity, measurability, or one-sided boundedness on a set of positive Lebesgue measure) collapse the solution space in a single jump to $\{c\ln x : c \in \mathbb{R}\}$. We establish an exact intermediate phase transition governed by the Gibbs–Shannon coboundary $\mathcal{G}_f(x,y) = (x+y)f(x+y) - xf(x) - yf(y)$. With no continuity, monotonicity, measurability, or local boundedness assumed on $f : (0,\infty) \to \mathbb{R}$, we prove in $\mathrm{ZF}$, via dyadic top-bit peeling on $\mathbb{Z}_{>0}$ and balanced binary-tree summation of $(x+y)^{2^m}$, that $f(xy) = f(x) + f(y)$ and $|\mathcal{G}_f(x,y)| \le M(x+y)$ hold for all $x, y > 0$ if and only if $f(x) = c\ln x + d(x)/x$ for a unique constant $c = f(2)/\ln 2$ and a unique additive field derivation $d : \mathbb{R} \to \mathbb{R}$. Because nontrivial derivations exist in $\mathrm{ZFC}$ and give $f$ a dense graph in $(0,\infty)\times\mathbb{R}$, Darboux–Ostrowski theorems cannot apply; nevertheless, every $\mathbb{Q}$-derivation vanishes on $\overline{\mathbb{Q}}$, so these two purely algebraic-growth axioms unconditionally force $f(\alpha) = c\ln\alpha$ for every positive real algebraic number $\alpha$. Finally, we show that the integer-dilation observable $L_f(x)$, defined as the limit of $nx(f(nx+1)-f(nx))$ as $n\to\infty$, exists everywhere and equals $c - d(x)/x$, isolating $f(x) = c\ln x$ on all of $(0,\infty)$ if and only if $L_f(x) = L_f(1)$, with explicit sharpness counterexamples for every hypothesis.

## What was done

- Exact Kahler-Shannon decomposition in ZF without regularity (Theorems 1-2): with zero continuity, monotonicity, measurability, or local-boundedness assumptions, f(x y) = f(x) + f(y) and |(x + y) f(x + y) - x f(x) - y f(y)| <= M(x + y) hold on the positive cone of a subfield F subseteq R if and only if f(x) = c ln x + d(x)/x for a unique constant c = f(2)/ln 2 and a unique additive field derivation d : F -> R, proved via dyadic top-bit peeling and balanced binary-tree binomial contraction.
- Unconditional algebraic-number rigidity and discrete integer-dilation observable (Corollary 3 & Theorem 4): although nonzero derivations give f a dense graph in (0, infty) x R under ZFC, every Q-derivation vanishes on algebraic numbers, forcing f(alpha) = c ln alpha unconditionally for all alpha in Q-bar cap (0, infty); on all of (0, infty), L_f(x) := lim_{n -> infty} n x (f(n x + 1) - f(n x)) = c - d(x)/x isolates f(x) = c ln x via L_f(x) = L_f(1).
- Sharpness and critical-exponent dichotomy (Proposition 5): proves irredundancy of every hypothesis via f(x) = (x + 1)^(-1), the 3-adic valuation v_3, and dense-graph Kahler derivations on Q(pi), and shows every scaling exponent beta != 1 collapses c = 0.

## Contents

| File | What it is |
|---|---|
| [`paper.pdf`](paper.pdf) | The paper (11 pages) |
| [`paper.tex`](paper.tex) | Its LaTeX source |
| [`anc/verify.py`](anc/verify.py) | Standalone Python 3 verification suite (standard library only; under a second) checking 1-homogeneity, binary entropy bounds, dyadic top-bit peeling, balanced binary-tree polynomial contraction, Grothendieck extension, Q-bar vanishing, and all sharpness counterexamples. |
| [`anc/verification-output.txt`](anc/verification-output.txt) | What the scripts printed when this version was built |

## Checking the computations

```bash
python3 anc/verify.py
```

## Citing this paper

```bibtex
@misc{maciejewski2026kahlershannon,
  author = {Maciejewski, Tom},
  title  = {The {K}\"ahler–Shannon phase transition for $\log(xy)=\log x+\log y$: algebraic-number rigidity and field-derivation decomposition without regularity},
  year   = {2026},
  note   = {Preprint},
  doi    = {10.5281/zenodo.24911639},
}
```

## Status

This is a preprint and has not been peer reviewed. If you find an error, please open an issue.

## License

The paper is licensed under [CC BY 4.0](LICENSE). The code in `anc/` is under the [MIT License](LICENSE-CODE).
