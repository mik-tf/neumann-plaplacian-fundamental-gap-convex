# The Sharp Fundamental Gap for the One-Dimensional Neumann p-Laplacian with Convex Potentials

Michaël Perreault, ORCID [0009-0003-0017-7658](https://orcid.org/0009-0003-0017-7658), Independent researcher.

Version 1.0.1, 2026-12-30.

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25798708.svg)](https://doi.org/10.5281/zenodo.25798708)

Archived at [doi:10.5281/zenodo.25798708](https://doi.org/10.5281/zenodo.25798708).

For every exponent $1 < p < \infty$, every bounded open interval $I \subset \mathbb{R}$ of length $D > 0$, and every continuous convex potential $V \in C(\overline{I})$, the first two Neumann eigenvalues of $-(|u'|^{p-2}u')' + V(x)|u|^{p-2}u = \lambda|u|^{p-2}u$ with $u'(\partial I) = 0$ satisfy
$$\lambda_{2,p}^N(V) - \lambda_{1,p}^N(V) \ge (p - 1)\left(\frac{\pi_p}{D}\right)^p, \qquad \pi_p := \frac{2\pi}{p \sin(\pi/p)},$$
with equality if and only if $V$ is constant on $I$.

## Main components

- **Convex-to-affine reduction and coercivity:** Reduces arbitrary convex potentials to affine tilts $V_a(x) = a x$ on $[-1, 1]$ via logarithmic-flux monotonicity, nodal-rescaling differentiability, and half-line $a^{1/(p+1)}$ coercivity.
- **Nonlinear energy trace identity:** Forces $\lambda_2(a) > a$ at every stationary tilt $a > 0$, eliminating the generalized Prüfer turning point inside $[-1, 1]$.
- **Inverse generalized Prüfer reflection:** Proves $X'(s) < X'(\pi_p - s)$, $X(s) + X(\pi_p - s) < 0$, $X(s)^2 > X(\pi_p - s)^2$, and paired-integral positivity $I > 0$, contradicting any gap below $G_0$.
- **Equality rigidity:** Envelope monotonicity and the two-moment chord inequality prove strict inequality for every non-constant convex potential.

## Contents

| Path | What it is |
|:--|:--|
| `paper.md`, `neumann-plaplacian-fundamental-gap-convex.pdf` | the research paper |
| `intro/intro.md`, `intro/intro.pdf` | plain-English companion introduction |
| `lean/` | standalone Lean 4.36.0 formalization (`lean/NeumannPLapGap/`, `lean/Challenge.lean`) |
| `code/` | zero-libm C99 interval certifier (`cert_neumann_plap_gap.c`), replay harness, `mpmath`/`DOP853` cross-checks |
| `figures/` | vector PDF figures and plotting script |
| `results/` | archived outputs, dual-compiler parity logs, Lean check receipt, `SHA256SUMS` |
| `PROVENANCE.md` | authorship, verification boundary, and priority audit record |

## Cite as

Michaël Perreault, *The Sharp Fundamental Gap for the One-Dimensional Neumann p-Laplacian with Convex Potentials*, preprint, version 1.0.1, 2026. See `CITATION.cff`.

## Licenses

The text and figures are licensed under CC BY 4.0 (`LICENSE-paper.md`). The code and Lean formalization are licensed under the MIT License (`LICENSE`).
