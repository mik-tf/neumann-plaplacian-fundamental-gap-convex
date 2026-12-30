---
title: "Why Tilting a Nonlinear Drum Never Shrinks Its Fundamental Tone Gap"
author: "Michaël Perreault"
description: "A plain-language introduction to the sharp fundamental gap for the one-dimensional Neumann p-Laplacian with convex potentials across all p in (1, infinity)."
date: "2026-12-30"
format: "article"
toc: false
mainfont: "Latin Modern Roman"
mainfontoptions: "SmallCapsFont=Latin Modern Roman Caps"
sansfont: "Latin Modern Sans"
monofont: "Latin Modern Mono"
greekfont: "cmunrm.otf"
greekfontoptions: "BoldFont=cmunbx.otf,ItalicFont=cmunti.otf,BoldItalicFont=cmunbi.otf"
header_footer_policy: "all"
footer: "© 2026 Michaël Perreault · CC BY 4.0"
pageof: true
date_footer: "YYYY-MM-DD"
header_title: "Neumann p-Laplacian fundamental gap"
header-includes:
  - |
    ```{=latex}
    \usepackage{float}\floatplacement{figure}{H}
    ```
---

Michaël Perreault, ORCID 0009-0003-0017-7658, Independent researcher.

**Abstract.** A vibrating string or nonlinear rod with free ends has a lowest uniform mode and a first oscillating mode, separated by an eigenvalue gap. In the linear world ($p = 2$), adding any bowl-shaped (convex) potential energy $V(x)$ is known to widen the separation $\lambda_2 - \lambda_1$ between the first two Neumann eigenvalues relative to a flat potential. When the differential operator becomes nonlinear ($p \in (1, \infty)$), the familiar linear tools disappear. This companion note explains why the sharp Neumann gap bound $(p - 1)(\pi_p/D)^p$ still holds universally for every exponent $p > 1$, every interval length $D > 0$, and every continuous convex potential, with equality only when the potential is completely flat.

**Keywords.** $p$-Laplacian, Neumann eigenvalues, fundamental gap, convex potential, generalized Prüfer phase.

**MSC 2020.** 35P30 (primary); 35J92, 34L15, 35P15 (secondary).

*Version 1.0.1, 2026-12-30. DOI: [10.5281/zenodo.25798708](https://doi.org/10.5281/zenodo.25798708). Preprint. CC BY 4.0.*

# Free ends and the nonlinear tone gap {#sec.free}

Consider a one-dimensional medium on an interval $I$ of length $D > 0$ whose ends are left free to move, expressed by the Neumann boundary condition $u'(\partial I) = 0$. Its standing vibration modes satisfy the nonlinear $p$-Laplacian equation
$$-\bigl(|u'|^{p-2} u'\bigr)' + V(x)|u|^{p-2}u = \lambda |u|^{p-2}u, \qquad p \in (1, \infty),$$
where $V(x)$ represents a continuous convex background potential. When $V$ is constant, the ground mode is completely flat ($u_1 = \text{const}$) with $\lambda_{1,p}^N = V$, while the second mode has eigenvalue gap $G_0 = (p - 1)(\pi_p/D)^p$. Does adding a non-constant convex potential $V$ ever bring the first two eigenvalues $\lambda_{1,p}^N$ and $\lambda_{2,p}^N$ closer together than $G_0$?

![Neumann eigenmodes under an affine tilt and the universal convex gap floor. Panel (a) shows the normalized first two modes $u_1$ and $u_2$ on $(-1, 1)$ for $p = 2$ with flat potential ($V = 0$, dashed) and tilted potential ($V = 1.5 x$, solid). Panel (b) compares the normalized gap $g(V)/G_0$ for affine ($x$), quadratic ($5 x^2$), and V-shaped ($10|x|$) convex potentials across $1.5 \le p \le 4.5$, all staying strictly above the constant-potential floor $1.0$.](figures/fig1_neumann_gap_overview.pdf){#fig.intro width=88%}

<!-- audio-description
Figure 1 has two panels. Panel (a) plots the first two L^2-normalized Neumann eigenfunctions on [-1, 1] at p = 2: for flat V = 0, u_1 is constant at 1/sqrt(2) (blue dashed) and u_2 is -sin(pi x / 2) (orange dashed); for tilted V = 1.5 x, u_1 decays monotonically from 1.0 to 0.38 (blue solid) and u_2 crosses zero to the left of x = 0 (orange solid). Panel (b) plots g(V)/G_0 against p in [1.5, 4.5] for V = x (blue), 5 x^2 (green dashed), and 10|x| (orange dash-dot), all strictly above the dashed line 1.0 and the shaded forbidden zone below 1.0.
-->

Figure \ref{fig.intro} shows how convex bending and tilting elevate the gap strictly above the uniform-potential floor $G_0$. By contrast, pinning the endpoints to zero (the Dirichlet problem settled by Chen and Hauer [CH26]) yields a strictly larger gap constant $(p - 1)(2^p - 1)(\pi_p/D)^p$, while leaving the ends free changes the phase boundary conditions and forces a completely different analytical comparison.

# Why tilting cannot shrink the gap {#sec.tilt}

By a convexity-to-affine reduction, any convex potential $V$ on $[-1, 1]$ can be compared against straight linear ramps $V_a(x) = a x$. At first sight, tilting by $a > 0$ looks dangerous: the lowest eigenvalue $\lambda_{1,p}^N(a x)$ drops below zero into $(-a, 0)$, and if $\lambda_{2,p}^N(a x)$ were ever smaller than $a$, the potential crossing $a x = \lambda_2$ could permit the generalized Prüfer phase velocity $\theta'(x) = k(1 - (a x / \lambda_2)|C_p(\theta)|^p)$ to change sign or vanish inside $[-1, 1]$.

Three elementary steps close the gap unconditionally:

- **Energy balance at the endpoints:** Integrating the nonlinear energy along $[-1, 1]$ relates the boundary densities at $-1$ and $+1$ to $\lambda_i$ and $a$. At any slope $a > 0$ where the gap could reach a minimum, subtracting the two balances forces $\lambda_2(a) > a$, keeping $1 - (a x/\lambda_2)|C_p(\theta)|^p \ge 1 - a/\lambda_2 > 0$ strictly positive everywhere on $[-1, 1]$.
- **Reflected phase comparison:** Because $\lambda_2(a) > a$, the generalized Prüfer angle $\theta(x)$ moves strictly forward from $0$ to $\pi_p$. Its inverse $X(s)$ moves faster on the right half-period than on the left, forcing $X(s) + X(\pi_p - s) < 0$ and $X(s)^2 > X(\pi_p - s)^2$ on $(0, \pi_p/2)$.
- **Paired positivity:** Pairing opposite points $(s, \pi_p - s)$ turns the net phase integral into a strictly positive integral, proving $\lambda_2(a) > G_0$ and $\lambda_2(a) - \lambda_1(a) > G_0$.

Combining this exclusion for linear tilts with envelope monotonicity extends the sharp lower bound and constant-potential rigidity to every continuous convex potential.

# Verification and scope {#sec.scope}

The ordered-field algebraic steps of the endpoint identity, reflected derivative ordering, square gap, paired-integral positivity, and contradiction assembly are formalized without `sorry` in `lean/NeumannPLapGap/` (`lean/Challenge.lean` contains the separate 13-theorem statement-benchmark file verified against the library), supplemented by a zero-libm directed-rounding C99 interval certifier (`code/cert_neumann_plap_gap.c`) and independent `mpmath`/`DOP853` cross-checks (`code/mpmath_crosscheck.py`). The theorem applies specifically to the one-dimensional Neumann $p$-Laplacian on bounded intervals with continuous convex potentials; higher dimensions, mixed Robin couplings, and higher eigenvalue gaps lie outside its scope.

# Use of AI {#sec.ai}

Gemini (Google), ChatGPT (OpenAI), Grok (xAI) and Qwen (Alibaba) were used in December 2026, under the author's direction, for drafting, figures and checks.

# Read the research paper {#sec.read}

For complete proofs, Lean 4 formalization details, and interval certification tables, see the companion research article *The Sharp Fundamental Gap for the One-Dimensional Neumann p-Laplacian with Convex Potentials* (`paper.md` and the main article PDF in this repository).

# References {#sec.refs}

- **[AC11]** B. Andrews, J. Clutterbuck, *Proof of the fundamental gap conjecture*, J. Amer. Math. Soc. **24** (2011), no. 3, 899-916, doi:10.1090/s0894-0347-2011-00699-1, arXiv:1006.1686.
- **[ACH20]** B. Andrews, J. Clutterbuck, D. Hauer, *The fundamental gap for a one-dimensional Schrödinger operator with Robin boundary conditions*, preprint (2020), arXiv:2002.06900.
- **[CH26]** R. Chen, D. Hauer, *Fundamental gaps for the Dirichlet p-Laplacian on convex domains*, preprint (2026), arXiv:2608.13443.
- **[Lav94]** R. B. Lavine, *The eigenvalue gap for one-dimensional convex potentials*, Proc. Amer. Math. Soc. **121** (1994), no. 3, 815-821, doi:10.1090/s0002-9939-1994-1185270-4.
- **[Per26]** M. Perreault, *Sharp Conical Lower Bounds and Large-p Asymptotics for the Fundamental Eigenvalue Ratio of One-Dimensional p-Laplacian Confining Convex Wells*, preprint (2026), doi:10.5281/zenodo.25774928.
- **[PW60]** L. E. Payne, H. F. Weinberger, *An optimal Poincaré inequality for convex domains*, Arch. Rational Mech. Anal. **5** (1960), 286-292, doi:10.1007/BF00252910.
