---
title: "The Sharp Fundamental Gap for the One-Dimensional Neumann p-Laplacian with Convex Potentials"
author: "Michaël Perreault"
description: "Universal sharp fundamental gap lower bound lambda_{2,p}^N(V) - lambda_{1,p}^N(V) >= (p - 1)(pi_p / D)^p for all 1 < p < infinity, all bounded intervals I of length D > 0, and all continuous convex potentials V in C(bar(I)), with equality iff V is constant on I."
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
    \usepackage{needspace}
    \numberwithin{lemma}{section}
    \makeatletter\AtBeginDocument{\let\c@corollary\c@theorem\let\thecorollary\thetheorem}\makeatother
    ```
---

Michaël Perreault, ORCID 0009-0003-0017-7658, Independent researcher.

**Abstract.** Let $1 < p < \infty$, let $I \subset \mathbb{R}$ be a bounded open interval of length $D > 0$, and let $V \in C(\overline{I})$ be convex. We prove that the first two Neumann eigenvalues $\lambda_{1,p}^N(V) < \lambda_{2,p}^N(V)$ of the one-dimensional $p$-Laplacian Schrödinger operator $-\bigl(|u'|^{p-2}u'\bigr)' + V(x)|u|^{p-2}u = \lambda|u|^{p-2}u$ on $I$, subject to $u'(\partial I) = 0$, satisfy the sharp fundamental gap inequality $\lambda_{2,p}^N(V) - \lambda_{1,p}^N(V) \ge (p - 1)(\pi_p/D)^p$, where $\pi_p := 2\pi/(p\sin(\pi/p))$, with equality if and only if $V$ is constant on $I$. This settles the pure Neumann nonlinear gap problem across all exponents $p > 1$, complementing the Dirichlet $p$-Laplacian gap bound $(p - 1)(2^p - 1)(\pi_p/D)^p$ of Chen and Hauer and the whole-line conical eigenvalue ratio bound for confining convex wells. Our proof, relying on standard simplicity and nodal results, normalizes to $[-1, 1]$, reduces convex potentials to affine tilts $V_a(x) = a x$ with half-line rescaling coercivity at scale $a^{1/(p+1)}$, and establishes a nonlinear energy trace identity forcing $\lambda_{2,p}^N(a x) > a$ at any stationary tilt $a > 0$, thereby eliminating the generalized Prüfer turning point inside $(-1, 1)$. Inverting the generalized Prüfer phase $X = \theta^{-1} : [0, \pi_p] \to [-1, 1]$ yields the reflected derivative ordering $X'(s) < X'(\pi_p - s)$, reflected sum negativity $X(s) + X(\pi_p - s) < 0$, and paired-integral positivity $I > 0$, forcing a contradiction with any putative gap below the free constant-potential bound. Equality rigidity for general non-affine convex potentials follows via envelope monotonicity and the two-moment chord inequality. The ordered-field algebraic core is formalized without `sorry` in standalone Lean 4.36.0 (paired with a separate 13-theorem statement-benchmark file), supplemented by a zero-libm directed-rounding C99 interval certifier and independent numerical cross-checks.

**Keywords.** $p$-Laplacian, Neumann eigenvalues, fundamental gap, convex potential, generalized Prüfer transformation, energy trace identity, Lean 4.

**MSC 2020.** 35P30 (primary); 35J92, 34L15, 35P15 (secondary).

*Version 1.0.1, 2026-12-30. DOI: [10.5281/zenodo.25798708](https://doi.org/10.5281/zenodo.25798708). Preprint. CC BY 4.0.*

# Introduction {#sec.intro}

## The nonlinear Neumann fundamental gap problem {#sec.question}

The fundamental gap $\lambda_2 - \lambda_1$ of a Schrödinger operator $-\Delta + V$ with convex potential $V$ on a bounded convex domain $\Omega \subset \mathbb{R}^d$ of diameter $D$ is a classical subject linking spectral geometry, log-concavity, and comparison analysis. In the linear case $p = 2$, Singer, Wong, Yau, and Yau [SWYY85] initiated convexity gap estimates under Dirichlet boundary conditions, Payne and Weinberger [PW60] established the sharp Neumann Poincaré bound $\lambda_{2,2}^N(0) \ge \pi^2/D^2$ for zero potential, Brascamp and Lieb [BL76] proved log-concavity of ground states, Ashbaugh and Benguria [AB89] proved the sharp symmetric single-well gap inequality in dimension one, Lavine [Lav94] settled the one-dimensional Dirichlet and Neumann fundamental gaps for general convex potentials, and Andrews and Clutterbuck [AC11] resolved the multi-dimensional Dirichlet fundamental gap conjecture $\lambda_2 - \lambda_1 \ge 3\pi^2/D^2$.

For the nonlinear $p$-Laplacian ($1 < p < \infty$), extending sharp gap bounds faces substantial obstructions: linear Wronskians, Brascamp-Lieb log-concavity, and $L^2$ orthogonality fail when $p \ne 2$, and the ground state can exhibit flat or degenerate slope behavior. On bounded intervals, Lindqvist [Lin90] and Allegretto and Huang [AH98] developed Picone uniqueness and variational simplicity; Fleckinger, Harrell, and de Thélin [FHT04] studied eigenvalue ratios; Cheng, Lian, and Wang [CLW11] proved dual Dirichlet eigenvalue gap bounds for centered single-well potentials and Cheng [Che14] established $\lambda_{2,p}^N \ge \lambda_{1,p}^D$ under symmetric transition hypotheses; Andrews, Clutterbuck, and Hauer [ACH20] established the nonlinear Robin and Neumann symmetric single-well gap, strict convex-to-affine reduction, eigenvalue variation formulas, and logarithmic-flux monotonicity on intervals; and Chen and Hauer [CH26] recently proved the sharp Dirichlet $p$-Laplacian fundamental gap lower bound $\lambda_{2,p}^D(V) - \lambda_{1,p}^D(V) \ge (p - 1)(2^p - 1)(\pi_p/D)^p$ for convex potentials on bounded intervals. On the whole real line $\mathbb{R}$, Perreault [Per26] established the scale-invariant lower bound $\lambda_2^{(p)}(V)/\lambda_1^{(p)}(V) \ge C_{\mathrm{Airy}}(p)$ for even confining convex wells normalized by $V(0) = 0$ via the linear cone $V(x) = c|x|$.

What remained open across the full exponent range $1 < p < \infty$ was the **Neumann** $p$-Laplacian fundamental gap $\lambda_{2,p}^N(V) - \lambda_{1,p}^N(V)$ for general (including asymmetric) continuous convex potentials on a bounded interval $I$ of length $D > 0$, and specifically the unrestricted asymmetric affine comparison problem $\lambda_{2,p}^N(a x) - \lambda_{1,p}^N(a x) > G_0$ for $a \ne 0$. Notice three features that make the Neumann problem structurally distinct from both the Dirichlet gap [CH26] and the whole-line ratio [Per26]:
1. Under Neumann boundary conditions $u'(\partial I) = 0$, the free gap $G_0 = (p - 1)(\pi_p/D)^p$ is strictly smaller than the Dirichlet gap $(p - 1)(2^p - 1)(\pi_p/D)^p$ by the factor $2^p - 1$, and there is no symmetric reflection barrier $V = c|x|$ on $\mathbb{R}$ because the spectrum on a bounded interval starts with $\lambda_{1,p}^N(0) = 0$.
2. Under an affine tilt $V_a(x) = a x$ ($a > 0$) on $[-1, 1]$, the ground eigenvalue is strictly negative ($\lambda_{1,p}^N(a x) \in (-a, 0)$) with nonlinear small-tilt asymptotics when $1 < p < 2$, while for general slopes $a > 0$ a turning point $x_* = \lambda_{2,p}^N(a x)/a \in (-1, 1]$ can occur whenever $\lambda_2 \le a$ (interior when $\lambda_2 < a$), obstructing direct Prüfer integration across $[-1, 1]$.
3. Unlike the Dirichlet case where $u_i(\partial I) = 0$, the boundary densities $L_i = |u_i(-1)|^p$ and $R_i = |u_i(1)|^p$ are nonzero and carry exact variational balance information at any stationary tilt.

In this paper we resolve the one-dimensional Neumann $p$-Laplacian fundamental gap completely for all $1 < p < \infty$ and all continuous convex potentials $V \in C(\overline{I})$.

## Main theorem and proof overview {#sec.theorems}

For $1 < p < \infty$, let $p' := p/(p-1) \in (1, \infty)$ be the conjugate exponent and define the generalized trigonometric half-period
$$\pi_p := 2 \int_0^1 \frac{dt}{(1 - t^p)^{1/p}} = \frac{2\pi}{p \sin(\pi/p)}.$$
Given a bounded open interval $I = (x_-, x_+) \subset \mathbb{R}$ of length $D = x_+ - x_- > 0$ and a continuous convex potential $V \in C(\overline{I})$, we study the weak Neumann eigenvalue problem
$$-\bigl(|u'|^{p-2} u'\bigr)' + V(x)|u|^{p-2}u = \lambda |u|^{p-2}u \quad \text{on } I, \qquad u'(x_-) = u'(x_+) = 0, \tag{1}$$
whose first two Lusternik-Schnirelmann variational eigenvalues are $\lambda_{1,p}^N(V) < \lambda_{2,p}^N(V)$.

```{=latex}
\begin{theorem}[Sharp fundamental gap for the 1D Neumann $p$-Laplacian]\label{thm.main}
Let $1 < p < \infty$, let $I \subset \mathbb{R}$ be a bounded open interval of length $D > 0$, and let $V \in C(\overline{I})$ be convex. Then the first two Neumann eigenvalues of (1) satisfy
\[\lambda_{2,p}^N(V) - \lambda_{1,p}^N(V) \ge (p - 1)\left(\frac{\pi_p}{D}\right)^p, \qquad \pi_p := \frac{2\pi}{p \sin(\pi/p)},\]
with equality if and only if $V$ is constant on $I$.
\end{theorem}
```

<!-- statement
id: thm-main
label: PROVED
-->

The main asymmetric affine comparison and turning-point elimination are proved completely from first principles, building on standard one-dimensional $p$-Laplacian variational simplicity and logarithmic-flux foundations [Lin90; AH98; ACH20]. After normalizing $I$ to $(-1, 1)$ ($D = 2$, free Neumann gap $G_0 := (p - 1)(\pi_p/2)^p$), the proof proceeds in six steps:

1. **Convex-to-affine reduction and coercivity (Section \ref{sec.affine}):** Using the logarithmic flux quotient $w_i = |u_i'|^{p-2}u_i' / (|u_i|^{p-2}u_i)$ (following [ACH20, Lemma 2.3]), $(u_2/u_1)' > 0$ on $(-1, 1)$ with $(u_2/u_1)'(\pm 1) = 0$ holds for all $1 < p < \infty$. Nodal-domain rescaling with $p$-Pohozaev cancellation proves differentiability of $\lambda_{2,p}^N$ along $V_{t,a} = t V + a x$ for every $V \in C([-1, 1])$ convex (compare [ACH20, Lemma 2.1]), and rescaling $y = a^{1/(p+1)}(x+1)$ establishes half-line coercivity $\lim_{|a|\to\infty} g(a) = +\infty$, where $g(a) := \lambda_{2,p}^N(a x) - \lambda_{1,p}^N(a x)$.
2. **Stationary endpoint ordering and nonlinear energy trace identity (Section \ref{sec.trace}):** At any stationary tilt $a > 0$ ($g'(a) = 0$), the two-moment conditions $\int_{-1}^1 D = \int_{-1}^1 x D = 0$ on $D = |u_2|^p - |u_1|^p$ force $L_2 > L_1$ and $R_2 > R_1$, while $-a < \lambda_1 < 0$ forces $u_1' < 0$ and $L_1 > R_1$. Integrating the nonlinear energy $\mathcal{E}_i = (p-1)|u_i'|^p + (\lambda_i - a x)|u_i|^p$ gives $(\lambda_i - a)R_i - (\lambda_i + a)L_i = -a$, and subtraction forces $\lambda_2(a) > a$, eliminating any turning point inside $[-1, 1]$.
3. **Inverse generalized Prüfer reflection (Section \ref{sec.prufer}):** With $k = (\lambda_2/(p-1))^{1/p}$ and $b = a/\lambda_2 \in (0, 1)$, the generalized Prüfer phase $\theta$ of $u_2$ is strictly increasing from $\theta(-1) = 0$ to $\theta(1) = \pi_p$, so $X = \theta^{-1} : [0, \pi_p] \to [-1, 1]$ obeys $X'(s) < X'(\pi_p - s)$ on $(0, \pi_p/2)$.
4. **Reflected sum negativity and square ordering (Section \ref{sec.prufer}):** Setting $S(s) := X(s) + X(\pi_p - s)$ gives $S(0) = 0$ and $S'(s) < 0$, hence $X(s) + X(\pi_p - s) < 0$ and $X(s)^2 > X(\pi_p - s)^2$ on $(0, \pi_p/2)$.
5. **Paired-integral positivity (Section \ref{sec.prufer}):** Integrating $\theta'(x) = k(1 - b x F(\theta(x)))$ and pairing $(s, \pi_p - s)$ after integration by parts yields $\pi_p = 2k - k b I$ with $I = -\frac{1}{2}\int_0^{\pi_p/2} (X(s)^2 - X(\pi_p - s)^2)F'(s)\,ds > 0$, forcing $\lambda_2(a) > G_0$ and $g(a) > G_0$.
6. **Equality rigidity (Section \ref{sec.rigidity}):** Monotonicity of $h(t) := \min_a \mathrm{gap}(t V + a x)$ on $[0, 1]$ combined with strict positivity of $\int_{-1}^1 (V - \ell) D_V\,dx$ for non-affine convex $V$ proves $\mathrm{gap}(V) = G_0$ if and only if $V$ is constant.

We illustrate these lower-bound predictions numerically across representative affine tilts and curved convex potentials before beginning the proof.

![Normalized Neumann fundamental gap excess for affine and non-affine convex potentials on the normalized interval $(-1, 1)$. Panel (a) shows $(\lambda_{2,p}^N(a x) - \lambda_{1,p}^N(a x))/G_0$ versus affine slope $0 \le a \le 3$ across $p \in \{1.5, 2.0, 3.0, 4.5\}$, touching the sharp floor $1$ only at $a = 0$. Panel (b) compares affine, quadratic ($5 x^2$), V-well ($10|x|$), and exponential ($5 e^x$) convex potentials across $1.3 \le p \le 4.5$, all lying strictly above $G_0$.\label{fig.ratios}](figures/fig1_neumann_gap_ratios.pdf){width=96%}

<!-- audio-description
Figure 1 has two panels. Panel (a) plots the normalized affine gap g(a)/G_0 against slope a from 0 to 3 for p = 1.5 (blue solid), p = 2.0 (green dashed), p = 3.0 (orange dash-dot), and p = 4.5 (purple dotted), with a black dot at (0, 1.0) marked Equality iff a = 0 and a translucent peach forbidden zone below 1.0; all four curves rise strictly above 1.0 for a > 0 up to 1.50 to 1.65 at a = 3.0. Panel (b) plots g(V)/G_0 against p from 1.3 to 4.5 for V = x (blue, near 1.04 to 1.13), 5 x^2 (green dashed, 1.21 to 1.56), 10|x| (orange dash-dot, 1.57 to 2.17), and 5 exp(x) (purple dotted, 2.23 to 2.44), all strictly above the dashed floor 1.0.
-->

Both panels in Figure \ref{fig.ratios} confirm the threshold $G_0$ as a sharp global floor across exponents $p > 1$, with equality attained exclusively at $a = 0$. We now carry out the six analytical steps in detail.

# Variational Formulation, Differentiability, and Coercivity {#sec.affine}

## Normalization, regularity, and quotient monotonicity {#sec.quotient}

Let $I = (c - D/2, c + D/2)$ with $D > 0$. Setting $x = c + (D/2)y$ for $y \in (-1, 1)$ transforms (1) into
$$-\bigl(|v'|^{p-2} v'\bigr)' + \tilde{V}(y)|v|^{p-2}v = \tilde{\lambda} |v|^{p-2}v \quad \text{on } (-1, 1), \qquad v'(\pm 1) = 0,$$
where $v(y) = u(c + (D/2)y)$, $\tilde{V}(y) = (D/2)^p V(c + (D/2)y)$ remains continuous and convex on $[-1, 1]$, and $\tilde{\lambda} = (D/2)^p \lambda$. Because $(D/2)^p (p - 1)(\pi_p/D)^p = (p - 1)(\pi_p/2)^p =: G_0$, proving Theorem \ref{thm.main} on $I = (-1, 1)$ ($D = 2$) establishes the general interval statement immediately. Moreover, adding any constant $c_0$ to $V$ shifts every eigenvalue by $c_0$ and leaves $\lambda_{2,p}^N(V) - \lambda_{1,p}^N(V)$ unchanged.

On $(-1, 1)$, the Sobolev space $W^{1,p}(-1, 1)$ embeds compactly into $C([-1, 1])$. Define the Rayleigh quotient
$$\mathcal{R}_V(u) := \frac{\int_{-1}^1 (|u'|^p + V |u|^p)\,dx}{\int_{-1}^1 |u|^p\,dx}, \qquad u \in W^{1,p}(-1, 1) \setminus \{0\}.$$
The first two Lusternik-Schnirelmann Neumann eigenvalues are
$$\lambda_{1,p}^N(V) = \inf_{u \in \mathcal{S}_p} \mathcal{R}_V(u), \qquad \lambda_{2,p}^N(V) = \inf_{A \in \Sigma_2} \max_{u \in A} \mathcal{R}_V(u),$$
where $\mathcal{S}_p = \{u \in W^{1,p}(-1, 1) : \|u\|_{L^p(-1,1)} = 1\}$ and $\Sigma_2$ is the family of compact symmetric subsets of $\mathcal{S}_p$ of Krasnoselskii genus at least $2$.

```{=latex}
\begin{lemma}[Regularity, uniqueness, and nodal characterization]\label{lem.reg}
Let $V \in C([-1, 1])$ and $1 < p < \infty$. Every eigenfunction $u$ of (1) on $(-1, 1)$ belongs to $C^1([-1, 1])$ with dual flux $w := |u'|^{p-2}u' \in C^1([-1, 1])$, and $|u'|^p = |w|^{p'} \in C^1([-1, 1])$ satisfies $(|u'|^p)' = p' u' w'$ everywhere on $[-1, 1]$. Both $\lambda_{1,p}^N(V)$ and $\lambda_{2,p}^N(V)$ are simple, with $\lambda_{1,p}^N(V) < \lambda_{2,p}^N(V)$; the $L^p$-normalized ground state $u_1$ may be chosen strictly positive on $[-1, 1]$, and the $L^p$-normalized second eigenfunction $u_2$ has a unique zero $z_0 \in (-1, 1)$ with $u_2(\pm 1) \ne 0$ and $u_2'(z_0) \ne 0$.
\end{lemma}
```

<!-- statement
id: lem-reg
label: PROVED
-->

*Proof of Lemma \ref{lem.reg}.* From the weak Neumann formulation, $w = |u'|^{p-2}u'$ has weak derivative $w' = (V - \lambda)|u|^{p-2}u \in C([-1, 1])$, so $w \in C^1([-1, 1])$ with $w(\pm 1) = 0$. Since $\phi_p(t) := |t|^{p-2}t$ is a strictly increasing homeomorphism of $\mathbb{R}$ with inverse $\phi_{p'}(s) = |s|^{p'-2}s$, we obtain $u' = \phi_{p'}(w) \in C([-1, 1])$ and $u'(\pm 1) = 0$. Because $p' = p/(p-1) > 1$, the function $s \mapsto |s|^{p'}$ is $C^1(\mathbb{R})$ with derivative $p' |s|^{p'-2} s = p' \phi_{p'}(s)$; hence $|u'|^p = |w|^{p'} \in C^1([-1, 1])$ and $(|u'|^p)' = p' u' w'$ everywhere, including at critical points where $u' = w = 0$.

If $u(x_0) = u'(x_0) = 0$ at some $x_0 \in [-1, 1]$, then $E(x) := |w(x)|^{p'} + |u(x)|^p$ satisfies $E(x_0) = 0$ and
$$|E'(x)| = \bigl|p'(V(x) - \lambda) + p\bigr|\,|u(x)|^{p-1}|u'(x)| \le C_0 \left(\frac{p-1}{p}|u(x)|^p + \frac{1}{p}|w(x)|^{p'}\right) \le C_0 E(x)$$
by Young's inequality, so Grönwall's inequality forces $u \equiv 0$, meaning no nontrivial eigenfunction can vanish at $\pm 1$ or have a double zero in $(-1, 1)$. Standard Picone identity arguments [Lin90; AH98] imply that $\lambda_{1,p}^N(V)$ is simple with a strictly positive minimizer $u_1 > 0$ on $[-1, 1]$ and that any eigenfunction at $\lambda > \lambda_{1,p}^N(V)$ changes sign. By [ACH20, Lemma 2.2], the Neumann eigenvalues satisfy $\lambda_{1,p}^N(V) < \lambda_{2,p}^N(V) < \lambda_{3,p}^N(V)$, both $\lambda_{1,p}^N(V)$ and $\lambda_{2,p}^N(V)$ are simple, and the second eigenfunction $u_2$ has a unique simple interior zero $z_0 \in (-1, 1)$ with $u_2'(z_0) \ne 0$. $\square$

Next we verify the logarithmic-flux quotient monotonicity (compare [ACH20, Lemma 2.3]).

```{=latex}
\begin{lemma}[Quotient monotonicity]\label{lem.quotient}
Let $V \in C([-1, 1])$ and let $u_1 > 0$ and $u_2$ (chosen with $u_2(-1) < 0 < u_2(1)$) be the $L^p$-normalized first and second Neumann eigenfunctions of (1). Then $q(x) := u_2(x)/u_1(x)$ satisfies $q'(x) > 0$ for all $x \in (-1, 1)$ and is strictly increasing on $[-1, 1]$.
\end{lemma}
```

<!-- statement
id: lem-quotient
label: PROVED
-->

*Proof of Lemma \ref{lem.quotient}.* On $\{u_i \ne 0\}$, set $w_i(x) := |u_i'(x)|^{p-2}u_i'(x) / (|u_i(x)|^{p-2}u_i(x)) = \phi_p(u_i'(x)/u_i(x))$. Differentiating gives the first-order Riccati equation
$$w_i'(x) = V(x) - \lambda_i - (p - 1)|w_i(x)|^{p'}, \qquad i = 1, 2,$$
with Neumann boundary values $w_1(\pm 1) = w_2(\pm 1) = 0$. Note that $w_2'(x) - w_1'(x) = -(\lambda_2 - \lambda_1) < 0$ at any point where $w_2(x) = w_1(x)$.

On $(-1, z_0)$, where $u_2 < 0$ and $u_2(z_0^-) = 0$ with $u_2'(z_0) > 0$, we have $w_2(-1) - w_1(-1) = 0$ and $(w_2 - w_1)'(-1) = -(\lambda_2 - \lambda_1) < 0$, so $w_2 < w_1$ immediately to the right of $-1$. Because $(w_2 - w_1)' < 0$ at every crossing $w_2 = w_1$, $w_2 - w_1$ cannot return to $0$ from below, so $w_2(x) < w_1(x)$ on all of $(-1, z_0)$. Since $\phi_{p'}$ is strictly increasing, $u_2'/u_2 < u_1'/u_1$ on $(-1, z_0)$. Writing $u_2 = -|u_2| < 0$ yields
$$q'(x) = \frac{u_2' u_1 - u_2 u_1'}{u_1^2} = \frac{|u_2|}{u_1}\left(\frac{u_1'}{u_1} - \frac{u_2'}{u_2}\right) > 0 \qquad \text{on } (-1, z_0).$$
Similarly, on $(z_0, 1)$, we have $\lim_{x \to z_0^+} w_2(x) = +\infty > w_1(z_0)$, $w_2(1) - w_1(1) = 0$, and $(w_2 - w_1)'(1) = -(\lambda_2 - \lambda_1) < 0$, so $w_2(x) - w_1(x) > 0$ for all $x < 1$ sufficiently close to $1$. If $w_2(x_0) \le w_1(x_0)$ held at some $x_0 \in (z_0, 1)$, then by continuity there would be a rightmost crossing $x_1 \in [x_0, 1)$ where $w_2(x_1) = w_1(x_1)$ and $(w_2 - w_1)'(x_1) \ge 0$, contradicting $(w_2 - w_1)'(x_1) = -(\lambda_2 - \lambda_1) < 0$. Hence $w_2 > w_1$ and $u_2'/u_2 > u_1'/u_1$ on $(z_0, 1)$, giving $q' = (u_2/u_1)(u_2'/u_2 - u_1'/u_1) > 0$ on $(z_0, 1)$. Finally, $q'(z_0) = u_2'(z_0)/u_1(z_0) > 0$ and $q'(\pm 1) = 0$ (since $u_1'(\pm 1) = u_2'(\pm 1) = 0$), so $q'(x) > 0$ on all of $(-1, 1)$ and $q$ is strictly increasing on $[-1, 1]$. $\square$

## Differentiability of eigenvalues and affine perturbations {#sec.diff}

For $V \in C([-1, 1])$ convex and $(t, a) \in [0, 1] \times \mathbb{R}$, set $V_{t,a}(x) := t V(x) + a x$ and let $\lambda_i(t, a) := \lambda_{i,p}^N(V_{t,a})$ with normalized eigenfunctions $u_i^{(t,a)}$ ($u_1 > 0$, $u_2(-1) < 0 < u_2(1)$) and gap $G(t, a) := \lambda_2(t, a) - \lambda_1(t, a)$.

```{=latex}
\begin{lemma}[Nodal-rescaling differentiability of $\lambda_1$ and $\lambda_2$]\label{lem.diff}
For every convex potential $V \in C([-1, 1])$ and $W \in C([-1, 1])$, the eigenvalues $\lambda_i(V + s W)$ ($i = 1, 2$) are differentiable with respect to $s$ at $s = 0$, with
\[\left.\frac{d}{ds}\right|_{s=0} \lambda_i(V + s W) = \int_{-1}^1 W(x) |u_i(x)|^p\,dx.\]
In particular, $\lambda_1(t, a)$, $\lambda_2(t, a)$, and $G(t, a)$ are $C^1$ in $(t, a) \in [0, 1] \times \mathbb{R}$, with $\partial_t G(t, a) = \int_{-1}^1 V D_{t,a}\,dx$ and $\partial_a G(t, a) = \int_{-1}^1 x D_{t,a}\,dx$, where $D_{t,a} := |u_2^{(t,a)}|^p - |u_1^{(t,a)}|^p$.
\end{lemma}
```

<!-- statement
id: lem-diff
label: PROVED
-->

*Proof of Lemma \ref{lem.diff}.* By the variational definitions on $\mathcal{S}_p$ and $\Sigma_2$, testing $V + s W$ against $V$ gives the uniform minmax Lipschitz estimate $|\lambda_i(V + s W) - \lambda_i(V)| \le |s|\|W\|_\infty$. Uniform $W^{1,p}$ bounds $\|u_i^{(s)}\|_{W^{1,p}} \le C$, compact embedding $W^{1,p}(-1, 1) \hookrightarrow C([-1, 1])$, and simplicity of $\lambda_i(V)$ (Lemma \ref{lem.reg}) force $u_i^{(s)} \to u_i$ uniformly on $[-1, 1]$ as $s \to 0$; integrating $w_i^{(s)}(x) = \int_{-1}^x (V + sW - \lambda_i(V+sW))|u_i^{(s)}|^{p-2}u_i^{(s)}\,dy$ then yields $w_i^{(s)} \to w_i$ uniformly, hence $u_i'^{(s)} = \phi_{p'}(w_i^{(s)}) \to u_i'$ uniformly, so $u_i^{(s)} \to u_i$ in $C^1([-1, 1])$ (and $z_s \to z_0$ for the unique zero of $u_2^{(s)}$). For $i = 1$, testing $\lambda_1(V + s W)$ with $u_1$ and $\lambda_1(V)$ with $u_1^{(s)}$ immediately yields
$$\int_{-1}^1 W |u_1^{(s)}|^p\,dx \le \frac{\lambda_1(V + s W) - \lambda_1(V)}{s} \le \int_{-1}^1 W |u_1|^p\,dx \quad (s > 0),$$
and the reversed inequalities for $s < 0$, proving the $i = 1$ formula.

For $i = 2$, $u_2$ restricts on $(-1, z_0)$ and $(z_0, 1)$ to ground states of the mixed Neumann-Dirichlet and Dirichlet-Neumann problems; setting $\theta_- := \int_{-1}^{z_0} |u_2|^p\,dx$, $\theta_+ := \int_{z_0}^1 |u_2|^p\,dx$ ($\theta_- + \theta_+ = 1$), the rescaled restrictions $u_- := \theta_-^{-1/p} u_2|_{[-1, z_0]}$ and $u_+ := \theta_+^{-1/p} u_2|_{[z_0, 1]}$ are individually $L^p$-normalized. Because $V \in C([-1, 1])$ is convex, its right derivative $V'_+$ is nondecreasing on $(-1, 1)$ and $V \in W^{1,1}(-1, 1)$; moreover, convexity implies $V(-1) \ge V(y) + V'_+(y)(-1 - y)$ and $V'_+(y) \le V'_+(z_0 + \delta_0)$ for $y \in (-1, z_0 + \delta_0]$ ($\delta_0 > 0$ small so $z_0 + \delta_0 < 1$), so $|(y+1)V'_+(y)|$ is uniformly bounded on $(-1, z_0 + \delta_0]$, and symmetrically $|(1-y)V'_+(y)|$ is uniformly bounded on $[z_0 - \delta_0, 1)$.

Multiplying the equation $(|u_-'|^{p-2} u_-')' = (V - \lambda_2)|u_-|^{p-2} u_-$ by $(x+1)u_-'$ and integrating over $(-1, z_0)$ (using $|u_-'|^p = |w_-|^{p'} \in C^1$, $V \in W^{1,1}$, and $u_-(z_0) = 0$) yields the $p$-Pohozaev identity
$$-p\int_{-1}^{z_0} |u_-'|^p\,dx + \int_{-1}^{z_0} (x+1) V'_+(x) |u_-(x)|^p\,dx = -(p - 1)(1 + z_0)|u_-'(z_0)|^p. \tag{2}$$
Put $\delta := z_s - z_0$. Rescaling $[-1, z_0]$ onto $[-1, z_s]$ via $y = -1 + \alpha_-(x + 1)$ with $\alpha_- = (1 + z_s)/(1 + z_0) = 1 + \frac{\delta}{1+z_0}$ gives an admissible test function $\hat{u}_-(y) = \alpha_-^{-1/p} u_-(x)$ for the left nodal domain $(-1, z_s)$ of $V + s W$, with $\hat{u}_-'(y) = \alpha_-^{-1 - 1/p} u_-'(x)$ and $dy = \alpha_-\,dx$. Expanding $\alpha_-^{-p} = 1 - \frac{p\delta}{1+z_0} + O(\delta^2)$ and writing $\frac{V(-1 + \alpha_-(x+1)) - V(x)}{\delta} \to \frac{x+1}{1+z_0} V'_+(x)$ almost everywhere with dominated convergence on the bounded integrand $|(x+1)V'_+|$, together with uniform continuity of $W$, gives
$$\int_{-1}^{z_s} |\hat{u}_-'|^p\,dy - \int_{-1}^{z_0}|u_-'|^p\,dx = -\frac{p\delta}{1+z_0}\int_{-1}^{z_0}|u_-'|^p\,dx + O(\delta^2),$$
$$\int_{-1}^{z_s} V(y)|\hat{u}_-|^p\,dy - \int_{-1}^{z_0} V(x)|u_-|^p\,dx = \frac{\delta}{1+z_0}\int_{-1}^{z_0}(x+1)V'_+(x)|u_-|^p\,dx + o(|\delta|),$$
and $s\int_{-1}^{z_s} W|\hat{u}_-|^p\,dy = \frac{s}{\theta_-}\int_{-1}^{z_0} W|u_2|^p\,dx + o(|s|)$. Comparing the variational characterization on $(-1, z_s)$ with $\lambda_2(V) = \int_{-1}^{z_0}(|u_-'|^p + V|u_-|^p)\,dx$ and substituting the Pohozaev identity (2) directly yields
$$\lambda_2(V + s W) - \lambda_2(V) \le \frac{s}{\theta_-}\int_{-1}^{z_0} W |u_2|^p\,dx - \frac{(p-1)|u_2'(z_0)|^p}{\theta_-}\delta + o(|s| + |\delta|).$$
Symmetrically, rescaling $[z_0, 1]$ onto $[z_s, 1]$ via $y = 1 - \alpha_+(1 - x)$ with $\alpha_+ = (1 - z_s)/(1 - z_0)$ yields
$$\lambda_2(V + s W) - \lambda_2(V) \le \frac{s}{\theta_+}\int_{z_0}^1 W |u_2|^p\,dx + \frac{(p-1)|u_2'(z_0)|^p}{\theta_+}\delta + o(|s| + |\delta|).$$
Combining the left upper bound (when $\delta \ge 0$) or the right upper bound (when $\delta \le 0$) with the minmax lower bound $\lambda_2(V + s W) - \lambda_2(V) \ge -|s|\|W\|_\infty$ moves $(p - 1)|u_2'(z_0)|^p|\delta|/\max(\theta_-, \theta_+)$ to the left-hand side; since $|u_2'(z_0)| > 0$, absorbing the $o(|s| + |\delta|)$ remainder forces $|z_s - z_0| = O(|s|)$ for small $|s|$. Multiplying the two nodal upper bounds by $\theta_-$ and $\theta_+$ and adding cancels the $\delta$ terms identically, leaving
$$\lambda_2(V + s W) - \lambda_2(V) \le s \int_{-1}^1 W |u_2|^p\,dx + o(|s|).$$
For the matching lower bound, we test the original $V$-problem (without differentiating $W$) with $\hat{v}_-(x) := (\theta_-^{(s)})^{-1/p} \alpha_-^{1/p} u_2^{(s)}(-1 + \alpha_-(x+1))$ on $(-1, z_0)$, where $\theta_-^{(s)} := \int_{-1}^{z_s} |u_2^{(s)}|^p\,dy = \theta_- + o(1)$. Because $\hat{v}_-(z_0) = 0$ and $\|\hat{v}_-\|_{L^p(-1, z_0)} = 1$, by the mixed Neumann-Dirichlet variational characterization on $(-1, z_0)$ we have $\lambda_2(V) \le \int_{-1}^{z_0} (|\hat{v}_-'|^p + V(x)|\hat{v}_-|^p)\,dx$, whereas $\lambda_2(V + s W) = (\theta_-^{(s)})^{-1}\int_{-1}^{z_s} (|(u_2^{(s)})'|^p + (V + s W)|u_2^{(s)}|^p)\,dy$. Changing variables via $y = -1 + \alpha_-(x+1)$, applying $\alpha_-^p = 1 + \frac{p\delta}{1+z_0} + O(\delta^2)$, $u_2^{(s)} \to u_2$ in $C^1$, $\delta = O(|s|)$, dominated convergence on the convex difference $V(x) - V(-1 + \alpha_-(x+1))$, uniform continuity of $W$, and (2) gives
$$\lambda_2(V + s W) - \lambda_2(V) \ge \frac{s}{\theta_-}\int_{-1}^{z_0} W |u_2|^p\,dx - \frac{(p-1)|u_2'(z_0)|^p}{\theta_-}\delta + o(|s|),$$
and symmetrically on $(z_0, 1)$ with $+\frac{(p-1)|u_2'(z_0)|^p}{\theta_+}\delta$. Weighting by $\theta_-$ and $\theta_+$ cancels $\delta$ identically and yields $\lambda_2(V + s W) - \lambda_2(V) \ge s \int_{-1}^1 W |u_2|^p\,dx + o(|s|)$. Dividing by $s$ and letting $s \to 0$ proves the derivative formula for $\lambda_2$ along every continuous perturbation $W$; in particular, taking $W = V$ or $W = x$ shows that $\partial_t \lambda_i(t, a)$ and $\partial_a \lambda_i(t, a)$ exist everywhere on $[0, 1] \times \mathbb{R}$ and depend continuously on $(t, a)$ because $u_i^{(t,a)}$ varies continuously in $C([-1, 1])$, establishing $C^1$ regularity of $G(t, a)$. $\square$

## Half-line rescaling coercivity {#sec.coercivity}

```{=latex}
\begin{lemma}[Coercivity in the affine tilt]\label{lem.coercivity}
Let $V \in C([-1, 1])$ be convex and $1 < p < \infty$. Then $\lim_{|a|\to\infty} G(t, a) = +\infty$ uniformly for $t \in [0, 1]$. Consequently, the continuous even function $g(a) := G(0, a) = \lambda_{2,p}^N(a x) - \lambda_{1,p}^N(a x)$ attains its global minimum on $\mathbb{R}$ at some finite slope $a_* \ge 0$ (and if $\inf_{\mathbb{R}} g < G_0$, or if $g(a_0) \le G_0$ for some $a_0 \ne 0$, then a global minimum is attained at a finite $a_* > 0$ where $g'(a_*) = 0$).
\end{lemma}
```

<!-- statement
id: lem-coercivity
label: PROVED
-->

*Proof of Lemma \ref{lem.coercivity}.* By the reflection $x \mapsto -x$, $g(-a) = g(a)$; for general $t \in [0, 1]$, replacing $V(x)$ by $V(-x)$ reduces $a < 0$ to $a > 0$. Fix $a > 0$ and introduce the rescaled coordinate $y := a^{1/(p+1)}(x + 1) \in [0, L_a]$, where $L_a := 2 a^{1/(p+1)} \to +\infty$. Setting $v(y) = u(-1 + a^{-1/(p+1)} y)$ turns (1) with potential $V_{t,a}(x) = t V(x) + a x$ into
$$-\bigl(|v'|^{p-2} v'\bigr)' + \Bigl(y + a^{-p/(p+1)} t V(-1 + a^{-1/(p+1)} y)\Bigr)|v|^{p-2}v = \mu |v|^{p-2}v \quad \text{on } (0, L_a),$$
with $v'(0) = v'(L_a) = 0$ and $\lambda_j(t, a) = -a + a^{p/(p+1)} \mu_j(t, a)$. Since $|a^{-p/(p+1)} t V| \le a^{-p/(p+1)}\|V\|_\infty \to 0$ uniformly on $[0, L_a]$, we have $|\mu_j(t, a) - \mu_j^{\mathrm{lin}}(L_a)| \le a^{-p/(p+1)}\|V\|_\infty \to 0$, where $\mu_j^{\mathrm{lin}}(L)$ are the first two Neumann eigenvalues of $-(|v'|^{p-2}v')' + y|v|^{p-2}v = \mu|v|^{p-2}v$ on $(0, L)$.

To see that $\liminf_{L\to\infty}(\mu_2^{\mathrm{lin}}(L) - \mu_1^{\mathrm{lin}}(L)) > 0$, test $\mathcal{R}_y$ with two fixed disjointly supported smooth functions on $(0, 2)$ to obtain $\mu_1^{\mathrm{lin}}(L) < \mu_2^{\mathrm{lin}}(L) \le M_0 < \infty$ for all $L \ge 2$. Let $X_{\mathrm{lin}} := \{w \in W^{1,p}(0, \infty) : \int_0^\infty y |w|^p\,dy < \infty\}$, and let $\mu_1^\infty := \inf_{w \in X_{\mathrm{lin}}\setminus\{0\}} \frac{\int_0^\infty (|w'|^p + y|w|^p)\,dy}{\int_0^\infty |w|^p\,dy}$. Testing $\mu_1^{\mathrm{lin}}(L)$ with truncated elements of a minimizing sequence for $\mu_1^\infty$ shows $\limsup_{L\to\infty} \mu_1^{\mathrm{lin}}(L) \le \mu_1^\infty$.

Suppose for contradiction that $\liminf_{L\to\infty} \mu_2^{\mathrm{lin}}(L) \le \mu_1^\infty$, and choose a sequence $L_k \to \infty$ realizing this limit inferior. Let $v_2^{(k)}$ be the second eigenfunction on $(0, L_k)$ with unique zero $z_k \in (0, L_k)$, and define the $L^p$-normalized nodal pieces $w_-^{(k)} = \mathbf{1}_{(0, z_k)} v_2^{(k)} / \|v_2^{(k)}\|_{L^p(0, z_k)}$ and $w_+^{(k)} = \mathbf{1}_{(z_k, L_k)} v_2^{(k)} / \|v_2^{(k)}\|_{L^p(z_k, L_k)}$, both having Rayleigh quotient $\mu_2^{\mathrm{lin}}(L_k) \le M_0$. For any $R \in (0, L_k)$,
$$\int_R^{L_k} |w_\pm^{(k)}(y)|^p\,dy \le \frac{1}{R}\int_R^{L_k} y|w_\pm^{(k)}(y)|^p\,dy \le \frac{M_0}{R}.$$
In particular, $1 = \int_{z_k}^{L_k} |w_+^{(k)}|^p\,dy \le M_0/z_k$ forces $z_k \le M_0$ uniformly, whereas $w_-^{(k)}(z_k) = 0$ gives $|w_-^{(k)}(y)| \le \int_y^{z_k} |(w_-^{(k)})'| \le z_k^{1/p'}\|(w_-^{(k)})'\|_{L^p(0, z_k)}$ for $y \in (0, z_k)$ and hence $1 = \int_0^{z_k} |w_-^{(k)}|^p\,dy \le z_k^p M_0$, forcing $z_k \ge M_0^{-1/p} > 0$ uniformly from below. Fixing any $R > M_0$, once $L_k > R$ both $w_-^{(k)}$ and $w_+^{(k)}$ are uniformly bounded in $W^{1,p}(0, R)$; by diagonal extraction over $R \in \mathbb{N}$ along a subsequence with $z_k \to z_* \in [M_0^{-1/p}, M_0]$, we obtain weak limits $w_-, w_+ \in W^{1,p}_{\mathrm{loc}}([0, \infty))$ with $w_\pm^{(k)} \to w_\pm$ strongly in $L^p_{\mathrm{loc}}([0, \infty))$. Extending $w_\pm^{(k)}$ by $0$ beyond $L_k$ solely for the $L^p(0, \infty)$ norm, the uniform tail bound $M_0/R \to 0$ yields strong convergence in $L^p(0, \infty)$, so $\|w_-\|_{L^p(0,\infty)} = \|w_+\|_{L^p(0,\infty)} = 1$. Weak lower semicontinuity on $(0, R)$ and Fatou's lemma give $w_\pm \in X_{\mathrm{lin}}$ with Rayleigh quotients $\le \liminf \mu_2^{\mathrm{lin}}(L_k) \le \mu_1^\infty$. Thus $|w_-|$ and $|w_+|$ both attain the half-line infimum $\mu_1^\infty$, so on every finite interval $(0, R)$ with $R > z_*$, each satisfies the weak Euler-Lagrange flux equation $-\bigl(||w|'|^{p-2}|w|'\bigr)' + (y - \mu_1^\infty)|w|^{p-1} = 0$ with $|w| \in C^1_{\mathrm{loc}}([0, \infty))$. Because $w_- = 0$ on $[z_*, R]$ and $w_+ = 0$ on $[0, z_*]$ while both $|w_\pm|(z_*) = |w_\pm|'(z_*) = 0$, applying the bounded-interval Grönwall energy estimate of Lemma \ref{lem.reg} on $[0, R]$ forces $w_- \equiv 0$ and $w_+ \equiv 0$ on $[0, R]$ for all $R > z_*$, contradicting $\int_0^\infty |w_\pm|^p\,dy = 1$. Hence $\liminf_{L\to\infty}(\mu_2^{\mathrm{lin}}(L) - \mu_1^{\mathrm{lin}}(L)) = \delta_0 > 0$, so $G(t, a) \ge \frac{1}{2}\delta_0 a^{p/(p+1)} \to +\infty$ uniformly in $t \in [0, 1]$. $\square$

# Nonlinear Energy Trace Identity and Elimination of the Turning Point {#sec.trace}

Suppose $a > 0$ is a stationary point of $g(a) = \lambda_2(a) - \lambda_1(a)$ on $(0, \infty)$, so $g'(a) = 0$. Let $u_1 > 0$ and $u_2$ (here chosen with $u_2(-1) > 0 > u_2(1)$ so that $u_2$ matches the Prüfer phase normalization $\theta(-1) = 0$) be the $L^p$-normalized eigenfunctions of (1) with potential $V_a(x) = a x$ on $[-1, 1]$, and define the boundary densities
$$L_i := |u_i(-1)|^p, \qquad R_i := |u_i(1)|^p, \qquad i = 1, 2.$$

```{=latex}
\begin{lemma}[Stationary endpoint ordering]\label{lem.endord}
At any stationary slope $a > 0$ ($g'(a) = 0$), we have: (1) $L_2 > L_1$ and $R_2 > R_1$; (2) $-a < \lambda_1(a) < 0$; and (3) $u_1'(x) < 0$ for all $x \in (-1, 1)$, hence $L_1 > R_1$.
\end{lemma}
```

<!-- statement
id: lem-endord
label: PROVED
-->

*Proof of Lemma \ref{lem.endord}.* (1) Set $D(x) := |u_2(x)|^p - |u_1(x)|^p$. By normalization and Lemma \ref{lem.diff},
$$\int_{-1}^1 D(x)\,dx = 0 \qquad \text{and} \qquad g'(a) = \int_{-1}^1 x D(x)\,dx = 0.$$
By Lemma \ref{lem.quotient} (applied to $-u_2$, so $u_2/u_1$ is strictly decreasing from positive at $-1$ through $z_0$ to negative at $1$), $|u_2|/u_1$ is strictly decreasing on $[-1, z_0]$ and strictly increasing on $[z_0, 1]$, vanishing at $z_0$. Hence $D(x) = u_1(x)^p\bigl((|u_2(x)|/u_1(x))^p - 1\bigr)$ vanishes at most once on $[-1, z_0)$ and at most once on $(z_0, 1]$, with $D(z_0) = -u_1(z_0)^p < 0$. Notice $D$ cannot satisfy $D \le 0$ everywhere on $(-1, 1)$, because continuity and $D(z_0) < 0$ would force $\int_{-1}^1 D(x)\,dx < 0$. If $D$ had exactly one sign change in $(-1, 1)$, say at $c \in (-1, 1)$, then $D$ would carry opposite nonstrict signs on $(-1, c)$ and $(c, 1)$, so $(x - c)D(x)$ would keep a single nonstrict sign on $(-1, 1)$ while being nonzero near $z_0$, contradicting $\int_{-1}^1 (x - c)D(x)\,dx = 0$. Therefore $D$ has at least two sign changes in $(-1, 1)$, which by piecewise monotonicity forces exactly two interior zeros $-1 < x_1 < z_0 < x_2 < 1$ with sign pattern $(+, -, +)$ on $[-1, 1]$, and hence strictly positive endpoint values $D(-1) > 0$ ($L_2 > L_1$) and $D(1) > 0$ ($R_2 > R_1$).

(2) Testing $\mathcal{R}_{ax}$ with the constant function $u \equiv 1$ gives $\lambda_1(a) \le \frac{1}{2}\int_{-1}^1 a x\,dx = 0$, and equality is impossible because a constant does not solve $(|u'|^{p-2}u')' = (a x - \lambda_1)|u|^{p-2}u$ for $a > 0$; thus $\lambda_1(a) < 0$. Meanwhile, $\lambda_1(a) = \int_{-1}^1 (|u_1'|^p + a x |u_1|^p)\,dx > -a \int_{-1}^1 |u_1|^p\,dx = -a$.

(3) Set $x_* := \lambda_1(a)/a \in (-1, 0)$. For $w_1 = |u_1'|^{p-2}u_1'$, we have $w_1(-1) = w_1(1) = 0$ and $w_1'(x) = (a x - \lambda_1)u_1(x)^{p-1}$, which is strictly negative on $[-1, x_*)$ and strictly positive on $(x_*, 1]$. Hence $w_1(x)$ decreases strictly from $0$ to $w_1(x_*) < 0$ on $[-1, x_*]$ and increases strictly back to $0$ on $[x_*, 1]$, so $w_1(x) < 0$ and $u_1'(x) < 0$ for all $x \in (-1, 1)$. Consequently $u_1(-1) > u_1(1) > 0$, giving $L_1 > R_1$. $\square$

We now prove the decisive nonlinear energy trace identity that eliminates the turning point on $[-1, 1]$.

```{=latex}
\begin{lemma}[Nonlinear energy trace identity and $\lambda_2(a) > a$]\label{lem.trace}
For each $i = 1, 2$ and any $a \in \mathbb{R}$, the eigenfunctions of (1) with $V_a(x) = a x$ satisfy
\[(\lambda_i - a)R_i - (\lambda_i + a)L_i = -a.\]
Consequently, at any stationary slope $a > 0$ ($g'(a) = 0$), subtracting the $i = 1$ identity from $i = 2$ yields
\[(\lambda_2 - a)(R_2 - R_1) = (\lambda_2 + a)(L_2 - L_1) + g(a)(L_1 - R_1),\]
and in particular $\lambda_2(a) > a$.
\end{lemma}
```

<!-- statement
id: lem-trace
label: PROVED
-->

*Proof of Lemma \ref{lem.trace}.* Define the nonlinear energy function
$$\mathcal{E}_i(x) := (p - 1)|u_i'(x)|^p + (\lambda_i - a x)|u_i(x)|^p = (p - 1)|w_i(x)|^{p'} + (\lambda_i - a x)|u_i(x)|^p.$$
By Lemma \ref{lem.reg}, both $|w_i|^{p'}$ and $|u_i|^p$ belong to $C^1([-1, 1])$, with $(|w_i|^{p'})' = p' u_i' w_i' = p' u_i'(a x - \lambda_i)|u_i|^{p-2}u_i$. Since $(p - 1)p' = p$, differentiating $\mathcal{E}_i$ gives exact cancellation:
$$\mathcal{E}_i'(x) = p(a x - \lambda_i)|u_i|^{p-2}u_i u_i' + p(\lambda_i - a x)|u_i|^{p-2}u_i u_i' - a|u_i(x)|^p = -a|u_i(x)|^p.$$
Integrating over $[-1, 1]$ and using $u_i'(\pm 1) = 0$ together with $\int_{-1}^1 |u_i|^p\,dx = 1$ yields
$$(\lambda_i - a)R_i - (\lambda_i + a)L_i = \mathcal{E}_i(1) - \mathcal{E}_i(-1) = -a.$$
Subtracting $i = 1$ from $i = 2$ and substituting $\lambda_1 = \lambda_2 - g(a)$ gives
$$(\lambda_2 - a)(R_2 - R_1) + g(a)R_1 - (\lambda_2 + a)(L_2 - L_1) - g(a)L_1 = 0,$$
which rearranges to
$$(\lambda_2 - a)(R_2 - R_1) = (\lambda_2 + a)(L_2 - L_1) + g(a)(L_1 - R_1).$$
At a stationary slope $a > 0$, Lemma \ref{lem.endord} guarantees $L_2 - L_1 > 0$, $R_2 - R_1 > 0$, $L_1 - R_1 > 0$, and $\lambda_2 + a > \lambda_1 + a > 0$, while $g(a) = \lambda_2 - \lambda_1 > 0$. Thus every factor on the right-hand side is strictly positive and $R_2 - R_1 > 0$, forcing $\lambda_2(a) - a > 0$. $\square$

# Generalized Prüfer Reflection and Paired-Integral Positivity {#sec.prufer}

Fix a stationary tilt $a > 0$, write $\lambda := \lambda_2(a) > a$, and define
$$k := \left(\frac{\lambda}{p - 1}\right)^{1/p} > 0, \qquad b := \frac{a}{\lambda} \in (0, 1).$$
Let $C_p : \mathbb{R} \to \mathbb{R}$ denote the generalized cosine solving
$$-\bigl(|C_p'|^{p-2} C_p'\bigr)' = (p - 1)|C_p|^{p-2} C_p, \qquad C_p(0) = 1, \qquad C_p'(0) = 0.$$
Multiplying by $C_p'$ (using $(|C_p'|^{p-2}C_p') \in C^1$) shows that $|C_p(s)|^p + |C_p'(s)|^p = 1$ for all $s \in \mathbb{R}$. On $[0, \pi_p/2]$, $C_p$ decreases strictly from $1$ to $0$ with $C_p'(s) = -(1 - C_p(s)^p)^{1/p} < 0$ on $(0, \pi_p/2]$, and by odd-reflection symmetry $C_p(\pi_p - s) = -C_p(s)$ for all $s \in [0, \pi_p]$. Define
$$F(s) := |C_p(s)|^p \qquad (s \in [0, \pi_p]).$$
Then $F \in C^1([0, \pi_p])$ satisfies $F(0) = F(\pi_p) = 1$, $F(\pi_p/2) = 0$, $F(\pi_p - s) = F(s)$, $F'(s) = p |C_p(s)|^{p-2} C_p(s) C_p'(s) < 0$ strictly on $(0, \pi_p/2)$, and $F'(\pi_p - s) = -F'(s)$.

```{=latex}
\begin{lemma}[Inverse generalized Prüfer phase equation]\label{lem.prufer}
Let $u_2$ (with $u_2(-1) > 0 > u_2(1)$) be the second Neumann eigenfunction of (1) for $V_a(x) = a x$ at a stationary slope $a > 0$, so $b = a/\lambda_2(a) \in (0, 1)$. Define the generalized Prüfer coordinates $(r, \theta)$ by
\[u_2(x) = r(x) C_p(\theta(x)), \qquad u_2'(x) = k r(x) C_p'(\theta(x)), \qquad \theta(-1) = 0, \quad r(x) > 0.\]
Then $\theta \in C^1([-1, 1])$ satisfies $\theta(1) = \pi_p$ and
\[\theta'(x) = k\bigl(1 - b x F(\theta(x))\bigr) \ge k(1 - b) > 0 \qquad \text{for all } x \in [-1, 1].\]
Consequently, $\theta : [-1, 1] \to [0, \pi_p]$ is a $C^1$ diffeomorphism whose inverse $X := \theta^{-1} : [0, \pi_p] \to [-1, 1]$ satisfies $X(0) = -1$, $X(\pi_p) = 1$, and
\[X'(s) = \frac{1}{k\bigl(1 - b X(s) F(s)\bigr)} > 0 \qquad \text{for all } s \in [0, \pi_p].\]
\end{lemma}
```

<!-- statement
id: lem-prufer
label: PROVED
-->

*Proof of Lemma \ref{lem.prufer}.* Since $u_2$ and $u_2'$ never vanish simultaneously (Lemma \ref{lem.reg}), $r(x) := \bigl(|u_2(x)|^p + k^{-p}|u_2'(x)|^p\bigr)^{1/p} > 0$ on $[-1, 1]$, and $r(x)^p = |u_2(x)|^p + k^{-p}|w_2(x)|^{p'} \in C^1([-1, 1])$ because $|w_2|^{p'} \in C^1$ (Lemma \ref{lem.reg}); thus $r \in C^1([-1, 1])$. Introduce the flux curve $\Gamma_p := \{(\xi, \eta) \in \mathbb{R}^2 : |\xi|^p + |\eta|^{p'} = 1\}$ and the map $\Phi_p(s) := \bigl(C_p(s),\, \phi_p(C_p'(s))\bigr) \in \Gamma_p$. Because $\phi_p(C_p')$ has continuous derivative $(\phi_p(C_p'))'(s) = -(p - 1)\phi_p(C_p(s))$ everywhere on $\mathbb{R}$ and $|C_p|^p + |C_p'|^p = 1$, $\Phi_p : \mathbb{R} \to \Gamma_p$ is a $C^1$ immersion with $\Phi_p'(s) = \bigl(C_p'(s), -(p-1)\phi_p(C_p(s))\bigr) \ne (0, 0)$ everywhere. On the eigenfunction side, $\Psi(x) := \bigl(u_2(x)/r(x),\, w_2(x)/(k r(x))^{p-1}\bigr)$ belongs to $C^1([-1, 1]; \Gamma_p)$ since $u_2, w_2, r \in C^1([-1, 1])$ and $r > 0$. Lifting $\Phi_p(\theta(x)) = \Psi(x)$ continuously from $\theta(-1) = 0$ (where $u_2(-1) > 0$, $w_2(-1) = 0$) and applying local inversion of $\Phi_p$ establishes $\theta \in C^1([-1, 1])$ prior to differentiation.

Differentiating $u_2(x) = r(x) C_p(\theta(x))$ yields
$$r' C_p(\theta) + r C_p'(\theta)(\theta' - k) = 0. \tag{3}$$
Differentiating $w_2(x) = k^{p-1} r(x)^{p-1} \phi_p(C_p'(\theta(x)))$ directly everywhere on $[-1, 1]$ using $(\phi_p(C_p'))' = -(p-1)\phi_p(C_p)$ gives
$$(p - 1)k^{p-1} r^{p-2} r' \phi_p(C_p'(\theta)) - (p - 1)k^{p-1} r^{p-1} \phi_p(C_p(\theta))\theta' = -(p - 1)k^p(1 - b x) r^{p-1} \phi_p(C_p(\theta)),$$
and dividing by $(p - 1)k^{p-1}r^{p-2} > 0$ produces
$$r' |C_p'(\theta)|^{p-2} C_p'(\theta) - r |C_p(\theta)|^{p-2} C_p(\theta) \theta' = -k r (1 - b x) |C_p(\theta)|^{p-2} C_p(\theta). \tag{4}$$
Multiplying (4) by $C_p(\theta)$ and substituting $r' C_p(\theta) = -r C_p'(\theta)(\theta' - k)$ from (3) gives
$$-r |C_p'(\theta)|^p (\theta' - k) - r |C_p(\theta)|^p \theta' = -k r (1 - b x)|C_p(\theta)|^p.$$
Because $|C_p'(\theta)|^p + |C_p(\theta)|^p = 1$ and $r > 0$, this simplifies directly to
$$\theta'(x) = k\bigl(1 - b x F(\theta(x))\bigr) \ge k(1 - b) > 0.$$
Because $u_2$ has a unique interior zero in $(-1, 1)$ and $u_2'(1) = 0$ with $u_2(1) < 0$, strict monotonicity of $\theta$ forces $\theta(1) = \pi_p$, and the inverse function theorem gives $X'(s) = 1/\theta'(X(s))$. $\square$

```{=latex}
\begin{lemma}[Reflected derivative, sum, and square ordering]\label{lem.reflect}
For all $s \in (0, \pi_p/2)$: (1) $X'(s) < X'(\pi_p - s)$; (2) $S(s) := X(s) + X(\pi_p - s) < 0$; and (3) $X(s)^2 > X(\pi_p - s)^2$.
\end{lemma}
```

<!-- statement
id: lem-reflect
label: PROVED
-->

*Proof of Lemma \ref{lem.reflect}.* Fix $s \in (0, \pi_p/2)$. Since $s < \pi_p - s$ and $X' > 0$, we have $-1 < X(s) < X(\pi_p - s) < 1$. Because $b > 0$ and $F(s) = F(\pi_p - s) > 0$, it follows that $b X(s) F(s) < b X(\pi_p - s) F(\pi_p - s)$, and hence
$$1 - b X(s) F(s) > 1 - b X(\pi_p - s) F(\pi_p - s) \ge 1 - b > 0.$$
Taking reciprocals after multiplying by $k > 0$ yields $X'(s) < X'(\pi_p - s)$.

For $S(s) = X(s) + X(\pi_p - s)$, we have $S(0) = X(0) + X(\pi_p) = -1 + 1 = 0$ and $S'(s) = X'(s) - X'(\pi_p - s) < 0$ for all $s \in (0, \pi_p/2)$. Thus $S(s) < 0$ on $(0, \pi_p/2)$. Combining $X(\pi_p - s) - X(s) > 0$ with $X(\pi_p - s) + X(s) < 0$ yields
$$X(s)^2 - X(\pi_p - s)^2 = -\bigl(X(\pi_p - s) - X(s)\bigr)\bigl(X(\pi_p - s) + X(s)\bigr) > 0.$$
This completes the lemma. $\square$

```{=latex}
\begin{lemma}[Paired-integral positivity and affine lower bound]\label{lem.paired}
At any stationary slope $a > 0$ of $g$, the integral $I := \int_{-1}^1 x F(\theta(x))\,dx$ satisfies
\[I = -\frac{1}{2}\int_0^{\pi_p/2} \bigl(X(s)^2 - X(\pi_p - s)^2\bigr) F'(s)\,ds > 0.\]
Consequently, $\pi_p = 2k - k b I < 2k$, so $\lambda_2(a) > G_0$ and $g(a) = \lambda_2(a) - \lambda_1(a) > G_0$.
\end{lemma}
```

<!-- statement
id: lem-paired
label: PROVED
-->

*Proof of Lemma \ref{lem.paired}.* Integrating $\theta'(x) = k(1 - b x F(\theta(x)))$ over $[-1, 1]$ gives
$$\pi_p = \theta(1) - \theta(-1) = 2k - k b I, \qquad I = \int_{-1}^1 x F(\theta(x))\,dx.$$
Substituting $x = X(s)$ ($dx = X'(s)\,ds$) and integrating by parts gives
$$I = \int_0^{\pi_p} X(s) X'(s) F(s)\,ds = \left[\frac{1}{2} X(s)^2 F(s)\right]_0^{\pi_p} - \frac{1}{2}\int_0^{\pi_p} X(s)^2 F'(s)\,ds.$$
Because $X(0)^2 F(0) = (-1)^2 \cdot 1 = 1$ and $X(\pi_p)^2 F(\pi_p) = 1^2 \cdot 1 = 1$, the boundary terms cancel identically. Splitting $[0, \pi_p] = [0, \pi_p/2] \cup [\pi_p/2, \pi_p]$ and changing variables $s \mapsto \pi_p - s$ on $[\pi_p/2, \pi_p]$ using $F'(\pi_p - s) = -F'(s)$ produces
$$I = -\frac{1}{2}\int_0^{\pi_p/2} \bigl(X(s)^2 - X(\pi_p - s)^2\bigr) F'(s)\,ds.$$
By Lemma \ref{lem.reflect}, $X(s)^2 - X(\pi_p - s)^2 > 0$, while $F'(s) < 0$ on $(0, \pi_p/2)$. Therefore $I > 0$, so $\pi_p = 2k - k b I < 2k$. Raising to the $p$-th power and multiplying by $(p - 1)/2^p$ gives $\lambda_2(a) = (p - 1)k^p > (p - 1)(\pi_p/2)^p = G_0$. Since $\lambda_1(a) < 0$ (Lemma \ref{lem.endord}), $g(a) = \lambda_2(a) - \lambda_1(a) > G_0$. $\square$

Figure \ref{fig.prufer} depicts the inverse Prüfer curves and positive paired integrand at $a = 0.5$ across two representative exponents.

![Inverse generalized Prüfer reflection and paired-integral positivity at $a = 0.5$ for $p = 1.5$ and $p = 3.0$. Panel (a) displays $X(s)$, $X(\pi_p - s)$, and the strictly negative reflected sum $S(s) = X(s) + X(\pi_p - s) < 0$ on $(0, \pi_p/2)$. Panel (b) plots the strictly positive square difference $X(s)^2 - X(\pi_p - s)^2 > 0$ on $(0, \pi_p/2)$ and the positive paired integrand $-\frac{1}{2}(X(s)^2 - X(\pi_p - s)^2)F'(s)$ whose shaded area equals $I > 0$.\label{fig.prufer}](figures/fig2_prufer_reflection.pdf){width=96%}

<!-- audio-description
Figure 2 has two panels versus normalized phase s/pi_p from 0 to 0.5. Panel (a) shows X(s) rising from -1.0 to -0.11 (blue solid) and X(pi_p - s) falling from +1.0 to -0.11 (green dashed) for p = 1.5, a = 0.5, while their sum S(s) = X(s) + X(pi_p - s) starts at 0 and stays strictly negative (orange solid, shaded to 0; purple dash-dot for p = 3.0). Panel (b) shows X(s)^2 - X(pi_p - s)^2 > 0 peaking near 0.195 for p = 1.5 (blue solid) and 0.081 for p = 3.0 (orange dashed), alongside the positive paired integrand curves (green solid with translucent fill peaking near 0.052 for p = 1.5, purple dash-dot peaking near 0.062 for p = 3.0).
-->

As seen in Figure \ref{fig.prufer}, the symmetry-breaking delay $S(s) < 0$ keeps the square gap strictly positive across the half-period. Combining this affine exclusion with envelope monotonicity along $t V + a x$ proves the general theorem and its equality characterization.

# Proof of Theorem \ref{thm.main} and Equality Rigidity {#sec.rigidity}

*Proof of Theorem \ref{thm.main}.* After normalizing $I$ to $(-1, 1)$, first consider any affine potential $V_a(x) = a x$ ($a \in \mathbb{R}$). At $a = 0$, the constant mode $u_1 \equiv 2^{-1/p}$ has $\lambda_1(0) = 0$ and the second Neumann eigenfunction $u_2(x) = -c_p C_p\bigl(\frac{\pi_p}{2}(x+1)\bigr)$ (with normalization constant $c_p > 0$ chosen so $\|u_2\|_{L^p(-1, 1)} = 1$) has $u_2'(\pm 1) = 0$ and $\lambda_2(0) = (p - 1)(\pi_p/2)^p = G_0$, so $g(0) = G_0$. If $\inf_{a \in \mathbb{R}} g(a) < G_0$ (or if $g(a_0) \le G_0$ for some $a_0 \ne 0$), then by evenness $g(-a) = g(a)$ and coercivity (Lemma \ref{lem.coercivity}), $g$ attains its global minimum at some finite $a > 0$ (indeed, if $g(a_0) \le G_0$ with $a_0 \ne 0$, then either $\min g < G_0$ is attained at some $a > 0$, or $\min g = G_0$ is attained at $|a_0| > 0$). At that minimizer $a > 0$, $g'(a) = 0$ by Lemma \ref{lem.diff}, so Lemma \ref{lem.paired} implies $g(a) > G_0$, a contradiction. Therefore $g(a) > G_0$ for every $a \ne 0$ and $g(0) = G_0$.

Now let $V \in C([-1, 1])$ be an arbitrary continuous convex potential and define $G(t, a) := \lambda_{2,p}^N(t V + a x) - \lambda_{1,p}^N(t V + a x)$ and $h(t) := \min_{a \in \mathbb{R}} G(t, a)$ for $t \in [0, 1]$. By Lemma \ref{lem.coercivity}, for every $t \in [0, 1]$ the minimizers of $a \mapsto G(t, a)$ lie in a single compact interval $[-A_0, A_0]$, so $h(t)$ is well-defined and finite. By Lemma \ref{lem.diff}, $G$ is $C^1$ on $[0, 1] \times [-A_0, A_0]$, so $h$ is Lipschitz on $[0, 1]$ (hence differentiable almost everywhere and equal to the integral of its derivative). At any $t \in [0, 1]$ and any minimizer $a_t$ of $a \mapsto G(t, a)$, we have $\partial_a G(t, a_t) = \int_{-1}^1 x D_{t, a_t}\,dx = 0$ alongside $\int_{-1}^1 D_{t, a_t}\,dx = 0$. Repeating the two-moment sign-pattern argument of Lemma \ref{lem.endord}(1) for $V_{t, a_t}$ shows that $D_{t, a_t}$ has exactly two interior zeros $-1 < x_1(t) < x_2(t) < 1$ with sign pattern $(+, -, +)$. Let $\ell_t(x)$ be the unique affine chord of $V$ passing through $(x_1(t), V(x_1(t)))$ and $(x_2(t), V(x_2(t)))$. Convexity of $V$ implies $V - \ell_t \ge 0$ on $[-1, x_1(t)] \cup [x_2(t), 1]$ and $V - \ell_t \le 0$ on $[x_1(t), x_2(t)]$, so $(V - \ell_t) D_{t, a_t} \ge 0$ everywhere on $[-1, 1]$. Since $\ell_t$ is affine, the two moment conditions yield
$$\partial_t G(t, a_t) = \int_{-1}^1 V(x) D_{t, a_t}(x)\,dx = \int_{-1}^1 \bigl(V(x) - \ell_t(x)\bigr) D_{t, a_t}(x)\,dx \ge 0. \tag{5}$$
At any point $t \in (0, 1)$ where $h'(t)$ exists, choosing any minimizer $a_t$ gives $h(t + \delta) - h(t) \le G(t + \delta, a_t) - G(t, a_t)$ for both signs of $\delta$, forcing $h'(t) = \partial_t G(t, a_t) \ge 0$. Integrating gives
$$\lambda_{2,p}^N(V) - \lambda_{1,p}^N(V) = G(1, 0) \ge h(1) = h(0) + \int_0^1 h'(t)\,dt \ge h(0) = G_0.$$

Finally, suppose equality $\lambda_{2,p}^N(V) - \lambda_{1,p}^N(V) = G_0$ holds. Then $G_0 = h(0) \le h(1) \le G(1, 0) = G_0$, so $h(t) = G_0$ for all $t \in [0, 1]$ and $a = 0$ is a minimizer of $a \mapsto G(1, a)$. Hence at $t = 1, a = 0$, we have $\partial_a G(1, 0) = 0$, so $D_{1,0}$ has two interior zeros $x_1 < x_2$ and (5) holds with chord $\ell_1$. Because $D_{1,0}(x) \ne 0$ everywhere outside $\{x_1, x_2\}$ and $(V - \ell_1) D_{1,0} \ge 0$ everywhere on $[-1, 1]$, the integrand $(V - \ell_1) D_{1,0}$ vanishes identically on $[-1, 1]$ if and only if $V \equiv \ell_1$ on all of $[-1, 1]$. Thus whenever $V$ is not affine on $[-1, 1]$, $\partial_t G(1, 0) = \int_{-1}^1 (V - \ell_1) D_{1,0}\,dx > 0$, so for sufficiently small $\varepsilon > 0$, $h(1 - \varepsilon) \le G(1 - \varepsilon, 0) < G(1, 0) = G_0 = h(0)$, contradicting that $h$ is nondecreasing on $[0, 1]$. Therefore $V$ must be affine, $V(x) = a x + c$. Shifting by $c$ preserves the gap, so $g(a) = G_0$, which forces $a = 0$ by the affine step above; hence $V$ is constant on $[-1, 1]$. Conversely, any constant potential $V \equiv c$ has $\lambda_{2,p}^N(c) - \lambda_{1,p}^N(c) = G_0$. $\square$

# Formal Verification, Interval Certification, and Numerical Checks {#sec.checks}

## Lean 4.36.0 formalization and `Challenge.lean` statement audit {#sec.lean}

The directory `lean/` contains a standalone, zero-Mathlib Lean 4.36.0 formalization (`lean/NeumannPLapGap/`) of the ordered-field algebraic and inequality core, built using only Lean's built-in ordered-field typeclasses (`Lean.Grind`) and verified by `lake build`, `lake env lean AxiomsCheck.lean`, and `lake env leanchecker NeumannPLapGap` (`results/lean_check.txt`, exit `0`, zero `sorry` in `lean/NeumannPLapGap/`, and standard axioms `[propext, Classical.choice, Quot.sound]` only). Separately, `lean/Challenge.lean` is a 101-line standalone statement-signature file declaring the 13 audited theorem signatures with `sorry` bodies, verified against the proved `NeumannPLapGap` library via `lean-challenge-check`. Table \ref{tab:lean} summarizes the proved library modules.

| Module | Theorems formalized | Proof step covered |
|:--------------|:----------------------------------------------------------|:-------------------------------|
| `Basic.lean` | Ordered-field positivity and quotients | Field arithmetic foundation |
| `Endpoint.lean` | `endpoint_trace_identity`, `stationary_lambda2_gt_slope`, `stationary_b_in_unit` | Lemma \ref{lem.trace}: $\lambda_2 > a$, $b \in (0,1)$ |
| `Reflection.lean` | `prufer_denom_pos`, `inverse_prufer_deriv_lt` | Lemma \ref{lem.reflect}(1): $X'(s) < X'(\pi_p-s)$ |
| `Squares.lean` | `reflected_sum_neg_of_mean_slope`, `reflected_sum_neg_discrete`, `reflected_square_gt` | Lemma \ref{lem.reflect}(2)--(3): $S < 0$, $X_L^2 > X_R^2$ |
| `Integral.lean` | `paired_integrand_pos`, `paired_riemann_sum_pos`, `paired_integral_pos` | Lemma \ref{lem.paired}: $I > 0$ |
| `Gap.lean` | `prufer_period_lt_two_k`, `neumann_plap_affine_gap`, `neumann_plap_convex_gap` | Contradiction at $a > 0$, convex gap |

: Modules and audited theorems in `lean/NeumannPLapGap/`. Analytic ODE existence, Sobolev compactness, and Prüfer coordinate existence are proved in prose in Sections \ref{sec.affine}--\ref{sec.rigidity}.\label{tab:lean}

While Lean certifies the ordered-field implication chain, the continuum enclosures and shooting tests are verified independently below.

## Zero-libm C99 interval certifier and `DOP853` cross-checks {#sec.numerics}

To supplement the analytical proof with machine-checked arithmetic, `code/cert_neumann_plap_gap.c` implements a standalone zero-libm IEEE-754 binary64 outward-rounded (MXCSR `RC = +inf`) interval certifier compiled with `-std=c99 -Wall -Wextra -Werror -ffp-contract=off -frounding-math -fno-fast-math -mno-fma -mno-80387 -fno-builtin`. Disassembly and symbol audits under both GCC 13.3.0 and GCC 15.2.0 (`code/replay.sh`, `code/c99_parity_record.txt`) verify `FMA=0`, `hwsqrt=0`, `x87=0`, `libm=0`, and `bad_math_sym=0`, with 6-way byte-identical output across `-O0`, `-O2`, and `-O1 -fsanitize=undefined,address` on both compilers (parity digest archived in `code/c99_parity_record.txt`). All five intentional sabotage mutants (`b > 1`, swapped $L_1 < R_1$, reversed $X_L > X_R$, sign-flipped $F' > 0$, and inflated $G_0$) are cleanly rejected against the passing unsabotaged control (`results/cert_sabotage.txt`).

| $p$ | $\pi_p$ enclosure | $G_0(p)$ enclosure | $a$ | $g(a)/G_0$ enclosure |
|:-----:|:-------------------------|:-------------------------|:-----:|:-------------------------|
| $3/2$ | $[4.83679830, 4.83679831]$ | $[1.88045080, 1.88045081]$ | $0^*$ | Kernel verified |
| $2$ | $[3.14159265, 3.14159266]$ | $[2.46740110, 2.46740111]$ | $0.25$ | $[1.00603403, 1.00603404]$ |
| $2$ | $[3.14159265, 3.14159266]$ | $[2.46740110, 2.46740111]$ | $0.50$ | $[1.02391203, 1.02391204]$ |
| $2$ | $[3.14159265, 3.14159266]$ | $[2.46740110, 2.46740111]$ | $1.00$ | $[1.09235119, 1.09235120]$ |
| $3$ | $[2.41839915, 2.41839916]$ | $[3.53609524, 3.53609525]$ | $0^*$ | Kernel verified |
| $4$ | $[2.22144146, 2.22144147]$ | $[4.56605114, 4.56605115]$ | $0^*$ | Kernel verified |

: Outward binary64 decimal enclosures from `results/cert_neumann_plap_gap.txt` (exact hexadecimal IEEE-754 bounds archived in the receipt; footnote $0^*$ marks exponents where $\pi_p$, $G_0(p)$, and the algebraic Prüfer kernel are certified in C99 while nonlinear ODE shooting is cross-checked in `results/mpmath_crosscheck.txt`).\label{tab:c99}

Independent 50-digit `mpmath` evaluations of $\pi_p$ and $G_0(p)$ paired with binary64 SciPy `DOP853` ODE shooting (`code/mpmath_crosscheck.py`, `results/mpmath_crosscheck.txt`) confirm all analytical claims across 25 affine runs ($p \in \{1.3, 1.5, 2.0, 3.0, 4.5\}$, $a \in \{0.05, 0.20, 0.50, 1.00, 3.00\}$), 4 generalized Prüfer inverse-ODE integrations at $a = 0.5$, 16 non-affine convex potentials, and 9 half-line coercivity scalings ($a \in \{5, 10, 20\}$). Table \ref{tab:num} records representative verified values rounded outward to four decimals.

| Test category | Parameters | Verified quantity | Margin / Error |
|:----------------------|:--------------------------|:------------------------------|:-----------------------|
| Affine $p$-Laplacian | $25$ runs ($p \in [1.3, 4.5]$) | $\lambda_1 \in (-a,0)$, $L_1>R_1$, $g'>0$ | Err $< 4.21 \times 10^{-7}$ |
| Inverse Prüfer ($a=0.5$) | $p \in \{1.5, 2.0, 3.0, 4.5\}$ | $S < 0$, $X_L^2 > X_R^2$, $I > 0$ | Err $< 1.0 \times 10^{-8}$ |
| Non-affine $5x^2$ | $p \in \{1.5, 2.0, 3.0, 4.5\}$ | $g/G_0 \in [1.3054, 1.5542]$ | $\ge +30.5\%$ |
| Non-affine $10|x|$ | $p \in \{1.5, 2.0, 3.0, 4.5\}$ | $g/G_0 \in [1.7677, 2.1687]$ | $\ge +76.7\%$ |
| Non-affine $20(x+0.3)_+$ | $p \in \{1.5, 2.0, 3.0, 4.5\}$ | $g/G_0 \in [3.4938, 4.7374]$ | $\ge +249.3\%$ |
| Non-affine $5e^x$ | $p \in \{1.5, 2.0, 3.0, 4.5\}$ | $g/G_0 \in [2.1725, 2.4116]$ | $\ge +117.2\%$ |

: Summary of independent `mpmath`/`DOP853` verification runs (`results/mpmath_crosscheck.txt`).\label{tab:num}

All non-zero benchmark runs in Table \ref{tab:num} lie strictly above the sharp gap floor across every tested potential and exponent.

# Concluding remarks {#sec.concluding}

Theorem \ref{thm.main} closes the one-dimensional pure Neumann $p$-Laplacian fundamental gap problem without parameter restrictions, establishing the sharp bound $\lambda_{2,p}^N(V) - \lambda_{1,p}^N(V) \ge (p - 1)(\pi_p/D)^p$ with constant-potential rigidity across all $1 < p < \infty$, all interval lengths $D > 0$, and all continuous convex potentials $V \in C(\overline{I})$. The proof pairs the one-dimensional nonlinear energy trace identity, which rules out turning points at stationary tilts, with inverse generalized Prüfer phase reflection on $[-1, 1]$. The result is specific to the one-dimensional pure Neumann problem $u'(\partial I) = 0$; higher-dimensional convex domains ($d \ge 2$), asymmetric Robin boundary couplings, and higher eigenvalue gaps lie outside the scope of the present proof.

# Code and data {#sec.code}

All verification sources, receipts, Lean 4 formalizations, and figure scripts are contained in this repository:
- Lean 4.36.0 library and audit file: `lean/NeumannPLapGap/`, `lean/Challenge.lean`, `lean/AxiomsCheck.lean`, and `results/lean_check.txt`.
- Zero-libm C99 interval certifier and dual-compiler replay harness: `code/cert_neumann_plap_gap.c`, `code/replay.sh`, `code/c99_parity_record.txt`, `results/cert_neumann_plap_gap.txt`, `results/cert_sabotage.txt`, `results/cert_gcc13.txt`, and `results/cert_gcc15.txt`.
- Independent `mpmath`/`DOP853` cross-check and figure generator: `code/mpmath_crosscheck.py`, `results/mpmath_crosscheck.txt`, and `figures/make_figures.py`.
- Integrity manifest: `results/SHA256SUMS` (verified via `make verify-sums`).

The code and data are archived at https://github.com/mik-tf/neumann-plaplacian-fundamental-gap-convex (DOI: 10.5281/zenodo.25798708).

# Acknowledgements {#sec.ack .unnumbered}

We are grateful to Ben Andrews, Julie Clutterbuck, and Daniel Hauer, whose convex-to-affine reduction, eigenvalue variation formulas, and logarithmic-flux monotonicity in *The fundamental gap for a one-dimensional Schrödinger operator with Robin boundary conditions* [ACH20] are the starting point of our analysis, and to Rui Chen and Daniel Hauer for their Dirichlet $p$-Laplacian gap result in *Fundamental gaps for the Dirichlet p-Laplacian on convex domains* [CH26].

# Use of AI {#sec.ai .unnumbered}

Gemini (Google), ChatGPT (OpenAI), Grok (xAI) and Qwen (Alibaba) were used in December 2026, under the author's direction, for exploratory computation, derivations, code, checks, literature search and drafting.

# References {#sec.refs .unnumbered}

- **[AB89]** M. S. Ashbaugh, R. D. Benguria, *Optimal lower bound for the gap between the first two eigenvalues of one-dimensional Schrödinger operators with symmetric single-well potentials*, Proc. Amer. Math. Soc. **105** (1989), no. 2, 419-424, doi:10.2307/2046959.
- **[AC11]** B. Andrews, J. Clutterbuck, *Proof of the fundamental gap conjecture*, J. Amer. Math. Soc. **24** (2011), no. 3, 899-916, doi:10.1090/s0894-0347-2011-00699-1, arXiv:1006.1686.
- **[ACH20]** B. Andrews, J. Clutterbuck, D. Hauer, *The fundamental gap for a one-dimensional Schrödinger operator with Robin boundary conditions*, preprint (2020), arXiv:2002.06900.
- **[AH98]** W. Allegretto, Y. X. Huang, *A Picone's identity for the p-Laplacian and applications*, Nonlinear Anal. **32** (1998), no. 7, 819-830, doi:10.1016/S0362-546X(97)00530-0.
- **[BL76]** H. J. Brascamp, E. H. Lieb, *On extensions of the Brunn-Minkowski and Prékopa-Leindler theorems, including inequalities for log concave functions, and with an application to the diffusion equation*, J. Funct. Anal. **22** (1976), no. 4, 366-389, doi:10.1016/0022-1236(76)90004-5.
- **[CH26]** R. Chen, D. Hauer, *Fundamental gaps for the Dirichlet p-Laplacian on convex domains*, preprint (2026), arXiv:2608.13443.
- **[Che14]** Y.-H. Cheng, *Eigenvalue problems with $p$-Laplacian operators*, Electron. J. Differential Equations **2014** (2014), no. 139, 1-11.
- **[CLW11]** Y.-H. Cheng, W.-C. Lian, W.-C. Wang, *The dual eigenvalue problems for p-Laplacian*, preprint (2011), arXiv:1105.2182.
- **[FHT04]** J. Fleckinger, E. M. Harrell, F. de Thélin, *On the fundamental eigenvalue ratio of the p-Laplacian*, preprint (2004), arXiv:math/0411013.
- **[Lav94]** R. B. Lavine, *The eigenvalue gap for one-dimensional convex potentials*, Proc. Amer. Math. Soc. **121** (1994), no. 3, 815-821, doi:10.1090/s0002-9939-1994-1185270-4.
- **[Lin90]** P. Lindqvist, *On the equation $\mathrm{div}(|\nabla u|^{p-2}\nabla u)+\lambda|u|^{p-2}u=0$*, Proc. Amer. Math. Soc. **109** (1990), no. 1, 157-164, doi:10.2307/2048375.
- **[Per26]** M. Perreault, *Sharp Conical Lower Bounds and Large-p Asymptotics for the Fundamental Eigenvalue Ratio of One-Dimensional p-Laplacian Confining Convex Wells*, preprint (2026), doi:10.5281/zenodo.25774928.
- **[PW60]** L. E. Payne, H. F. Weinberger, *An optimal Poincaré inequality for convex domains*, Arch. Rational Mech. Anal. **5** (1960), 286-292, doi:10.1007/BF00252910.
- **[SWYY85]** I. M. Singer, B. Wong, S.-T. Yau, S. S.-T. Yau, *An estimate of the gap of the first two eigenvalues in the Schrödinger operator*, Ann. Scuola Norm. Sup. Pisa Cl. Sci. (4) **12** (1985), no. 2, 319-333.
