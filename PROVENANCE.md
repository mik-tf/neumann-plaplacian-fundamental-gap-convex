# Provenance

Author model family: Gemini (Google)
Referee model family: ChatGPT (OpenAI), Grok (xAI)
Priority auditor model family: ChatGPT (OpenAI)
Writing reviewer model family: Qwen (Alibaba)

## Commit log

| Date (UTC) | Milestone |
|---|---|
| 2026-12-30 | Milestone 1: Standalone zero-Mathlib Lean 4.36.0 library (`lean/NeumannPLapGap/`, 14 declarations in `AxiomsCheck.lean` with `0 sorry` and standard axioms only, `lake env leanchecker` exit `0`), paired with standalone 13-theorem statement-benchmark file `lean/Challenge.lean` (`lean-challenge-check` pass), zero-libm IEEE-754 binary64 directed-rounding C99 interval certifier (`code/cert_neumann_plap_gap.c`, `code/replay.sh`, dual-compiler GCC 13.3.0 / GCC 15.2.0 disassembly audit (`FMA = 0, hwsqrt = 0, x87 = 0, libm = 0, bad_math_sym = 0`), 6-way `-O0 == -O2 == ASan+UBSan` byte-identical parity archived in `results/cert_gcc13.txt` and `results/cert_gcc15.txt`, 5/5 matched sabotage rejections), 50-digit `mpmath` constants combined with binary64 `DOP853` ODE shooting (`code/mpmath_crosscheck.py`), and adversarial boundary-hypothesis scan (`results/boundary_scan.txt`). |
| 2026-12-30 | Milestone 2: Analytical manuscript (`paper.md`, `neumann-plaplacian-fundamental-gap-convex.pdf`), 4-page plain-English companion (`intro/intro.md`), three two-panel vector PDF figures (`figures/make_figures.py`), dated literature and Lean Zulip records, BibTeX (`references.bib`), and release packaging metadata (`CITATION.cff`, `.zenodo.json`, `README.md`, `LICENSE`, `LICENSE-paper.md`). |

## Authorship

- Idea and mathematical direction: Michaël Perreault (ORCID 0009-0003-0017-7658).
- AI assistance: disclosed in the `Use of AI` sections of `paper.md` and `intro/intro.md` using canonical product-family names (`Gemini (Google)`, `ChatGPT (OpenAI)`, `Grok (xAI)`, `Qwen (Alibaba)`).

## Cross-Family Adversarial Priority Audit

Priority auditor model family: ChatGPT (OpenAI)

- Proof bodies and intermediate estimates were inspected across all relevant spectral-gap and nonlinear $p$-Laplacian literature: Chen and Hauer (`arXiv:2608.13443`, Dirichlet $p$-Laplacian fundamental gap Theorem 1.1), Andrews, Clutterbuck, and Hauer (`arXiv:2002.06900`, Theorems 1.1--1.2 and Lemmas 2.1--2.3 on nonlinear symmetric single-well gaps, strict convex-to-affine reduction, eigenvalue variation, simplicity/nodal counts, and logarithmic flux monotonicity), Cheng, Lian, and Wang (`arXiv:1105.2182`, centered single-well Dirichlet eigenvalue gap Theorem 1.1), Cheng (2014, *Electron. J. Differential Equations* **2014**, no. 139, pp. 1-11, centered single-well comparison $\lambda_{2,p}^N \ge \lambda_{1,p}^D$), Andrews and Clutterbuck (`arXiv:1006.1686`), Lavine (1994, `doi:10.1090/s0002-9939-1994-1185270-4`), Allegretto and Huang (1998, `doi:10.1016/S0362-546X(97)00530-0`), Lindqvist (1990, `doi:10.2307/2048375`), Payne and Weinberger (1960, `doi:10.1007/BF00252910`), and Perreault (`doi:10.5281/zenodo.25774928`, whole-line even confining conical eigenvalue ratio normalized by $V(0) = 0$).
- Automated multi-source literature searches (arXiv, OpenAlex, Crossref, Zenodo, GitHub, Hexagon) and live Lean Zulip public-stream searches were completed and archived in the project records.
- Status: Priority verdict: CLEAR (confirmed across ChatGPT (OpenAI) Rounds 3-7 and Grok (xAI) Parts 1-3 at commit `02f80b8427421abce623cd5ea71d309bbe16f79f`, isolating the pure Neumann nonlinear gap from the Dirichlet collision in `arXiv:2608.13443`).

## Unformalized-Prose Lemma Inventory

Within the layered verification boundary, the Lean 4.36.0 library `lean/NeumannPLapGap/` (14 declarations in `AxiomsCheck.lean`, `0 sorry`, `0 native_decide`, `lake env leanchecker` exit `0`, standard axioms `{propext, Classical.choice, Quot.sound}` only; separately audited against the 13 `sorry`-placeholder signatures in `lean/Challenge.lean` via `lean-challenge-check`) formalizes the ordered-field algebraic and inequality core: the endpoint energy trace subtraction and $\lambda_2 > a$ (`Endpoint.lean`), inverse generalized Prüfer denominator positivity and derivative ordering (`Reflection.lean`), reflected sum negativity and strict square ordering (`Squares.lean`), paired integrand and Riemann-sum positivity (`Integral.lean`), and the affine contradiction and convex assembly (`Gap.lean`).

The following analytic continuum steps are proved in prose or cited as indicated in `paper.md` (Sections 2 through 5) rather than inside the standalone zero-Mathlib Lean 4 kernel, and are corroborated numerically by `code/cert_neumann_plap_gap.c` and `code/mpmath_crosscheck.py`:

| Lemma / Result | Exact Proof Location in `paper.md` | Status (`new` or `cited`) | Checked by Referee Family | Why not in Lean |
|---|---|---|---|---|
| $C^1$ dual-flux regularity ($\|u'\|^p = \|w\|^{p'}$), zero-data Grönwall vanishing, Picone simplicity, strict eigenvalue ordering, and single-zero characterization of $u_2$ | Section 2.1 (Lemma 2.1) | cited [Lin90; AH98; ACH20 Lemma 2.2] + new $C^1$ dual-flux deduction | ChatGPT (OpenAI), Grok (xAI) | Sobolev spaces $W^{1,p}(-1,1)$, Picone identity, and Sturm-Picone nodal theory outside standalone zero-Mathlib Lean kernel |
| Logarithmic flux quotient monotonicity $(u_2/u_1)' > 0$ on $(-1, 1)$ | Section 2.1 (Lemma 2.2) | cited ([ACH20 Lemma 2.3], verified for $1 < p < \infty$) | ChatGPT (OpenAI), Grok (xAI) | Differential comparison of Riccati ODEs outside standalone Lean kernel |
| Nodal-domain rescaling and $p$-Pohozaev cancellation proving $C^1$ differentiability of $\lambda_{1,p}^N, \lambda_{2,p}^N$ for general $V \in C([-1,1])$ convex | Section 2.2 (Lemma 2.3) | new (nodal-displacement & reverse-$V$ proof; compare [ACH20 Lemma 2.1]) | ChatGPT (OpenAI), Grok (xAI) | Lebesgue integration by parts, $W^{1,1}$ convexity bounds, and dominated convergence outside standalone Lean kernel |
| Half-line rescaling coercivity $\lim_{\lvert a\rvert \to \infty} G(t, a) = +\infty$ via $a^{1/(p+1)}$ scaling and uniform tail bounds | Section 2.3 (Lemma 2.4) | new | ChatGPT (OpenAI), Grok (xAI) | Weak compactness in $W^{1,p}_{\mathrm{loc}}$, Fatou's lemma, and half-line ground-state positivity outside standalone Lean kernel |
| Stationary two-moment endpoint ordering ($L_2 > L_1$, $R_2 > R_1$, $-a < \lambda_1 < 0$, $L_1 > R_1$) and integration of $\mathcal{E}_i' = -a\|u_i\|^p$ | Section 3 (Lemmas 3.1--3.2) | new | ChatGPT (OpenAI), Grok (xAI) | Integral moment sign-pattern argument and $C^1$ energy differentiation outside standalone Lean kernel (algebraic subtraction formalized in `Endpoint.lean`) |
| Existence of $C^1$ generalized Prüfer coordinates $(r, \theta)$ via flux immersion, diffeomorphism $X = \theta^{-1}$, integration by parts of $I$, and envelope rigidity | Sections 4--5 (Lemmas 4.1--4.3, Theorem 1) | new | ChatGPT (OpenAI), Grok (xAI) | Generalized trigonometric ODEs, inverse function theorem, integration by parts, and Lipschitz envelope differentiation outside standalone Lean kernel |
