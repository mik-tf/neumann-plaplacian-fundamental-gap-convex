"""Publication-grade vector PDF figures for:
  "The Sharp Fundamental Gap for the One-Dimensional Neumann p-Laplacian
   with Convex Potentials (1 < p < infinity)"
"""
import math
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

plt.rcParams.update({
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "font.family": "serif",
    "font.serif": ["DejaVu Serif", "Latin Modern Roman", "Times New Roman"],
    "mathtext.fontset": "cm",
    "font.size": 10.5,
    "axes.titlesize": 11.5,
    "axes.labelsize": 10.5,
    "xtick.labelsize": 10.0,
    "ytick.labelsize": 10.0,
    "legend.fontsize": 8.6,
    "axes.linewidth": 0.9,
    "lines.linewidth": 1.8,
})

BLUE = "#0072B2"
VERMILION = "#D55E00"
GREEN = "#009E73"
ORANGE = "#E69F00"
PURPLE = "#CC79A7"
DARK = "#222222"
GRAY = "#777777"


_trapz = getattr(np, "trapezoid", None) or np.trapz


def pi_p(p):
    return 2.0 * math.pi / (p * math.sin(math.pi / p))


def G0_fn(p):
    return (p - 1.0) * (pi_p(p) / 2.0) ** p


def solve_neumann_plap(p, V_fn, affine_a=None):
    def shoot(lam, dense=False, tol=1e-10):
        def rhs(x, y):
            u, w = y
            up = math.copysign(abs(w) ** (1.0 / (p - 1.0)), w) if w != 0.0 else 0.0
            wp = (V_fn(x) - lam) * (math.copysign(abs(u) ** (p - 1.0), u) if u != 0.0 else 0.0)
            return [up, wp]

        def hit_big(x, y):
            return 1e4 - max(abs(y[0]), abs(y[1]))

        hit_big.terminal = True
        return solve_ivp(
            rhs, (-1.0, 1.0), [1.0, 0.0], method="DOP853",
            rtol=tol, atol=tol * 1e-2, first_step=0.01, max_step=0.04 if not dense else 0.01,
            events=hit_big, dense_output=dense,
        )

    xs_v = np.linspace(-1.0, 1.0, 101)
    Vmin = min(V_fn(x) for x in xs_v)
    Vmax = max(V_fn(x) for x in xs_v)
    e2_0 = G0_fn(p)
    if affine_a is not None and affine_a > 0:
        r1 = brentq(
            lambda l: shoot(l, tol=1e-10).y[1, -1],
            -affine_a + 1e-9, -1e-12 if affine_a > 0.01 else 0.0, xtol=1e-11,
        )
        ls2 = np.linspace(max(r1 + 0.05, e2_0 * 0.5), Vmax + e2_0 + 4.0, 35)
        vals2 = [shoot(l, tol=1e-8).y[1, -1] for l in ls2]
        r2 = None
        for i in range(len(ls2) - 1):
            if vals2[i] * vals2[i + 1] <= 0:
                r2 = brentq(lambda l: shoot(l, tol=1e-10).y[1, -1], ls2[i], ls2[i + 1], xtol=1e-11)
                break
        roots = [r1, r2]
    else:
        ls = np.linspace(Vmin + 1e-7, Vmax + e2_0 + 4.0, 45)
        vals = []
        for l in ls:
            s = shoot(l, tol=1e-8)
            vals.append(s.y[1, -1] if s.t[-1] > 0.999999 else math.copysign(1e12, s.y[1, -1]))
        roots = []
        for i in range(len(ls) - 1):
            if abs(vals[i]) < 1e10 and abs(vals[i + 1]) < 1e10 and vals[i] * vals[i + 1] <= 0:
                r = brentq(lambda l: shoot(l, tol=1e-10).y[1, -1], ls[i], ls[i + 1], xtol=1e-11)
                if not roots or abs(r - roots[-1]) > 1e-5:
                    roots.append(r)
            if len(roots) >= 2:
                break
    sols = [shoot(roots[0], dense=True, tol=1e-11), shoot(roots[1], dense=True, tol=1e-11)]
    xg = np.linspace(-1.0, 1.0, 801)
    u1 = sols[0].sol(xg)[0]
    u2 = sols[1].sol(xg)[0]
    u1 /= (_trapz(np.abs(u1) ** p, xg)) ** (1.0 / p)
    u2 /= (_trapz(np.abs(u2) ** p, xg)) ** (1.0 / p)
    return roots[0], roots[1], xg, u1, u2


def make_fig1(out_path):
    a_grid = list(np.linspace(0.0, 3.0, 19))
    p_vals = [1.5, 2.0, 3.0, 4.5]
    colors = [BLUE, GREEN, ORANGE, PURPLE]
    styles = ["-", "--", "-.", ":"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.4, 4.4), dpi=300)
    fig.subplots_adjust(wspace=0.27, left=0.07, right=0.97, top=0.88, bottom=0.14)

    # Panel (a): affine normalized gap g(a)/G0 vs slope a
    ax1.axhspan(0.85, 1.0, color=VERMILION, alpha=0.10, label=r"Forbidden ($g(a) < G_0$)")
    ax1.axhline(1.0, color=DARK, linestyle="--", linewidth=1.1, label=r"Free gap floor $g/G_0 = 1$")

    for p, col, ls in zip(p_vals, colors, styles):
        G0 = G0_fn(p)
        ratios = [1.0]
        for a in a_grid[1:]:
            l1, l2, _, _, _ = solve_neumann_plap(p, lambda x, aa=a: aa * x, affine_a=a)
            ratios.append((l2 - l1) / G0)
        ax1.plot(a_grid, ratios, ls, color=col, linewidth=1.9, label=rf"$p = {p:.1f}$")
    ax1.plot(0.0, 1.0, "o", color=DARK, markersize=5.5, zorder=5)
    ax1.annotate(
        r"Equality iff $a = 0$",
        xy=(0.0, 1.0), xytext=(0.45, 0.90),
        fontsize=8.8, color=DARK,
        arrowprops=dict(arrowstyle="->", color=DARK, lw=1.0),
    )
    ax1.set_xlim(-0.08, 3.08)
    ax1.set_ylim(0.85, 1.72)
    ax1.set_xlabel(r"Affine slope $a$ in $V_a(x) = a x$ on $[-1, 1]$")
    ax1.set_ylabel(r"Normalized gap $(\lambda_{2,p}^N - \lambda_{1,p}^N) / G_0$")
    ax1.set_title(r"(a) Affine tilt excess and equality at $a = 0$")
    ax1.grid(True, alpha=0.22, linewidth=0.5)
    ax1.legend(loc="upper left", frameon=True, framealpha=0.92)

    # Panel (b): convex potential benchmarks across p in [1.3, 4.5]
    p_bench = [1.3, 1.5, 2.0, 2.5, 3.0, 3.8, 4.5]
    pots = [
        (r"Affine $V = x$", lambda x: x, BLUE, "o-"),
        (r"Quadratic $V = 5x^2$", lambda x: 5.0 * x ** 2, GREEN, "s--"),
        (r"V-well $V = 10|x|$", lambda x: 10.0 * abs(x), ORANGE, "^-."),
        (r"Exponential $V = 5e^x$", lambda x: 5.0 * math.exp(x), PURPLE, "D:"),
    ]
    ax2.axhspan(0.80, 1.0, color=VERMILION, alpha=0.10)
    ax2.axhline(1.0, color=DARK, linestyle="--", linewidth=1.1, label=r"Constant $V \equiv c$ ($g/G_0 = 1$)")
    for label, vfn, col, fmt in pots:
        vals = []
        for p in p_bench:
            G0 = G0_fn(p)
            l1, l2, _, _, _ = solve_neumann_plap(p, vfn)
            vals.append((l2 - l1) / G0)
        ax2.plot(p_bench, vals, fmt, color=col, markersize=4.6, linewidth=1.7, label=label)

    ax2.set_xlim(1.2, 4.65)
    ax2.set_ylim(0.80, 3.45)
    ax2.set_xlabel(r"Exponent $p$")
    ax2.set_ylabel(r"Normalized gap $g(V) / G_0$")
    ax2.set_title(r"(b) Strict separation across convex potentials")
    ax2.grid(True, alpha=0.22, linewidth=0.5)
    ax2.legend(loc="upper right", frameon=True, framealpha=0.92)

    fig.savefig(out_path, bbox_inches="tight")
    plt.close(fig)


def compute_prufer_curves(p, a):
    P = pi_p(p)
    lam1, lam2, _, _, _ = solve_neumann_plap(p, lambda x: a * x, affine_a=a)
    k = (lam2 / (p - 1.0)) ** (1.0 / p)
    b = a / lam2

    def rhs_cp(s, y):
        c, w = y
        cp = math.copysign(abs(w) ** (1.0 / (p - 1.0)), w) if w != 0.0 else 0.0
        wp = -(p - 1.0) * (math.copysign(abs(c) ** (p - 1.0), c) if c != 0.0 else 0.0)
        return [cp, wp]

    sol_cp = solve_ivp(rhs_cp, (0.0, P), [1.0, 0.0], method="DOP853", rtol=1e-12, atol=1e-14, max_step=0.005, dense_output=True)
    F_fn = lambda s: abs(sol_cp.sol(s)[0]) ** p
    Fp_fn = lambda s: p * (abs(sol_cp.sol(s)[0]) ** (p - 1.0)) * math.copysign(1.0, sol_cp.sol(s)[0]) * (
        math.copysign(abs(sol_cp.sol(s)[1]) ** (1.0 / (p - 1.0)), sol_cp.sol(s)[1]) if sol_cp.sol(s)[1] != 0.0 else 0.0
    )
    sol_X = solve_ivp(
        lambda s, y: [1.0 / (k * (1.0 - b * y[0] * F_fn(s)))],
        (0.0, P), [-1.0], method="DOP853", rtol=1e-11, atol=1e-13, max_step=0.005, dense_output=True,
    )
    ss = np.linspace(0.0, P / 2.0, 300)
    XL = np.array([sol_X.sol(s)[0] for s in ss])
    XR = np.array([sol_X.sol(P - s)[0] for s in ss])
    Fp = np.array([Fp_fn(s) for s in ss])
    S_sum = XL + XR
    sq_diff = XL ** 2 - XR ** 2
    integrand = -0.5 * sq_diff * Fp
    return ss / P, XL, XR, S_sum, sq_diff, integrand


def make_fig2(out_path):
    u15, XL15, XR15, S15, sq15, int15 = compute_prufer_curves(1.5, 0.5)
    u30, XL30, XR30, S30, sq30, int30 = compute_prufer_curves(3.0, 0.5)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.4, 4.4), dpi=300)
    fig.subplots_adjust(wspace=0.27, left=0.07, right=0.97, top=0.88, bottom=0.14)

    # Panel (a): X(s), X(P-s), and S(s) < 0
    ax1.axhline(0.0, color=GRAY, linestyle=":", linewidth=1.0)
    ax1.plot(u15, XL15, "-", color=BLUE, linewidth=1.8, label=r"$X(s)$ ($p = 1.5, a = 0.5$)")
    ax1.plot(u15, XR15, "--", color=GREEN, linewidth=1.8, label=r"$X(\pi_p - s)$ ($p = 1.5, a = 0.5$)")
    ax1.plot(u15, S15, "-", color=VERMILION, linewidth=2.0, label=r"$S(s) = X(s) + X(\pi_p - s) < 0$")
    ax1.plot(u30, S30, "-.", color=PURPLE, linewidth=1.7, label=r"$S(s)$ ($p = 3.0, a = 0.5$)")
    ax1.fill_between(u15, S15, 0.0, color=VERMILION, alpha=0.10)
    ax1.plot(0.0, 0.0, "o", color=VERMILION, markersize=4.5, zorder=5)
    ax1.set_xlim(0.0, 0.5)
    ax1.set_ylim(-1.05, 1.15)
    ax1.set_xlabel(r"Normalized phase $s / \pi_p$")
    ax1.set_ylabel(r"Position $X$ and reflected sum $S$")
    ax1.set_title(r"(a) Inverse Prüfer phase and reflected sum negativity")
    ax1.grid(True, alpha=0.22, linewidth=0.5)
    ax1.legend(loc="upper right", frameon=True, framealpha=0.92)

    # Panel (b): X(s)^2 - X(P-s)^2 > 0 and paired integrand
    ymax_b = max(float(np.max(sq15)), float(np.max(sq30)))
    ax2.axhline(0.0, color=GRAY, linestyle=":", linewidth=1.0)
    ax2.plot(u15, sq15, "-", color=BLUE, linewidth=1.8, label=r"$X(s)^2 - X(\pi_p - s)^2$ ($p = 1.5$)")
    ax2.plot(u15, int15, "-", color=GREEN, linewidth=1.9, label=r"Integrand $-\frac{1}{2}(X^2 - X_{\mathrm{ref}}^2) F'(s)$ ($p = 1.5$)")
    ax2.fill_between(u15, 0.0, int15, color=GREEN, alpha=0.14)
    ax2.plot(u30, sq30, "--", color=ORANGE, linewidth=1.7, label=r"$X(s)^2 - X(\pi_p - s)^2$ ($p = 3.0$)")
    ax2.plot(u30, int30, "-.", color=PURPLE, linewidth=1.7, label=r"Integrand ($p = 3.0$)")
    ax2.set_xlim(0.0, 0.5)
    ax2.set_ylim(-0.008, ymax_b * 1.48)
    ax2.set_xlabel(r"Normalized phase $s / \pi_p$")
    ax2.set_ylabel(r"Squared difference and paired integrand")
    ax2.set_title(r"(b) Paired-integral positivity $I > 0$")
    ax2.grid(True, alpha=0.22, linewidth=0.5)
    ax2.legend(loc="upper right", frameon=True, framealpha=0.92)

    fig.savefig(out_path, bbox_inches="tight")
    plt.close(fig)


def make_intro_fig(out_path):
    x0 = np.linspace(-1.0, 1.0, 401)
    u1_0 = np.full_like(x0, 1.0 / math.sqrt(2.0))
    u2_0 = -np.sin(0.5 * math.pi * x0)
    _, _, xa, u1_a, u2_a = solve_neumann_plap(2.0, lambda x: 1.5 * x, affine_a=1.5)
    if u1_a[0] < 0: u1_a = -u1_a
    if u2_a[0] < 0: u2_a = -u2_a

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.4, 4.4), dpi=300)
    fig.subplots_adjust(wspace=0.27, left=0.07, right=0.97, top=0.88, bottom=0.14)

    # Panel (a): ground and second modes
    ax1.axhline(0.0, color=GRAY, linestyle=":", linewidth=0.9)
    ax1.plot(x0, u1_0, "--", color=BLUE, linewidth=1.6, label=r"$u_1$ (flat $V=0$)")
    ax1.plot(xa, u1_a, "-", color=BLUE, linewidth=2.0, label=r"$u_1$ (tilted $V=1.5x$)")
    ax1.plot(x0, u2_0, "--", color=VERMILION, linewidth=1.6, label=r"$u_2$ (flat $V=0$)")
    ax1.plot(xa, u2_a, "-", color=VERMILION, linewidth=2.0, label=r"$u_2$ (tilted $V=1.5x$)")
    ax1.set_xlim(-1.0, 1.0)
    ax1.set_xlabel(r"Position $x \in [-1, 1]$")
    ax1.set_ylabel(r"Normalized eigenfunctions")
    ax1.set_title(r"(a) Neumann modes under an affine tilt ($p = 2$)")
    ax1.grid(True, alpha=0.22, linewidth=0.5)
    ax1.legend(loc="lower left", frameon=True, framealpha=0.92)

    # Panel (b): universal gap floor
    p_vals = [1.5, 2.0, 3.0, 4.5]
    ax2.axhspan(0.7, 1.0, color=VERMILION, alpha=0.10, label=r"Forbidden ($g/G_0 < 1$)")
    ax2.axhline(1.0, color=DARK, linestyle="--", linewidth=1.2, label=r"Constant $V$ ($g/G_0 = 1$)")
    for label, vfn, col, fmt in [
        (r"Affine $V = x$", lambda x: x, BLUE, "o-"),
        (r"Quadratic $V = 5x^2$", lambda x: 5.0 * x ** 2, GREEN, "s--"),
        (r"V-well $V = 10|x|$", lambda x: 10.0 * abs(x), ORANGE, "^-."),
    ]:
        vals = []
        for p in p_vals:
            l1, l2, _, _, _ = solve_neumann_plap(p, vfn)
            vals.append((l2 - l1) / G0_fn(p))
        ax2.plot(p_vals, vals, fmt, color=col, markersize=5.0, linewidth=1.8, label=label)
    ax2.set_xlim(1.3, 4.7)
    ax2.set_ylim(0.7, 3.9)
    ax2.set_xlabel(r"Exponent $p$")
    ax2.set_ylabel(r"Gap relative to flat interval ($g(V)/G_0$)")
    ax2.set_title(r"(b) Convex potentials always widen the Neumann gap")
    ax2.grid(True, alpha=0.22, linewidth=0.5)
    ax2.legend(loc="upper right", frameon=True, framealpha=0.92)

    fig.savefig(out_path, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    root = Path(__file__).resolve().parent.parent
    make_fig1(root / "figures" / "fig1_neumann_gap_ratios.pdf")
    make_fig2(root / "figures" / "fig2_prufer_reflection.pdf")
    make_intro_fig(root / "intro" / "figures" / "fig1_neumann_gap_overview.pdf")
    print("Generated all 3 vector PDF figures cleanly.")
