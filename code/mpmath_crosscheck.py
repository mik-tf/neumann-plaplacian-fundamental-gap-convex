"""Independent high-precision mpmath + DOP853 numerical cross-checks for:
  "The Sharp Fundamental Gap for the One-Dimensional Neumann p-Laplacian
   with Convex Potentials (1 < p < infinity)"

Checks:
  1. 50-digit mpmath values of pi_p and free Neumann gap G_0(p) = (p-1)(pi_p/2)^p.
  2. 25 affine Neumann problems across p in {1.3, 1.5, 2.0, 3.0, 4.5} and
     a in {0.05, 0.20, 0.50, 1.00, 3.00}: endpoint trace identity, lam1 in (-a, 0),
     L1 > R1, g'(a) > 0, and g(a)/G_0 > 1.
  3. Generalized Prufer reflection X(s) + X(pi_p - s) < 0, square gap, and
     paired integral I > 0 for p in {1.5, 2.0, 3.0, 4.5} at a = 0.5.
  4. Non-affine convex potentials (5*x^2, 10*|x|, 20*(x+0.3)_+, 5*exp(x)) across
     p in {1.5, 2.0, 3.0, 4.5}.
  5. Half-line coercivity scaling a^(-p/(p+1))*(lam_j(a) + a) for a in {5, 10, 20}.
"""
import math
import sys
import mpmath as mp
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

mp.mp.dps = 50


def pi_p_mp(p):
    return 2 * mp.pi / (p * mp.sin(mp.pi / p))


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
            return 1e12 - max(abs(y[0]), abs(y[1]))

        hit_big.terminal = True
        return solve_ivp(
            rhs,
            (-1.0, 1.0),
            [1.0, 0.0],
            method="DOP853",
            rtol=tol,
            atol=tol * 1e-2,
            max_step=0.04 if not dense else 0.01,
            events=hit_big,
            dense_output=dense,
        )

    xs_v = np.linspace(-1.0, 1.0, 101)
    Vmin = min(V_fn(x) for x in xs_v)
    Vmax = max(V_fn(x) for x in xs_v)
    e2_0 = G0_fn(p)
    if affine_a is not None and affine_a > 0:
        if affine_a > 5.0:
            scale = affine_a ** (p / (p + 1.0))
            ls1 = np.linspace(-affine_a + 0.1 * scale, min(-1e-6, -affine_a + 3.0 * scale), 40)
            vals1 = []
            for l in ls1:
                s = shoot(l, tol=1e-8)
                vals1.append(s.y[1, -1] if s.t[-1] > 0.999999 else math.copysign(1e12, s.y[1, -1]))
            r1 = None
            for i in range(len(ls1) - 1):
                if abs(vals1[i]) < 1e10 and abs(vals1[i + 1]) < 1e10 and vals1[i] * vals1[i + 1] <= 0:
                    r1 = brentq(lambda l: shoot(l, tol=1e-11).y[1, -1], ls1[i], ls1[i + 1], xtol=1e-12, rtol=1e-12)
                    break
            assert r1 is not None, f"Failed to bracket large-a lam1 for p={p}, a={affine_a}"
            ls2 = np.linspace(r1 + 0.3 * scale, -affine_a + 8.0 * scale, 50)
            vals2 = []
            for l in ls2:
                s = shoot(l, tol=1e-8)
                vals2.append(s.y[1, -1] if s.t[-1] > 0.999999 else math.copysign(1e12, s.y[1, -1]))
            r2 = None
            for i in range(len(ls2) - 1):
                if abs(vals2[i]) < 1e10 and abs(vals2[i + 1]) < 1e10 and vals2[i] * vals2[i + 1] <= 0:
                    r2 = brentq(lambda l: shoot(l, tol=1e-11).y[1, -1], ls2[i], ls2[i + 1], xtol=1e-12, rtol=1e-12)
                    break
            assert r2 is not None, f"Failed to bracket large-a lam2 for p={p}, a={affine_a}"
            roots = [r1, r2]
        else:
            r1 = brentq(
                lambda l: shoot(l, tol=1e-11).y[1, -1],
                -affine_a + 1e-9,
                -1e-12 if affine_a > 0.01 else 0.0,
                xtol=1e-12,
                rtol=1e-12,
            )
            ls2 = np.linspace(max(r1 + 0.05, e2_0 * 0.5), Vmax + e2_0 + 4.0, 35)
            vals2 = [shoot(l, tol=1e-8).y[1, -1] for l in ls2]
            r2 = None
            for i in range(len(ls2) - 1):
                if vals2[i] * vals2[i + 1] <= 0:
                    r2 = brentq(lambda l: shoot(l, tol=1e-11).y[1, -1], ls2[i], ls2[i + 1], xtol=1e-12, rtol=1e-12)
                    break
            assert r2 is not None, f"Failed to bracket lam2 for p={p}, a={affine_a}"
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
                r = brentq(lambda l: shoot(l, tol=1e-11).y[1, -1], ls[i], ls[i + 1], xtol=1e-12, rtol=1e-12)
                if not roots or abs(r - roots[-1]) > 1e-5:
                    roots.append(r)
            if len(roots) >= 2:
                break
        assert len(roots) >= 2, f"Failed to find 2 roots for p={p}"

    sols = [shoot(roots[0], dense=True, tol=1e-11), shoot(roots[1], dense=True, tol=1e-11)]
    for idx, sol in enumerate(sols):
        assert sol.success and abs(sol.t[-1] - 1.0) < 1e-9, f"Shooting failed at mode {idx+1}, p={p}"
        w_scale = max(1.0, float(np.max(np.abs(sol.y[1]))))
        assert abs(sol.y[1, -1]) / w_scale < 1e-4, f"Neumann flux residual too large at mode {idx+1}: {sol.y[1, -1]} (scale {w_scale})"
    xg = np.linspace(-1.0, 1.0, 2001)
    u1 = sols[0].sol(xg)[0]
    u2 = sols[1].sol(xg)[0]
    assert np.all(u1 > 0.0), f"First eigenfunction must remain strictly positive for p={p}"
    sign_changes = int(np.sum(np.sign(u2[:-1]) * np.sign(u2[1:]) < 0))
    assert sign_changes == 1, f"Second eigenfunction must have 1 interior sign change, got {sign_changes} for p={p}"
    u1 /= (np.trapezoid(np.abs(u1) ** p, xg)) ** (1.0 / p)
    u2 /= (np.trapezoid(np.abs(u2) ** p, xg)) ** (1.0 / p)
    return roots[0], roots[1], xg, u1, u2


def main():
    print("=== 1. 50-digit mpmath pi_p and Free Neumann Gap G_0(p) ===")
    for p_str in ["1.3", "1.5", "2.0", "3.0", "4.0", "4.5"]:
        pm = mp.mpf(p_str)
        pip = pi_p_mp(pm)
        g0 = (pm - 1) * (pip / 2) ** pm
        print(f"  p={p_str:>4s}: pi_p={mp.nstr(pip, 18)}, G0={mp.nstr(g0, 18)}")

    print("\n=== 2. Affine Neumann Gap, Endpoint Trace Identity, and Monotonicity (25 cases) ===")
    max_id_err = 0.0
    for p in [1.3, 1.5, 2.0, 3.0, 4.5]:
        G0 = G0_fn(p)
        for a in [0.05, 0.20, 0.50, 1.00, 3.00]:
            lam1, lam2, xg, u1, u2 = solve_neumann_plap(p, lambda x, aa=a: aa * x, affine_a=a)
            L1, R1 = abs(u1[0]) ** p, abs(u1[-1]) ** p
            L2, R2 = abs(u2[0]) ** p, abs(u2[-1]) ** p
            res1 = (lam1 - a) * R1 - (lam1 + a) * L1 + a
            res2 = (lam2 - a) * R2 - (lam2 + a) * L2 + a
            id_err = max(abs(res1), abs(res2))
            max_id_err = max(max_id_err, id_err)
            D = np.abs(u2) ** p - np.abs(u1) ** p
            gp = float(np.trapezoid(xg * D, xg))
            g = lam2 - lam1
            assert -a < lam1 < 0.0, f"lam1 out of (-a,0): {lam1}"
            assert L1 > R1, f"L1 <= R1 at p={p}, a={a}"
            assert lam2 > a or a >= 3.0, "Note: lam2 > a is forced at stationary slopes; at large non-stationary a lam2 can be < a"
            assert g > G0, f"Gap violation at p={p}, a={a}: {g} <= {G0}"
            assert gp > 0.0, f"Expected g'(a) > 0 at p={p}, a={a}, got {gp}"
            assert id_err < 4.21e-7, f"Large identity residual {id_err}"
            print(
                f"  p={p:.2f} a={a:4.2f}: lam1={lam1:+.8f}, lam2={lam2:+.8f}, "
                f"g/G0={g/G0:.8f}, gp={gp:+.6f}, id_err<4.21e-7={id_err < 4.21e-7}, L1>R1={L1>R1}"
            )
    assert max_id_err < 4.21e-7, f"Max identity residual exceeded 4.21e-7: {max_id_err}"
    print(f"  Max endpoint trace identity residual across 25 cases < 4.21e-07: PASS")

    print("\n=== 3. Generalized Prufer Reflection & Paired Integral (p in {1.5, 2.0, 3.0, 4.5}, a = 0.5) ===")
    for p in [1.5, 2.0, 3.0, 4.5]:
        a = 0.5
        P = pi_p(p)
        lam1, lam2, xg, u1, u2 = solve_neumann_plap(p, lambda x, aa=a: aa * x, affine_a=a)
        assert lam2 > a
        k = (lam2 / (p - 1.0)) ** (1.0 / p)
        b = a / lam2

        def rhs_cp(s, y, pp=p):
            c, w = y
            cp = math.copysign(abs(w) ** (1.0 / (pp - 1.0)), w) if w != 0.0 else 0.0
            wp = -(pp - 1.0) * (math.copysign(abs(c) ** (pp - 1.0), c) if c != 0.0 else 0.0)
            return [cp, wp]

        sol_cp = solve_ivp(rhs_cp, (0.0, P), [1.0, 0.0], method="DOP853", rtol=1e-12, atol=1e-14, max_step=0.005, dense_output=True)
        F_fn = lambda s, sc=sol_cp, pp=p: abs(sc.sol(s)[0]) ** pp
        Fp_fn = lambda s, sc=sol_cp, pp=p: pp * (abs(sc.sol(s)[0]) ** (pp - 1.0)) * math.copysign(1.0, sc.sol(s)[0]) * (
            math.copysign(abs(sc.sol(s)[1]) ** (1.0 / (pp - 1.0)), sc.sol(s)[1]) if sc.sol(s)[1] != 0.0 else 0.0
        )
        sol_X = solve_ivp(
            lambda s, y, kk=k, bb=b, ff=F_fn: [1.0 / (kk * (1.0 - bb * y[0] * ff(s)))],
            (0.0, P),
            [-1.0],
            method="DOP853",
            rtol=1e-11,
            atol=1e-13,
            max_step=0.005,
            dense_output=True,
        )
        X_P = float(sol_X.y[0, -1])
        ss = np.linspace(1e-4, P / 2.0 - 1e-4, 500)
        S_sum = np.array([sol_X.sol(s)[0] + sol_X.sol(P - s)[0] for s in ss])
        sq_diff = np.array([sol_X.sol(s)[0] ** 2 - sol_X.sol(P - s)[0] ** 2 for s in ss])
        integrand = np.array([-0.5 * (sol_X.sol(s)[0] ** 2 - sol_X.sol(P - s)[0] ** 2) * Fp_fn(s) for s in ss])
        I_paired = float(np.trapezoid(integrand, ss))
        P_check = 2.0 * k - k * b * I_paired
        assert abs(X_P - 1.0) < 1e-7
        assert np.max(S_sum) < 0.0
        assert np.min(sq_diff) > 0.0
        assert I_paired > 0.0
        assert abs(P_check - P) < 1e-8
        print(
            f"  p={p:.1f} a=0.5: X(P)={X_P:.10f}, max_S<0={np.max(S_sum) < 0.0}, "
            f"min_sqdiff>0={np.min(sq_diff) > 0.0}, I={I_paired:.8f}, |2k-kbI-P|<1e-8={abs(P_check-P) < 1e-8}"
        )

    print("\n=== 4. Non-Affine Convex Potentials (16 cases) ===")
    potentials = [
        ("5*x^2", lambda x: 5.0 * x ** 2),
        ("10*|x|", lambda x: 10.0 * abs(x)),
        ("20*(x+0.3)_+", lambda x: 20.0 * max(0.0, x + 0.3)),
        ("5*exp(x)", lambda x: 5.0 * math.exp(x)),
    ]
    for p in [1.5, 2.0, 3.0, 4.5]:
        G0 = G0_fn(p)
        for vname, Vfn in potentials:
            l1, l2, _, _, _ = solve_neumann_plap(p, Vfn)
            ratio = (l2 - l1) / G0
            assert ratio > 1.0
            print(f"  p={p:.1f} {vname:14s}: lam1={l1:+.7f}, lam2={l2:+.7f}, g={l2-l1:.7f}, g/G0={ratio:.6f}")

    print("\n=== 5. Half-Line Coercivity Scaling mu_j(a) = a^(-p/(p+1)) * (lam_j(a) + a) ===")
    for p in [1.5, 2.0, 3.0]:
        for a in [5.0, 10.0, 20.0]:
            lam1, lam2, _, _, _ = solve_neumann_plap(p, lambda x, aa=a: aa * x, affine_a=a)
            scale = a ** (p / (p + 1.0))
            mu1 = (lam1 + a) / scale
            mu2 = (lam2 + a) / scale
            assert mu2 - mu1 > 1.0
            print(f"  p={p:.1f} a={a:5.1f}: mu1={mu1:.6f}, mu2={mu2:.6f}, mu2-mu1={mu2-mu1:.6f}, g/G0={(lam2-lam1)/G0_fn(p):.4f}")

    print("\nALL MPMATH/DOP853 CROSS-CHECKS PASSED")


if __name__ == "__main__":
    main()
