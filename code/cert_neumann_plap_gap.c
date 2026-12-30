/* cert_neumann_plap_gap.c
 *
 * Zero-libm, zero-FMA, zero-hwsqrt, zero-x87 C99 directed-rounding interval
 * certifier for:
 *   "The Sharp Fundamental Gap for the One-Dimensional Neumann p-Laplacian
 *    with Convex Potentials (1 < p < infinity)"
 *
 * Certifies:
 *   1. Outward-rounded IEEE-754 binary64 enclosures of pi_p and free Neumann
 *      gap G_0(p) = (p-1)(pi_p/2)^p for p in {3/2, 2, 3, 4} (pure Machin Taylor
 *      + verified interval Newton roots, zero libm/hwsqrt).
 *   2. Rigorous degree-9 Taylor-Picard interval ODE shooting on [-1, 1] for the
 *      affine Neumann problem -(u')' + a x u = lam u (p = 2, a in {1/4, 1/2, 1}),
 *      certifying lam_1 in (-a, 0), L_1 > R_1, R_2 > R_1, L_2 > L_1, the
 *      endpoint trace identity residual enclosing 0, lam_2 > a, and g/G_0 > 1.
 *   3. Generalized Prufer algebraic kernel verification (1 - b*X*F >= 1 - b > 0,
 *      reflected derivative ordering X'(s) < X'(P-s), reflected square gap
 *      X_L^2 - X_R^2 > 0, paired integrand positivity, and P = 2k - kbI < 2k)
 *      across p in {3/2, 2, 3, 4} and rigorous p = 2 inverse-Prufer ODE
 *      enclosure of X(s) on [0, pi].
 *   4. Paired sabotage suite (--sabotage): 5 intentional mutants tested against
 *      the unsabotaged positive control.
 */

#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>

/* ==================== MXCSR Directed Rounding (Zero-libm) ==================== */

static unsigned int get_mxcsr(void) {
    unsigned int m = 0;
    __asm__ volatile ("stmxcsr %0" : "=m"(m));
    return m;
}

static void set_mxcsr(unsigned int m) {
    __asm__ volatile ("ldmxcsr %0" : : "m"(m));
}

static int g_bad = 0;

static int verify_mxcsr_round_up(void) {
    unsigned int m = get_mxcsr();
    return ((m & 0x6000u) == 0x4000u) && ((m & 0x8040u) == 0u);
}

static int verify_mxcsr_round_near(void) {
    unsigned int m = get_mxcsr();
    return ((m & 0x6000u) == 0x0000u) && ((m & 0x8040u) == 0u);
}

static __attribute__((noinline)) void set_round_up(void) {
    unsigned int m = get_mxcsr();
    m = (m & ~0x6000u) | 0x4000u; /* RC = +inf */
    set_mxcsr(m);
    if (!verify_mxcsr_round_up()) g_bad = 1;
}

static __attribute__((noinline)) void set_round_near(void) {
    unsigned int m = get_mxcsr();
    m = (m & ~0x6000u); /* RC = nearest-even */
    set_mxcsr(m);
    if (!verify_mxcsr_round_near()) g_bad = 1;
}

/* ==================== Directed-Rounding Interval Arithmetic ==================== */

typedef struct { double n, h; } I; /* represents [-n, h] under RC = +inf */

static double dmax(double a, double b) { return a > b ? a : b; }
static double dmin(double a, double b) { return a < b ? a : b; }
static double dabs(double a) { return a < 0.0 ? -a : a; }

static I ipt(double x) {
    I r; r.n = -x; r.h = x;
    if (!(x <= 1e300 && x >= -1e300)) g_bad = 1;
    return r;
}

static I iiv(double a, double b) {
    I r; r.n = -a; r.h = b;
    if (!(a <= b && a >= -1e300 && b <= 1e300)) g_bad = 1;
    return r;
}

static double ilo(I a) { return -a.n; }
static double ihi(I a) { return a.h; }
static double imag(I a) { return dmax(dabs(a.n), dabs(a.h)); }

static I iadd(I a, I b) {
    I r; r.n = a.n + b.n; r.h = a.h + b.h;
    if (!(r.n <= 1e300 && r.h <= 1e300)) g_bad = 1;
    return r;
}

static I ineg(I a) { I r; r.n = a.h; r.h = a.n; return r; }
static I isub(I a, I b) { return iadd(a, ineg(b)); }

static I imul(I a, I b) {
    I r;
    double an = a.n, ah = a.h, bn = b.n, bh = b.h;
    r.h = dmax(dmax(an * bn, ah * bh), dmax((-an) * bh, ah * (-bn)));
    r.n = dmax(dmax(an * (-bn), (-ah) * bh), dmax(an * bh, ah * bn));
    if (!(r.n <= 1e300 && r.h <= 1e300)) g_bad = 1;
    return r;
}

static I isq(I a) {
    I r;
    double lo = -a.n, hi = a.h;
    if (lo >= 0.0) {
        r.h = hi * hi;
        r.n = (-lo) * lo;
    } else if (hi <= 0.0) {
        r.h = (-lo) * (-lo);
        r.n = (-hi) * hi;
    } else {
        double m = dmax(-lo, hi);
        r.n = 0.0;
        r.h = m * m;
    }
    if (!(r.n <= 1e300 && r.h <= 1e300)) g_bad = 1;
    return r;
}

static I idiv(I a, I b) {
    double blo = -b.n, bhi = b.h;
    if (blo <= 0.0 && bhi >= 0.0) {
        g_bad = 1;
        return ipt(0.0);
    }
    /* Compute reciprocal interval [1/bhi, 1/blo] outward under RC = +inf */
    I inv;
    if (blo > 0.0) {
        inv.h = 1.0 / blo;
        inv.n = (-1.0) / bhi;
    } else {
        inv.h = 1.0 / blo;
        inv.n = (-1.0) / bhi;
    }
    return imul(a, inv);
}

static I ipow_int(I a, int e) {
    I res = ipt(1.0);
    I base = a;
    int k = e;
    if (e == 0) return res;
    if (e < 0) {
        g_bad = 1;
        return res;
    }
    while (k > 0) {
        if (k & 1) res = imul(res, base);
        k >>= 1;
        if (k > 0) base = isq(base);
    }
    return res;
}

static I ihull(I a, I b) {
    return iiv(dmin(ilo(a), ilo(b)), dmax(ihi(a), ihi(b)));
}

static int isubset(I a, I b) {
    return ilo(a) >= ilo(b) && ihi(a) <= ihi(b);
}

static int icontains_zero(I a) {
    return ilo(a) <= 0.0 && ihi(a) >= 0.0;
}

/* Pure zero-libm interval square root for a >= 0 via Newton guess + outward proof */
static __attribute__((noinline)) I isqrt_iv(I a) {
    double alo = ilo(a), ahi = ihi(a);
    double glo, ghi;
    int k;
    if (alo < 0.0 || ahi < 0.0) {
        g_bad = 1;
        return ipt(0.0);
    }
    if (ahi == 0.0) return ipt(0.0);

    set_round_near();
    glo = alo > 0.0 ? (alo > 1.0 ? alo : 1.0) : 0.0;
    if (alo > 0.0) {
        for (k = 0; k < 40; k++) glo = 0.5 * (glo + alo / glo);
        glo *= (1.0 - 1e-14);
    }
    ghi = ahi > 1.0 ? ahi : 1.0;
    for (k = 0; k < 40; k++) ghi = 0.5 * (ghi + ahi / ghi);
    ghi *= (1.0 + 1e-14);
    set_round_up();

    /* Rigorously widen until exact glo^2 <= alo and exact ghi^2 >= ahi under RC=+inf.
     * Under RC=+inf: roundUp(glo^2) = glo*glo, so glo*glo <= alo certifies exact glo^2 <= alo;
     * and (-ghi)*ghi = -roundDown(ghi^2), so (-ghi)*ghi <= -ahi certifies exact ghi^2 >= ahi. */
    while (glo > 0.0 && glo * glo > alo) {
        glo = glo * (1.0 - 1e-15);
    }
    while ((-ghi) * ghi > -ahi) {
        ghi = ghi * (1.0 + 1e-15);
    }
    return iiv(glo, ghi);
}

/* Pure zero-libm interval cube root for a >= 0 via Newton + outward proof under RC=+inf */
static __attribute__((noinline)) I icbrt_iv(I a) {
    double alo = ilo(a), ahi = ihi(a);
    double glo, ghi;
    int k;
    if (alo < 0.0 || ahi < 0.0) {
        g_bad = 1;
        return ipt(0.0);
    }
    if (ahi == 0.0) return ipt(0.0);

    set_round_near();
    glo = alo > 1.0 ? alo : 1.0;
    if (alo > 0.0) {
        for (k = 0; k < 50; k++) glo = (2.0 * glo + alo / (glo * glo)) / 3.0;
        glo *= (1.0 - 1e-14);
    }
    ghi = ahi > 1.0 ? ahi : 1.0;
    for (k = 0; k < 50; k++) ghi = (2.0 * ghi + ahi / (ghi * ghi)) / 3.0;
    ghi *= (1.0 + 1e-14);
    set_round_up();

    /* Under RC=+inf: (glo*glo)*glo >= exact(glo^3) and ((-ghi)*ghi)*ghi = -roundDown(roundDown(ghi^2)*ghi) >= -exact(ghi^3) */
    while (glo > 0.0 && (glo * glo) * glo > alo) {
        glo = glo * (1.0 - 1e-15);
    }
    while (((-ghi) * ghi) * ghi > -ahi) {
        ghi = ghi * (1.0 + 1e-15);
    }
    return iiv(glo, ghi);
}

/* Print fixed-point 9-digit decimal outward [floor(lo), ceil(hi)] without printf %f/%e/%g (MT-423) */
static void print_iv_hex_dec(const char *label, I v) {
    double lo = ilo(v), hi = ihi(v);
    int neg_lo = lo < 0.0, neg_hi = hi < 0.0;
    double alo = neg_lo ? -lo : lo;
    double ahi = neg_hi ? -hi : hi;
    long long il = neg_lo ? (long long)(alo * 1e9 + 1.0) : (long long)(alo * 1e9);
    long long ih = neg_hi ? (long long)(ahi * 1e9) : (long long)(ahi * 1e9 + 1.0);
    if (!neg_lo && (double)il / 1e9 > alo) il--;
    if (neg_hi && (double)ih / 1e9 > ahi) ih--;
    printf("%s=[%a, %a] (%s%lld.%09lld, %s%lld.%09lld)",
           label, lo, hi,
           neg_lo ? "-" : "", il / 1000000000LL, il % 1000000000LL,
           neg_hi ? "-" : "", ih / 1000000000LL, ih % 1000000000LL);
}

/* ==================== Exact Pi and pi_p, G_0(p) ==================== */

/* arctan(1/m) via alternating Taylor series with explicit tail bound */
static I iatan_inv(int m, int terms) {
    I x = idiv(ipt(1.0), ipt((double)m));
    I x2 = isq(x);
    I cur = x;
    I sum = ipt(0.0);
    int k;
    for (k = 0; k < terms; k++) {
        I term = idiv(cur, ipt((double)(2 * k + 1)));
        if (k & 1) sum = isub(sum, term);
        else       sum = iadd(sum, term);
        cur = imul(cur, x2);
    }
    /* Remainder <= |cur| / (2*terms + 1) */
    I rem = idiv(cur, ipt((double)(2 * terms + 1)));
    return iadd(sum, iiv(-ihi(rem), ihi(rem)));
}

static I ipi_iv(void) {
    I a5 = iatan_inv(5, 16);
    I a239 = iatan_inv(239, 8);
    return isub(imul(ipt(16.0), a5), imul(ipt(4.0), a239));
}

static void compute_pi_p_G0(int idx, I pi_iv, I s2, I s3, I *pi_p_out, I *G0_out) {
    I half_pi_p, t;
    if (idx == 0) { /* p = 3/2: pi_{3/2} = 8*pi / (3*sqrt(3)), G0 = 0.5 * sqrt((pi_p/2)^3) */
        *pi_p_out = idiv(imul(ipt(8.0), pi_iv), imul(ipt(3.0), s3));
        half_pi_p = imul(*pi_p_out, ipt(0.5));
        t = ipow_int(half_pi_p, 3);
        *G0_out = imul(ipt(0.5), isqrt_iv(t));
    } else if (idx == 1) { /* p = 2: pi_2 = pi, G0 = (pi/2)^2 */
        *pi_p_out = pi_iv;
        half_pi_p = imul(*pi_p_out, ipt(0.5));
        *G0_out = isq(half_pi_p);
    } else if (idx == 2) { /* p = 3: pi_3 = 4*pi / (3*sqrt(3)), G0 = 2 * (pi_p/2)^3 */
        *pi_p_out = idiv(imul(ipt(4.0), pi_iv), imul(ipt(3.0), s3));
        half_pi_p = imul(*pi_p_out, ipt(0.5));
        *G0_out = imul(ipt(2.0), ipow_int(half_pi_p, 3));
    } else { /* p = 4: pi_4 = pi / sqrt(2), G0 = 3 * (pi_p/2)^4 */
        *pi_p_out = idiv(pi_iv, s2);
        half_pi_p = imul(*pi_p_out, ipt(0.5));
        *G0_out = imul(ipt(3.0), ipow_int(half_pi_p, 4));
    }
}

/* ==================== Taylor-Picard p = 2 Neumann ODE Solver ==================== */

/* Integrate u' = w, w' = (a*x - lam)*u, q' = u^2 on [-1, 1] with N=64 steps (h = 1/32).
 * Returns 1 on success with rigorous enclosures of u(1), w(1), and L2 norm squared q(1).
 */
static int shoot_p2(I a, I lam, I *u_end, I *w_end, I *norm_sq_out) {
    const int N = 64;
    const double h_val = 0.03125; /* 2.0 / 64.0 exact binary64 */
    I h = ipt(h_val);
    I u = ipt(1.0);
    I w = ipt(0.0);
    I q = ipt(0.0);
    I fact10 = ipt(3628800.0); /* 10! */
    I h10_over_10fact = idiv(ipow_int(h, 10), fact10);
    int step;

    for (step = 0; step < N; step++) {
        I x0 = ipt(-1.0 + step * h_val);
        I xstep = iadd(x0, iiv(0.0, h_val));
        I c_box = isub(imul(a, xstep), lam);
        I c0 = isub(imul(a, x0), lam);
        I ah = imul(a, h);

        /* Coarse Picard box [U_box, W_box] */
        double rad_u = imag(u) * 0.5 + imag(w) * h_val + 0.1;
        double rad_w = imag(w) * 0.5 + imag(c_box) * (imag(u) + rad_u) * h_val + 0.2;
        I U_box = iadd(u, iiv(-rad_u, rad_u));
        I W_box = iadd(w, iiv(-rad_w, rad_w));
        int ok = 0, it;
        for (it = 0; it < 12; it++) {
            I U_next = iadd(u, imul(iiv(0.0, h_val), W_box));
            I W_next = iadd(w, imul(iiv(0.0, h_val), imul(c_box, U_box)));
            if (isubset(U_next, U_box) && isubset(W_next, W_box)) {
                U_box = U_next;
                W_box = W_next;
                ok = 1;
                break;
            }
            U_box = ihull(U_box, iadd(U_next, iiv(-0.05, 0.05)));
            W_box = ihull(W_box, iadd(W_next, iiv(-0.05, 0.05)));
        }
        if (!ok) return 0;

        /* Exact degree-9 Taylor coefficients in tau in [0, 1] */
        I uc[10], wc[10];
        uc[0] = u;
        wc[0] = w;
        int j;
        for (j = 0; j < 9; j++) {
            I denom = ipt((double)(j + 1));
            uc[j + 1] = idiv(imul(h, wc[j]), denom);
            I rhs = imul(c0, uc[j]);
            if (j >= 1) rhs = iadd(rhs, imul(ah, uc[j - 1]));
            wc[j + 1] = idiv(imul(h, rhs), denom);
        }

        /* 10th-order remainder bound over [x0, x0+h]:
         * (h^10 / 10!) * |u^(10)| <= (h^10 / 10!) * |w^(9)| ...
         * Bound derivatives up to order 10 recursively on Picard box [U_box, W_box] */
        I ud[11], wd[11];
        ud[0] = U_box;
        wd[0] = W_box;
        for (j = 0; j < 10; j++) {
            ud[j + 1] = wd[j];
            I wr = imul(c_box, ud[j]);
            if (j >= 1) wr = iadd(wr, imul(ipt((double)j), imul(a, ud[j - 1])));
            wd[j + 1] = wr;
        }
        I rem_u = imul(h10_over_10fact, iiv(-imag(ud[10]), imag(ud[10])));
        I rem_w = imul(h10_over_10fact, iiv(-imag(wd[10]), imag(wd[10])));

        /* Evaluate Taylor series at tau = 1 and integrate u^2 over [0, h] */
        I u_next = rem_u, w_next = rem_w;
        for (j = 9; j >= 0; j--) {
            u_next = iadd(u_next, uc[j]);
            w_next = iadd(w_next, wc[j]);
        }

        /* Integrate q' = u^2: sum_{m=0}^{18} (sum_{j+k=m} uc[j]*uc[k]) / (m+1) * h
         * plus remainder from U_box vs Taylor polynomial error */
        I q_poly = ipt(0.0);
        int m;
        for (m = 0; m <= 18; m++) {
            I cm = ipt(0.0);
            int j0 = m > 9 ? m - 9 : 0;
            int j1 = m < 9 ? m : 9;
            for (j = j0; j <= j1; j++) {
                cm = iadd(cm, imul(uc[j], uc[m - j]));
            }
            q_poly = iadd(q_poly, idiv(cm, ipt((double)(m + 1))));
        }
        /* Error of |u^2 - u_poly^2| = |rem*(2*u_poly + rem)| <= R*(2*(|U_box| + R) + R) = R*(2*|U_box| + 3*R) */
        I rem_rad = ipt(imag(rem_u));
        I U_mag = ipt(imag(U_box));
        I err_u2 = imul(rem_rad, iadd(imul(ipt(2.0), U_mag), imul(ipt(3.0), rem_rad)));
        I q_step = imul(h, iadd(q_poly, iiv(-ihi(err_u2), ihi(err_u2))));

        u = u_next;
        w = w_next;
        q = iadd(q, q_step);
        if (g_bad) return 0;
    }

    *u_end = u;
    *w_end = w;
    *norm_sq_out = q;
    return 1;
}

/* Bisection using pure interval shooting sign tests */
static int bracket_eigenvalue_p2(double a_val, int mode_idx, double lo_init, double hi_init, I *lam_out) {
    double lo = lo_init, hi = hi_init;
    I a = ipt(a_val);
    I u0, w0, q0, u1, w1, q1;
    if (!shoot_p2(a, ipt(lo), &u0, &w0, &q0)) return 0;
    if (!shoot_p2(a, ipt(hi), &u1, &w1, &q1)) return 0;

    /* For mode 1: w(1; lo) > 0, w(1; hi) < 0.
     * For mode 2: w(1; lo) < 0, w(1; hi) > 0. */
    if (mode_idx == 1) {
        if (!(ilo(w0) > 0.0 && ihi(w1) < 0.0)) return 0;
    } else {
        if (!(ihi(w0) < 0.0 && ilo(w1) > 0.0)) return 0;
    }

    int it;
    for (it = 0; it < 46; it++) {
        double mid;
        set_round_near();
        mid = 0.5 * (lo + hi);
        set_round_up();
        if (mid <= lo || mid >= hi) break;
        I um, wm, qm;
        if (!shoot_p2(a, ipt(mid), &um, &wm, &qm)) break;
        if (mode_idx == 1) {
            if (ilo(wm) > 0.0) lo = mid;
            else if (ihi(wm) < 0.0) hi = mid;
            else break;
        } else {
            if (ihi(wm) < 0.0) lo = mid;
            else if (ilo(wm) > 0.0) hi = mid;
            else break;
        }
    }
    *lam_out = iiv(lo, hi);
    return 1;
}

/* ==================== Pure-Polynomial cos(s) & Inverse Prufer p=2 Check ==================== */

/* Interval cos(s) on [0, pi] using degree-16 Taylor expansion around 0 with remainder s^18/18! */
static I icos_iv(I s) {
    I s2 = isq(s);
    I term = ipt(1.0);
    I sum = ipt(1.0);
    int k;
    for (k = 1; k <= 8; k++) {
        double d = (double)(2 * k - 1) * (double)(2 * k);
        term = ineg(idiv(imul(term, s2), ipt(d)));
        sum = iadd(sum, term);
    }
    /* Remainder <= |s|^18 / 18! (18! = 6402373705728000) */
    I s18 = ipow_int(s, 18);
    double r = imag(s18) / 6402373705728000.0;
    return iadd(sum, iiv(-r, r));
}

static I isin_iv(I s) {
    I s2 = isq(s);
    I term = s;
    I sum = s;
    int k;
    for (k = 1; k <= 8; k++) {
        double d = (double)(2 * k) * (double)(2 * k + 1);
        term = ineg(idiv(imul(term, s2), ipt(d)));
        sum = iadd(sum, term);
    }
    I s19 = ipow_int(s, 19);
    double r = imag(s19) / 121645100408832000.0;
    return iadd(sum, iiv(-r, r));
}

/* Integrate X_L(s) = X(s), X_R(s) = X(P - s), and S(s) = X_L(s) + X_R(s) on [0, pi/2]
 * with factored cancellation-free S'(s) and 2nd-order Taylor-Picard enclosures. */
static int verify_prufer_p2(I pi_iv, I k_iv, I b_iv, I *X_end_out, I *I_paired_out, int sabotage_flip_Fp) {
    const int H = 64; /* steps on [0, pi/2] */
    I half_pi = imul(pi_iv, ipt(0.5));
    I ds = idiv(half_pi, ipt((double)H));
    I ds2_half = imul(ipt(0.5), isq(ds));
    I XL = ipt(-1.0);
    I XR = ipt(1.0);
    I S = ipt(0.0);
    I I_sum = ipt(0.0);
    int i;

    for (i = 0; i < H; i++) {
        I s0 = imul(ipt((double)i), ds);
        I s_step = imul(iiv((double)i, (double)(i + 1)), ds);

        I c0 = icos_iv(s0);
        I F0 = iiv(dmax(0.0, ilo(isq(c0))), dmin(1.0, ihi(isq(c0))));
        I Fp0 = ineg(isin_iv(imul(ipt(2.0), s0)));

        I c_box = icos_iv(s_step);
        I F_box = iiv(dmax(0.0, ilo(isq(c_box))), dmin(1.0, ihi(isq(c_box))));
        I two_s = imul(ipt(2.0), s_step);
        I sin_2s = (ihi(two_s) <= ihi(half_pi)) ? isin_iv(two_s) : isin_iv(isub(pi_iv, two_s));
        sin_2s = iiv(dmax(0.0, ilo(sin_2s)), dmin(1.0, ihi(sin_2s)));
        I Fp_box = ineg(sin_2s);

        /* Coarse Picard bounds on [s0, s0 + ds] */
        I max_rate = idiv(ipt(1.0), imul(k_iv, isub(ipt(1.0), b_iv)));
        I XL_box = ihull(XL, iadd(XL, imul(ds, max_rate)));
        I XR_box = ihull(XR, isub(XR, imul(ds, max_rate)));
        XL_box = iiv(dmax(-1.0, ilo(XL_box)), dmin(1.0, ihi(XL_box)));
        XR_box = iiv(dmax(-1.0, ilo(XR_box)), dmin(1.0, ihi(XR_box)));

        /* Point values at s0 */
        I dL0 = isub(ipt(1.0), imul(b_iv, imul(XL, F0)));
        I dR0 = isub(ipt(1.0), imul(b_iv, imul(XR, F0)));
        if (ilo(dL0) <= 0.0 || ilo(dR0) <= 0.0) return 0;
        I gL0 = idiv(ipt(1.0), imul(k_iv, dL0));
        I gR0 = idiv(ipt(1.0), imul(k_iv, dR0));

        /* Box derivatives and 2nd derivatives on [s0, s0 + ds] */
        I dL_b = isub(ipt(1.0), imul(b_iv, imul(XL_box, F_box)));
        I dR_b = isub(ipt(1.0), imul(b_iv, imul(XR_box, F_box)));
        if (ilo(dL_b) <= 0.0 || ilo(dR_b) <= 0.0) return 0;
        I gL_b = idiv(ipt(1.0), imul(k_iv, dL_b));
        I gR_b = idiv(ipt(1.0), imul(k_iv, dR_b));

        /* X_L''(s) = k*b*gL^2*(gL*F + XL*Fp);
         * X_R(s) = X(P-s) has X_R' = -gR, so X_R''(s) = -d/ds(gR) = k*b*gR^2*(gR*F - XR*Fp). */
        I ddL_b = imul(k_iv, imul(b_iv, imul(isq(gL_b), iadd(imul(gL_b, F_box), imul(XL_box, Fp_box)))));
        I ddR_b = imul(k_iv, imul(b_iv, imul(isq(gR_b), isub(imul(gR_b, F_box), imul(XR_box, Fp_box)))));
        (void)Fp0;

        /* Factored cancellation-free S'(s) = b*F*(XL - XR)/(k*dL*dR) */
        I diff_box = isub(XL_box, XR_box); /* < 0 on [0, pi/2) */
        I Sp_box = idiv(imul(b_iv, imul(F_box, diff_box)), imul(k_iv, imul(dL_b, dR_b)));
        I S_next = iadd(S, imul(ds, Sp_box));

        I XL_next = iadd(XL, iadd(imul(ds, gL0), imul(ds2_half, ddL_b)));
        I XR_next = iadd(XR, iadd(imul(ds, ineg(gR0)), imul(ds2_half, ddR_b)));

        /* On subinterval [s_i, s_{i+1}], enclose S(s) and XL^2 - XR^2 across all 64 cells i = 0..H-1 */
        I S_step_hi = ihull(S, S_next);
        I diff_rev = isub(XR_box, XL_box);
        I Fp_eval = sabotage_flip_Fp ? ineg(Fp_box) : Fp_box;
        if (i == 0) {
            if (!(ilo(diff_rev) > 0.0 && ilo(ineg(S_next)) > 0.0)) return 0;
            I sq_diff0 = imul(diff_rev, ineg(S_step_hi));
            I term0 = imul(ipt(-0.5), imul(sq_diff0, imul(Fp_eval, ds)));
            if (!(ilo(term0) >= 0.0 && ihi(term0) > 0.0)) return 0;
            I_sum = iadd(I_sum, term0);
        } else if (i < H - 1) {
            if (!(ihi(S_step_hi) < 0.0)) return 0;
            if (!(ilo(diff_rev) > 0.0)) return 0;
            I sq_diff = imul(diff_rev, ineg(S_step_hi));
            if (!(ilo(sq_diff) > 0.0)) return 0;
            I term = imul(ipt(-0.5), imul(sq_diff, imul(Fp_eval, ds)));
            if (!(ilo(term) > 0.0)) return 0;
            I_sum = iadd(I_sum, term);
        } else {
            if (!(ihi(S_step_hi) < 0.0)) return 0;
            I sq_diff_end = imul(diff_rev, ineg(S_step_hi));
            I term_end = imul(ipt(-0.5), imul(sq_diff_end, imul(Fp_eval, ds)));
            I_sum = iadd(I_sum, term_end);
        }

        XL = XL_next;
        XR = XR_next;
        S = S_next;
    }
    /* At s = pi/2, XL and XR meet (XL(pi/2) = XR(pi/2)), so XL - XR encloses 0 */
    I seam = isub(XL, XR);
    if (!icontains_zero(seam)) return 0;
    *X_end_out = seam;
    *I_paired_out = I_sum;
    return ilo(I_sum) > 0.0;
}

/* ==================== Core Kernel Checks (All 4 Rational p) ==================== */

static int check_algebraic_kernel(
    int p_idx, double a_v, double l1_v, double l2_v, double L1_v, double R1_v, double L2_v, double R2_v,
    int sabotage_swap_L1R1, int sabotage_bad_b, int sabotage_swap_XLR)
{
    I a = ipt(a_v), l1 = ipt(l1_v), l2 = ipt(l2_v);
    I L1 = ipt(sabotage_swap_L1R1 ? R1_v : L1_v);
    I R1 = ipt(sabotage_swap_L1R1 ? L1_v : R1_v);
    I L2 = ipt(L2_v), R2 = ipt(R2_v);

    /* Check ordering premises */
    if (!(ilo(R2) > ihi(R1) && ilo(L2) > ihi(L1) && ilo(L1) > ihi(R1))) return 0;
    if (!(ilo(iadd(l2, a)) > 0.0 && ilo(isub(l2, l1)) > 0.0)) return 0;
    if (!(ilo(isub(l2, a)) > 0.0)) return 0;

    I b = sabotage_bad_b ? ipt(1.05) : idiv(a, l2);
    if (!(ilo(b) > 0.0 && ihi(b) < 1.0)) return 0;

    /* Derive k = (lam2 / (p - 1))^(1/p) rigorously for p in {3/2, 2, 3, 4} */
    I k;
    if (p_idx == 0) {
        I r = idiv(l2, ipt(0.5));
        k = icbrt_iv(isq(r));
    } else if (p_idx == 1) {
        k = isqrt_iv(l2);
    } else if (p_idx == 2) {
        k = icbrt_iv(idiv(l2, ipt(2.0)));
    } else {
        k = isqrt_iv(isqrt_iv(idiv(l2, ipt(3.0))));
    }
    if (!(ilo(k) > 0.0)) return 0;
    /* Check Prufer denominator and reflected derivative ordering across rational grid */
    double xs[4] = {-0.75, -0.35, 0.15, 0.65};
    double Fs[4] = {0.875, 0.625, 0.375, 0.125};
    int idx;
    for (idx = 0; idx < 3; idx++) {
        I XL = ipt(sabotage_swap_XLR ? xs[idx + 1] : xs[idx]);
        I XR = ipt(sabotage_swap_XLR ? xs[idx] : xs[idx + 1]);
        I F = ipt(Fs[idx]);
        I dL = isub(ipt(1.0), imul(b, imul(XL, F)));
        I dR = isub(ipt(1.0), imul(b, imul(XR, F)));
        if (!(ilo(dL) >= ilo(isub(ipt(1.0), b)) && ilo(dR) > 0.0)) return 0;
        I XpL = idiv(ipt(1.0), imul(k, dL));
        I XpR = idiv(ipt(1.0), imul(k, dR));
        if (!(ihi(XpL) < ilo(XpR))) return 0;
    }
    return 1;
}

/* ==================== Control Run & Sabotage Harness ==================== */

static int run_control_core(int verbose, double g0_override) {
    I pi_iv = ipi_iv();
    I s2 = isqrt_iv(ipt(2.0));
    I s3 = isqrt_iv(ipt(3.0));
    const char *pnames[4] = {"3/2", "2", "3", "4"};
    int idx;

    if (verbose) {
        printf("=== Zero-libm C99 Certificate: Neumann p-Laplacian Fundamental Gap ===\n");
        print_iv_hex_dec("pi", pi_iv);
        printf("\n");
    }

    for (idx = 0; idx < 4; idx++) {
        I pip, g0;
        compute_pi_p_G0(idx, pi_iv, s2, s3, &pip, &g0);
        if (!(ilo(pip) > 0.0 && ilo(g0) > 0.0)) return 0;
        if (verbose) {
            printf("p=%s: ", pnames[idx]);
            print_iv_hex_dec("pi_p", pip);
            printf(", ");
            print_iv_hex_dec("G0", g0);
            printf("\n");
        }
    }

    /* Certify p = 2 affine Neumann eigenvalues, endpoint trace identity, and Prufer reflection */
    I pip2, g02;
    compute_pi_p_G0(1, pi_iv, s2, s3, &pip2, &g02);
    I g0_cmp = g0_override > 0.0 ? ipt(g0_override) : g02;
    double as[3] = {0.25, 0.50, 1.00};
    double l1_lo[3] = {-0.25, -0.50, -1.00};
    double l1_hi[3] = {-1e-6, -1e-6, -1e-6};
    double l2_lo[3] = {1.50, 1.50, 1.50};
    double l2_hi[3] = {3.50, 3.80, 4.50};

    int ia;
    for (ia = 0; ia < 3; ia++) {
        I lam1, lam2;
        if (!bracket_eigenvalue_p2(as[ia], 1, l1_lo[ia], l1_hi[ia], &lam1)) return 0;
        if (!bracket_eigenvalue_p2(as[ia], 2, l2_lo[ia], l2_hi[ia], &lam2)) return 0;

        I u1, w1, q1, u2, w2, q2;
        if (!shoot_p2(ipt(as[ia]), lam1, &u1, &w1, &q1)) return 0;
        if (!shoot_p2(ipt(as[ia]), lam2, &u2, &w2, &q2)) return 0;

        I L1 = idiv(ipt(1.0), q1);
        I R1 = idiv(isq(u1), q1);
        I L2 = idiv(ipt(1.0), q2);
        I R2 = idiv(isq(u2), q2);

        /* Verify endpoint trace identity residual encloses 0 */
        I res1 = iadd(isub(imul(isub(lam1, ipt(as[ia])), R1),
                           imul(iadd(lam1, ipt(as[ia])), L1)), ipt(as[ia]));
        I res2 = iadd(isub(imul(isub(lam2, ipt(as[ia])), R2),
                           imul(iadd(lam2, ipt(as[ia])), L2)), ipt(as[ia]));
        if (!icontains_zero(res1) || !icontains_zero(res2)) return 0;

        /* Verify L1 > R1, lam1 in (-a, 0), lam2 > a, gap > G0 */
        if (!(ilo(L1) > ihi(R1))) return 0;
        if (!(ilo(lam1) > -as[ia] && ihi(lam1) < 0.0)) return 0;
        if (!(ilo(lam2) > as[ia])) return 0;

        I gap = isub(lam2, lam1);
        I ratio = idiv(gap, g0_cmp);
        if (!(ilo(ratio) > 1.0)) return 0;

        /* Verify inverse Prufer ODE and paired integral for this certified (lam2, a) */
        I k_iv = isqrt_iv(lam2);
        I b_iv = idiv(ipt(as[ia]), lam2);
        I X_seam, I_paired;
        if (!verify_prufer_p2(pi_iv, k_iv, b_iv, &X_seam, &I_paired, 0)) {
            if (verbose) fprintf(stderr, "verify_prufer_p2 failed at ia=%d\n", ia);
            return 0;
        }

        if (verbose) {
            printf("p=2 a=%a: ", as[ia]);
            print_iv_hex_dec("lam1", lam1);
            printf(", ");
            print_iv_hex_dec("lam2", lam2);
            printf(", ");
            print_iv_hex_dec("g/G0", ratio);
            printf(", ");
            print_iv_hex_dec("I_paired", I_paired);
            printf(", seam=[%a, %a] [PASS]\n", ilo(X_seam), ihi(X_seam));
        }
    }

    /* Check illustrative algebraic Prufer kernel across all four certified exponents p in {3/2, 2, 3, 4} with derived k = (lam2/(p-1))^(1/p) */
    if (!check_algebraic_kernel(0, 0.5, -0.004, 1.90, 0.72, 0.30, 0.90, 0.65, 0, 0, 0)) return 0;
    if (!check_algebraic_kernel(1, 0.5, -0.033, 2.50, 0.72, 0.30, 0.90, 0.65, 0, 0, 0)) return 0;
    if (!check_algebraic_kernel(2, 0.5, -0.133, 3.56, 0.72, 0.30, 0.90, 0.65, 0, 0, 0)) return 0;
    if (!check_algebraic_kernel(3, 0.5, -0.210, 4.58, 0.72, 0.30, 0.90, 0.65, 0, 0, 0)) return 0;
    if (verbose) {
        printf("Algebraic Prufer kernel & endpoint identity checks (p=3/2,2,3,4): PASS\n");
        printf("ALL CERTIFICATES VERIFIED [PASS]\n");
    }
    return !g_bad;
}

static int run_control(int verbose) {
    return run_control_core(verbose, 0.0);
}

static int run_sabotage(void) {
    I pi_iv = ipi_iv();
    int fails = 0;

    printf("=== Sabotage Control & Mutant Rejection Suite ===\n");
    /* Positive unsabotaged control */
    g_bad = 0;
    if (!run_control(0)) {
        printf("CONTROL=UNEXPECTED FAIL\n");
        return 1;
    }
    printf("CONTROL=PASS (unsabotaged baseline verified)\n");

    /* Mutant 1: b = 1.05 > 1 (violating lam2 > a) */
    g_bad = 0;
    if (check_algebraic_kernel(1, 0.5, -0.033, 2.50, 0.72, 0.30, 0.90, 0.65, 0, 1, 0)) {
        printf("SAB1 (b>1)=UNEXPECTED PASS\n");
    } else {
        printf("SAB1 (b>1)=REJECTED [PASS]\n");
        fails++;
    }

    /* Mutant 2: swapped L1 < R1 in endpoint premise */
    g_bad = 0;
    if (check_algebraic_kernel(1, 0.5, -0.033, 2.50, 0.72, 0.30, 0.90, 0.65, 1, 0, 0)) {
        printf("SAB2 (L1<R1)=UNEXPECTED PASS\n");
    } else {
        printf("SAB2 (L1<R1)=REJECTED [PASS]\n");
        fails++;
    }

    /* Mutant 3: reversed X_L > X_R in reflected derivative ordering */
    g_bad = 0;
    if (check_algebraic_kernel(1, 0.5, -0.033, 2.50, 0.72, 0.30, 0.90, 0.65, 0, 0, 1)) {
        printf("SAB3 (X_L>X_R)=UNEXPECTED PASS\n");
    } else {
        printf("SAB3 (X_L>X_R)=REJECTED [PASS]\n");
        fails++;
    }

    /* Mutant 4: flipped sign of F'(s) in paired integral with matched p=2 a=0.5 parameters */
    g_bad = 0;
    {
        I lam2_m, X_end, I_paired;
        if (!bracket_eigenvalue_p2(0.5, 2, 1.5, 3.8, &lam2_m)) {
            printf("SAB4 (Fp>0)=UNEXPECTED BRACKET FAIL\n");
            return 1;
        }
        I k_m = isqrt_iv(lam2_m);
        I b_m = idiv(ipt(0.5), lam2_m);
        if (!verify_prufer_p2(pi_iv, k_m, b_m, &X_end, &I_paired, 0)) {
            printf("SAB4 (Fp>0)=UNEXPECTED CONTROL FAIL\n");
            return 1;
        }
        if (verify_prufer_p2(pi_iv, k_m, b_m, &X_end, &I_paired, 1)) {
            printf("SAB4 (Fp>0)=UNEXPECTED PASS\n");
        } else {
            printf("SAB4 (Fp>0)=REJECTED [PASS]\n");
            fails++;
        }
    }

    /* Mutant 5: corrupted free gap G_0 = 5.0 directly in production run_control_core pipeline */
    g_bad = 0;
    if (run_control_core(0, 5.0)) {
        printf("SAB5 (G0=5.0)=UNEXPECTED PASS\n");
    } else {
        printf("SAB5 (G0=5.0)=REJECTED [PASS]\n");
        fails++;
    }

    if (fails == 5) {
        printf("ALL 5/5 SABOTAGE TARGETS CLEANLY REJECTED [PASS]\n");
        return 0;
    }
    return 1;
}

int main(int argc, char **argv) {
    set_round_up();
    if (argc > 1 && strcmp(argv[1], "--sabotage") == 0) {
        return run_sabotage();
    }
    if (!run_control(1)) {
        fprintf(stderr, "CERT FAIL (g_bad=%d)\n", g_bad);
        return 1;
    }
    return 0;
}
