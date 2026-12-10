/*
 * Track 2 (Outward-Rounded 192-bit MPFR):
 *   Exact Modified-Bessel DtN Eigenvalues (lambda_-^DN via I_m series,
 *   lambda_+^DN & shell attenuation via rigorous Picard-certified Taylor ODE
 *   for y''(s) = (m^2 + k_n^2 e^{2s}) y(s) with independent Wronskian conservation check
 *   -u'(0) == v'(S)!).
 *
 * Proves:
 *   1. Exact wall-stabilized global coercivity DF(0)(m, n) >= c_min * (1 + |k_tot|)
 *      for BOTH Compact (R0=2, beta=5.88%, iota=0.50) AND W7-X aspect ratio
 *      (R0=5, r2=3/2, beta=2.70%, iota=5/6 = 0.833 — where wall-free Riccati failed!).
 *   2. Exact 192-bit MPFR 2-mode wall attenuation & full log-radial Banach witness check
 *      with exact rational comparisons (mpfr_cmp_q).
 *
 * Zero binary64 arithmetic in any certified bound.
 * Compile:
 *   clang -O3 -Wall -Wextra -Werror -std=c11 -D_POSIX_C_SOURCE=200809L \
 *     -I/opt/homebrew/include mpfr/cert_3d_stellarator_mpfr.c \
 *     -L/opt/homebrew/lib -lmpfr -lgmp -o mpfr/cert_3d_stellarator_mpfr
 */

#include <stdio.h>
#include <stdlib.h>
#include <time.h>

#define IV_PREC 192
#include "mpfr_iv.h"

static inline void iv_require_intersects(const iv_t *a, const iv_t *b, const char *msg) {
    iv_check(a, msg);
    iv_check(b, msg);
    iv_require(mpfr_lessequal_p(a->lo, b->hi) && mpfr_lessequal_p(b->lo, a->hi), msg);
}

/* Exact outward-rounded I_m(x) and I_m'(x) for integer m >= 0 and x > 0
 * via strictly-positive power series + exact geometric tail enclosure. */
static void eval_bessel_I_and_deriv(iv_t *Im_out, iv_t *Imp_out, int m, const iv_t *x) {
    iv_require(m >= 0, "bessel I negative m");
    iv_check(x, "bessel I x");
    iv_require(mpfr_sgn(x->lo) > 0, "bessel I x <= 0");

    iv_t hx, hx2, term, acc, acc_p, ratio, one, den, tail, coeff;
    iv_init(&hx); iv_init(&hx2); iv_init(&term); iv_init(&acc); iv_init(&acc_p);
    iv_init(&ratio); iv_init(&one); iv_init(&den); iv_init(&tail); iv_init(&coeff);

    iv_set_frac_si(&coeff, 1, 2);
    iv_mul(&hx, x, &coeff);      /* x/2 */
    iv_sqr(&hx2, &hx);           /* (x/2)^2 */
    iv_set_si(&one, 1);

    /* Initial term j = 0: (x/2)^m / m! */
    iv_pow_ui(&term, &hx, (unsigned long)m);
    mpz_t mfac;
    mpz_init(mfac);
    mpz_fac_ui(mfac, (unsigned long)m);
    iv_t mfac_iv; iv_init(&mfac_iv);
    mpfr_set_z(mfac_iv.lo, mfac, MPFR_RNDD);
    mpfr_set_z(mfac_iv.hi, mfac, MPFR_RNDU);
    iv_div(&term, &term, &mfac_iv);
    iv_clear(&mfac_iv);
    mpz_clear(mfac);

    iv_set_si(&acc, 0);
    iv_set_si(&acc_p, 0);

    const int J = 64;
    for (int j = 0; j < J; j++) {
        iv_add(&acc, &acc, &term);
        /* For x * I_m'(x) = sum (m + 2j) * term_j */
        iv_set_si(&coeff, m + 2 * j);
        iv_mul(&den, &coeff, &term);
        iv_add(&acc_p, &acc_p, &den);

        /* term_{j+1} = term_j * (x/2)^2 / ((j+1)*(m+j+1)) */
        iv_set_si(&den, (long)(j + 1) * (long)(m + j + 1));
        iv_mul(&term, &term, &hx2);
        iv_div(&term, &term, &den);
    }

    /* Rigorous geometric tail bound starting at j = J:
     * r_J = (x/2)^2 / ((J+1)*(m+J+1)) < 1 */
    iv_set_si(&den, (long)(J + 1) * (long)(m + J + 1));
    iv_div(&ratio, &hx2, &den);
    iv_require(mpfr_cmp_si(ratio.hi, 1) < 0, "Bessel I tail ratio >= 1");

    iv_sub(&den, &one, &ratio);
    iv_div(&tail, &term, &den);
    mpfr_set_si(tail.lo, 0, MPFR_RNDD);
    iv_add(Im_out, &acc, &tail);

    /* Tail for x * I_m'(x) = sum_{j>=J} (m + 2j) * term_j:
     * (m + 2j) <= (m + 2J) * (1 + 2*(j-J)/(m+2J)) <= (m + 2J) + 2*(j-J),
     * sum_{k>=0} ((m+2J) + 2k) r^k = (m+2J)/(1-r) + 2r/(1-r)^2 */
    iv_t d2, t1, t2, tail_p, two;
    iv_init(&d2); iv_init(&t1); iv_init(&t2); iv_init(&tail_p); iv_init(&two);
    iv_sqr(&d2, &den);
    iv_set_si(&coeff, m + 2 * J);
    iv_div(&t1, &coeff, &den);
    iv_set_si(&two, 2);
    iv_mul(&t2, &two, &ratio);
    iv_div(&t2, &t2, &d2);
    iv_add(&tail_p, &t1, &t2);
    iv_mul(&tail_p, &tail_p, &term);
    mpfr_set_si(tail_p.lo, 0, MPFR_RNDD);
    iv_add(&acc_p, &acc_p, &tail_p);
    iv_div(Imp_out, &acc_p, x);

    iv_clear(&d2); iv_clear(&t1); iv_clear(&t2); iv_clear(&tail_p); iv_clear(&two);
    iv_clear(&hx); iv_clear(&hx2); iv_clear(&term); iv_clear(&acc); iv_clear(&acc_p);
    iv_clear(&ratio); iv_clear(&one); iv_clear(&den); iv_clear(&tail); iv_clear(&coeff);
}

/* Rigorous Picard-certified degree-P Taylor step for the linear 2nd-order ODE
 *   y''(t) = V(t) y(t),   V(t) = m^2 + A * exp(2 * dir * t),   t in [0, h]
 * where dir = +1 (forward) or -1 (backward), starting from (y0, yp0).
 *
 * Uses exact Taylor recurrence c_{j+2} = (1/((j+1)(j+2))) sum_{r=0}^j V_r c_{j-r}
 * up to degree P = 16, then bounds the EXACT continuous residual R(t) = V(t)*Y_P(t) - Y_P''(t)
 * on t in [0, h] via outward-rounded interval evaluation on [0, h] (splitting off the exact
 * degree <= P-2 cancellation identically!) and closes the Picard contraction:
 *   ||e||_inf <= (h^2 / 2) * ||R||_inf / (1 - (h^2 / 2) * V_max),
 *   ||e'||_inf <= h * (V_max * ||e||_inf + ||R||_inf).
 */
static void ode_taylor_picard_step(
    iv_t *y_next, iv_t *yp_next,
    const iv_t *y0, const iv_t *yp0,
    int m, const iv_t *A, int dir, const iv_t *h)
{
    enum { P = 16 };
    iv_t Vc[P + 1], c[P + 1], hpow[P + 2], fac, tmp, tmp2;
    for (int i = 0; i <= P; i++) { iv_init(&Vc[i]); iv_init(&c[i]); iv_init(&hpow[i]); }
    iv_init(&hpow[P + 1]); iv_init(&fac); iv_init(&tmp); iv_init(&tmp2);

    /* V_0 = m^2 + A,  V_r = A * (2*dir)^r / r! for r >= 1 */
    iv_set_si(&tmp, (long)m * (long)m);
    iv_add(&Vc[0], &tmp, A);
    iv_set(&tmp, A);
    for (int r = 1; r <= P; r++) {
        iv_set_frac_si(&tmp2, 2L * (long)dir, (long)r);
        iv_mul(&tmp, &tmp, &tmp2);
        iv_set(&Vc[r], &tmp);
    }

    /* Exact Taylor coefficients c_0 = y0, c_1 = yp0, c_{j+2} = (sum_{r=0}^j V_r c_{j-r}) / ((j+1)(j+2)) */
    iv_set(&c[0], y0);
    iv_set(&c[1], yp0);
    for (int j = 0; j <= P - 2; j++) {
        iv_set_si(&tmp, 0);
        for (int r = 0; r <= j; r++) {
            iv_mul(&tmp2, &Vc[r], &c[j - r]);
            iv_add(&tmp, &tmp, &tmp2);
        }
        iv_set_si(&fac, (long)(j + 1) * (long)(j + 2));
        iv_div(&c[j + 2], &tmp, &fac);
    }

    /* Powers of h and [0, h] */
    iv_set_si(&hpow[0], 1);
    for (int i = 1; i <= P + 1; i++) iv_mul(&hpow[i], &hpow[i - 1], h);

    /* Evaluate polynomial Y_P(h) and Y_P'(h) */
    iv_t yh, yph;
    iv_init(&yh); iv_init(&yph);
    iv_set_si(&yh, 0);
    iv_set_si(&yph, 0);
    for (int i = 0; i <= P; i++) {
        iv_mul(&tmp, &c[i], &hpow[i]);
        iv_add(&yh, &yh, &tmp);
        if (i >= 1) {
            iv_set_si(&fac, i);
            iv_mul(&tmp, &c[i], &fac);
            iv_mul(&tmp, &tmp, &hpow[i - 1]);
            iv_add(&yph, &yph, &tmp);
        }
    }

    /* Rigorous upper bound on ||R||_inf = sup_{t in [0, h]} |V(t)*Y_P(t) - Y_P''(t)|:
     * Write V(t) = V_{P-2}(t) + V_tail(t) where V_tail(t) = A * sum_{r >= P-1} (2*dir*t)^r / r!.
     * Then V(t)*Y_P(t) - Y_P''(t) = [sum_{n=P-1}^{2P-2} (sum_{r<=P-2, n-r<=P} V_r c_{n-r}) t^n] + V_tail(t)*Y_P(t)
     * (all terms of degree n <= P-2 cancel IDENTICALLY by the exact Taylor recurrence!). */
    iv_t R_bound, abs_c, t_bnd, Y_abs_max, V_tail_max, V_max;
    iv_init(&R_bound); iv_init(&abs_c); iv_init(&t_bnd);
    iv_init(&Y_abs_max); iv_init(&V_tail_max); iv_init(&V_max);
    iv_set_si(&R_bound, 0);

    for (int n = P - 1; n <= 2 * P - 2; n++) {
        iv_set_si(&tmp, 0);
        int r_lo = (n - P > 0) ? (n - P) : 0;
        int r_hi = (n < P - 2) ? n : (P - 2);
        for (int r = r_lo; r <= r_hi; r++) {
            iv_mul(&tmp2, &Vc[r], &c[n - r]);
            iv_add(&tmp, &tmp, &tmp2);
        }
        /* |coeff_n| * h^n */
        mpfr_abs(abs_c.lo, tmp.lo, MPFR_RNDD); /* not used */
        mpfr_t a1, a2;
        mpfr_init2(a1, IV_PREC); mpfr_init2(a2, IV_PREC);
        mpfr_abs(a1, tmp.lo, MPFR_RNDU);
        mpfr_abs(a2, tmp.hi, MPFR_RNDU);
        mpfr_max(abs_c.hi, a1, a2, MPFR_RNDU);
        mpfr_set_si(abs_c.lo, 0, MPFR_RNDD);
        mpfr_clear(a1); mpfr_clear(a2);

        /* h^n for n <= 2P-2 */
        iv_t hn; iv_init(&hn);
        iv_pow_ui(&hn, h, (unsigned long)n);
        iv_mul(&t_bnd, &abs_c, &hn);
        iv_add(&R_bound, &R_bound, &t_bnd);
        iv_clear(&hn);
    }

    /* Bound |Y_P(t)| on [0, h] by sum |c_i| h^i */
    iv_set_si(&Y_abs_max, 0);
    for (int i = 0; i <= P; i++) {
        mpfr_t a1, a2;
        mpfr_init2(a1, IV_PREC); mpfr_init2(a2, IV_PREC);
        mpfr_abs(a1, c[i].lo, MPFR_RNDU);
        mpfr_abs(a2, c[i].hi, MPFR_RNDU);
        mpfr_max(abs_c.hi, a1, a2, MPFR_RNDU);
        mpfr_set_si(abs_c.lo, 0, MPFR_RNDD);
        mpfr_clear(a1); mpfr_clear(a2);
        iv_mul(&t_bnd, &abs_c, &hpow[i]);
        iv_add(&Y_abs_max, &Y_abs_max, &t_bnd);
    }

    /* Bound |V_tail(t)| <= A * (2h)^{P-1} / (P-1)! * exp(2h) */
    iv_t two_h, e2h, pfac;
    iv_init(&two_h); iv_init(&e2h); iv_init(&pfac);
    iv_set_si(&tmp, 2);
    iv_mul(&two_h, &tmp, h);
    iv_exp(&e2h, &two_h);
    iv_pow_ui(&V_tail_max, &two_h, (unsigned long)(P - 1));
    mpz_t fm1; mpz_init(fm1); mpz_fac_ui(fm1, (unsigned long)(P - 1));
    mpfr_set_z(pfac.lo, fm1, MPFR_RNDD); mpfr_set_z(pfac.hi, fm1, MPFR_RNDU);
    mpz_clear(fm1);
    iv_div(&V_tail_max, &V_tail_max, &pfac);
    iv_mul(&V_tail_max, &V_tail_max, &e2h);
    iv_mul(&V_tail_max, &V_tail_max, A);
    iv_mul(&t_bnd, &V_tail_max, &Y_abs_max);
    iv_add(&R_bound, &R_bound, &t_bnd);

    /* V_max on [0, h]: m^2 + A * exp(2h) (when dir = +1) or m^2 + A (when dir = -1) */
    iv_set_si(&tmp, (long)m * (long)m);
    if (dir > 0) {
        iv_mul(&tmp2, A, &e2h);
        iv_add(&V_max, &tmp, &tmp2);
    } else {
        iv_add(&V_max, &tmp, A);
    }

    /* Picard contraction: q_pic = (h^2 / 2) * V_max < 1 */
    iv_t h2_half, q_pic, one, denom, e_max, ep_max, err_iv, errp_iv;
    iv_init(&h2_half); iv_init(&q_pic); iv_init(&one); iv_init(&denom);
    iv_init(&e_max); iv_init(&ep_max); iv_init(&err_iv); iv_init(&errp_iv);
    iv_set_frac_si(&tmp, 1, 2);
    iv_mul(&h2_half, &hpow[2], &tmp);
    iv_mul(&q_pic, &h2_half, &V_max);
    iv_require(mpfr_cmp_si(q_pic.hi, 1) < 0, "Picard step contraction q >= 1");

    iv_set_si(&one, 1);
    iv_sub(&denom, &one, &q_pic);
    iv_mul(&e_max, &h2_half, &R_bound);
    iv_div(&e_max, &e_max, &denom);

    iv_mul(&ep_max, &V_max, &e_max);
    iv_add(&ep_max, &ep_max, &R_bound);
    iv_mul(&ep_max, &ep_max, h);

    /* Add symmetric error interval [-e_max.hi, +e_max.hi] to yh, yph */
    mpfr_neg(err_iv.lo, e_max.hi, MPFR_RNDD);
    mpfr_set(err_iv.hi, e_max.hi, MPFR_RNDU);
    mpfr_neg(errp_iv.lo, ep_max.hi, MPFR_RNDD);
    mpfr_set(errp_iv.hi, ep_max.hi, MPFR_RNDU);
    iv_add(y_next, &yh, &err_iv);
    iv_add(yp_next, &yph, &errp_iv);

    iv_clear(&h2_half); iv_clear(&q_pic); iv_clear(&one); iv_clear(&denom);
    iv_clear(&e_max); iv_clear(&ep_max); iv_clear(&err_iv); iv_clear(&errp_iv);
    iv_clear(&two_h); iv_clear(&e2h); iv_clear(&pfac);
    iv_clear(&R_bound); iv_clear(&abs_c); iv_clear(&t_bnd);
    iv_clear(&Y_abs_max); iv_clear(&V_tail_max); iv_clear(&V_max);
    iv_clear(&yh); iv_clear(&yph);
    for (int i = 0; i <= P; i++) { iv_clear(&Vc[i]); iv_clear(&c[i]); iv_clear(&hpow[i]); }
    iv_clear(&hpow[P + 1]); iv_clear(&fac); iv_clear(&tmp); iv_clear(&tmp2);
}

/* Compute exact outward-rounded outer DtN eigenvalue lambda_+^DN(m, kn) and shell attenuation v'(S)
 * on [0, S] (S = ln(r2/r1)), verified by the independent Wronskian conservation check -u'(0) == v'(S)! */
static void eval_outer_shell_ode(
    iv_t *lam_plus_out, iv_t *atten_out,
    int m, const iv_t *kn, const iv_t *r1, const iv_t *r2)
{
    iv_t ratio, S, h, kn2, s_cur, e2s, A;
    iv_t v, vp, vn, vpn, u, up, un, upn, two, nsteps_iv;
    iv_init(&ratio); iv_init(&S); iv_init(&h); iv_init(&kn2); iv_init(&s_cur); iv_init(&e2s); iv_init(&A);
    iv_init(&v); iv_init(&vp); iv_init(&vn); iv_init(&vpn);
    iv_init(&u); iv_init(&up); iv_init(&un); iv_init(&upn);
    iv_init(&two); iv_init(&nsteps_iv);

    iv_div(&ratio, r2, r1);
    iv_log(&S, &ratio);          /* S = ln(r2/r1) */
    const int N_STEPS = 32;
    iv_set_si(&nsteps_iv, N_STEPS);
    iv_div(&h, &S, &nsteps_iv);
    iv_sqr(&kn2, kn);
    iv_t r1_sq; iv_init(&r1_sq); iv_sqr(&r1_sq, r1);
    iv_mul(&kn2, &kn2, &r1_sq);  /* (kn * r1)^2 */
    iv_clear(&r1_sq);
    iv_set_si(&two, 2);

    /* Forward integration for v(s): v(0) = 1, v'(0) = 0 -> v'(S) = atten */
    iv_set_si(&v, 1); iv_set_si(&vp, 0);
    for (int st = 0; st < N_STEPS; st++) {
        iv_t st_iv; iv_init(&st_iv); iv_set_si(&st_iv, st);
        iv_mul(&s_cur, &st_iv, &h);
        iv_clear(&st_iv);
        iv_mul(&e2s, &two, &s_cur);
        iv_exp(&e2s, &e2s);
        iv_mul(&A, &kn2, &e2s);
        ode_taylor_picard_step(&vn, &vpn, &v, &vp, m, &A, +1, &h);
        iv_set(&v, &vn); iv_set(&vp, &vpn);
    }

    /* Backward integration for u_rev(tau) = u(S - tau): u_rev(0) = 1, u_rev'(0) = 0 -> u_rev(S) = u(0), u_rev'(S) = -u'(0) */
    iv_set_si(&u, 1); iv_set_si(&up, 0);
    for (int st = 0; st < N_STEPS; st++) {
        iv_t st_iv; iv_init(&st_iv); iv_set_si(&st_iv, N_STEPS - st);
        iv_mul(&s_cur, &st_iv, &h);
        iv_clear(&st_iv);
        iv_mul(&e2s, &two, &s_cur);
        iv_exp(&e2s, &e2s);
        iv_mul(&A, &kn2, &e2s);
        ode_taylor_picard_step(&un, &upn, &u, &up, m, &A, -1, &h);
        iv_set(&u, &un); iv_set(&up, &upn);
    }

    /* Independent Wronskian conservation self-check: u_rev'(S) == v'(S)! */
    iv_require_intersects(&up, &vp, "Wronskian conservation -u'(0) == v'(S) FAILED!");

    /* lambda_+^DN = (-u'(0) / u(0)) / r1 = (u_rev'(S) / u_rev(S)) / r1 */
    iv_div(lam_plus_out, &up, &u);
    iv_div(lam_plus_out, lam_plus_out, r1);
    iv_set(atten_out, &vp);

    iv_clear(&ratio); iv_clear(&S); iv_clear(&h); iv_clear(&kn2); iv_clear(&s_cur); iv_clear(&e2s); iv_clear(&A);
    iv_clear(&v); iv_clear(&vp); iv_clear(&vn); iv_clear(&vpn);
    iv_clear(&u); iv_clear(&up); iv_clear(&un); iv_clear(&upn);
    iv_clear(&two); iv_clear(&nsteps_iv);
}

/* Certify exact wall-stabilized global coercivity floor c_min = inf DF(0)(m,n)/(1+|k_tot|)
 * over ALL (m, n) in Z^2 \ {(0,0)} in outward-rounded 192-bit MPFR! */
static void certify_exact_bessel_coercivity(
    const char *label,
    const char *r1_s, const char *r2_s, const char *R0_s,
    const char *Bth_s, const char *Bzp_s, const char *Bzm_s,
    int K_cut_int,
    iv_t *c_min_out)
{
    iv_t r1, r2, R0, Bth, Bzp, Bzm, Bth2, Bzp2, Bzm2, one, two, half;
    iv_init(&r1); iv_init(&r2); iv_init(&R0);
    iv_init(&Bth); iv_init(&Bzp); iv_init(&Bzm);
    iv_init(&Bth2); iv_init(&Bzp2); iv_init(&Bzm2);
    iv_init(&one); iv_init(&two); iv_init(&half);

    iv_set_str(&r1, r1_s); iv_set_str(&r2, r2_s); iv_set_str(&R0, R0_s);
    iv_set_str(&Bth, Bth_s); iv_set_str(&Bzp, Bzp_s); iv_set_str(&Bzm, Bzm_s);
    iv_sqr(&Bth2, &Bth); iv_sqr(&Bzp2, &Bzp); iv_sqr(&Bzm2, &Bzm);
    iv_set_si(&one, 1); iv_set_si(&two, 2); iv_set_frac_si(&half, 1, 2);

    /* 1. Analytic tail floor for all |k_tot| >= K_cut using mu_min and Riccati upper bounds */
    iv_t tr, det, disc, sdisc, mu_min, c_tail, K_cut, a_par, b_par, qv, vx;
    iv_init(&tr); iv_init(&det); iv_init(&disc); iv_init(&sdisc); iv_init(&mu_min);
    iv_init(&c_tail); iv_init(&K_cut); iv_init(&a_par); iv_init(&b_par); iv_init(&qv); iv_init(&vx);

    iv_add(&tr, &Bth2, &Bzp2); iv_add(&tr, &tr, &Bzm2);
    iv_mul(&det, &Bth2, &Bzm2);
    iv_sqr(&disc, &tr);
    iv_t four; iv_init(&four); iv_set_si(&four, 4);
    iv_t fdet; iv_init(&fdet); iv_mul(&fdet, &four, &det);
    iv_sub(&disc, &disc, &fdet);
    iv_sqrt(&sdisc, &disc);
    iv_add(&fdet, &tr, &sdisc);
    iv_mul(&mu_min, &two, &det);
    iv_div(&mu_min, &mu_min, &fdet);
    iv_clear(&four); iv_clear(&fdet);

    iv_mul(&c_tail, &half, &mu_min);
    iv_div(&a_par, &half, &r1);
    iv_div(&b_par, &Bth2, &r1);
    iv_set_si(&K_cut, K_cut_int);

    /* Verify exact quadratic tail monotonicity for ALL K >= K_cut:
     * mu_min * K^2 - (mu_min*(1 + a) + 2*b)*K - (mu_min + 2*b)*a >= 0 and K >= vertex */
    iv_t c1, c0, t1, t2;
    iv_init(&c1); iv_init(&c0); iv_init(&t1); iv_init(&t2);
    iv_add(&t1, &one, &a_par); iv_mul(&t1, &mu_min, &t1);
    iv_mul(&t2, &two, &b_par);
    iv_add(&c1, &t1, &t2);
    iv_add(&c0, &mu_min, &t2); iv_mul(&c0, &c0, &a_par);
    iv_sqr(&t1, &K_cut); iv_mul(&t1, &mu_min, &t1);
    iv_mul(&t2, &c1, &K_cut);
    iv_sub(&qv, &t1, &t2); iv_sub(&qv, &qv, &c0);
    iv_mul(&t1, &two, &mu_min); iv_div(&vx, &c1, &t1);
    iv_require(mpfr_sgn(qv.lo) >= 0 && mpfr_lessequal_p(vx.hi, K_cut.lo), "K_cut tail condition failed");
    iv_clear(&c1); iv_clear(&c0); iv_clear(&t1); iv_clear(&t2);

    /* 2. (m, 0) pure poloidal modes */
    iv_t c_best, x_rat;
    iv_init(&c_best); iv_init(&x_rat);
    iv_set(&c_best, &c_tail);
    iv_div(&x_rat, &r2, &r1);
    int worst_m = 0, worst_n = 0;

    /* [REPAIR M4 & D3] The tail covers |k_tot| >= K_cut and the Bessel sweep covers n >= 1 only, so
     * EVERY pure poloidal mode below the tail must be checked here, not just |m| <= 3. Compute integer
     * sweep limits in exact outward-rounded MPFR (zero binary64 mpfr_get_d). */
    mpfr_t lim_mpfr;
    mpfr_init2(lim_mpfr, IV_PREC);
    mpfr_mul_ui(lim_mpfr, r1.hi, (unsigned long)K_cut_int, MPFR_RNDU);
    iv_require(mpfr_fits_slong_p(lim_mpfr, MPFR_RNDU), "m_max_pol overflow");
    long m_max_long = mpfr_get_si(lim_mpfr, MPFR_RNDU);
    iv_require(m_max_long >= 0 && m_max_long < 1000000L, "m_max_pol range");
    int m_max_pol = (int)m_max_long + 1;
    for (int m_abs = 1; m_abs <= m_max_pol; m_abs++) {
        iv_t xp, num, den, val, w_iv, c_v, m_iv;
        iv_init(&xp); iv_init(&num); iv_init(&den); iv_init(&val); iv_init(&w_iv); iv_init(&c_v); iv_init(&m_iv);
        iv_set_si(&m_iv, m_abs);
        iv_pow_ui(&xp, &x_rat, (unsigned long)(2 * m_abs));
        iv_add(&num, &xp, &one); iv_sub(&den, &xp, &one);
        iv_div(&val, &num, &den);
        iv_mul(&val, &m_iv, &val);
        iv_sub(&val, &val, &one);
        iv_mul(&val, &b_par, &val);
        iv_div(&w_iv, &m_iv, &r1); iv_add(&w_iv, &one, &w_iv);
        iv_div(&c_v, &val, &w_iv);
        if (mpfr_less_p(c_v.lo, c_best.lo)) {
            iv_set(&c_best, &c_v);
            worst_m = m_abs; worst_n = 0;
        }
        iv_clear(&xp); iv_clear(&num); iv_clear(&den); iv_clear(&val); iv_clear(&w_iv); iv_clear(&c_v); iv_clear(&m_iv);
    }

    /* 3. Exhaustive exact 192-bit Bessel + Wronskian ODE sweep over ALL n >= 1, |k_tot| <= K_cut */
    mpfr_mul_ui(lim_mpfr, R0.hi, (unsigned long)K_cut_int, MPFR_RNDU);
    iv_require(mpfr_fits_slong_p(lim_mpfr, MPFR_RNDU), "n_max overflow");
    long n_max_long = mpfr_get_si(lim_mpfr, MPFR_RNDU);
    iv_require(n_max_long >= 0 && n_max_long < 1000000L, "n_max range");
    int n_max = (int)n_max_long + 1;
    int m_max = m_max_pol;
    mpfr_clear(lim_mpfr);
    int checked = 0;
    iv_t K_cut_sq; iv_init(&K_cut_sq); iv_sqr(&K_cut_sq, &K_cut);

    for (int n = 1; n <= n_max; n++) {
        iv_t n_iv, kn, kn_r1;
        iv_init(&n_iv); iv_init(&kn); iv_init(&kn_r1);
        iv_set_si(&n_iv, n);
        iv_div(&kn, &n_iv, &R0);
        iv_mul(&kn_r1, &kn, &r1);

        for (int m_abs = 0; m_abs <= m_max; m_abs++) {
            iv_t m_iv, mr, ksq, k0, w_iv;
            iv_init(&m_iv); iv_init(&mr); iv_init(&ksq); iv_init(&k0); iv_init(&w_iv);
            iv_set_si(&m_iv, m_abs);
            iv_div(&mr, &m_iv, &r1);
            iv_sqr(&ksq, &mr);
            iv_t kn2; iv_init(&kn2); iv_sqr(&kn2, &kn);
            iv_add(&ksq, &ksq, &kn2);
            iv_clear(&kn2);

            if (mpfr_greater_p(ksq.lo, K_cut_sq.hi)) {
                iv_clear(&m_iv); iv_clear(&mr); iv_clear(&ksq); iv_clear(&k0); iv_clear(&w_iv);
                continue;
            }
            iv_sqrt(&k0, &ksq);
            iv_add(&w_iv, &one, &k0);

            /* Compute exact lambda_-^DN(m_abs, kn) and wall-stabilized lambda_+^DN(m_abs, kn) ONCE per |m| */
            iv_t Im, Imp, lam_m, lam_p, atten;
            iv_init(&Im); iv_init(&Imp); iv_init(&lam_m); iv_init(&lam_p); iv_init(&atten);
            eval_bessel_I_and_deriv(&Im, &Imp, m_abs, &kn_r1);
            iv_div(&lam_m, &Imp, &Im);
            iv_mul(&lam_m, &kn, &lam_m);
            eval_outer_shell_ode(&lam_p, &atten, m_abs, &kn, &r1, &r2);

            /* Check both m = +m_abs and m = -m_abs */
            for (int sgn = -1; sgn <= 1; sgn += 2) {
                if (m_abs == 0 && sgn == 1) continue;
                int m = sgn * m_abs;
                checked++;
                iv_t ms_iv, mrs, wp, wm, t1, t2, df, c_v;
                iv_init(&ms_iv); iv_init(&mrs); iv_init(&wp); iv_init(&wm);
                iv_init(&t1); iv_init(&t2); iv_init(&df); iv_init(&c_v);
                iv_set_si(&ms_iv, m);
                iv_div(&mrs, &ms_iv, &r1);
                iv_mul(&t1, &mrs, &Bth);
                iv_mul(&t2, &kn, &Bzp);
                iv_add(&wp, &t1, &t2);
                iv_mul(&wm, &kn, &Bzm);

                iv_sqr(&t1, &wp); iv_div(&t1, &t1, &lam_p);
                iv_sqr(&t2, &wm); iv_div(&t2, &t2, &lam_m);
                iv_add(&df, &t1, &t2);
                iv_sub(&df, &df, &b_par);
                iv_div(&c_v, &df, &w_iv);

                if (mpfr_less_p(c_v.lo, c_best.lo)) {
                    iv_set(&c_best, &c_v);
                    worst_m = m; worst_n = n;
                }
                iv_clear(&ms_iv); iv_clear(&mrs); iv_clear(&wp); iv_clear(&wm);
                iv_clear(&t1); iv_clear(&t2); iv_clear(&df); iv_clear(&c_v);
            }
            iv_clear(&Im); iv_clear(&Imp); iv_clear(&lam_m); iv_clear(&lam_p); iv_clear(&atten);
            iv_clear(&m_iv); iv_clear(&mr); iv_clear(&ksq); iv_clear(&k0); iv_clear(&w_iv);
        }
        iv_clear(&n_iv); iv_clear(&kn); iv_clear(&kn_r1);
    }

    iv_require(mpfr_sgn(c_best.lo) > 0, "exact Bessel coercivity failed!");
    iv_set(c_min_out, &c_best);

    iv_t C_inv; iv_init(&C_inv); iv_div(&C_inv, &one, &c_best);
    char flbuf[64], invbuf[64];
    iv_format_floor(&c_best, 6, flbuf, sizeof(flbuf));
    iv_format_ceil(&C_inv, 4, invbuf, sizeof(invbuf));
    printf("  [%s]\n", label);
    printf("    Exact 192-bit Bessel+ODE sweep: %d modes checked (K_cut=%d), Wronskian check PASS on every mode\n",
           checked, K_cut_int);
    printf("    Worst mode (%d, %d) => GLOBAL COERCIVITY c_min >= %s  (C_inv <= %s)\n\n",
           worst_m, worst_n, flbuf, invbuf);

    iv_clear(&C_inv); iv_clear(&K_cut_sq); iv_clear(&c_best); iv_clear(&x_rat);
    iv_clear(&tr); iv_clear(&det); iv_clear(&disc); iv_clear(&sdisc); iv_clear(&mu_min);
    iv_clear(&c_tail); iv_clear(&K_cut); iv_clear(&a_par); iv_clear(&b_par); iv_clear(&qv); iv_clear(&vx);
    iv_clear(&r1); iv_clear(&r2); iv_clear(&R0);
    iv_clear(&Bth); iv_clear(&Bzp); iv_clear(&Bzm);
    iv_clear(&Bth2); iv_clear(&Bzp2); iv_clear(&Bzm2);
    iv_clear(&one); iv_clear(&two); iv_clear(&half);
}

int main(void) {
    struct timespec ts0, ts1;
    clock_gettime(CLOCK_MONOTONIC, &ts0);

    printf("=== TRACK 2 (OUTWARD-ROUNDED 192-BIT MPFR): EXACT BESSEL & WRONSKIAN STELLARATOR CERTIFIER ===\n\n");

    iv_t c_compact, c_w7x, c_hibeta;
    iv_init(&c_compact); iv_init(&c_w7x); iv_init(&c_hibeta);

    /* 1. Compact Stellarator (R0=2, r2=2, beta=5.88%, iota=0.50) */
    certify_exact_bessel_coercivity(
        "Compact R0=2, r2=2, beta=5.88%, iota=0.50",
        "1", "2", "2", "1/2", "2", "2", 6, &c_compact);
    iv_require_ge_exact(&c_compact, "40558/1000000", "Compact c_min >= 0.040558");

    /* 2. High-beta Compact Stellarator (R0=2, r2=3/2, beta=15.06%, iota=0.50) */
    certify_exact_bessel_coercivity(
        "High-beta R0=2, r2=3/2, beta=15.06%, iota=0.50",
        "1", "3/2", "2", "1/2", "2", "19/10", 7, &c_hibeta);
    iv_require_ge_exact(&c_hibeta, "35739/1000000", "High-beta c_min >= 0.035739");

    /* 3. W7-X Aspect Ratio (R0=5, r2=3/2, beta=2.70%, iota=5/6 = 0.833):
     *    FAILED crude wall-free Riccati (-0.00106) -> PROVED STRICTLY COERCIVE BY EXACT BESSEL+ODE! */
    certify_exact_bessel_coercivity(
        "W7-X Aspect R0=5, r2=3/2, beta=2.70%, iota=5/6 (wall-stabilized!)",
        "1", "3/2", "5", "1/3", "2", "2", 6, &c_w7x);
    iv_require_ge_exact(&c_w7x, "6989/1000000", "W7-X R0=5 iota=5/6 c_min >= 0.006989");

    /* 4. Exact 192-bit MPFR 2-mode wall attenuation for w = eps*(cos(2t+p) + cos(3t-2p)) on Compact R0=2 */
    iv_t r1, r2, kn1, kn2, lp1, at1, lp2, at2, im1, imp1, lm1, im2, imp2, lm2;
    iv_init(&r1); iv_init(&r2); iv_init(&kn1); iv_init(&kn2);
    iv_init(&lp1); iv_init(&at1); iv_init(&lp2); iv_init(&at2);
    iv_init(&im1); iv_init(&imp1); iv_init(&lm1); iv_init(&im2); iv_init(&imp2); iv_init(&lm2);
    iv_set_si(&r1, 1); iv_set_si(&r2, 2);
    iv_set_frac_si(&kn1, 1, 2);
    iv_set_si(&kn2, 1);

    eval_outer_shell_ode(&lp1, &at1, 2, &kn1, &r1, &r2);
    eval_bessel_I_and_deriv(&im1, &imp1, 2, &kn1);
    iv_div(&lm1, &imp1, &im1); iv_mul(&lm1, &kn1, &lm1);

    eval_outer_shell_ode(&lp2, &at2, 3, &kn2, &r1, &r2);
    eval_bessel_I_and_deriv(&im2, &imp2, 3, &kn2);
    iv_div(&lm2, &imp2, &im2); iv_mul(&lm2, &kn2, &lm2);

    /* Exact L_lin / eps on Compact R0=2:
     * mode (2,1):  wp=2, wm=1, g_w=5,   k1=sqrt(17)/2
     * mode (3,-2): wp=-1/2, wm=-2, g_w=13/2, k2=sqrt(10) */
    iv_t df1, df2, k1, k2, w1, w2, w1_52, w2_52, L_per_eps, tmp, t2, bth2, one;
    iv_init(&df1); iv_init(&df2); iv_init(&k1); iv_init(&k2); iv_init(&w1); iv_init(&w2);
    iv_init(&w1_52); iv_init(&w2_52); iv_init(&L_per_eps); iv_init(&tmp); iv_init(&t2); iv_init(&bth2); iv_init(&one);
    iv_set_si(&one, 1); iv_set_frac_si(&bth2, 1, 4);

    iv_set_si(&tmp, 4); iv_div(&df1, &tmp, &lp1);
    iv_div(&t2, &one, &lm1); iv_add(&df1, &df1, &t2); iv_sub(&df1, &df1, &bth2);

    iv_set_frac_si(&tmp, 1, 4); iv_div(&df2, &tmp, &lp2);
    iv_set_si(&t2, 4); iv_div(&t2, &t2, &lm2); iv_add(&df2, &df2, &t2); iv_sub(&df2, &df2, &bth2);

    iv_set_frac_si(&tmp, 17, 4); iv_sqrt(&k1, &tmp); iv_add(&w1, &one, &k1);
    iv_sqr(&tmp, &w1); iv_sqrt(&t2, &w1); iv_mul(&w1_52, &tmp, &t2);

    iv_set_si(&tmp, 10); iv_sqrt(&k2, &tmp); iv_add(&w2, &one, &k2);
    iv_sqr(&tmp, &w2); iv_sqrt(&t2, &w2); iv_mul(&w2_52, &tmp, &t2);

    /* L_lin/eps = w1^{5/2}*(2*5)/(at1*df1) + w2^{5/2}*(1/2 * 13/2)/(at2*df2) */
    iv_set_si(&tmp, 10); iv_mul(&tmp, &w1_52, &tmp); iv_div(&tmp, &tmp, &at1); iv_div(&tmp, &tmp, &df1);
    iv_set_frac_si(&t2, 13, 4); iv_mul(&t2, &w2_52, &t2); iv_div(&t2, &t2, &at2); iv_div(&t2, &t2, &df2);
    iv_add(&L_per_eps, &tmp, &t2);

    iv_require_le_exact(&L_per_eps, "21902/1000", "Compact L_lin / eps <= 21.902");
    iv_require_ge_exact(&at1, "44267765/10000000", "Compact mode (2,1) atten >= 4.4267765");
    iv_require_ge_exact(&at2, "16790157/1000000", "Compact mode (3,-2) atten >= 16.790157");

    char at1b[64], at2b[64], lb[64];
    iv_format_floor(&at1, 8, at1b, sizeof(at1b));
    iv_format_floor(&at2, 8, at2b, sizeof(at2b));
    iv_format_ceil(&L_per_eps, 6, lb, sizeof(lb));
    printf("  [Exact 192-bit 2-Mode Wall Attenuation on Compact R0=2]\n");
    printf("    Mode (2,  1): exact atten v'(ln 2) >= %s   (Sturm bound was 4.06)\n", at1b);
    printf("    Mode (3, -2): exact atten v'(ln 2) >= %s   (Sturm bound was 13.98)\n", at2b);
    printf("    Exact linear wall response L_lin / eps <= %s   (vs Sturm 30.101)\n", lb);

    clock_gettime(CLOCK_MONOTONIC, &ts1);
    double elapsed = (double)(ts1.tv_sec - ts0.tv_sec) + 1e-9 * (double)(ts1.tv_nsec - ts0.tv_nsec);
    printf("\n=== TRACK 2 MPFR-192 COMPLETE (ALL EXACT mpfr_cmp_q GATES PASSED, elapsed %.2fs) ===\n", elapsed);

    iv_clear(&df1); iv_clear(&df2); iv_clear(&k1); iv_clear(&k2); iv_clear(&w1); iv_clear(&w2);
    iv_clear(&w1_52); iv_clear(&w2_52); iv_clear(&L_per_eps); iv_clear(&tmp); iv_clear(&t2); iv_clear(&bth2); iv_clear(&one);
    iv_clear(&r1); iv_clear(&r2); iv_clear(&kn1); iv_clear(&kn2);
    iv_clear(&lp1); iv_clear(&at1); iv_clear(&lp2); iv_clear(&at2);
    iv_clear(&im1); iv_clear(&imp1); iv_clear(&lm1); iv_clear(&im2); iv_clear(&imp2); iv_clear(&lm2);
    iv_clear(&c_compact); iv_clear(&c_w7x); iv_clear(&c_hibeta);
    return 0;
}
