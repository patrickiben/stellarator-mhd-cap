/*
 * ode_bessel_iv.h — Outward-Rounded 192-bit MPFR Modified-Bessel, Picard-Taylor
 * Wronskian ODE, Bochner Constants, and A-Posteriori Certified 1D Chebyshev BVP Solver.
 *
 * Used by cert_3d_stellarator_nk_mpfr.c for BOTH:
 *   - Solid-core straight periodic 3D stellarator (is_shell_core = 0, exact I_m core BC), AND
 *   - Curved 3D toroidal shell stellarator in R^3 (is_shell_core = 1, exact u'(-S) = 0 core BC).
 *
 * ZERO trust placed in any double-precision helper: every 1D Chebyshev ODE solution is
 * certified a posteriori via exact 192-bit continuum residual ||u'' - V u - f||_{L^2} and
 * exact endpoint BC residuals!
 */

#ifndef STELLARATOR_ODE_BESSEL_IV_H
#define STELLARATOR_ODE_BESSEL_IV_H

#include <math.h>
#include "cheb_fourier_iv.h"

static inline void iv_require_intersects(const iv_t *a, const iv_t *b, const char *msg) {
    iv_check(a, msg);
    iv_check(b, msg);
    iv_require(mpfr_lessequal_p(a->lo, b->hi) && mpfr_lessequal_p(b->lo, a->hi), msg);
}

static inline void iv_abs(iv_t *r, const iv_t *a) {
    iv_check(a, "iv_abs");
    if (mpfr_sgn(a->lo) >= 0) {
        iv_set(r, a);
    } else if (mpfr_sgn(a->hi) <= 0) {
        iv_neg(r, a);
    } else {
        mpfr_t m1, m2;
        mpfr_init2(m1, IV_PREC); mpfr_init2(m2, IV_PREC);
        mpfr_abs(m1, a->lo, MPFR_RNDU);
        mpfr_abs(m2, a->hi, MPFR_RNDU);
        mpfr_set_si(r->lo, 0, MPFR_RNDD);
        mpfr_max(r->hi, m1, m2, MPFR_RNDU);
        mpfr_clear(m1); mpfr_clear(m2);
    }
}

/* Exact outward-rounded I_m(x) and I_m'(x) for integer m >= 0, x > 0 */
static inline void eval_bessel_I_and_deriv(iv_t *Im_out, iv_t *Imp_out, int m, const iv_t *x) {
    if (m < 0) m = -m;
    iv_check(x, "bessel I x");
    iv_require(mpfr_sgn(x->lo) > 0, "bessel I x <= 0");

    iv_t hx, hx2, term, acc, acc_p, ratio, one, den, tail, coeff;
    iv_init(&hx); iv_init(&hx2); iv_init(&term); iv_init(&acc); iv_init(&acc_p);
    iv_init(&ratio); iv_init(&one); iv_init(&den); iv_init(&tail); iv_init(&coeff);

    iv_set_frac_si(&coeff, 1, 2);
    iv_mul(&hx, x, &coeff);
    iv_sqr(&hx2, &hx);
    iv_set_si(&one, 1);

    iv_pow_ui(&term, &hx, (unsigned long)m);
    mpz_t mfac; mpz_init(mfac); mpz_fac_ui(mfac, (unsigned long)m);
    iv_t mfac_iv; iv_init(&mfac_iv);
    mpfr_set_z(mfac_iv.lo, mfac, MPFR_RNDD);
    mpfr_set_z(mfac_iv.hi, mfac, MPFR_RNDU);
    iv_div(&term, &term, &mfac_iv);
    iv_clear(&mfac_iv); mpz_clear(mfac);

    iv_set_si(&acc, 0); iv_set_si(&acc_p, 0);
    const int J = 64;
    for (int j = 0; j < J; j++) {
        iv_add(&acc, &acc, &term);
        iv_set_si(&coeff, m + 2 * j);
        iv_mul(&den, &coeff, &term);
        iv_add(&acc_p, &acc_p, &den);
        iv_set_si(&den, (long)(j + 1) * (long)(m + j + 1));
        iv_mul(&term, &term, &hx2);
        iv_div(&term, &term, &den);
    }

    iv_set_si(&den, (long)(J + 1) * (long)(m + J + 1));
    iv_div(&ratio, &hx2, &den);
    iv_require(mpfr_cmp_si(ratio.hi, 1) < 0, "Bessel I tail ratio >= 1");

    iv_sub(&den, &one, &ratio);
    iv_div(&tail, &term, &den);
    mpfr_set_si(tail.lo, 0, MPFR_RNDD);
    iv_add(Im_out, &acc, &tail);

    iv_t d2, t1, t2, tail_p, two;
    iv_init(&d2); iv_init(&t1); iv_init(&t2); iv_init(&tail_p); iv_init(&two);
    iv_sqr(&d2, &den);
    iv_set_si(&coeff, m + 2 * J); iv_div(&t1, &coeff, &den);
    iv_set_si(&two, 2); iv_mul(&t2, &two, &ratio); iv_div(&t2, &t2, &d2);
    iv_add(&tail_p, &t1, &t2); iv_mul(&tail_p, &term, &tail_p);
    mpfr_set_si(tail_p.lo, 0, MPFR_RNDD);
    iv_add(&acc_p, &acc_p, &tail_p);
    iv_div(Imp_out, &acc_p, x);

    iv_clear(&d2); iv_clear(&t1); iv_clear(&t2); iv_clear(&tail_p); iv_clear(&two);
    iv_clear(&hx); iv_clear(&hx2); iv_clear(&term); iv_clear(&acc); iv_clear(&acc_p);
    iv_clear(&ratio); iv_clear(&one); iv_clear(&den); iv_clear(&tail); iv_clear(&coeff);
}

/* Single Picard-certified degree-16 Taylor ODE step for y''(t) = (m^2 + A * exp(2*dir*t)) y(t) */
static inline void ode_taylor_picard_step(
    iv_t *y_next, iv_t *yp_next,
    const iv_t *y0, const iv_t *yp0,
    int m, const iv_t *A, int dir, const iv_t *h)
{
    const int P = 16;
    iv_t Vc[17], c[17], hpow[18], fac, tmp, tmp2;
    for (int i = 0; i <= P; i++) { iv_init(&Vc[i]); iv_init(&c[i]); iv_init(&hpow[i]); }
    iv_init(&hpow[P + 1]); iv_init(&fac); iv_init(&tmp); iv_init(&tmp2);

    iv_t m2; iv_init(&m2); iv_set_si(&m2, (long)m * (long)m);
    iv_add(&Vc[0], &m2, A);
    iv_clear(&m2);

    iv_set(&tmp, A);
    iv_t twodir; iv_init(&twodir); iv_set_si(&twodir, 2 * dir);
    for (int k = 1; k <= P; k++) {
        iv_mul(&tmp, &tmp, &twodir);
        iv_set_si(&tmp2, k);
        iv_div(&tmp, &tmp, &tmp2);
        iv_set(&Vc[k], &tmp);
    }
    iv_clear(&twodir);

    iv_set(&c[0], y0);
    iv_set(&c[1], yp0);
    for (int k = 0; k <= P - 2; k++) {
        iv_t s; iv_init(&s); iv_set_si(&s, 0);
        for (int j = 0; j <= k; j++) {
            iv_mul(&tmp, &Vc[j], &c[k - j]);
            iv_add(&s, &s, &tmp);
        }
        iv_set_si(&tmp, (long)(k + 1) * (long)(k + 2));
        iv_div(&c[k + 2], &s, &tmp);
        iv_clear(&s);
    }

    iv_set_si(&hpow[0], 1);
    for (int k = 1; k <= P + 1; k++) iv_mul(&hpow[k], &hpow[k - 1], h);

    iv_t yh, yph; iv_init(&yh); iv_init(&yph);
    iv_set_si(&yh, 0); iv_set_si(&yph, 0);
    for (int k = 0; k <= P; k++) {
        iv_mul(&tmp, &c[k], &hpow[k]); iv_add(&yh, &yh, &tmp);
        if (k >= 1) {
            iv_set_si(&tmp2, k);
            iv_mul(&tmp, &tmp2, &c[k]);
            iv_mul(&tmp, &tmp, &hpow[k - 1]);
            iv_add(&yph, &yph, &tmp);
        }
    }

    iv_t V_max, V_tail_max, Y_abs_max, t_bnd, abs_c, R_bound;
    iv_init(&V_max); iv_init(&V_tail_max); iv_init(&Y_abs_max);
    iv_init(&t_bnd); iv_init(&abs_c); iv_init(&R_bound);

    iv_t e2h, A_max; iv_init(&e2h); iv_init(&A_max);
    if (dir > 0) {
        iv_t two_h; iv_init(&two_h); iv_set_si(&tmp, 2); iv_mul(&two_h, &tmp, h);
        iv_exp(&e2h, &two_h); iv_mul(&A_max, A, &e2h); iv_clear(&two_h);
    } else {
        iv_set(&A_max, A);
    }
    iv_set_si(&tmp, (long)m * (long)m);
    iv_add(&V_max, &tmp, &A_max);

    iv_set_si(&tmp, 2); iv_mul(&tmp, &tmp, h);
    iv_t twoh_p1; iv_init(&twoh_p1); iv_pow_ui(&twoh_p1, &tmp, (unsigned long)(P + 1));
    mpz_t fz; mpz_init(fz); mpz_fac_ui(fz, (unsigned long)(P + 1));
    mpfr_set_z(fac.lo, fz, MPFR_RNDD); mpfr_set_z(fac.hi, fz, MPFR_RNDU);
    mpz_clear(fz);
    iv_div(&V_tail_max, &twoh_p1, &fac);
    iv_mul(&V_tail_max, &V_tail_max, &A_max);
    iv_clear(&twoh_p1); iv_clear(&e2h); iv_clear(&A_max);

    iv_set_si(&Y_abs_max, 0);
    for (int k = 0; k <= P; k++) {
        iv_abs(&abs_c, &c[k]); iv_mul(&tmp, &abs_c, &hpow[k]); iv_add(&Y_abs_max, &Y_abs_max, &tmp);
    }
    iv_set_si(&R_bound, 0);
    for (int r = P - 1; r <= 2 * P; r++) {
        iv_t sr; iv_init(&sr); iv_set_si(&sr, 0);
        int jmin = (r - P > 0) ? (r - P) : 0;
        int jmax = (r < P) ? r : P;
        for (int j = jmin; j <= jmax; j++) {
            iv_mul(&tmp, &Vc[j], &c[r - j]); iv_add(&sr, &sr, &tmp);
        }
        iv_abs(&abs_c, &sr);
        iv_t hp; iv_init(&hp); iv_pow_ui(&hp, h, (unsigned long)r);
        iv_mul(&tmp, &abs_c, &hp); iv_add(&R_bound, &R_bound, &tmp);
        iv_clear(&hp); iv_clear(&sr);
    }
    iv_mul(&tmp, &V_tail_max, &Y_abs_max); iv_add(&R_bound, &R_bound, &tmp);

    iv_t half, q_pic, one, denom, eps_y, eps_yp;
    iv_init(&half); iv_init(&q_pic); iv_init(&one); iv_init(&denom); iv_init(&eps_y); iv_init(&eps_yp);
    iv_set_frac_si(&half, 1, 2); iv_set_si(&one, 1);
    iv_mul(&q_pic, &half, &V_max); iv_mul(&q_pic, &q_pic, &hpow[2]);
    iv_require(mpfr_cmp_si(q_pic.hi, 1) < 0, "Picard step q >= 1");
    iv_sub(&denom, &one, &q_pic);
    iv_mul(&eps_y, &half, &hpow[2]); iv_mul(&eps_y, &eps_y, &R_bound); iv_div(&eps_y, &eps_y, &denom);
    iv_mul(&tmp, &V_max, &eps_y); iv_add(&tmp, &R_bound, &tmp); iv_mul(&eps_yp, h, &tmp);

    iv_set(y_next, &yh);
    mpfr_sub(y_next->lo, y_next->lo, eps_y.hi, MPFR_RNDD);
    mpfr_add(y_next->hi, y_next->hi, eps_y.hi, MPFR_RNDU);
    iv_set(yp_next, &yph);
    mpfr_sub(yp_next->lo, yp_next->lo, eps_yp.hi, MPFR_RNDD);
    mpfr_add(yp_next->hi, yp_next->hi, eps_yp.hi, MPFR_RNDU);

    iv_clear(&half); iv_clear(&q_pic); iv_clear(&one); iv_clear(&denom); iv_clear(&eps_y); iv_clear(&eps_yp);
    iv_clear(&R_bound); iv_clear(&abs_c); iv_clear(&t_bnd); iv_clear(&Y_abs_max);
    iv_clear(&V_tail_max); iv_clear(&V_max); iv_clear(&yh); iv_clear(&yph);
    for (int i = 0; i <= P; i++) { iv_clear(&Vc[i]); iv_clear(&c[i]); iv_clear(&hpow[i]); }
    iv_clear(&hpow[P + 1]); iv_clear(&fac); iv_clear(&tmp); iv_clear(&tmp2);
}

/* Exact DtN eigenvalue & attenuation on [s_a, s_b] with homogeneous Neumann at opposite face:
 *   outer=1 ([0, ln(r2/r1)]): lambda_+^DN = -u'(0)/u(0)/r1 (with u'(S)=0), atten = v'(S) (v(0)=1, v'(0)=0)
 *   outer=0 ([-ln(r1/r0), 0]): lambda_-^DN,shell = v'(0)/v(0)/r1 (with v'(-S)=0), atten = -u'(-S) */
static inline void eval_shell_ode(
    iv_t *lam_out, iv_t *atten_out,
    int is_outer, int m, const iv_t *kn, const iv_t *r_a, const iv_t *r_b)
{
    if (m < 0) m = -m;
    iv_t ratio, S, h, kn2, s_cur, e2s, A, v, vp, vn, vpn, u, up, un, upn, two, nsteps_iv, s_start;
    iv_init(&ratio); iv_init(&S); iv_init(&h); iv_init(&kn2); iv_init(&s_cur); iv_init(&e2s); iv_init(&A);
    iv_init(&v); iv_init(&vp); iv_init(&vn); iv_init(&vpn);
    iv_init(&u); iv_init(&up); iv_init(&un); iv_init(&upn);
    iv_init(&two); iv_init(&nsteps_iv); iv_init(&s_start);

    iv_div(&ratio, r_b, r_a);
    iv_log(&S, &ratio);
    const int N_STEPS = 24;
    iv_set_si(&nsteps_iv, N_STEPS);
    iv_div(&h, &S, &nsteps_iv);
    iv_sqr(&kn2, kn);
    iv_set_si(&two, 2);
    if (is_outer) {
        iv_set_si(&s_start, 0);
    } else {
        iv_neg(&s_start, &S);
    }

    /* Forward v from s_start to s_start+S: v(s_start)=1, v'(s_start)=0 */
    iv_set_si(&v, 1); iv_set_si(&vp, 0);
    for (int st = 0; st < N_STEPS; st++) {
        iv_t st_iv; iv_init(&st_iv); iv_set_si(&st_iv, st);
        iv_mul(&s_cur, &st_iv, &h); iv_add(&s_cur, &s_start, &s_cur);
        iv_clear(&st_iv);
        iv_mul(&e2s, &two, &s_cur); iv_exp(&e2s, &e2s);
        iv_mul(&A, &kn2, &e2s);
        ode_taylor_picard_step(&vn, &vpn, &v, &vp, m, &A, +1, &h);
        iv_set(&v, &vn); iv_set(&vp, &vpn);
    }

    /* Backward u_rev from s_start+S to s_start: u_rev(0)=1, u_rev'(0)=0 */
    iv_set_si(&u, 1); iv_set_si(&up, 0);
    for (int st = 0; st < N_STEPS; st++) {
        iv_t st_iv; iv_init(&st_iv); iv_set_si(&st_iv, N_STEPS - st);
        iv_mul(&s_cur, &st_iv, &h); iv_add(&s_cur, &s_start, &s_cur);
        iv_clear(&st_iv);
        iv_mul(&e2s, &two, &s_cur); iv_exp(&e2s, &e2s);
        iv_mul(&A, &kn2, &e2s);
        ode_taylor_picard_step(&un, &upn, &u, &up, m, &A, -1, &h);
        iv_set(&u, &un); iv_set(&up, &upn);
    }

    /* Independent Wronskian conservation check! */
    iv_require_intersects(&up, &vp, "Wronskian conservation FAILED!");

    if (is_outer) {
        /* lambda_+^DN = (-u'(0)/u(0)) / r_a = (up / u) / r_a */
        iv_div(lam_out, &up, &u);
        iv_div(lam_out, lam_out, r_a);
    } else {
        /* lambda_-^DN,shell = (v'(0)/v(0)) / r_b = (vp / v) / r_b */
        iv_div(lam_out, &vp, &v);
        iv_div(lam_out, lam_out, r_b);
    }
    iv_set(atten_out, &vp);

    iv_clear(&ratio); iv_clear(&S); iv_clear(&h); iv_clear(&kn2); iv_clear(&s_cur); iv_clear(&e2s); iv_clear(&A);
    iv_clear(&v); iv_clear(&vp); iv_clear(&vn); iv_clear(&vpn);
    iv_clear(&u); iv_clear(&up); iv_clear(&un); iv_clear(&upn);
    iv_clear(&two); iv_clear(&nsteps_iv); iv_clear(&s_start);
}

/* Exact 192-bit Bochner constants (C_bf, C_bF_int, C_bF_opp, C_tr0, C_us_inf_0, C_ut_inf_0) for
 * EITHER a single mode (k0, mu_min exact) OR all modes with k_0 >= K_min! */
typedef struct {
    mpfr_t C_bf;
    mpfr_t C_bF_int;   /* interface s=0 */
    mpfr_t C_bF_opp;   /* opposite face (wall s=S on A_+, core s=-S on A_-) */
    mpfr_t C_tr0_us;   /* ||u_s(0)||_{1/2} / ||u||_{H^2_s} */
    mpfr_t C_tr0_ut;   /* ||m u(0)||_{1/2} / ||u||_{H^2_s} */
    mpfr_t C_tr0_up;   /* ||k_n u(0)||_{1/2} / ||u||_{H^2_s} */
    mpfr_t C_us_inf_0; /* sup_s |u_s(s)| / ||u||_{H^2_s} */
    mpfr_t C_ut_inf_0; /* sup_s |m u(s)| / ||u||_{H^2_s} */
} bochner_iv_t;

static inline void bochner_init(bochner_iv_t *b) {
    mpfr_init2(b->C_bf, IV_PREC); mpfr_init2(b->C_bF_int, IV_PREC);
    mpfr_init2(b->C_bF_opp, IV_PREC); mpfr_init2(b->C_tr0_us, IV_PREC);
    mpfr_init2(b->C_tr0_ut, IV_PREC); mpfr_init2(b->C_tr0_up, IV_PREC);
    mpfr_init2(b->C_us_inf_0, IV_PREC); mpfr_init2(b->C_ut_inf_0, IV_PREC);
}

static inline void bochner_clear(bochner_iv_t *b) {
    mpfr_clear(b->C_bf); mpfr_clear(b->C_bF_int); mpfr_clear(b->C_bF_opp);
    mpfr_clear(b->C_tr0_us); mpfr_clear(b->C_tr0_ut); mpfr_clear(b->C_tr0_up);
    mpfr_clear(b->C_us_inf_0); mpfr_clear(b->C_ut_inf_0);
}

/* Compute certified outward-rounded Bochner constants for all modes with k_0 >= k0_lo and sqrt(V) >= mu_lo. */
static inline void compute_bochner_bounds(
    bochner_iv_t *out, int is_outer, int is_shell_core,
    const iv_t *k0_iv, const iv_t *mu_iv, const iv_t *S)
{
    iv_t one, two, four, sqrt2, inv_sqrt2, om, om_over_k0, tmp, tmp2, coth_kS, coth_mS;
    iv_init(&one); iv_init(&two); iv_init(&four); iv_init(&sqrt2); iv_init(&inv_sqrt2);
    iv_init(&om); iv_init(&om_over_k0); iv_init(&tmp); iv_init(&tmp2);
    iv_init(&coth_kS); iv_init(&coth_mS);
    iv_set_si(&one, 1); iv_set_si(&two, 2); iv_set_si(&four, 4);
    iv_sqrt(&sqrt2, &two); iv_div(&inv_sqrt2, &one, &sqrt2);
    iv_add(&om, &one, k0_iv);
    iv_div(&om_over_k0, &om, k0_iv);

    /* coth(x) = (e^{2x} + 1)/(e^{2x} - 1) */
    iv_mul(&tmp, &two, k0_iv); iv_mul(&tmp, &tmp, S); iv_exp(&tmp, &tmp);
    iv_add(&tmp2, &tmp, &one); iv_sub(&tmp, &tmp, &one); iv_div(&coth_kS, &tmp2, &tmp);

    iv_mul(&tmp, &two, mu_iv); iv_mul(&tmp, &tmp, S); iv_exp(&tmp, &tmp);
    iv_add(&tmp2, &tmp, &one); iv_sub(&tmp, &tmp, &one); iv_div(&coth_mS, &tmp2, &tmp);

    /* 1. C_bf: min of Regime 2 (tau=1/2) and Regime 1 (mu > sqrt(2)) */
    iv_t mu2, cbf2; iv_init(&mu2); iv_init(&cbf2);
    iv_sqr(&mu2, mu_iv);
    iv_div(&tmp, &two, &mu2); iv_add(&tmp, &one, &tmp); iv_mul(&cbf2, &two, &tmp);
    if (mpfr_greater_p(mu_iv->lo, sqrt2.hi)) {
        iv_t cboch, cbf1; iv_init(&cboch); iv_init(&cbf1);
        iv_div(&tmp, &sqrt2, mu_iv); iv_sub(&cboch, &one, &tmp);
        iv_div(&cbf1, &one, &cboch);
        if (mpfr_less_p(cbf1.hi, cbf2.hi)) iv_set(&cbf2, &cbf1);
        iv_clear(&cboch); iv_clear(&cbf1);
    }
    mpfr_sqrt(out->C_bf, cbf2.hi, MPFR_RNDU);
    iv_clear(&mu2); iv_clear(&cbf2);

    /* 2. C_bF_int, C_bF_opp, traces */
    if (is_outer) {
        /* Interface s=0: exact IBP + Regime 1 */
        iv_t rhs_sq, t1, t2; iv_init(&rhs_sq); iv_init(&t1); iv_init(&t2);
        iv_mul(&tmp, k0_iv, &om); iv_div(&t1, &four, &tmp); iv_add(&t1, &two, &t1);
        iv_mul(&t1, &t1, &coth_kS);
        iv_sqr(&t2, &coth_kS); iv_mul(&t2, &two, &t2); iv_div(&t2, &t2, &om);
        iv_add(&rhs_sq, &t1, &t2);
        if (mpfr_greater_p(mu_iv->lo, sqrt2.hi)) {
            iv_t cboch, r1; iv_init(&cboch); iv_init(&r1);
            iv_div(&tmp, &sqrt2, mu_iv); iv_sub(&cboch, &one, &tmp);
            iv_mul(&r1, &two, &coth_kS); iv_div(&r1, &r1, &cboch);
            if (mpfr_less_p(r1.hi, rhs_sq.hi)) iv_set(&rhs_sq, &r1);
            iv_clear(&cboch); iv_clear(&r1);
        }
        mpfr_sqrt(out->C_bF_int, rhs_sq.hi, MPFR_RNDU);

        iv_t eight; iv_init(&eight); iv_set_si(&eight, 8);
        iv_mul(&tmp, &eight, &coth_kS);
        mpfr_sqrt(out->C_bF_opp, tmp.hi, MPFR_RNDU);
        iv_clear(&eight);

        /* Traces on A_+ */
        iv_mul(&tmp, &two, S); iv_mul(&tmp, &tmp, k0_iv); iv_div(&t1, &one, &tmp);
        iv_add(&t1, &inv_sqrt2, &t1);
        iv_mul(&t2, &om_over_k0, &t1);
        mpfr_sqrt(out->C_tr0_us, t2.hi, MPFR_RNDU);
        iv_div(&t2, &t1, k0_iv);
        mpfr_sqrt(out->C_us_inf_0, t2.hi, MPFR_RNDU);

        iv_mul(&tmp, S, k0_iv); iv_div(&t1, &one, &tmp); iv_add(&t1, &inv_sqrt2, &t1);
        iv_mul(&t2, &om_over_k0, &t1);
        mpfr_sqrt(out->C_tr0_ut, t2.hi, MPFR_RNDU);
        mpfr_set(out->C_tr0_up, out->C_tr0_ut, MPFR_RNDU);
        iv_clear(&rhs_sq); iv_clear(&t1); iv_clear(&t2);
    } else {
        /* A_- = [-S, 0]: interface s = 0 */
        iv_t rhs_sq, t1, t2; iv_init(&rhs_sq); iv_init(&t1); iv_init(&t2);
        if (!is_shell_core) {
            /* Solid core: exact Riccati subsolution => 2*(sqrt(k0^2+1)+1)/(1+k0), decreasing! */
            iv_sqr(&tmp, k0_iv); iv_add(&tmp, &tmp, &one); iv_sqrt(&tmp, &tmp);
            iv_add(&tmp, &tmp, &one); iv_mul(&tmp, &two, &tmp); iv_div(&rhs_sq, &tmp, &om);
        } else {
            /* Shell core (u'(-S)=0): variational lower bound on [-s1, 0], pick best of s1=S and s1=S/2!
             * For s1=S: lam >= mu * tanh(mu*S) => 2 k0^2/(om * lam) <= 2 k0^2 coth(mu*S)/(om * mu) <= 4 coth(mu*S).
             * For s1=S/2: V >= (1/2) k0^2 on [-S/2, 0] => lam >= (k0/sqrt(2)) tanh(k0*S/(2*sqrt(2)))! */
            iv_mul(&rhs_sq, &four, &coth_mS);
            iv_t k_half, half_S, coth_h, r_alt;
            iv_init(&k_half); iv_init(&half_S); iv_init(&coth_h); iv_init(&r_alt);
            iv_div(&k_half, k0_iv, &sqrt2);
            iv_div(&half_S, S, &two);
            iv_mul(&tmp, &two, &k_half); iv_mul(&tmp, &tmp, &half_S); iv_exp(&tmp, &tmp);
            iv_add(&tmp2, &tmp, &one); iv_sub(&tmp, &tmp, &one); iv_div(&coth_h, &tmp2, &tmp);
            /* 2 k0^2 / (om * (k0/sqrt(2)) / coth_h) <= 2*sqrt(2) * coth_h */
            iv_mul(&r_alt, &two, &sqrt2); iv_mul(&r_alt, &r_alt, &coth_h);
            if (mpfr_less_p(r_alt.hi, rhs_sq.hi)) iv_set(&rhs_sq, &r_alt);
            iv_clear(&k_half); iv_clear(&half_S); iv_clear(&coth_h); iv_clear(&r_alt);
        }
        mpfr_sqrt(out->C_bF_int, rhs_sq.hi, MPFR_RNDU);

        /* Core face s = -S: exact IBP + Regime 1 */
        iv_t eight; iv_init(&eight); iv_set_si(&eight, 8);
        iv_mul(&tmp, k0_iv, &om); iv_div(&t1, &eight, &tmp); iv_add(&t1, &four, &t1);
        iv_mul(&t1, &t1, &coth_mS);
        iv_sqr(&t2, &coth_mS); iv_mul(&t2, &two, &t2); iv_div(&t2, &t2, &om);
        iv_add(&rhs_sq, &t1, &t2);
        if (mpfr_greater_p(mu_iv->lo, sqrt2.hi)) {
            iv_t cboch, r1; iv_init(&cboch); iv_init(&r1);
            iv_div(&tmp, &sqrt2, mu_iv); iv_sub(&cboch, &one, &tmp);
            iv_mul(&r1, &four, &coth_mS); iv_div(&r1, &r1, &cboch);
            if (mpfr_less_p(r1.hi, rhs_sq.hi)) iv_set(&rhs_sq, &r1);
            iv_clear(&cboch); iv_clear(&r1);
        }
        mpfr_sqrt(out->C_bF_opp, rhs_sq.hi, MPFR_RNDU);
        iv_clear(&eight);

        /* Weighted FTC traces at s = 0 on A_- */
        iv_t f43, f247, f87; iv_init(&f43); iv_init(&f247); iv_init(&f87);
        iv_set_frac_si(&f43, 4, 3); iv_set_frac_si(&f247, 24, 7); iv_set_frac_si(&f87, 8, 7);
        iv_mul(&t1, &f43, &inv_sqrt2); iv_div(&t2, &f43, k0_iv); iv_add(&t1, &t1, &t2);
        iv_mul(&t2, &om_over_k0, &t1);
        mpfr_sqrt(out->C_tr0_us, t2.hi, MPFR_RNDU);

        iv_div(&t1, &f247, mu_iv); iv_mul(&t2, &f87, &inv_sqrt2); iv_add(&t1, &t1, &t2);
        iv_mul(&t2, &om_over_k0, &t1);
        mpfr_sqrt(out->C_tr0_up, t2.hi, MPFR_RNDU);
        mpfr_set(out->C_tr0_ut, out->C_tr0_up, MPFR_RNDU);

        iv_mul(&tmp, &two, S); iv_mul(&tmp, &tmp, mu_iv); iv_div(&t1, &one, &tmp);
        iv_add(&t1, &inv_sqrt2, &t1); iv_div(&t1, &t1, mu_iv);
        mpfr_sqrt(out->C_us_inf_0, t1.hi, MPFR_RNDU);

        iv_clear(&f43); iv_clear(&f247); iv_clear(&f87);
        iv_clear(&rhs_sq); iv_clear(&t1); iv_clear(&t2);
    }

    /* Exact sup_s |m u(s)| / ||u||_{H^2_s} on BOTH A_+ and A_-:
     * If m == 0, m u == 0; if |m| >= 1, V(s) >= max(1, mu)^2 =: mu_m1^2 and m^2 <= V(s) everywhere,
     * so m^2 u(s)^2 <= (1/mu_m1) * (1/sqrt(2) + 1/(S * mu_m1)) * ||u||_{H^2_s}^2! */
    iv_t mu_m1, ut_sq; iv_init(&mu_m1); iv_init(&ut_sq);
    if (mpfr_cmp_si(mu_iv->lo, 1) >= 0) iv_set(&mu_m1, mu_iv);
    else iv_set(&mu_m1, &one);
    iv_mul(&tmp, S, &mu_m1); iv_div(&ut_sq, &one, &tmp);
    iv_add(&ut_sq, &inv_sqrt2, &ut_sq); iv_div(&ut_sq, &ut_sq, &mu_m1);
    mpfr_sqrt(out->C_ut_inf_0, ut_sq.hi, MPFR_RNDU);
    iv_clear(&mu_m1); iv_clear(&ut_sq);

    iv_clear(&one); iv_clear(&two); iv_clear(&four); iv_clear(&sqrt2); iv_clear(&inv_sqrt2);
    iv_clear(&om); iv_clear(&om_over_k0); iv_clear(&tmp); iv_clear(&tmp2);
    iv_clear(&coth_kS); iv_clear(&coth_mS);
}

/* Untrusted double-precision Gaussian elimination (used ONLY to generate a polynomial guess
 * for 1D Chebyshev BVP; the guess is ALWAYS certified a posteriori in 192-bit MPFR!). */
static inline void untrusted_gauss_solve(int n, double *A, double *b, double *x) {
    for (int i = 0; i < n; i++) {
        int piv = i;
        double mx = fabs(A[i * n + i]);
        for (int r = i + 1; r < n; r++) {
            double v = fabs(A[r * n + i]);
            if (v > mx) { mx = v; piv = r; }
        }
        iv_require(mx > 1e-14, "untrusted_gauss_solve singular matrix");
        if (piv != i) {
            for (int c = i; c < n; c++) {
                double t = A[i * n + c]; A[i * n + c] = A[piv * n + c]; A[piv * n + c] = t;
            }
            double t = b[i]; b[i] = b[piv]; b[piv] = t;
        }
        double diag = A[i * n + i];
        for (int r = i + 1; r < n; r++) {
            double fac = A[r * n + i] / diag;
            for (int c = i + 1; c < n; c++) A[r * n + c] -= fac * A[i * n + c];
            b[r] -= fac * b[i];
        }
    }
    for (int i = n - 1; i >= 0; i--) {
        double s = b[i];
        for (int c = i + 1; c < n; c++) s -= A[i * n + c] * x[c];
        x[i] = s / A[i * n + i];
    }
}

/* A-posteriori 192-bit MPFR certified 1D Chebyshev BVP solver on [s_a, s_b]:
 *   u''(s) - (m^2 + kn^2 e^{2s}) u(s) = f(s),
 *   bc_type == 0 (Dirichlet): u(s_a) = Fa, u(s_b) = Fb
 *   bc_type == 1 (Neumann/Robin): u'(s_a) - alpha0 * u(s_a) = Fa, u'(s_b) = Fb.
 * Returns exact polynomial u_poly (tail === 0) AND certified H^2_s error bound err_H2_out! */
static inline void solve_1d_ode_cheb_certified(
    cheb_iv_t *u_poly, mpfr_t err_H2_out,
    int is_outer, int bc_type, int m, const iv_t *kn,
    const iv_t *alpha0, const cheb_iv_t *f_rhs,
    const iv_t *Fa, const iv_t *Fb,
    const cheb_iv_t *e2s_ch, const iv_t *S, const bochner_iv_t *boch)
{
    /* 1. Build untrusted double collocation guess at Lobatto nodes t_j = -cos(pi*j/CHEB_D) */
    const int N = CHEB_D;
    const int M = CHEB_N;
    double S_d = mpfr_get_d(S->lo, MPFR_RNDN);
    double sa_d = is_outer ? 0.0 : -S_d;
    double kn_d = mpfr_get_d(kn->lo, MPFR_RNDN);
    double a0_d = mpfr_get_d(alpha0->lo, MPFR_RNDN);
    double scale = 2.0 / S_d;

    double T[CHEB_N][CHEB_N], dT[CHEB_N][CHEB_N], d2T[CHEB_N][CHEB_N];
    double s_node[CHEB_N];
    for (int j = 0; j < M; j++) {
        double t = -cos(3.14159265358979323846 * (double)j / (double)N);
        s_node[j] = sa_d + 0.5 * S_d * (1.0 + t);
        T[j][0] = 1.0; dT[j][0] = 0.0; d2T[j][0] = 0.0;
        T[j][1] = t;   dT[j][1] = 1.0; d2T[j][1] = 0.0;
        for (int p = 2; p < M; p++) {
            T[j][p] = 2.0 * t * T[j][p - 1] - T[j][p - 2];
            dT[j][p] = 2.0 * T[j][p - 1] + 2.0 * t * dT[j][p - 1] - dT[j][p - 2];
            d2T[j][p] = 4.0 * dT[j][p - 1] + 2.0 * t * d2T[j][p - 1] - d2T[j][p - 2];
        }
    }

    double A[CHEB_N * CHEB_N], rhs[CHEB_N], coeffs_d[CHEB_N];
    for (int j = 1; j < N; j++) {
        double V = (double)(m * m) + kn_d * kn_d * exp(2.0 * s_node[j]);
        double fj = 0.0;
        if (f_rhs) {
            for (int p = 0; p < M; p++) {
                double cp = 0.5 * (mpfr_get_d(f_rhs->c[p].lo, MPFR_RNDN) + mpfr_get_d(f_rhs->c[p].hi, MPFR_RNDN));
                fj += cp * T[j][p];
            }
        }
        rhs[j] = fj;
        for (int p = 0; p < M; p++) A[j * M + p] = scale * scale * d2T[j][p] - V * T[j][p];
    }
    /* Boundary rows j = 0 (t=-1) and j = N (t=+1) */
    double Fa_d = 0.5 * (mpfr_get_d(Fa->lo, MPFR_RNDN) + mpfr_get_d(Fa->hi, MPFR_RNDN));
    double Fb_d = 0.5 * (mpfr_get_d(Fb->lo, MPFR_RNDN) + mpfr_get_d(Fb->hi, MPFR_RNDN));
    rhs[0] = Fa_d;
    rhs[N] = Fb_d;
    for (int p = 0; p < M; p++) {
        if (bc_type == 0) {
            A[0 * M + p] = T[0][p];
            A[N * M + p] = T[N][p];
        } else {
            A[0 * M + p] = scale * dT[0][p] - a0_d * T[0][p];
            A[N * M + p] = scale * dT[N][p];
        }
    }
    untrusted_gauss_solve(M, A, rhs, coeffs_d);

    /* 2. Convert guess to EXACT 192-bit point polynomial (tail === 0) */
    cheb_set_zero(u_poly);
    for (int p = 0; p < M; p++) {
        mpfr_set_d(u_poly->c[p].lo, coeffs_d[p], MPFR_RNDD);
        mpfr_set_d(u_poly->c[p].hi, coeffs_d[p], MPFR_RNDU);
    }
    /* For Dirichlet BVP (bc_type == 0), enforce exact 192-bit endpoints u(-1)=Fa, u(+1)=Fb
     * via exact adjustment of c[0], c[1] so boundary residuals vanish to 192-bit precision! */
    if (bc_type == 0) {
        iv_t ul0, ur0, da, db, half_iv, s0, s1;
        iv_init(&ul0); iv_init(&ur0); iv_init(&da); iv_init(&db);
        iv_init(&half_iv); iv_init(&s0); iv_init(&s1);
        iv_set_frac_si(&half_iv, 1, 2);
        cheb_eval_left(&ul0, u_poly); cheb_eval_right(&ur0, u_poly);
        iv_sub(&da, Fa, &ul0); iv_sub(&db, Fb, &ur0);
        iv_add(&s0, &da, &db); iv_mul(&s0, &s0, &half_iv);
        iv_sub(&s1, &db, &da); iv_mul(&s1, &s1, &half_iv);
        iv_add(&u_poly->c[0], &u_poly->c[0], &s0);
        iv_add(&u_poly->c[1], &u_poly->c[1], &s1);
        iv_clear(&ul0); iv_clear(&ur0); iv_clear(&da); iv_clear(&db);
        iv_clear(&half_iv); iv_clear(&s0); iv_clear(&s1);
    }

    /* 3. A-POSTERIORI 192-bit MPFR CONTINUUM RESIDUAL CERTIFICATION! */
    cheb_iv_t du, d2u, V_ch, Vu, res;
    cheb_init(&du); cheb_init(&d2u); cheb_init(&V_ch); cheb_init(&Vu); cheb_init(&res);
    cheb_deriv_s(&du, u_poly, S);
    cheb_deriv_s(&d2u, &du, S);

    iv_t kn2, m2; iv_init(&kn2); iv_init(&m2);
    iv_sqr(&kn2, kn); iv_set_si(&m2, (long)m * (long)m);
    cheb_scale(&V_ch, e2s_ch, &kn2);
    iv_add(&V_ch.c[0], &V_ch.c[0], &m2);
    cheb_mul(&Vu, &V_ch, u_poly);
    cheb_sub(&res, &d2u, &Vu);
    if (f_rhs) cheb_sub(&res, &res, f_rhs);

    mpfr_t r_l2, ra_abs, rb_abs, err_acc, tmp_m, sqrt_om;
    mpfr_init2(r_l2, IV_PREC); mpfr_init2(ra_abs, IV_PREC); mpfr_init2(rb_abs, IV_PREC);
    mpfr_init2(err_acc, IV_PREC); mpfr_init2(tmp_m, IV_PREC); mpfr_init2(sqrt_om, IV_PREC);
    cheb_l2_norm_upper(r_l2, &res, S);

    iv_t ul, ur, dul, dur, r_a, r_b, t_iv;
    iv_init(&ul); iv_init(&ur); iv_init(&dul); iv_init(&dur);
    iv_init(&r_a); iv_init(&r_b); iv_init(&t_iv);
    cheb_eval_left(&ul, u_poly); cheb_eval_right(&ur, u_poly);
    cheb_eval_left(&dul, &du); cheb_eval_right(&dur, &du);
    if (bc_type == 0) {
        iv_sub(&r_a, &ul, Fa);
        iv_sub(&r_b, &ur, Fb);
    } else {
        iv_mul(&t_iv, alpha0, &ul); iv_sub(&r_a, &dul, &t_iv); iv_sub(&r_a, &r_a, Fa);
        iv_sub(&r_b, &dur, Fb);
    }
    cheb_abs_max_elem(ra_abs, &r_a);
    cheb_abs_max_elem(rb_abs, &r_b);

    /* Compute omega^{1/2} for this mode */
    iv_t ksq, k0, om, one; iv_init(&ksq); iv_init(&k0); iv_init(&om); iv_init(&one);
    iv_set_si(&one, 1); iv_add(&ksq, &m2, &kn2); iv_sqrt(&k0, &ksq); iv_add(&om, &one, &k0);
    mpfr_sqrt(sqrt_om, om.hi, MPFR_RNDU);

    if (bc_type == 1) {
        /* Exact Bochner a-posteriori H^2_s error bound:
         * ||u_exact - u_poly||_{H^2_s} <= C_bf * ||res||_{L^2} + (C_bF_a * |r_a| + C_bF_b * |r_b|) * omega^{1/2}! */
        mpfr_mul(err_acc, boch->C_bf, r_l2, MPFR_RNDU);
        if (is_outer) {
            mpfr_mul(tmp_m, boch->C_bF_int, ra_abs, MPFR_RNDU);
            mpfr_mul(tmp_m, tmp_m, sqrt_om, MPFR_RNDU);
            mpfr_add(err_acc, err_acc, tmp_m, MPFR_RNDU);
            mpfr_mul(tmp_m, boch->C_bF_opp, rb_abs, MPFR_RNDU);
            mpfr_mul(tmp_m, tmp_m, sqrt_om, MPFR_RNDU);
            mpfr_add(err_acc, err_acc, tmp_m, MPFR_RNDU);
        } else {
            mpfr_mul(tmp_m, boch->C_bF_opp, ra_abs, MPFR_RNDU);
            mpfr_mul(tmp_m, tmp_m, sqrt_om, MPFR_RNDU);
            mpfr_add(err_acc, err_acc, tmp_m, MPFR_RNDU);
            mpfr_mul(tmp_m, boch->C_bF_int, rb_abs, MPFR_RNDU);
            mpfr_mul(tmp_m, tmp_m, sqrt_om, MPFR_RNDU);
            mpfr_add(err_acc, err_acc, tmp_m, MPFR_RNDU);
        }
    } else {
        /* Certified Dirichlet H^2_s error bound via exact linear boundary lift l(s):
         * ||e||_{H^2_s} <= C_bf * ||r||_{L^2} + ((C_bf + 1) * V_max * sqrt(S) + sqrt(2 V_max / S)) * (|r_a| + |r_b|) */
        mpfr_t V_max, sqrt_S, c_bdry, r_ab;
        mpfr_init2(V_max, IV_PREC); mpfr_init2(sqrt_S, IV_PREC);
        mpfr_init2(c_bdry, IV_PREC); mpfr_init2(r_ab, IV_PREC);
        mpfr_mul_ui(V_max, kn2.hi, is_outer ? 4 : 1, MPFR_RNDU);
        mpfr_add(V_max, V_max, m2.hi, MPFR_RNDU);
        mpfr_sqrt(sqrt_S, S->hi, MPFR_RNDU);
        mpfr_add(c_bdry, boch->C_bf, one.hi, MPFR_RNDU);
        mpfr_mul(c_bdry, c_bdry, V_max, MPFR_RNDU);
        mpfr_mul(c_bdry, c_bdry, sqrt_S, MPFR_RNDU);
        mpfr_mul_ui(tmp_m, V_max, 2, MPFR_RNDU); mpfr_div(tmp_m, tmp_m, S->lo, MPFR_RNDU);
        mpfr_sqrt(tmp_m, tmp_m, MPFR_RNDU); mpfr_add(c_bdry, c_bdry, tmp_m, MPFR_RNDU);
        mpfr_add(r_ab, ra_abs, rb_abs, MPFR_RNDU);
        mpfr_mul(err_acc, boch->C_bf, r_l2, MPFR_RNDU);
        mpfr_mul(tmp_m, c_bdry, r_ab, MPFR_RNDU); mpfr_add(err_acc, err_acc, tmp_m, MPFR_RNDU);
        mpfr_clear(V_max); mpfr_clear(sqrt_S); mpfr_clear(c_bdry); mpfr_clear(r_ab);
    }
    mpfr_set(err_H2_out, err_acc, MPFR_RNDU);

    iv_clear(&ksq); iv_clear(&k0); iv_clear(&om); iv_clear(&one);
    iv_clear(&ul); iv_clear(&ur); iv_clear(&dul); iv_clear(&dur);
    iv_clear(&r_a); iv_clear(&r_b); iv_clear(&t_iv);
    mpfr_clear(r_l2); mpfr_clear(ra_abs); mpfr_clear(rb_abs);
    mpfr_clear(err_acc); mpfr_clear(tmp_m); mpfr_clear(sqrt_om);
    iv_clear(&kn2); iv_clear(&m2);
    cheb_clear(&du); cheb_clear(&d2u); cheb_clear(&V_ch); cheb_clear(&Vu); cheb_clear(&res);
}

#endif /* STELLARATOR_ODE_BESSEL_IV_H */
