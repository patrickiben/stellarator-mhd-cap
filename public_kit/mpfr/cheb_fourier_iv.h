/*
 * cheb_fourier_iv.h — Outward-Rounded 192-bit MPFR Chebyshev-Wiener &
 * Stellarator-Symmetric Fourier Banach Algebra Header.
 *
 * Zero IEEE-754 floating-point arithmetic in any certified enclosure.
 * Zero point-sampling or quadrature shortcuts:
 *   - Every 1D function on [s_a, s_b] is enclosed as
 *       f(t) = sum_{p=0}^{CHEB_D} c[p] * T_p(t)  +  err(t),   sup_{|t|<=1} |err(t)| <= tail,
 *     with exact Chebyshev product T_p T_q = (1/2) T_{p+q} + (1/2) T_{|p-q|}
 *     (exact Banach algebra constant = 1 in the Chebyshev Wiener norm!).
 *   - Exact L^2([s_a, s_b]) norm uses the exact rational Gram matrix
 *       G_{pq} = int_{-1}^1 T_p(t) T_q(t) dt = 1/(1-(p+q)^2) + 1/(1-(p-q)^2)  (p+q even, else 0)
 *     plus rigorous tail triangle bound sqrt(S) * tail!
 *   - Exact differentiation acts ONLY on exact finite polynomials (iv_require tail == 0)
 *     via the exact backward recurrence c'_{p-1} = c'_{p+1} + 2*p*c_p, scaled by 2/S.
 *   - Exact Chebyshev enclosures for exp(a + b*t) on [-1, 1] use exact power-series
 *     composition of t = T_1(t) with certified geometric tail remainder.
 */

#ifndef STELLARATOR_CHEB_FOURIER_IV_H
#define STELLARATOR_CHEB_FOURIER_IV_H

#include <string.h>
#include "mpfr_iv.h"

#define CHEB_D 16
#define CHEB_N (CHEB_D + 1)

typedef struct {
    iv_t c[CHEB_N];
    mpfr_t tail; /* rigorous non-negative upper bound on sup_{|t|<=1} |remainder(t)| */
} cheb_iv_t;

static inline void cheb_init(cheb_iv_t *f) {
    for (int p = 0; p < CHEB_N; p++) iv_init(&f->c[p]);
    mpfr_init2(f->tail, IV_PREC);
    mpfr_set_si(f->tail, 0, MPFR_RNDU);
}

static inline void cheb_clear(cheb_iv_t *f) {
    for (int p = 0; p < CHEB_N; p++) iv_clear(&f->c[p]);
    mpfr_clear(f->tail);
}

static inline void cheb_set_zero(cheb_iv_t *f) {
    for (int p = 0; p < CHEB_N; p++) iv_set_si(&f->c[p], 0);
    mpfr_set_si(f->tail, 0, MPFR_RNDU);
}

static inline void cheb_set(cheb_iv_t *dst, const cheb_iv_t *src) {
    for (int p = 0; p < CHEB_N; p++) iv_set(&dst->c[p], &src->c[p]);
    mpfr_set(dst->tail, src->tail, MPFR_RNDU);
}

static inline void cheb_set_const(cheb_iv_t *f, const iv_t *val) {
    cheb_set_zero(f);
    iv_set(&f->c[0], val);
}

static inline void cheb_abs_max_elem(mpfr_t out, const iv_t *x) {
    mpfr_t a, b;
    mpfr_init2(a, IV_PREC); mpfr_init2(b, IV_PREC);
    mpfr_abs(a, x->lo, MPFR_RNDU);
    mpfr_abs(b, x->hi, MPFR_RNDU);
    mpfr_max(out, a, b, MPFR_RNDU);
    mpfr_clear(a); mpfr_clear(b);
}

/* Rigorous upper bound on the Chebyshev Wiener norm sum_{p=0}^D |c_p| + tail >= sup_{|t|<=1} |f(t)| */
static inline void cheb_wiener_norm(mpfr_t out, const cheb_iv_t *f) {
    mpfr_t acc, tmp;
    mpfr_init2(acc, IV_PREC); mpfr_init2(tmp, IV_PREC);
    mpfr_set(acc, f->tail, MPFR_RNDU);
    for (int p = 0; p < CHEB_N; p++) {
        cheb_abs_max_elem(tmp, &f->c[p]);
        mpfr_add(acc, acc, tmp, MPFR_RNDU);
    }
    mpfr_set(out, acc, MPFR_RNDU);
    mpfr_clear(acc); mpfr_clear(tmp);
}

/* Exact point evaluation at t = -1 (left endpoint s_a) and t = +1 (right endpoint s_b) */
static inline void cheb_eval_left(iv_t *out, const cheb_iv_t *f) {
    iv_t acc, term;
    iv_init(&acc); iv_init(&term);
    iv_set_si(&acc, 0);
    for (int p = 0; p < CHEB_N; p++) {
        if (p & 1) iv_neg(&term, &f->c[p]);
        else iv_set(&term, &f->c[p]);
        iv_add(&acc, &acc, &term);
    }
    mpfr_sub(acc.lo, acc.lo, f->tail, MPFR_RNDD);
    mpfr_add(acc.hi, acc.hi, f->tail, MPFR_RNDU);
    iv_set(out, &acc);
    iv_clear(&acc); iv_clear(&term);
}

static inline void cheb_eval_right(iv_t *out, const cheb_iv_t *f) {
    iv_t acc;
    iv_init(&acc);
    iv_set_si(&acc, 0);
    for (int p = 0; p < CHEB_N; p++) iv_add(&acc, &acc, &f->c[p]);
    mpfr_sub(acc.lo, acc.lo, f->tail, MPFR_RNDD);
    mpfr_add(acc.hi, acc.hi, f->tail, MPFR_RNDU);
    iv_set(out, &acc);
    iv_clear(&acc);
}

static inline void cheb_add(cheb_iv_t *r, const cheb_iv_t *a, const cheb_iv_t *b) {
    for (int p = 0; p < CHEB_N; p++) iv_add(&r->c[p], &a->c[p], &b->c[p]);
    mpfr_add(r->tail, a->tail, b->tail, MPFR_RNDU);
}

static inline void cheb_sub(cheb_iv_t *r, const cheb_iv_t *a, const cheb_iv_t *b) {
    for (int p = 0; p < CHEB_N; p++) iv_sub(&r->c[p], &a->c[p], &b->c[p]);
    mpfr_add(r->tail, a->tail, b->tail, MPFR_RNDU);
}

static inline void cheb_scale(cheb_iv_t *r, const cheb_iv_t *a, const iv_t *s) {
    for (int p = 0; p < CHEB_N; p++) iv_mul(&r->c[p], &a->c[p], s);
    mpfr_t sa; mpfr_init2(sa, IV_PREC);
    cheb_abs_max_elem(sa, s);
    mpfr_mul(r->tail, a->tail, sa, MPFR_RNDU);
    mpfr_clear(sa);
}

/* Exact Chebyshev Banach-algebra product: T_p T_q = (1/2) T_{p+q} + (1/2) T_{|p-q|}.
 * All terms with p+q > CHEB_D AND all tail cross-terms are rigorously accumulated into r->tail! */
static inline void cheb_mul(cheb_iv_t *r, const cheb_iv_t *a, const cheb_iv_t *b) {
    cheb_iv_t out;
    cheb_init(&out);
    iv_t prod, half, hprod;
    iv_init(&prod); iv_init(&half); iv_init(&hprod);
    iv_set_frac_si(&half, 1, 2);

    mpfr_t tail_acc, tmp, na, nb;
    mpfr_init2(tail_acc, IV_PREC); mpfr_init2(tmp, IV_PREC);
    mpfr_init2(na, IV_PREC); mpfr_init2(nb, IV_PREC);
    mpfr_set_si(tail_acc, 0, MPFR_RNDU);

    /* Poly * Poly part */
    for (int p = 0; p < CHEB_N; p++) {
        if (mpfr_zero_p(a->c[p].lo) && mpfr_zero_p(a->c[p].hi)) continue;
        for (int q = 0; q < CHEB_N; q++) {
            if (mpfr_zero_p(b->c[q].lo) && mpfr_zero_p(b->c[q].hi)) continue;
            iv_mul(&prod, &a->c[p], &b->c[q]);
            iv_mul(&hprod, &prod, &half);
            int d = p >= q ? (p - q) : (q - p);
            iv_add(&out.c[d], &out.c[d], &hprod);
            int s = p + q;
            if (s <= CHEB_D) {
                iv_add(&out.c[s], &out.c[s], &hprod);
            } else {
                cheb_abs_max_elem(tmp, &hprod);
                mpfr_add(tail_acc, tail_acc, tmp, MPFR_RNDU);
            }
        }
    }

    /* Rigorous tail cross-terms: tail_a * ||b_poly||_W + tail_b * ||a_poly||_W + tail_a * tail_b */
    if (!mpfr_zero_p(a->tail) || !mpfr_zero_p(b->tail)) {
        mpfr_set_si(na, 0, MPFR_RNDU);
        mpfr_set_si(nb, 0, MPFR_RNDU);
        for (int p = 0; p < CHEB_N; p++) {
            cheb_abs_max_elem(tmp, &a->c[p]); mpfr_add(na, na, tmp, MPFR_RNDU);
            cheb_abs_max_elem(tmp, &b->c[p]); mpfr_add(nb, nb, tmp, MPFR_RNDU);
        }
        mpfr_mul(tmp, a->tail, nb, MPFR_RNDU); mpfr_add(tail_acc, tail_acc, tmp, MPFR_RNDU);
        mpfr_mul(tmp, b->tail, na, MPFR_RNDU); mpfr_add(tail_acc, tail_acc, tmp, MPFR_RNDU);
        mpfr_mul(tmp, a->tail, b->tail, MPFR_RNDU); mpfr_add(tail_acc, tail_acc, tmp, MPFR_RNDU);
    }

    mpfr_set(out.tail, tail_acc, MPFR_RNDU);
    cheb_set(r, &out);

    mpfr_clear(tail_acc); mpfr_clear(tmp); mpfr_clear(na); mpfr_clear(nb);
    iv_clear(&prod); iv_clear(&half); iv_clear(&hprod);
    cheb_clear(&out);
}

/* Exact s-derivative of an EXACT polynomial cheb_iv_t (requires f->tail == 0!) on [s_a, s_b] of width S.
 * d/ds = (2/S) d/dt; exact Chebyshev recurrence: c'_{p-1} = c'_{p+1} + 2*p*c_p, with c'_0 halved. */
static inline void cheb_deriv_s(cheb_iv_t *df, const cheb_iv_t *f, const iv_t *S) {
    iv_require(mpfr_zero_p(f->tail), "cheb_deriv_s called on non-zero tail!");
    cheb_iv_t out;
    cheb_init(&out);
    iv_t two, p_iv, term, scale;
    iv_init(&two); iv_init(&p_iv); iv_init(&term); iv_init(&scale);
    iv_set_si(&two, 2);

    /* Backward recurrence for d/dt */
    iv_set_si(&out.c[CHEB_D], 0);
    if (CHEB_D >= 1) {
        iv_set_si(&p_iv, 2 * CHEB_D);
        iv_mul(&out.c[CHEB_D - 1], &p_iv, &f->c[CHEB_D]);
    }
    for (int p = CHEB_D - 1; p >= 1; p--) {
        iv_set_si(&p_iv, 2 * p);
        iv_mul(&term, &p_iv, &f->c[p]);
        if (p + 1 <= CHEB_D) iv_add(&out.c[p - 1], &out.c[p + 1], &term);
        else iv_set(&out.c[p - 1], &term);
    }
    iv_t half; iv_init(&half); iv_set_frac_si(&half, 1, 2);
    iv_mul(&out.c[0], &out.c[0], &half);
    iv_clear(&half);

    /* Scale by 2/S */
    iv_div(&scale, &two, S);
    cheb_scale(df, &out, &scale);
    mpfr_set_si(df->tail, 0, MPFR_RNDU);

    iv_clear(&two); iv_clear(&p_iv); iv_clear(&term); iv_clear(&scale);
    cheb_clear(&out);
}

/* Exact rigorous upper bound on ||f||_{L^2([s_a, s_b])} using exact rational Chebyshev Gram matrix
 * G_{pq} = int_{-1}^1 T_p(t) T_q(t) dt = 1/(1-(p+q)^2) + 1/(1-(p-q)^2) (p+q even) plus sqrt(S)*tail! */
static inline void cheb_l2_norm_upper(mpfr_t out, const cheb_iv_t *f, const iv_t *S) {
    iv_t quad, gpq, prod, half_S, t1, t2;
    iv_init(&quad); iv_init(&gpq); iv_init(&prod); iv_init(&half_S); iv_init(&t1); iv_init(&t2);
    iv_set_si(&quad, 0);

    for (int p = 0; p < CHEB_N; p++) {
        if (mpfr_zero_p(f->c[p].lo) && mpfr_zero_p(f->c[p].hi)) continue;
        for (int q = 0; q < CHEB_N; q++) {
            if (((p + q) & 1) != 0) continue;
            if (mpfr_zero_p(f->c[q].lo) && mpfr_zero_p(f->c[q].hi)) continue;
            long sp = (long)(p + q);
            long dp = (long)(p >= q ? (p - q) : (q - p));
            if (sp == 0) iv_set_si(&t1, 1);
            else iv_set_frac_si(&t1, -1, sp * sp - 1);
            if (dp == 0) iv_set_si(&t2, 1);
            else iv_set_frac_si(&t2, -1, dp * dp - 1);
            iv_add(&gpq, &t1, &t2);
            iv_mul(&prod, &f->c[p], &f->c[q]);
            iv_mul(&prod, &prod, &gpq);
            iv_add(&quad, &quad, &prod);
        }
    }
    iv_set_frac_si(&t1, 1, 2);
    iv_mul(&half_S, S, &t1);
    iv_mul(&quad, &quad, &half_S);
    /* ||f_poly||_{L^2} <= sqrt(max(0, quad.hi)) */
    mpfr_t poly_l2, sqrt_S, tail_l2;
    mpfr_init2(poly_l2, IV_PREC); mpfr_init2(sqrt_S, IV_PREC); mpfr_init2(tail_l2, IV_PREC);
    if (mpfr_sgn(quad.hi) <= 0) {
        mpfr_set_si(poly_l2, 0, MPFR_RNDU);
    } else {
        mpfr_sqrt(poly_l2, quad.hi, MPFR_RNDU);
    }
    mpfr_sqrt(sqrt_S, S->hi, MPFR_RNDU);
    mpfr_mul(tail_l2, sqrt_S, f->tail, MPFR_RNDU);
    mpfr_add(out, poly_l2, tail_l2, MPFR_RNDU);

    mpfr_clear(poly_l2); mpfr_clear(sqrt_S); mpfr_clear(tail_l2);
    iv_clear(&quad); iv_clear(&gpq); iv_clear(&prod); iv_clear(&half_S); iv_clear(&t1); iv_clear(&t2);
}

/* Exact rigorous upper bound on ||f||_{L^2} on the INNER half t in [-1, 0] or OUTER half t in [0, 1]
 * using the conservative Wiener norm on half-interval OR exact polynomial re-mapping:
 * Even cleaner and sharp: map u in [-1, 1] -> t = (u - 1)/2 (left half) or t = (u + 1)/2 (right half)
 * using exact Chebyshev composition, then call cheb_l2_norm_upper with S/2! */
static inline void cheb_restrict_half(cheb_iv_t *out, const cheb_iv_t *f, int right_half) {
    /* T_p(a*u + b) built by exact 3-term recurrence T_{p+1}(x) = 2*x*T_p(x) - T_{p-1}(x)
     * with x(u) = (1/2) T_1(u) + (right_half ? +1/2 : -1/2) T_0(u)! ZERO tail loss! */
    cheb_iv_t x, Tprev, Tcur, Tnext, acc, term, two_x;
    cheb_init(&x); cheb_init(&Tprev); cheb_init(&Tcur); cheb_init(&Tnext);
    cheb_init(&acc); cheb_init(&term); cheb_init(&two_x);

    iv_t half, b_iv, two;
    iv_init(&half); iv_init(&b_iv); iv_init(&two);
    iv_set_frac_si(&half, 1, 2);
    iv_set_frac_si(&b_iv, right_half ? 1 : -1, 2);
    iv_set_si(&two, 2);

    cheb_set_zero(&x);
    iv_set(&x.c[0], &b_iv);
    iv_set(&x.c[1], &half);
    cheb_scale(&two_x, &x, &two);

    cheb_set_zero(&Tprev); iv_set_si(&Tprev.c[0], 1);
    cheb_set(&Tcur, &x);
    cheb_set_zero(&acc);

    cheb_scale(&term, &Tprev, &f->c[0]); cheb_add(&acc, &acc, &term);
    if (CHEB_D >= 1) {
        cheb_scale(&term, &Tcur, &f->c[1]); cheb_add(&acc, &acc, &term);
    }
    for (int p = 2; p < CHEB_N; p++) {
        cheb_mul(&Tnext, &two_x, &Tcur);
        cheb_sub(&Tnext, &Tnext, &Tprev);
        cheb_scale(&term, &Tnext, &f->c[p]);
        cheb_add(&acc, &acc, &term);
        cheb_set(&Tprev, &Tcur);
        cheb_set(&Tcur, &Tnext);
    }
    mpfr_add(acc.tail, acc.tail, f->tail, MPFR_RNDU);
    cheb_set(out, &acc);

    iv_clear(&half); iv_clear(&b_iv); iv_clear(&two);
    cheb_clear(&x); cheb_clear(&Tprev); cheb_clear(&Tcur); cheb_clear(&Tnext);
    cheb_clear(&acc); cheb_clear(&term); cheb_clear(&two_x);
}

/* Exact rigorous Chebyshev enclosure of exp(alpha + beta * t) on t in [-1, 1]
 * via exact power series exp(alpha) * sum_{k=0}^{M} (beta*t)^k / k! + certified geometric tail! */
static inline void cheb_exp_affine(cheb_iv_t *out, const iv_t *alpha, const iv_t *beta) {
    cheb_iv_t bt, pow_bt, acc, term;
    cheb_init(&bt); cheb_init(&pow_bt); cheb_init(&acc); cheb_init(&term);

    iv_t e_alpha, k_iv, one;
    iv_init(&e_alpha); iv_init(&k_iv); iv_init(&one);
    iv_exp(&e_alpha, alpha);
    iv_set_si(&one, 1);

    cheb_set_zero(&bt);
    iv_set(&bt.c[1], beta); /* beta * T_1(t) = beta * t */

    cheb_set_zero(&pow_bt); iv_set(&pow_bt.c[0], &one);
    cheb_set_zero(&acc); iv_set(&acc.c[0], &one);

    const int M = 20;
    for (int k = 1; k <= M; k++) {
        cheb_mul(&pow_bt, &pow_bt, &bt);
        iv_set_si(&k_iv, k);
        iv_t inv_k; iv_init(&inv_k); iv_div(&inv_k, &one, &k_iv);
        cheb_scale(&pow_bt, &pow_bt, &inv_k);
        iv_clear(&inv_k);
        cheb_add(&acc, &acc, &pow_bt);
    }

    /* Certified geometric tail bound for sum_{k >= M+1} |beta|^k / k!:
     * <= (|beta|^{M+1} / (M+1)!) / (1 - |beta|/(M+2)) */
    mpfr_t babs, ratio, fac_term, denom, rem;
    mpfr_init2(babs, IV_PREC); mpfr_init2(ratio, IV_PREC);
    mpfr_init2(fac_term, IV_PREC); mpfr_init2(denom, IV_PREC); mpfr_init2(rem, IV_PREC);
    cheb_abs_max_elem(babs, beta);
    mpfr_div_ui(ratio, babs, (unsigned long)(M + 2), MPFR_RNDU);
    iv_require(mpfr_cmp_si(ratio, 1) < 0, "cheb_exp_affine beta too large for M=20");

    mpfr_set_si(fac_term, 1, MPFR_RNDU);
    for (int k = 1; k <= M + 1; k++) {
        mpfr_mul(fac_term, fac_term, babs, MPFR_RNDU);
        mpfr_div_ui(fac_term, fac_term, (unsigned long)k, MPFR_RNDU);
    }
    mpfr_ui_sub(denom, 1UL, ratio, MPFR_RNDD);
    iv_require(mpfr_sgn(denom) > 0, "cheb_exp_affine denom <= 0");
    mpfr_div(rem, fac_term, denom, MPFR_RNDU);
    mpfr_add(acc.tail, acc.tail, rem, MPFR_RNDU);

    cheb_scale(out, &acc, &e_alpha);

    mpfr_clear(babs); mpfr_clear(ratio); mpfr_clear(fac_term); mpfr_clear(denom); mpfr_clear(rem);
    iv_clear(&e_alpha); iv_clear(&k_iv); iv_clear(&one);
    cheb_clear(&bt); cheb_clear(&pow_bt); cheb_clear(&acc); cheb_clear(&term);
}

/* Exact rigorous 192-bit MPFR Chebyshev enclosure of exp(f) where ||f||_W < 1,
 * via Taylor series of degree K_exp + geometric tail! */
static inline void cheb_exp_small(cheb_iv_t *out, const cheb_iv_t *f, int K_exp) {
    cheb_iv_t acc, pow_f;
    cheb_init(&acc); cheb_init(&pow_f);
    iv_t one, inv_k, k_iv;
    iv_init(&one); iv_init(&inv_k); iv_init(&k_iv);
    iv_set_si(&one, 1);

    cheb_set_zero(&acc); iv_set(&acc.c[0], &one);
    cheb_set_zero(&pow_f); iv_set(&pow_f.c[0], &one);

    for (int k = 1; k <= K_exp; k++) {
        cheb_mul(&pow_f, &pow_f, f);
        iv_set_si(&k_iv, k);
        iv_div(&inv_k, &one, &k_iv);
        cheb_scale(&pow_f, &pow_f, &inv_k);
        cheb_add(&acc, &acc, &pow_f);
    }

    mpfr_t fn, ratio, fac, denom, rem;
    mpfr_init2(fn, IV_PREC); mpfr_init2(ratio, IV_PREC);
    mpfr_init2(fac, IV_PREC); mpfr_init2(denom, IV_PREC); mpfr_init2(rem, IV_PREC);
    cheb_wiener_norm(fn, f);
    mpfr_div_ui(ratio, fn, (unsigned long)(K_exp + 2), MPFR_RNDU);
    iv_require(mpfr_cmp_si(ratio, 1) < 0, "cheb_exp_small norm too large");
    mpfr_set_si(fac, 1, MPFR_RNDU);
    for (int k = 1; k <= K_exp + 1; k++) {
        mpfr_mul(fac, fac, fn, MPFR_RNDU);
        mpfr_div_ui(fac, fac, (unsigned long)k, MPFR_RNDU);
    }
    mpfr_ui_sub(denom, 1UL, ratio, MPFR_RNDD);
    mpfr_div(rem, fac, denom, MPFR_RNDU);
    mpfr_add(acc.tail, acc.tail, rem, MPFR_RNDU);
    cheb_set(out, &acc);

    mpfr_clear(fn); mpfr_clear(ratio); mpfr_clear(fac); mpfr_clear(denom); mpfr_clear(rem);
    iv_clear(&one); iv_clear(&inv_k); iv_clear(&k_iv);
    cheb_clear(&acc); cheb_clear(&pow_f);
}

/* Exact rigorous Chebyshev enclosure of 1 / (1 + g) where ||g||_W < 1,
 * via Neumann series sum_{k=0}^{K_inv} (-g)^k + ||g||_W^{K_inv+1}/(1 - ||g||_W). */
static inline void cheb_inv_1_plus(cheb_iv_t *out, const cheb_iv_t *g, int K_inv) {
    mpfr_t gn, denom, rem;
    mpfr_init2(gn, IV_PREC); mpfr_init2(denom, IV_PREC); mpfr_init2(rem, IV_PREC);
    cheb_wiener_norm(gn, g);
    iv_require(mpfr_cmp_si(gn, 1) < 0, "cheb_inv_1_plus ||g||_W >= 1!");

    cheb_iv_t ng, acc, pow_ng;
    cheb_init(&ng); cheb_init(&acc); cheb_init(&pow_ng);
    iv_t neg1, one;
    iv_init(&neg1); iv_init(&one);
    iv_set_si(&neg1, -1); iv_set_si(&one, 1);
    cheb_scale(&ng, g, &neg1);

    cheb_set_zero(&acc); iv_set(&acc.c[0], &one);
    cheb_set_zero(&pow_ng); iv_set(&pow_ng.c[0], &one);
    for (int k = 1; k <= K_inv; k++) {
        cheb_mul(&pow_ng, &pow_ng, &ng);
        cheb_add(&acc, &acc, &pow_ng);
    }
    mpfr_pow_ui(rem, gn, (unsigned long)(K_inv + 1), MPFR_RNDU);
    mpfr_ui_sub(denom, 1UL, gn, MPFR_RNDD);
    iv_require(mpfr_sgn(denom) > 0, "cheb_inv_1_plus denom <= 0");
    mpfr_div(rem, rem, denom, MPFR_RNDU);
    mpfr_add(acc.tail, acc.tail, rem, MPFR_RNDU);
    cheb_set(out, &acc);

    iv_clear(&neg1); iv_clear(&one);
    cheb_clear(&ng); cheb_clear(&acc); cheb_clear(&pow_ng);
    mpfr_clear(gn); mpfr_clear(denom); mpfr_clear(rem);
}

#endif /* STELLARATOR_CHEB_FOURIER_IV_H */
