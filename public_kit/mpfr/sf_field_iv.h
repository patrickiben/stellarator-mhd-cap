/*
 * sf_field_iv.h — Outward-Rounded 192-bit MPFR Sparse Stellarator-Symmetric
 * Fourier x Chebyshev-Wiener 3D Field Algebra.
 *
 * Canonical modes (m, n):
 *   (n == 0 && 0 <= m <= SF_M_MAX)  OR  (1 <= n <= SF_N_MAX && -SF_M_MAX <= m <= SF_M_MAX).
 * Parity:
 *   SF_EVEN (0): c_0(s) + sum_{k>=1} c_k(s) cos(m_k theta + n_k phi) + err
 *   SF_ODD  (1):          sum_{k>=1} c_k(s) sin(m_k theta + n_k phi) + err
 *
 * Exact continuum Banach algebra tracking:
 *   Every field carries rigorous upper bounds:
 *     rem_0  >= sup_s ||err(s)||_{ell^1_0}
 *     rem_12 >= sup_s ||err(s)||_{ell^1_{1/2}}
 *   where weight omega(m,n) = 1 + sqrt(m^2 + (n/R_eff)^2).
 *   Products of modes falling outside the tracked index box are accumulated outward-rounded
 *   directly into rem_0 and rem_12. Zero point-sampling, zero aliasing neglect!
 */

#ifndef STELLARATOR_SF_FIELD_IV_H
#define STELLARATOR_SF_FIELD_IV_H

#include <stdint.h>
#include "cheb_fourier_iv.h"

#define SF_M_MAX 12
#define SF_N_MAX 10
#define SF_M_SPAN (2 * SF_M_MAX + 1)
#define SF_MAX_MODES ((SF_M_MAX + 1) + SF_N_MAX * SF_M_SPAN)

#define SF_EVEN 0
#define SF_ODD  1

typedef struct {
    int m[SF_MAX_MODES];
    int n[SF_MAX_MODES];
    int lookup[SF_M_SPAN][SF_N_MAX + 1]; /* -1 if non-canonical */
    iv_t R_eff;
    iv_t omega[SF_MAX_MODES];            /* 1 + sqrt(m^2 + (n/R_eff)^2) */
    iv_t sqrt_omega[SF_MAX_MODES];       /* sqrt(omega) */
    int count;
} sf_table_t;

static inline void sf_table_init(sf_table_t *tab, const iv_t *R_eff) {
    iv_init(&tab->R_eff);
    iv_set(&tab->R_eff, R_eff);
    for (int i = 0; i < SF_M_SPAN; i++)
        for (int j = 0; j <= SF_N_MAX; j++)
            tab->lookup[i][j] = -1;

    iv_t one, m_iv, n_iv, kn, ksq, k0;
    iv_init(&one); iv_init(&m_iv); iv_init(&n_iv); iv_init(&kn); iv_init(&ksq); iv_init(&k0);
    iv_set_si(&one, 1);

    int idx = 0;
    for (int n = 0; n <= SF_N_MAX; n++) {
        int m_lo = (n == 0) ? 0 : -SF_M_MAX;
        for (int m = m_lo; m <= SF_M_MAX; m++) {
            iv_require(idx < SF_MAX_MODES, "sf_table overflow");
            tab->m[idx] = m;
            tab->n[idx] = n;
            tab->lookup[m + SF_M_MAX][n] = idx;
            iv_init(&tab->omega[idx]);
            iv_init(&tab->sqrt_omega[idx]);
            iv_set_si(&m_iv, m);
            iv_set_si(&n_iv, n);
            iv_div(&kn, &n_iv, R_eff);
            iv_sqr(&ksq, &m_iv);
            iv_t kn2; iv_init(&kn2); iv_sqr(&kn2, &kn);
            iv_add(&ksq, &ksq, &kn2);
            iv_clear(&kn2);
            if (m == 0 && n == 0) {
                iv_set_si(&k0, 0);
            } else {
                iv_sqrt(&k0, &ksq);
            }
            iv_add(&tab->omega[idx], &one, &k0);
            iv_sqrt(&tab->sqrt_omega[idx], &tab->omega[idx]);
            idx++;
        }
    }
    tab->count = idx;
    iv_clear(&one); iv_clear(&m_iv); iv_clear(&n_iv); iv_clear(&kn); iv_clear(&ksq); iv_clear(&k0);
}

static inline void sf_table_clear(sf_table_t *tab) {
    iv_clear(&tab->R_eff);
    for (int i = 0; i < tab->count; i++) {
        iv_clear(&tab->omega[i]);
        iv_clear(&tab->sqrt_omega[i]);
    }
}

/* Map any integer (m, n) to canonical (idx, sgn_sin):
 * Returns idx >= 0 if inside box, or -1 if outside box.
 * sgn_sin is +1 if already canonical, -1 if negated (matters only for sin!). */
static inline int sf_canon(const sf_table_t *tab, int m, int n, int *sgn_sin) {
    if (n < 0 || (n == 0 && m < 0)) {
        m = -m;
        n = -n;
        *sgn_sin = -1;
    } else {
        *sgn_sin = 1;
    }
    if (m < -SF_M_MAX || m > SF_M_MAX || n < 0 || n > SF_N_MAX) return -1;
    return tab->lookup[m + SF_M_MAX][n];
}

/* Exact upper bound on sqrt(1 + sqrt(m^2 + (n/R_eff)^2)) for ANY (m, n) (even outside box!) */
static inline void sf_sqrt_omega_any_upper(mpfr_t out, const sf_table_t *tab, int m, int n) {
    iv_t m_iv, n_iv, kn, ksq, k0, om, som, one;
    iv_init(&m_iv); iv_init(&n_iv); iv_init(&kn); iv_init(&ksq);
    iv_init(&k0); iv_init(&om); iv_init(&som); iv_init(&one);
    iv_set_si(&m_iv, m); iv_set_si(&n_iv, n); iv_set_si(&one, 1);
    iv_div(&kn, &n_iv, &tab->R_eff);
    iv_sqr(&ksq, &m_iv);
    iv_t kn2; iv_init(&kn2); iv_sqr(&kn2, &kn);
    iv_add(&ksq, &ksq, &kn2);
    iv_clear(&kn2);
    if (m == 0 && n == 0) iv_set_si(&k0, 0);
    else iv_sqrt(&k0, &ksq);
    iv_add(&om, &one, &k0);
    iv_sqrt(&som, &om);
    mpfr_set(out, som.hi, MPFR_RNDU);
    iv_clear(&m_iv); iv_clear(&n_iv); iv_clear(&kn); iv_clear(&ksq);
    iv_clear(&k0); iv_clear(&om); iv_clear(&som); iv_clear(&one);
}

typedef struct {
    int parity; /* SF_EVEN or SF_ODD */
    uint8_t active[SF_MAX_MODES];
    cheb_iv_t ch[SF_MAX_MODES];
    mpfr_t rem_0;
    mpfr_t rem_12;
} sf_field_t;

static inline sf_field_t *sf_alloc(int parity) {
    sf_field_t *f = (sf_field_t *)malloc(sizeof(sf_field_t));
    iv_require(f != NULL, "sf_alloc malloc");
    f->parity = parity;
    memset(f->active, 0, sizeof(f->active));
    for (int i = 0; i < SF_MAX_MODES; i++) cheb_init(&f->ch[i]);
    mpfr_init2(f->rem_0, IV_PREC); mpfr_set_si(f->rem_0, 0, MPFR_RNDU);
    mpfr_init2(f->rem_12, IV_PREC); mpfr_set_si(f->rem_12, 0, MPFR_RNDU);
    return f;
}

static inline void sf_free(sf_field_t *f) {
    if (!f) return;
    for (int i = 0; i < SF_MAX_MODES; i++) cheb_clear(&f->ch[i]);
    mpfr_clear(f->rem_0);
    mpfr_clear(f->rem_12);
    free(f);
}

static inline void sf_zero(sf_field_t *f, int parity) {
    f->parity = parity;
    for (int i = 0; i < SF_MAX_MODES; i++) {
        if (f->active[i]) {
            cheb_set_zero(&f->ch[i]);
            f->active[i] = 0;
        }
    }
    mpfr_set_si(f->rem_0, 0, MPFR_RNDU);
    mpfr_set_si(f->rem_12, 0, MPFR_RNDU);
}

static inline void sf_copy(sf_field_t *dst, const sf_field_t *src) {
    dst->parity = src->parity;
    for (int i = 0; i < SF_MAX_MODES; i++) {
        if (src->active[i]) {
            cheb_set(&dst->ch[i], &src->ch[i]);
            dst->active[i] = 1;
        } else if (dst->active[i]) {
            cheb_set_zero(&dst->ch[i]);
            dst->active[i] = 0;
        }
    }
    mpfr_set(dst->rem_0, src->rem_0, MPFR_RNDU);
    mpfr_set(dst->rem_12, src->rem_12, MPFR_RNDU);
}

static inline void sf_add_mode(sf_field_t *f, int idx, const cheb_iv_t *c) {
    iv_require(idx >= 0 && idx < SF_MAX_MODES, "sf_add_mode bad idx");
    if (f->parity == SF_ODD && idx == 0) return; /* sin(0) === 0 */
    if (!f->active[idx]) {
        cheb_set(&f->ch[idx], c);
        f->active[idx] = 1;
    } else {
        cheb_add(&f->ch[idx], &f->ch[idx], c);
    }
}

static inline void sf_add(sf_field_t *r, const sf_field_t *a, const sf_field_t *b) {
    iv_require(a->parity == b->parity, "sf_add parity mismatch");
    if (r == a) {
        for (int i = 0; i < SF_MAX_MODES; i++) {
            if (b->active[i]) sf_add_mode(r, i, &b->ch[i]);
        }
        mpfr_add(r->rem_0, r->rem_0, b->rem_0, MPFR_RNDU);
        mpfr_add(r->rem_12, r->rem_12, b->rem_12, MPFR_RNDU);
        return;
    }
    sf_copy(r, a);
    for (int i = 0; i < SF_MAX_MODES; i++) {
        if (b->active[i]) sf_add_mode(r, i, &b->ch[i]);
    }
    mpfr_add(r->rem_0, r->rem_0, b->rem_0, MPFR_RNDU);
    mpfr_add(r->rem_12, r->rem_12, b->rem_12, MPFR_RNDU);
}

static inline void sf_scale(sf_field_t *r, const sf_field_t *a, const iv_t *s) {
    if (r != a) sf_copy(r, a);
    mpfr_t sa; mpfr_init2(sa, IV_PREC);
    cheb_abs_max_elem(sa, s);
    for (int i = 0; i < SF_MAX_MODES; i++) {
        if (r->active[i]) cheb_scale(&r->ch[i], &r->ch[i], s);
    }
    mpfr_mul(r->rem_0, r->rem_0, sa, MPFR_RNDU);
    mpfr_mul(r->rem_12, r->rem_12, sa, MPFR_RNDU);
    mpfr_clear(sa);
}

static inline void sf_sub(sf_field_t *r, const sf_field_t *a, const sf_field_t *b) {
    sf_field_t *nb = sf_alloc(b->parity);
    iv_t neg1; iv_init(&neg1); iv_set_si(&neg1, -1);
    sf_scale(nb, b, &neg1);
    sf_add(r, a, nb);
    iv_clear(&neg1);
    sf_free(nb);
}

/* Compute exact upper bounds on sup_s ||f(s)||_{ell^1_0} and sup_s ||f(s)||_{ell^1_{1/2}} */
static inline void sf_wiener_norms(mpfr_t norm0_out, mpfr_t norm12_out,
                                   const sf_table_t *tab, const sf_field_t *f) {
    mpfr_t n0, n12, w, tmp;
    mpfr_init2(n0, IV_PREC); mpfr_init2(n12, IV_PREC);
    mpfr_init2(w, IV_PREC); mpfr_init2(tmp, IV_PREC);
    mpfr_set(n0, f->rem_0, MPFR_RNDU);
    mpfr_set(n12, f->rem_12, MPFR_RNDU);
    for (int i = 0; i < tab->count; i++) {
        if (!f->active[i]) continue;
        cheb_wiener_norm(w, &f->ch[i]);
        mpfr_add(n0, n0, w, MPFR_RNDU);
        mpfr_mul(tmp, w, tab->sqrt_omega[i].hi, MPFR_RNDU);
        mpfr_add(n12, n12, tmp, MPFR_RNDU);
    }
    mpfr_set(norm0_out, n0, MPFR_RNDU);
    mpfr_set(norm12_out, n12, MPFR_RNDU);
    mpfr_clear(n0); mpfr_clear(n12); mpfr_clear(w); mpfr_clear(tmp);
}

/* Rigorous L^2_s(ell^1_0) norm upper bound: sum_k ||c_k||_{L^2([s_a, s_b])} + sqrt(S) * rem_0 */
static inline void sf_l2_ell1_0_norm(mpfr_t out, const sf_table_t *tab,
                                     const sf_field_t *f, const iv_t *S) {
    mpfr_t acc, l2k, sqrt_S, rem_l2;
    mpfr_init2(acc, IV_PREC); mpfr_init2(l2k, IV_PREC);
    mpfr_init2(sqrt_S, IV_PREC); mpfr_init2(rem_l2, IV_PREC);
    mpfr_set_si(acc, 0, MPFR_RNDU);
    for (int i = 0; i < tab->count; i++) {
        if (!f->active[i]) continue;
        cheb_l2_norm_upper(l2k, &f->ch[i], S);
        mpfr_add(acc, acc, l2k, MPFR_RNDU);
    }
    mpfr_sqrt(sqrt_S, S->hi, MPFR_RNDU);
    mpfr_mul(rem_l2, sqrt_S, f->rem_0, MPFR_RNDU);
    mpfr_add(out, acc, rem_l2, MPFR_RNDU);
    mpfr_clear(acc); mpfr_clear(l2k); mpfr_clear(sqrt_S); mpfr_clear(rem_l2);
}

/* Exact face evaluation at left (t=-1) or right (t=+1) endpoint in dot-ell^1_{1/2} norm (ignoring (0,0) if drop_mean=1) */
static inline void sf_face_ell1_12_norm(mpfr_t out, const sf_table_t *tab,
                                        const sf_field_t *f, int right_end, int drop_mean) {
    mpfr_t acc, mag, tmp;
    mpfr_init2(acc, IV_PREC); mpfr_init2(mag, IV_PREC); mpfr_init2(tmp, IV_PREC);
    iv_t val; iv_init(&val);
    mpfr_set(acc, f->rem_12, MPFR_RNDU);
    int start = (drop_mean && f->parity == SF_EVEN) ? 1 : 0;
    for (int i = start; i < tab->count; i++) {
        if (!f->active[i]) continue;
        if (right_end) cheb_eval_right(&val, &f->ch[i]);
        else cheb_eval_left(&val, &f->ch[i]);
        cheb_abs_max_elem(mag, &val);
        mpfr_mul(tmp, mag, tab->sqrt_omega[i].hi, MPFR_RNDU);
        mpfr_add(acc, acc, tmp, MPFR_RNDU);
    }
    mpfr_set(out, acc, MPFR_RNDU);
    iv_clear(&val);
    mpfr_clear(acc); mpfr_clear(mag); mpfr_clear(tmp);
}

/* Exact tamed Banach-algebra face norm ||f||_{tame(K)} = sum_i sqrt(1 + k_0(i)/(1 + K)) * |f_i| + rem_12.
 * Satisfies: (1) ||f1 f2||_{tame(K)} <= ||f1||_{tame(K)} ||f2||_{tame(K)} (exact Banach algebra), and
 *            (2) ||f g||_{1/2} <= ||f||_{tame(K)} ||g||_{1/2} for ALL g supported on |k| >= K! */
static inline void sf_face_ell1_tame_norm(mpfr_t out, const sf_table_t *tab,
                                          const sf_field_t *f, int right_end, int drop_mean,
                                          mpfr_srcptr K_lo) {
    if (K_lo == NULL || mpfr_sgn(K_lo) <= 0) {
        sf_face_ell1_12_norm(out, tab, f, right_end, drop_mean);
        return;
    }
    mpfr_t acc, mag, one, denom, k0_hi, w_tame, tmp;
    mpfr_init2(acc, IV_PREC); mpfr_init2(mag, IV_PREC); mpfr_init2(one, IV_PREC);
    mpfr_init2(denom, IV_PREC); mpfr_init2(k0_hi, IV_PREC); mpfr_init2(w_tame, IV_PREC);
    mpfr_init2(tmp, IV_PREC);
    mpfr_set_si(one, 1, MPFR_RNDD);
    mpfr_add(denom, one, K_lo, MPFR_RNDD); /* 1 + K_lo rounded DOWN => ratio rounded UP */
    iv_t val; iv_init(&val);
    mpfr_set(acc, f->rem_12, MPFR_RNDU);
    int start = (drop_mean && f->parity == SF_EVEN) ? 1 : 0;
    for (int i = start; i < tab->count; i++) {
        if (!f->active[i]) continue;
        if (right_end) cheb_eval_right(&val, &f->ch[i]);
        else cheb_eval_left(&val, &f->ch[i]);
        cheb_abs_max_elem(mag, &val);
        mpfr_sub(k0_hi, tab->omega[i].hi, one, MPFR_RNDU);
        if (mpfr_sgn(k0_hi) < 0) mpfr_set_si(k0_hi, 0, MPFR_RNDU);
        mpfr_div(w_tame, k0_hi, denom, MPFR_RNDU);
        mpfr_add(w_tame, w_tame, one, MPFR_RNDU);
        mpfr_sqrt(w_tame, w_tame, MPFR_RNDU);
        mpfr_mul(tmp, mag, w_tame, MPFR_RNDU);
        mpfr_add(acc, acc, tmp, MPFR_RNDU);
    }
    mpfr_set(out, acc, MPFR_RNDU);
    iv_clear(&val);
    mpfr_clear(acc); mpfr_clear(mag); mpfr_clear(one); mpfr_clear(denom);
    mpfr_clear(k0_hi); mpfr_clear(w_tame); mpfr_clear(tmp);
}

/* Exact s-, theta-, and phi-derivatives of EXACT finite fields (requires rem_0 == 0 && rem_12 == 0!) */
static inline void sf_deriv_s(sf_field_t *df, const sf_table_t *tab, const sf_field_t *f, const iv_t *S) {
    iv_require(mpfr_zero_p(f->rem_0) && mpfr_zero_p(f->rem_12), "sf_deriv_s nonzero rem!");
    sf_zero(df, f->parity);
    for (int i = 0; i < tab->count; i++) {
        if (!f->active[i]) continue;
        cheb_deriv_s(&df->ch[i], &f->ch[i], S);
        df->active[i] = 1;
    }
}

static inline void sf_deriv_theta(sf_field_t *df, const sf_table_t *tab, const sf_field_t *f) {
    iv_require(mpfr_zero_p(f->rem_0) && mpfr_zero_p(f->rem_12), "sf_deriv_theta nonzero rem!");
    int out_par = (f->parity == SF_EVEN) ? SF_ODD : SF_EVEN;
    sf_zero(df, out_par);
    iv_t coeff; iv_init(&coeff);
    for (int i = 0; i < tab->count; i++) {
        if (!f->active[i] || tab->m[i] == 0) continue;
        long s = (f->parity == SF_EVEN) ? -(long)tab->m[i] : (long)tab->m[i];
        iv_set_si(&coeff, s);
        cheb_scale(&df->ch[i], &f->ch[i], &coeff);
        df->active[i] = 1;
    }
    iv_clear(&coeff);
}

static inline void sf_deriv_phi(sf_field_t *df, const sf_table_t *tab, const sf_field_t *f) {
    iv_require(mpfr_zero_p(f->rem_0) && mpfr_zero_p(f->rem_12), "sf_deriv_phi nonzero rem!");
    int out_par = (f->parity == SF_EVEN) ? SF_ODD : SF_EVEN;
    sf_zero(df, out_par);
    iv_t coeff; iv_init(&coeff);
    for (int i = 0; i < tab->count; i++) {
        if (!f->active[i] || tab->n[i] == 0) continue;
        long s = (f->parity == SF_EVEN) ? -(long)tab->n[i] : (long)tab->n[i];
        iv_set_si(&coeff, s);
        cheb_scale(&df->ch[i], &f->ch[i], &coeff);
        df->active[i] = 1;
    }
    iv_clear(&coeff);
}

/* Exact Banach-algebra product r = a * b in 3D Fourier x Chebyshev-Wiener space!
 * Handles all 4 parity combinations (EVEN*EVEN, ODD*ODD, EVEN*ODD, ODD*EVEN) with exact signs,
 * accumulating all out-of-box modes and remainder cross-terms rigorously into rem_0 and rem_12. */
static inline void sf_mul(sf_field_t *r, const sf_table_t *tab,
                          const sf_field_t *a, const sf_field_t *b) {
    int out_par = (a->parity == b->parity) ? SF_EVEN : SF_ODD;
    sf_field_t *out = sf_alloc(out_par);

    /* Signs of (A+B) and (A-B) before canonicalizing:
     *   EVEN * EVEN -> EVEN: +1/2 cos(A+B) + 1/2 cos(A-B)
     *   ODD  * ODD  -> EVEN: -1/2 cos(A+B) + 1/2 cos(A-B)
     *   EVEN * ODD  -> ODD:  +1/2 sin(A+B) - 1/2 sin(A-B)
     *   ODD  * EVEN -> ODD:  +1/2 sin(A+B) + 1/2 sin(A-B) */
    int sp_base = (a->parity == SF_ODD && b->parity == SF_ODD) ? -1 : 1;
    int sm_base = (a->parity == SF_EVEN && b->parity == SF_ODD) ? -1 : 1;

    iv_t half, nhalf;
    iv_init(&half); iv_init(&nhalf);
    iv_set_frac_si(&half, 1, 2);
    iv_set_frac_si(&nhalf, -1, 2);

    cheb_iv_t prod, hprod, nhprod;
    cheb_init(&prod); cheb_init(&hprod); cheb_init(&nhprod);

    mpfr_t pnorm, som, tmp;
    mpfr_init2(pnorm, IV_PREC); mpfr_init2(som, IV_PREC); mpfr_init2(tmp, IV_PREC);

    /* Active mode lists for sparse iteration */
    int a_idx[SF_MAX_MODES], b_idx[SF_MAX_MODES];
    int na = 0, nb = 0;
    for (int i = 0; i < tab->count; i++) {
        if (a->active[i]) a_idx[na++] = i;
        if (b->active[i]) b_idx[nb++] = i;
    }

    for (int ia = 0; ia < na; ia++) {
        int i = a_idx[ia];
        int m1 = tab->m[i], n1 = tab->n[i];
        for (int ib = 0; ib < nb; ib++) {
            int j = b_idx[ib];
            int m2 = tab->m[j], n2 = tab->n[j];
            cheb_mul(&prod, &a->ch[i], &b->ch[j]);
            cheb_scale(&hprod, &prod, &half);
            cheb_scale(&nhprod, &prod, &nhalf);

            /* Two output frequencies: (m1+m2, n1+n2) and (m1-m2, n1-n2) */
            int om[2] = { m1 + m2, m1 - m2 };
            int on[2] = { n1 + n2, n1 - n2 };
            int sb[2] = { sp_base, sm_base };
            for (int t = 0; t < 2; t++) {
                if (out_par == SF_ODD && om[t] == 0 && on[t] == 0) continue;
                int sgn_sin = 1;
                int k = sf_canon(tab, om[t], on[t], &sgn_sin);
                if (k >= 0) {
                    int sgn = sb[t] * ((out_par == SF_ODD) ? sgn_sin : 1);
                    sf_add_mode(out, k, (sgn > 0) ? &hprod : &nhprod);
                } else {
                    cheb_wiener_norm(pnorm, &hprod);
                    mpfr_add(out->rem_0, out->rem_0, pnorm, MPFR_RNDU);
                    sf_sqrt_omega_any_upper(som, tab, om[t], on[t]);
                    mpfr_mul(tmp, pnorm, som, MPFR_RNDU);
                    mpfr_add(out->rem_12, out->rem_12, tmp, MPFR_RNDU);
                }
            }
        }
    }

    /* Rigorous remainder cross-terms */
    if (!mpfr_zero_p(a->rem_0) || !mpfr_zero_p(b->rem_0) ||
        !mpfr_zero_p(a->rem_12) || !mpfr_zero_p(b->rem_12)) {
        mpfr_t a0, a12, b0, b12;
        mpfr_init2(a0, IV_PREC); mpfr_init2(a12, IV_PREC);
        mpfr_init2(b0, IV_PREC); mpfr_init2(b12, IV_PREC);
        mpfr_set_si(a0, 0, MPFR_RNDU); mpfr_set_si(a12, 0, MPFR_RNDU);
        mpfr_set_si(b0, 0, MPFR_RNDU); mpfr_set_si(b12, 0, MPFR_RNDU);
        for (int ia = 0; ia < na; ia++) {
            int i = a_idx[ia];
            cheb_wiener_norm(pnorm, &a->ch[i]);
            mpfr_add(a0, a0, pnorm, MPFR_RNDU);
            mpfr_mul(tmp, pnorm, tab->sqrt_omega[i].hi, MPFR_RNDU);
            mpfr_add(a12, a12, tmp, MPFR_RNDU);
        }
        for (int ib = 0; ib < nb; ib++) {
            int j = b_idx[ib];
            cheb_wiener_norm(pnorm, &b->ch[j]);
            mpfr_add(b0, b0, pnorm, MPFR_RNDU);
            mpfr_mul(tmp, pnorm, tab->sqrt_omega[j].hi, MPFR_RNDU);
            mpfr_add(b12, b12, tmp, MPFR_RNDU);
        }
        mpfr_mul(tmp, a->rem_0, b0, MPFR_RNDU); mpfr_add(out->rem_0, out->rem_0, tmp, MPFR_RNDU);
        mpfr_mul(tmp, b->rem_0, a0, MPFR_RNDU); mpfr_add(out->rem_0, out->rem_0, tmp, MPFR_RNDU);
        mpfr_mul(tmp, a->rem_0, b->rem_0, MPFR_RNDU); mpfr_add(out->rem_0, out->rem_0, tmp, MPFR_RNDU);

        mpfr_mul(tmp, a->rem_12, b12, MPFR_RNDU); mpfr_add(out->rem_12, out->rem_12, tmp, MPFR_RNDU);
        mpfr_mul(tmp, b->rem_12, a12, MPFR_RNDU); mpfr_add(out->rem_12, out->rem_12, tmp, MPFR_RNDU);
        mpfr_mul(tmp, a->rem_12, b->rem_12, MPFR_RNDU); mpfr_add(out->rem_12, out->rem_12, tmp, MPFR_RNDU);
        mpfr_clear(a0); mpfr_clear(a12); mpfr_clear(b0); mpfr_clear(b12);
    }

    sf_copy(r, out);
    sf_free(out);
    mpfr_clear(pnorm); mpfr_clear(som); mpfr_clear(tmp);
    cheb_clear(&prod); cheb_clear(&hprod); cheb_clear(&nhprod);
    iv_clear(&half); iv_clear(&nhalf);
}

/* Rigorously sweep any tiny mode with ||c_i||_W < tol into rem_0 and rem_12 (100% outward-rounded!).
 * Prevents O(1e-25) dust modes from filling the box during Taylor compositions. */
static inline void sf_prune_to_rem(sf_field_t *f, const sf_table_t *tab, double tol) {
    mpfr_t w, tmp;
    mpfr_init2(w, IV_PREC); mpfr_init2(tmp, IV_PREC);
    for (int i = 1; i < tab->count; i++) {
        if (!f->active[i]) continue;
        cheb_wiener_norm(w, &f->ch[i]);
        if (mpfr_cmp_d(w, tol) < 0) {
            mpfr_add(f->rem_0, f->rem_0, w, MPFR_RNDU);
            mpfr_mul(tmp, w, tab->sqrt_omega[i].hi, MPFR_RNDU);
            mpfr_add(f->rem_12, f->rem_12, tmp, MPFR_RNDU);
            cheb_set_zero(&f->ch[i]);
            f->active[i] = 0;
        }
    }
    mpfr_clear(w); mpfr_clear(tmp);
}

/* Exact Banach-algebra composition exp(f) for EVEN field f with ||f||_{1/2} < 1 */
static inline void sf_exp_small(sf_field_t *out, const sf_table_t *tab, const sf_field_t *f, int K_exp) {
    iv_require(f->parity == SF_EVEN, "sf_exp_small requires EVEN field");
    sf_field_t *acc = sf_alloc(SF_EVEN);
    sf_field_t *pow_f = sf_alloc(SF_EVEN);
    iv_t one, k_iv, inv_k;
    iv_init(&one); iv_init(&k_iv); iv_init(&inv_k);
    iv_set_si(&one, 1);

    cheb_iv_t c1; cheb_init(&c1); cheb_set_const(&c1, &one);
    sf_add_mode(acc, 0, &c1);
    sf_add_mode(pow_f, 0, &c1);
    cheb_clear(&c1);

    for (int k = 1; k <= K_exp; k++) {
        sf_mul(pow_f, tab, pow_f, f);
        iv_set_si(&k_iv, k);
        iv_div(&inv_k, &one, &k_iv);
        sf_scale(pow_f, pow_f, &inv_k);
        sf_prune_to_rem(pow_f, tab, 1e-18);
        sf_add(acc, acc, pow_f);
    }

    /* Certified geometric tail in BOTH ell^1_0 and ell^1_{1/2} */
    mpfr_t n0, n12, ratio, fac, denom, rem;
    mpfr_init2(n0, IV_PREC); mpfr_init2(n12, IV_PREC);
    mpfr_init2(ratio, IV_PREC); mpfr_init2(fac, IV_PREC);
    mpfr_init2(denom, IV_PREC); mpfr_init2(rem, IV_PREC);
    sf_wiener_norms(n0, n12, tab, f);

    mpfr_t *norms[2] = { &n0, &n12 };
    mpfr_t *rems[2]  = { &acc->rem_0, &acc->rem_12 };
    for (int q = 0; q < 2; q++) {
        mpfr_div_ui(ratio, *norms[q], (unsigned long)(K_exp + 2), MPFR_RNDU);
        iv_require(mpfr_cmp_si(ratio, 1) < 0, "sf_exp_small norm too large");
        mpfr_set_si(fac, 1, MPFR_RNDU);
        for (int k = 1; k <= K_exp + 1; k++) {
            mpfr_mul(fac, fac, *norms[q], MPFR_RNDU);
            mpfr_div_ui(fac, fac, (unsigned long)k, MPFR_RNDU);
        }
        mpfr_ui_sub(denom, 1UL, ratio, MPFR_RNDD);
        mpfr_div(rem, fac, denom, MPFR_RNDU);
        mpfr_add(*rems[q], *rems[q], rem, MPFR_RNDU);
    }

    sf_copy(out, acc);
    sf_free(acc); sf_free(pow_f);
    iv_clear(&one); iv_clear(&k_iv); iv_clear(&inv_k);
    mpfr_clear(n0); mpfr_clear(n12); mpfr_clear(ratio); mpfr_clear(fac); mpfr_clear(denom); mpfr_clear(rem);
}

/* Exact Banach-algebra composition 1 / (1 + g) for EVEN field g with ||g||_{1/2} < 1 */
static inline void sf_inv_1_plus(sf_field_t *out, const sf_table_t *tab, const sf_field_t *g, int K_inv) {
    iv_require(g->parity == SF_EVEN, "sf_inv_1_plus requires EVEN field");
    mpfr_t n0, n12, denom, rem;
    mpfr_init2(n0, IV_PREC); mpfr_init2(n12, IV_PREC);
    mpfr_init2(denom, IV_PREC); mpfr_init2(rem, IV_PREC);
    sf_wiener_norms(n0, n12, tab, g);
    iv_require(mpfr_cmp_si(n12, 1) < 0, "sf_inv_1_plus ||g||_{1/2} >= 1!");

    sf_field_t *ng = sf_alloc(SF_EVEN);
    sf_field_t *acc = sf_alloc(SF_EVEN);
    sf_field_t *pow_ng = sf_alloc(SF_EVEN);
    iv_t one, neg1; iv_init(&one); iv_init(&neg1);
    iv_set_si(&one, 1); iv_set_si(&neg1, -1);
    sf_scale(ng, g, &neg1);

    cheb_iv_t c1; cheb_init(&c1); cheb_set_const(&c1, &one);
    sf_add_mode(acc, 0, &c1);
    sf_add_mode(pow_ng, 0, &c1);
    cheb_clear(&c1);

    for (int k = 1; k <= K_inv; k++) {
        sf_mul(pow_ng, tab, pow_ng, ng);
        sf_prune_to_rem(pow_ng, tab, 1e-18);
        sf_add(acc, acc, pow_ng);
    }

    mpfr_pow_ui(rem, n0, (unsigned long)(K_inv + 1), MPFR_RNDU);
    mpfr_ui_sub(denom, 1UL, n0, MPFR_RNDD);
    mpfr_div(rem, rem, denom, MPFR_RNDU);
    mpfr_add(acc->rem_0, acc->rem_0, rem, MPFR_RNDU);

    mpfr_pow_ui(rem, n12, (unsigned long)(K_inv + 1), MPFR_RNDU);
    mpfr_ui_sub(denom, 1UL, n12, MPFR_RNDD);
    mpfr_div(rem, rem, denom, MPFR_RNDU);
    mpfr_add(acc->rem_12, acc->rem_12, rem, MPFR_RNDU);

    sf_copy(out, acc);
    sf_free(ng); sf_free(acc); sf_free(pow_ng);
    iv_clear(&one); iv_clear(&neg1);
    mpfr_clear(n0); mpfr_clear(n12); mpfr_clear(denom); mpfr_clear(rem);
}

/* Multiply every Fourier mode of f by a purely radial Chebyshev polynomial c(s) (no angular coupling!) */
static inline void sf_mul_cheb(sf_field_t *out, const sf_table_t *tab,
                               const sf_field_t *f, const cheb_iv_t *c) {
    if (out != f) sf_copy(out, f);
    for (int i = 0; i < tab->count; i++) {
        if (out->active[i]) cheb_mul(&out->ch[i], &out->ch[i], c);
    }
    mpfr_t cw; mpfr_init2(cw, IV_PREC);
    cheb_wiener_norm(cw, c);
    mpfr_mul(out->rem_0, out->rem_0, cw, MPFR_RNDU);
    mpfr_mul(out->rem_12, out->rem_12, cw, MPFR_RNDU);
    mpfr_clear(cw);
}

#endif /* STELLARATOR_SF_FIELD_IV_H */
