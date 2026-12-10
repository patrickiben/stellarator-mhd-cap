/*
 * witness_iv.h — 192-bit Outward-Rounded MPFR Witness Loader & Endpoint Enforcement
 * for 3D Sharp-Boundary (MRxMHD) Stellarator Equilibria.
 */

#ifndef STELLARATOR_WITNESS_IV_H
#define STELLARATOR_WITNESS_IV_H

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "sf_field_iv.h"

typedef struct {
    iv_t r1, r2, R_eff, Bth_p, Bz_p, Bz_m, eps1, eps2, kappa_tor, S;
    int is_shell_core;
    sf_table_t tab;
    sf_field_t *eta;    /* EVEN, const in s */
    sf_field_t *w;      /* EVEN, const in s */
    sf_field_t *hp;     /* EVEN on A_+ = [0, S] */
    sf_field_t *hm;     /* EVEN on A_- = [-S, 0] */
    sf_field_t *phip;   /* ODD on A_+ */
    sf_field_t *phim;   /* ODD on A_- */
    cheb_iv_t es_p, e2s_p, es_m, e2s_m;
} witness_t;

static inline void expect_token(FILE *fp, const char *tok) {
    char buf[64];
    iv_require(fscanf(fp, "%63s", buf) == 1 && strcmp(buf, tok) == 0, tok);
}

static inline void read_iv_str(FILE *fp, iv_t *out) {
    char buf[128];
    iv_require(fscanf(fp, "%127s", buf) == 1, "read_iv_str eof");
    iv_set_str(out, buf);
}

static inline void load_cheb_field(FILE *fp, const char *tag, sf_field_t *f, const sf_table_t *tab) {
    expect_token(fp, tag);
    int cnt = 0;
    iv_require(fscanf(fp, "%d", &cnt) == 1 && cnt >= 0, "load_cheb_field cnt");
    cheb_iv_t ch; cheb_init(&ch);
    for (int i = 0; i < cnt; i++) {
        int m, n;
        iv_require(fscanf(fp, "%d %d", &m, &n) == 2, "load_cheb_field m n");
        cheb_set_zero(&ch);
        for (int p = 0; p < CHEB_N; p++) read_iv_str(fp, &ch.c[p]);
        int sg = 1;
        int idx = sf_canon(tab, m, n, &sg);
        iv_require(idx > 0, "witness mode must be nonzero and inside SF box");
        if (f->parity == SF_ODD && sg < 0) {
            iv_t neg1; iv_init(&neg1); iv_set_si(&neg1, -1);
            cheb_scale(&ch, &ch, &neg1);
            iv_clear(&neg1);
        }
        sf_add_mode(f, idx, &ch);
    }
    cheb_clear(&ch);
}

/* Adjust c[0], c[1] of a Chebyshev polynomial so f(-1) == val_l and f(+1) == val_r identically! */
static inline void enforce_cheb_endpoints(cheb_iv_t *f, const iv_t *val_l, const iv_t *val_r) {
    iv_t cur_l, cur_r, d_l, d_r, sum, diff, half;
    iv_init(&cur_l); iv_init(&cur_r); iv_init(&d_l); iv_init(&d_r);
    iv_init(&sum); iv_init(&diff); iv_init(&half);
    iv_set_frac_si(&half, 1, 2);
    cheb_eval_left(&cur_l, f);
    cheb_eval_right(&cur_r, f);
    iv_sub(&d_l, val_l, &cur_l);
    iv_sub(&d_r, val_r, &cur_r);
    iv_add(&sum, &d_r, &d_l); iv_mul(&sum, &sum, &half);
    iv_sub(&diff, &d_r, &d_l); iv_mul(&diff, &diff, &half);
    iv_add(&f->c[0], &f->c[0], &sum);
    iv_add(&f->c[1], &f->c[1], &diff);
    iv_clear(&cur_l); iv_clear(&cur_r); iv_clear(&d_l); iv_clear(&d_r);
    iv_clear(&sum); iv_clear(&diff); iv_clear(&half);
}

static inline void witness_load(witness_t *W, const char *path) {
    FILE *fp = fopen(path, "r");
    iv_require(fp != NULL, "cannot open witness file");

    iv_init(&W->r1); iv_init(&W->r2); iv_init(&W->R_eff);
    iv_init(&W->Bth_p); iv_init(&W->Bz_p); iv_init(&W->Bz_m);
    iv_init(&W->eps1); iv_init(&W->eps2); iv_init(&W->kappa_tor); iv_init(&W->S);

    expect_token(fp, "PARAMS");
    read_iv_str(fp, &W->r1); read_iv_str(fp, &W->r2); read_iv_str(fp, &W->R_eff);
    read_iv_str(fp, &W->Bth_p); read_iv_str(fp, &W->Bz_p); read_iv_str(fp, &W->Bz_m);
    read_iv_str(fp, &W->eps1); read_iv_str(fp, &W->eps2); read_iv_str(fp, &W->kappa_tor);
    iv_require(fscanf(fp, "%d", &W->is_shell_core) == 1, "read is_shell_core");

    /* [REPAIR D2] Exact geometric & sign invariant guards required by downstream hardcoded constants:
     * r1 == 1, r2 == 2 (e^{s_max} = 2, e^{2 s_max} = 4, r_0 = 1/2),
     * 0 < R_eff <= 2 (K_min >= 1/2, mu_min >= 1/4),
     * Bth_p >= 0, Bz_p > 0, Bz_m > 0, kappa_tor >= 0 (used via .hi as magnitude bounds). */
    iv_require(mpfr_cmp_si(W->r1.lo, 1) == 0 && mpfr_cmp_si(W->r1.hi, 1) == 0, "witness_load requires exact r1 == 1");
    iv_require(mpfr_cmp_si(W->r2.lo, 2) == 0 && mpfr_cmp_si(W->r2.hi, 2) == 0, "witness_load requires exact r2 == 2");
    iv_require(mpfr_sgn(W->R_eff.lo) > 0 && mpfr_cmp_si(W->R_eff.hi, 2) <= 0, "witness_load requires 0 < R_eff <= 2");
    iv_require(mpfr_sgn(W->Bth_p.lo) >= 0, "witness_load requires Bth_p >= 0");
    iv_require(mpfr_sgn(W->Bz_p.lo) > 0 && mpfr_sgn(W->Bz_m.lo) > 0, "witness_load requires Bz_p > 0 and Bz_m > 0");
    iv_require(mpfr_sgn(W->kappa_tor.lo) >= 0, "witness_load requires kappa_tor >= 0");
    iv_require(W->is_shell_core == 0 || W->is_shell_core == 1, "witness_load invalid is_shell_core");
    iv_require(W->is_shell_core == 1 || mpfr_zero_p(W->kappa_tor.hi),
               "witness_load: solid-core Bessel BC requires kappa_tor == 0");

    iv_t rat; iv_init(&rat); iv_div(&rat, &W->r2, &W->r1); iv_log(&W->S, &rat); iv_clear(&rat);
    sf_table_init(&W->tab, &W->R_eff);

    W->eta = sf_alloc(SF_EVEN); W->w = sf_alloc(SF_EVEN);
    W->hp = sf_alloc(SF_EVEN); W->hm = sf_alloc(SF_EVEN);
    W->phip = sf_alloc(SF_ODD); W->phim = sf_alloc(SF_ODD);

    /* Wall w = eps1 cos(2t+p) + eps2 cos(-3t+2p) */
    int sg = 1;
    int i21 = sf_canon(&W->tab, 2, 1, &sg);
    int i3m2 = sf_canon(&W->tab, -3, 2, &sg);
    cheb_iv_t ch; cheb_init(&ch);
    cheb_set_const(&ch, &W->eps1); sf_add_mode(W->w, i21, &ch);
    cheb_set_const(&ch, &W->eps2); sf_add_mode(W->w, i3m2, &ch);

    expect_token(fp, "ETA_COUNT");
    int neta = 0; iv_require(fscanf(fp, "%d", &neta) == 1, "neta");
    iv_t val; iv_init(&val);
    for (int i = 0; i < neta; i++) {
        int m, n; iv_require(fscanf(fp, "%d %d", &m, &n) == 2, "eta m n");
        read_iv_str(fp, &val);
        int idx = sf_canon(&W->tab, m, n, &sg);
        iv_require(idx > 0, "eta mode invalid");
        cheb_set_const(&ch, &val);
        sf_add_mode(W->eta, idx, &ch);
    }
    load_cheb_field(fp, "HP_COUNT", W->hp, &W->tab);
    load_cheb_field(fp, "HM_COUNT", W->hm, &W->tab);
    load_cheb_field(fp, "PHIP_COUNT", W->phip, &W->tab);
    load_cheb_field(fp, "PHIM_COUNT", W->phim, &W->tab);
    fclose(fp);

    /* Enforce exact zero-(0,0)-mode invariant and boundary interpolation: hp(0)=eta, hp(S)=w; hm(-S)=0, hm(0)=eta! */
    iv_require(!W->eta->active[0] && !W->w->active[0] && !W->hp->active[0] && !W->hm->active[0]
               && !W->phip->active[0] && !W->phim->active[0], "witness_load forbids (0,0) mode");
    iv_t zero; iv_init(&zero); iv_set_si(&zero, 0);
    for (int i = 1; i < W->tab.count; i++) {
        if (W->eta->active[i] || W->w->active[i] || W->hp->active[i]) {
            const iv_t *el = W->eta->active[i] ? &W->eta->ch[i].c[0] : &zero;
            const iv_t *wr = W->w->active[i]   ? &W->w->ch[i].c[0]   : &zero;
            if (!W->hp->active[i]) { cheb_set_zero(&W->hp->ch[i]); W->hp->active[i] = 1; }
            enforce_cheb_endpoints(&W->hp->ch[i], el, wr);
        }
        if (W->eta->active[i] || W->hm->active[i]) {
            const iv_t *er = W->eta->active[i] ? &W->eta->ch[i].c[0] : &zero;
            if (!W->hm->active[i]) { cheb_set_zero(&W->hm->ch[i]); W->hm->active[i] = 1; }
            enforce_cheb_endpoints(&W->hm->ch[i], &zero, er);
        }
    }

    /* Precompute exact e^s, e^{2s} Chebyshev enclosures on A_+=[0,S] and A_-=[-S,0] */
    cheb_init(&W->es_p); cheb_init(&W->e2s_p); cheb_init(&W->es_m); cheb_init(&W->e2s_m);
    iv_t half_S, neg_half_S, neg_S, half;
    iv_init(&half_S); iv_init(&neg_half_S); iv_init(&neg_S); iv_init(&half);
    iv_set_frac_si(&half, 1, 2);
    iv_mul(&half_S, &W->S, &half);
    iv_neg(&neg_half_S, &half_S);
    iv_neg(&neg_S, &W->S);
    cheb_exp_affine(&W->es_p, &half_S, &half_S);
    cheb_exp_affine(&W->e2s_p, &W->S, &W->S);
    cheb_exp_affine(&W->es_m, &neg_half_S, &half_S);
    cheb_exp_affine(&W->e2s_m, &neg_S, &W->S);

    iv_clear(&half_S); iv_clear(&neg_half_S); iv_clear(&neg_S); iv_clear(&half);
    iv_clear(&val); iv_clear(&zero); cheb_clear(&ch);
}

static inline void witness_clear(witness_t *W) {
    sf_free(W->eta); sf_free(W->w); sf_free(W->hp); sf_free(W->hm);
    sf_free(W->phip); sf_free(W->phim);
    cheb_clear(&W->es_p); cheb_clear(&W->e2s_p); cheb_clear(&W->es_m); cheb_clear(&W->e2s_m);
    sf_table_clear(&W->tab);
    iv_clear(&W->r1); iv_clear(&W->r2); iv_clear(&W->R_eff);
    iv_clear(&W->Bth_p); iv_clear(&W->Bz_p); iv_clear(&W->Bz_m);
    iv_clear(&W->eps1); iv_clear(&W->eps2); iv_clear(&W->kappa_tor); iv_clear(&W->S);
}

#endif /* STELLARATOR_WITNESS_IV_H */
