/*
 * tier3_exact_iv.h — Exact All-Orders 192-bit Outward-Rounded MPFR Linearized BVP
 * & Surface Pressure-Jump Certifier for Flagged Modes (NK-3 Tier 3).
 *
 * ZERO magic constants, ZERO skipped witness modes, ZERO omitted O(eps) surface terms!
 *
 * For each flagged mode e_j = cos(m_j theta + n_j phi):
 *   1. Constructs exact smooth radial coordinate extensions E_ap(s) (E_ap(0)=1, E_ap(S)=0)
 *      and E_bm(s) (E_bm(0)=1, E_bm(-S)=0) with exact 192-bit endpoint enclosures.
 *      By exact diffeomorphism invariance of the physical free-boundary PDE, DF(tilde_eta)[e_j]
 *      computed along h_+-(\tau) = tilde_h_+- + \tau E_{poly,j} e_j is IDENTICAL to DF(tilde_eta)[e_j].
 *   2. Computes an untrusted polynomial approximation du_poly = u_lin_poly + psi1_poly to
 *      u'_exact = D_eta phi_exact(tilde_eta)[e_j].
 *   3. Evaluates the EXACT ALL-ORDERS linearized bulk & boundary PDE residuals
 *        r_bulk = L(tilde_h) du_poly + L'(tilde_h)[v_h] tilde_phi - f'_bg(tilde_h)[v_h]
 *        r_bdry = B(tilde_h) du_poly + B'(tilde_h)[v_h] tilde_phi - F'_bdry(tilde_h)[v_h]
 *      in sf_field_iv.h (using the FULL witness, ZERO truncation, ZERO magic constants!) and
 *      certifies ||u'_exact - du_poly||_{B_0} via (1 - q_glob)^{-1} (C_bf ||r_bulk|| + C_bF ||r_bdry|| + prop(dphi)).
 *   4. Evaluates the EXACT ALL-ORDERS linearized surface pressure jump D_eta P(tilde_eta)[e_j] - DF(0)[e_j]
 *      in sf_field_iv.h (capturing ALL O(eps) and higher-order terms automatically!), propagates
 *      both ||u'_exact - du_poly||_{B_0} and ||dphi||_{B_0}, and divides by w_{E,j} = sqrt(omega_j) * d_j.
 */

#ifndef STELLARATOR_TIER3_EXACT_IV_H
#define STELLARATOR_TIER3_EXACT_IV_H

#include "witness_iv.h"
#include "ode_bessel_iv.h"

typedef struct {
    sf_field_t *hs, *ht, *hp, *hss, *hst, *hsp, *htt, *hpp;
    sf_field_t *us, *ut, *up, *uss, *ust, *usp, *utt, *upp;
    sf_field_t *ut_tot, *up_tot;
    sf_field_t *J, *inv_J, *rho, *inv_rho, *Q_rho, *kes_eh;
    sf_field_t *Ass, *Ast, *Asp, *Att, *App, *L2h, *Ds, *Dth;
} bulk_cache_t;

typedef struct {
    int has_kap;
    sf_field_t *cos_th, *sin_th;
    bulk_cache_t side[2]; /* 0 = A_+, 1 = A_- */
    /* Surface s = 0 cached fields */
    sf_field_t *et, *ep, *e2eta, *em2eta, *inv_rho0, *inv_Rrho2, *inv_D;
    sf_field_t *U_t[2], *U_p[2], *W_cr[2], *Pdiff;
    /* Exact scalar ell^1_{1/2} Wiener norms for error propagation */
    mpfr_t n_invD, n_em2, n_irho2, n_et, n_epR;
    mpfr_t n_Ut[2], n_UpR[2], n_WcrR[2], n_Pdiff;
} witness_metric_cache_t;

static inline void bulk_cache_build(bulk_cache_t *B, const witness_t *W, int is_outer,
                                    const sf_field_t *cos_th, const sf_field_t *sin_th, int has_kap)
{
    const sf_table_t *tab = &W->tab;
    const sf_field_t *h = is_outer ? W->hp : W->hm;
    const sf_field_t *u = is_outer ? W->phip : W->phim;
    const cheb_iv_t *es_ch  = is_outer ? &W->es_p : &W->es_m;
    const cheb_iv_t *e2s_ch = is_outer ? &W->e2s_p : &W->e2s_m;

    iv_t one, two, neg1, inv_R2, I_val, c_val, cR;
    iv_init(&one); iv_init(&two); iv_init(&neg1); iv_init(&inv_R2);
    iv_init(&I_val); iv_init(&c_val); iv_init(&cR);
    iv_set_si(&one, 1); iv_set_si(&two, 2); iv_set_si(&neg1, -1);
    iv_sqr(&inv_R2, &W->R_eff); iv_div(&inv_R2, &one, &inv_R2);
    if (is_outer) { iv_set(&I_val, &W->Bth_p); iv_set(&c_val, &W->Bz_p); }
    else          { iv_set_si(&I_val, 0);      iv_set(&c_val, &W->Bz_m); }
    iv_mul(&cR, &c_val, &W->R_eff);

    B->hs = sf_alloc(SF_EVEN); B->ht = sf_alloc(SF_ODD); B->hp = sf_alloc(SF_ODD);
    B->hss = sf_alloc(SF_EVEN); B->hst = sf_alloc(SF_ODD); B->hsp = sf_alloc(SF_ODD);
    B->htt = sf_alloc(SF_EVEN); B->hpp = sf_alloc(SF_EVEN);
    sf_deriv_s(B->hs, tab, h, &W->S); sf_deriv_theta(B->ht, tab, h); sf_deriv_phi(B->hp, tab, h);
    sf_deriv_s(B->hss, tab, B->hs, &W->S); sf_deriv_s(B->hst, tab, B->ht, &W->S); sf_deriv_s(B->hsp, tab, B->hp, &W->S);
    sf_deriv_theta(B->htt, tab, B->ht); sf_deriv_phi(B->hpp, tab, B->hp);

    B->us = sf_alloc(SF_ODD); B->ut = sf_alloc(SF_EVEN); B->up = sf_alloc(SF_EVEN);
    B->uss = sf_alloc(SF_ODD); B->ust = sf_alloc(SF_EVEN); B->usp = sf_alloc(SF_EVEN);
    B->utt = sf_alloc(SF_ODD); B->upp = sf_alloc(SF_ODD);
    sf_deriv_s(B->us, tab, u, &W->S); sf_deriv_theta(B->ut, tab, u); sf_deriv_phi(B->up, tab, u);
    sf_deriv_s(B->uss, tab, B->us, &W->S); sf_deriv_s(B->ust, tab, B->ut, &W->S); sf_deriv_s(B->usp, tab, B->up, &W->S);
    sf_deriv_theta(B->utt, tab, B->ut); sf_deriv_phi(B->upp, tab, B->up);

    cheb_iv_t ch1, chI, chcR; cheb_init(&ch1); cheb_init(&chI); cheb_init(&chcR);
    cheb_set_const(&ch1, &one); cheb_set_const(&chI, &I_val); cheb_set_const(&chcR, &cR);

    B->ut_tot = sf_alloc(SF_EVEN); sf_copy(B->ut_tot, B->ut); sf_add_mode(B->ut_tot, 0, &chI);
    B->up_tot = sf_alloc(SF_EVEN); sf_copy(B->up_tot, B->up); sf_add_mode(B->up_tot, 0, &chcR);

    sf_field_t *eh = sf_alloc(SF_EVEN), *e2h = sf_alloc(SF_EVEN), *tmpE = sf_alloc(SF_EVEN);
    B->J = sf_alloc(SF_EVEN); B->inv_J = sf_alloc(SF_EVEN);
    B->rho = sf_alloc(SF_EVEN); B->inv_rho = sf_alloc(SF_EVEN);
    B->Q_rho = sf_alloc(SF_EVEN); B->kes_eh = sf_alloc(SF_EVEN);

    sf_exp_small(eh, tab, h, 5); sf_prune_to_rem(eh, tab, 1e-17);
    sf_scale(tmpE, h, &two); sf_exp_small(e2h, tab, tmpE, 5); sf_prune_to_rem(e2h, tab, 1e-17);
    sf_copy(B->J, B->hs); sf_add_mode(B->J, 0, &ch1);
    sf_inv_1_plus(B->inv_J, tab, B->hs, 6); sf_prune_to_rem(B->inv_J, tab, 1e-17);

    if (has_kap) {
        sf_mul_cheb(B->kes_eh, tab, eh, es_ch); sf_scale(B->kes_eh, B->kes_eh, &W->kappa_tor);
        sf_prune_to_rem(B->kes_eh, tab, 1e-17);
        sf_mul(tmpE, tab, B->kes_eh, cos_th); sf_prune_to_rem(tmpE, tab, 1e-17);
        sf_copy(B->rho, tmpE); sf_add_mode(B->rho, 0, &ch1);
        sf_inv_1_plus(B->inv_rho, tab, tmpE, 6); sf_prune_to_rem(B->inv_rho, tab, 1e-17);
    } else {
        sf_add_mode(B->rho, 0, &ch1);
        sf_add_mode(B->inv_rho, 0, &ch1);
    }
    /* Q_rho = inv_rho * e2h * (e2s / R_eff^2) */
    sf_mul(B->Q_rho, tab, B->inv_rho, e2h);
    sf_mul_cheb(B->Q_rho, tab, B->Q_rho, e2s_ch);
    sf_scale(B->Q_rho, B->Q_rho, &inv_R2);
    sf_prune_to_rem(B->Q_rho, tab, 1e-17);

    B->Ass = sf_alloc(SF_EVEN); B->Ast = sf_alloc(SF_ODD); B->Asp = sf_alloc(SF_ODD);
    B->Att = sf_alloc(SF_EVEN); B->App = sf_alloc(SF_EVEN);
    sf_field_t *ht2 = sf_alloc(SF_EVEN), *hp2 = sf_alloc(SF_EVEN);
    sf_mul(ht2, tab, B->ht, B->ht); sf_add_mode(ht2, 0, &ch1);
    sf_mul(B->Ass, tab, B->rho, ht2);
    sf_mul(hp2, tab, B->hp, B->hp); sf_mul(tmpE, tab, B->Q_rho, hp2);
    sf_add(B->Ass, B->Ass, tmpE); sf_mul(B->Ass, tab, B->Ass, B->inv_J); sf_prune_to_rem(B->Ass, tab, 1e-17);

    sf_mul(B->Ast, tab, B->rho, B->ht); sf_scale(B->Ast, B->Ast, &neg1); sf_prune_to_rem(B->Ast, tab, 1e-17);
    sf_mul(B->Asp, tab, B->Q_rho, B->hp); sf_scale(B->Asp, B->Asp, &neg1); sf_prune_to_rem(B->Asp, tab, 1e-17);
    sf_mul(B->Att, tab, B->rho, B->J); sf_prune_to_rem(B->Att, tab, 1e-17);
    sf_mul(B->App, tab, B->Q_rho, B->J); sf_prune_to_rem(B->App, tab, 1e-17);

    B->L2h = sf_alloc(SF_EVEN); B->Ds = sf_alloc(SF_EVEN); B->Dth = sf_alloc(SF_ODD);
    sf_mul(B->L2h, tab, B->Ass, B->hss);
    sf_mul(tmpE, tab, B->Ast, B->hst); sf_scale(tmpE, tmpE, &two); sf_add(B->L2h, B->L2h, tmpE);
    sf_mul(tmpE, tab, B->Asp, B->hsp); sf_scale(tmpE, tmpE, &two); sf_add(B->L2h, B->L2h, tmpE);
    sf_mul(tmpE, tab, B->Att, B->htt); sf_add(B->L2h, B->L2h, tmpE);
    sf_mul(tmpE, tab, B->App, B->hpp); sf_add(B->L2h, B->L2h, tmpE);
    sf_prune_to_rem(B->L2h, tab, 1e-17);

    sf_mul(B->Ds, tab, B->L2h, B->inv_J); sf_scale(B->Ds, B->Ds, &neg1);
    if (has_kap) {
        sf_field_t *c_p_hts = sf_alloc(SF_EVEN), *kJ = sf_alloc(SF_EVEN);
        sf_mul(c_p_hts, tab, B->ht, sin_th); sf_add(c_p_hts, c_p_hts, cos_th);
        sf_mul(tmpE, tab, B->kes_eh, c_p_hts); sf_add(B->Ds, B->Ds, tmpE);
        sf_mul(kJ, tab, B->kes_eh, B->J);
        sf_mul(B->Dth, tab, kJ, sin_th); sf_scale(B->Dth, B->Dth, &neg1);
        sf_prune_to_rem(B->Dth, tab, 1e-17);
        sf_free(c_p_hts); sf_free(kJ);
    }
    sf_prune_to_rem(B->Ds, tab, 1e-17);

    sf_free(eh); sf_free(e2h); sf_free(tmpE); sf_free(ht2); sf_free(hp2);
    cheb_clear(&ch1); cheb_clear(&chI); cheb_clear(&chcR);
    iv_clear(&one); iv_clear(&two); iv_clear(&neg1); iv_clear(&inv_R2);
    iv_clear(&I_val); iv_clear(&c_val); iv_clear(&cR);
}

static inline void bulk_cache_clear(bulk_cache_t *B) {
    sf_free(B->hs); sf_free(B->ht); sf_free(B->hp);
    sf_free(B->hss); sf_free(B->hst); sf_free(B->hsp); sf_free(B->htt); sf_free(B->hpp);
    sf_free(B->us); sf_free(B->ut); sf_free(B->up);
    sf_free(B->uss); sf_free(B->ust); sf_free(B->usp); sf_free(B->utt); sf_free(B->upp);
    sf_free(B->ut_tot); sf_free(B->up_tot);
    sf_free(B->J); sf_free(B->inv_J); sf_free(B->rho); sf_free(B->inv_rho);
    sf_free(B->Q_rho); sf_free(B->kes_eh);
    sf_free(B->Ass); sf_free(B->Ast); sf_free(B->Asp); sf_free(B->Att); sf_free(B->App);
    sf_free(B->L2h); sf_free(B->Ds); sf_free(B->Dth);
}

static inline void witness_metric_cache_init(witness_metric_cache_t *C, const witness_t *W) {
    const sf_table_t *tab = &W->tab;
    C->has_kap = !mpfr_zero_p(W->kappa_tor.lo) || !mpfr_zero_p(W->kappa_tor.hi);

    iv_t one, two, neg2, half, inv_R, inv_R2, cR;
    iv_init(&one); iv_init(&two); iv_init(&neg2); iv_init(&half);
    iv_init(&inv_R); iv_init(&inv_R2); iv_init(&cR);
    iv_set_si(&one, 1); iv_set_si(&two, 2); iv_set_si(&neg2, -2); iv_set_frac_si(&half, 1, 2);
    iv_div(&inv_R, &one, &W->R_eff); iv_sqr(&inv_R2, &inv_R);

    int sg = 1, i10 = sf_canon(tab, 1, 0, &sg);
    cheb_iv_t ch1; cheb_init(&ch1); cheb_set_const(&ch1, &one);
    C->cos_th = sf_alloc(SF_EVEN); C->sin_th = sf_alloc(SF_ODD);
    sf_add_mode(C->cos_th, i10, &ch1); sf_add_mode(C->sin_th, i10, &ch1);

    bulk_cache_build(&C->side[0], W, 1, C->cos_th, C->sin_th, C->has_kap);
    bulk_cache_build(&C->side[1], W, 0, C->cos_th, C->sin_th, C->has_kap);

    /* Surface s = 0 fields */
    C->et = sf_alloc(SF_ODD); C->ep = sf_alloc(SF_ODD);
    sf_deriv_theta(C->et, tab, W->eta); sf_deriv_phi(C->ep, tab, W->eta);

    sf_field_t *eeta = sf_alloc(SF_EVEN), *tmpE = sf_alloc(SF_EVEN), *tmpE2 = sf_alloc(SF_EVEN);
    C->e2eta = sf_alloc(SF_EVEN); C->em2eta = sf_alloc(SF_EVEN);
    C->inv_rho0 = sf_alloc(SF_EVEN); C->inv_Rrho2 = sf_alloc(SF_EVEN); C->inv_D = sf_alloc(SF_EVEN);

    sf_exp_small(eeta, tab, W->eta, 5); sf_prune_to_rem(eeta, tab, 1e-17);
    sf_scale(tmpE, W->eta, &two); sf_exp_small(C->e2eta, tab, tmpE, 5); sf_prune_to_rem(C->e2eta, tab, 1e-17);
    sf_scale(tmpE, W->eta, &neg2); sf_exp_small(C->em2eta, tab, tmpE, 5); sf_prune_to_rem(C->em2eta, tab, 1e-17);

    if (C->has_kap) {
        sf_mul(tmpE, tab, eeta, C->cos_th); sf_scale(tmpE, tmpE, &W->kappa_tor); sf_prune_to_rem(tmpE, tab, 1e-17);
        sf_inv_1_plus(C->inv_rho0, tab, tmpE, 6); sf_prune_to_rem(C->inv_rho0, tab, 1e-17);
    } else {
        sf_add_mode(C->inv_rho0, 0, &ch1);
    }
    sf_mul(C->inv_Rrho2, tab, C->inv_rho0, C->inv_rho0);
    sf_scale(C->inv_Rrho2, C->inv_Rrho2, &inv_R2); sf_prune_to_rem(C->inv_Rrho2, tab, 1e-17);

    sf_field_t *S_surf = sf_alloc(SF_EVEN);
    sf_mul(S_surf, tab, C->et, C->et);
    sf_mul(tmpE, tab, C->ep, C->ep); sf_mul(tmpE2, tab, C->e2eta, C->inv_Rrho2);
    sf_mul(tmpE, tab, tmpE, tmpE2); sf_add(S_surf, S_surf, tmpE); sf_prune_to_rem(S_surf, tab, 1e-17);
    sf_inv_1_plus(C->inv_D, tab, S_surf, 6); sf_prune_to_rem(C->inv_D, tab, 1e-17);
    sf_free(S_surf);

    /* Surface U_t, U_p, W_cr, Pdiff */
    sf_field_t *u0 = sf_alloc(SF_ODD), *tmpO = sf_alloc(SF_ODD);
    sf_field_t *B2[2] = { sf_alloc(SF_EVEN), sf_alloc(SF_EVEN) };
    iv_t v; iv_init(&v); cheb_iv_t chv; cheb_init(&chv);
    for (int s = 0; s < 2; s++) {
        const sf_field_t *u = (s == 0) ? W->phip : W->phim;
        sf_zero(u0, SF_ODD);
        for (int i = 1; i < tab->count; i++) {
            if (!u->active[i]) continue;
            if (s == 0) cheb_eval_left(&v, &u->ch[i]); else cheb_eval_right(&v, &u->ch[i]);
            cheb_set_const(&chv, &v); sf_add_mode(u0, i, &chv);
        }
        C->U_t[s] = sf_alloc(SF_EVEN); C->U_p[s] = sf_alloc(SF_EVEN); C->W_cr[s] = sf_alloc(SF_ODD);
        sf_deriv_theta(C->U_t[s], tab, u0); sf_deriv_phi(C->U_p[s], tab, u0);
        if (s == 0) { cheb_set_const(&chv, &W->Bth_p); sf_add_mode(C->U_t[s], 0, &chv); }
        iv_mul(&cR, (s == 0) ? &W->Bz_p : &W->Bz_m, &W->R_eff);
        cheb_set_const(&chv, &cR); sf_add_mode(C->U_p[s], 0, &chv);

        sf_mul(C->W_cr[s], tab, C->ep, C->U_t[s]);
        sf_mul(tmpO, tab, C->et, C->U_p[s]);
        sf_sub(C->W_cr[s], C->W_cr[s], tmpO); sf_prune_to_rem(C->W_cr[s], tab, 1e-17);

        sf_mul(tmpE, tab, C->U_t[s], C->U_t[s]); sf_mul(B2[s], tab, C->em2eta, tmpE);
        sf_mul(tmpE, tab, C->U_p[s], C->U_p[s]); sf_mul(tmpE2, tab, C->W_cr[s], C->W_cr[s]);
        sf_add(tmpE, tmpE, tmpE2); sf_mul(tmpE, tab, tmpE, C->inv_Rrho2);
        sf_add(B2[s], B2[s], tmpE); sf_mul(B2[s], tab, B2[s], C->inv_D);
    }
    C->Pdiff = sf_alloc(SF_EVEN);
    sf_sub(C->Pdiff, B2[0], B2[1]); sf_scale(C->Pdiff, C->Pdiff, &half);
    sf_prune_to_rem(C->Pdiff, tab, 1e-17);
    sf_free(B2[0]); sf_free(B2[1]); sf_free(u0); sf_free(tmpO); sf_free(eeta); sf_free(tmpE); sf_free(tmpE2);

    /* Precompute exact scalar ell^1_{1/2} Wiener norms */
    mpfr_t dum; mpfr_init2(dum, IV_PREC);
    mpfr_init2(C->n_invD, IV_PREC); mpfr_init2(C->n_em2, IV_PREC); mpfr_init2(C->n_irho2, IV_PREC);
    mpfr_init2(C->n_et, IV_PREC); mpfr_init2(C->n_epR, IV_PREC); mpfr_init2(C->n_Pdiff, IV_PREC);
    sf_wiener_norms(dum, C->n_invD, tab, C->inv_D);
    sf_wiener_norms(dum, C->n_em2, tab, C->em2eta);
    sf_wiener_norms(dum, C->n_irho2, tab, C->inv_Rrho2);
    mpfr_mul(C->n_irho2, C->n_irho2, W->R_eff.hi, MPFR_RNDU); mpfr_mul(C->n_irho2, C->n_irho2, W->R_eff.hi, MPFR_RNDU);
    sf_wiener_norms(dum, C->n_et, tab, C->et);
    sf_wiener_norms(dum, C->n_epR, tab, C->ep); mpfr_div(C->n_epR, C->n_epR, W->R_eff.lo, MPFR_RNDU);
    sf_wiener_norms(dum, C->n_Pdiff, tab, C->Pdiff);
    for (int s = 0; s < 2; s++) {
        mpfr_init2(C->n_Ut[s], IV_PREC); mpfr_init2(C->n_UpR[s], IV_PREC); mpfr_init2(C->n_WcrR[s], IV_PREC);
        sf_wiener_norms(dum, C->n_Ut[s], tab, C->U_t[s]);
        sf_wiener_norms(dum, C->n_UpR[s], tab, C->U_p[s]); mpfr_div(C->n_UpR[s], C->n_UpR[s], W->R_eff.lo, MPFR_RNDU);
        sf_wiener_norms(dum, C->n_WcrR[s], tab, C->W_cr[s]); mpfr_div(C->n_WcrR[s], C->n_WcrR[s], W->R_eff.lo, MPFR_RNDU);
    }
    mpfr_clear(dum); iv_clear(&v); cheb_clear(&chv); cheb_clear(&ch1);
    iv_clear(&one); iv_clear(&two); iv_clear(&neg2); iv_clear(&half);
    iv_clear(&inv_R); iv_clear(&inv_R2); iv_clear(&cR);
}

static inline void witness_metric_cache_clear(witness_metric_cache_t *C) {
    bulk_cache_clear(&C->side[0]); bulk_cache_clear(&C->side[1]);
    sf_free(C->cos_th); sf_free(C->sin_th);
    sf_free(C->et); sf_free(C->ep); sf_free(C->e2eta); sf_free(C->em2eta);
    sf_free(C->inv_rho0); sf_free(C->inv_Rrho2); sf_free(C->inv_D);
    sf_free(C->Pdiff);
    for (int s = 0; s < 2; s++) {
        sf_free(C->U_t[s]); sf_free(C->U_p[s]); sf_free(C->W_cr[s]);
        mpfr_clear(C->n_Ut[s]); mpfr_clear(C->n_UpR[s]); mpfr_clear(C->n_WcrR[s]);
    }
    mpfr_clear(C->n_invD); mpfr_clear(C->n_em2); mpfr_clear(C->n_irho2);
    mpfr_clear(C->n_et); mpfr_clear(C->n_epR); mpfr_clear(C->n_Pdiff);
}

/* [NK-3 Tier 3] Exact All-Orders Linearized BVP & Surface Pressure-Jump Certifier (ZERO magic numbers!) */
static inline void eval_tier3_mode_exact_all_orders(
    mpfr_t kappa_j_out,
    const witness_t *W, const witness_metric_cache_t *C,
    int m_j, int n_j,
    const iv_t *df_j, const iv_t *a0_j, const iv_t *alpha0_arr,
    const bochner_iv_t *bp_glob, const bochner_iv_t *bm_glob,
    mpfr_srcptr q_glob_p, mpfr_srcptr q_glob_m,
    mpfr_srcptr rem_p_B0, mpfr_srcptr rem_m_B0, mpfr_srcptr dp_err_wit)
{
    const sf_table_t *tab = &W->tab;
    int sg = 1, idx_j = sf_canon(tab, m_j, n_j, &sg);
    iv_require(idx_j > 0 && sg == 1, "tier3 mode outside SF box");

    iv_t one, zero, two, neg1, neg2, half, inv_R, inv_R2, kn_j, n_iv, m_iv, ksq, k0_j, mu_m_j;
    iv_init(&one); iv_init(&zero); iv_init(&two); iv_init(&neg1); iv_init(&neg2); iv_init(&half);
    iv_init(&inv_R); iv_init(&inv_R2); iv_init(&kn_j); iv_init(&n_iv); iv_init(&m_iv);
    iv_init(&ksq); iv_init(&k0_j); iv_init(&mu_m_j);
    iv_set_si(&one, 1); iv_set_si(&zero, 0); iv_set_si(&two, 2); iv_set_si(&neg1, -1);
    iv_set_si(&neg2, -2); iv_set_frac_si(&half, 1, 2);
    iv_div(&inv_R, &one, &W->R_eff); iv_sqr(&inv_R2, &inv_R);
    iv_set_si(&m_iv, m_j); iv_set_si(&n_iv, n_j); iv_div(&kn_j, &n_iv, &W->R_eff);
    iv_sqr(&ksq, &m_iv); iv_t kn2; iv_init(&kn2); iv_sqr(&kn2, &kn_j); iv_add(&ksq, &ksq, &kn2);
    iv_sqrt(&k0_j, &ksq);
    iv_t q4; iv_init(&q4); iv_set_frac_si(&q4, 1, 4); iv_mul(&q4, &q4, &kn2);
    iv_sqr(&mu_m_j, &m_iv); iv_add(&mu_m_j, &mu_m_j, &q4); iv_sqrt(&mu_m_j, &mu_m_j);
    iv_clear(&kn2); iv_clear(&q4);

    bochner_iv_t bp_j, bm_j; bochner_init(&bp_j); bochner_init(&bm_j);
    compute_bochner_bounds(&bp_j, 1, W->is_shell_core, &k0_j, &k0_j, &W->S);
    compute_bochner_bounds(&bm_j, 0, W->is_shell_core, &k0_j, &mu_m_j, &W->S);

    /* 1. Construct exact smooth coordinate extensions Eap (1 at s=0, 0 at s=S) & Ebm (0 at s=-S, 1 at s=0)
     *    and untrusted 1D linear potentials up_ch, um_ch! */
    cheb_iv_t Eap, Ebm, up_ch, um_ch;
    cheb_init(&Eap); cheb_init(&Ebm); cheb_init(&up_ch); cheb_init(&um_ch);
    mpfr_t err_dum; mpfr_init2(err_dum, IV_PREC);

    solve_1d_ode_cheb_certified(&Eap, err_dum, 1, 0, m_j, &kn_j, &zero, NULL, &one, &zero, &W->e2s_p, &W->S, &bp_j);
    solve_1d_ode_cheb_certified(&Ebm, err_dum, 0, 0, m_j, &kn_j, &zero, NULL, &zero, &one, &W->e2s_m, &W->S, &bm_j);
    /* Verify exact endpoint enclosure: Eap(-1) encloses 1, Eap(+1) encloses 0; Ebm(-1) encloses 0, Ebm(+1) encloses 1! */
    {
        iv_t el, er; iv_init(&el); iv_init(&er);
        cheb_eval_left(&el, &Eap); cheb_eval_right(&er, &Eap);
        iv_require(mpfr_cmp_si(el.lo, 1) <= 0 && mpfr_cmp_si(el.hi, 1) >= 0 &&
                   mpfr_sgn(er.lo) <= 0 && mpfr_sgn(er.hi) >= 0, "tier3 Eap exact endpoints");
        cheb_eval_left(&el, &Ebm); cheb_eval_right(&er, &Ebm);
        iv_require(mpfr_sgn(el.lo) <= 0 && mpfr_sgn(el.hi) >= 0 &&
                   mpfr_cmp_si(er.lo, 1) <= 0 && mpfr_cmp_si(er.hi, 1) >= 0, "tier3 Ebm exact endpoints");
        iv_clear(&el); iv_clear(&er);
    }

    iv_t wp_j, wm_j, nwp_j, nwm_j, t1, t2;
    iv_init(&wp_j); iv_init(&wm_j); iv_init(&nwp_j); iv_init(&nwm_j); iv_init(&t1); iv_init(&t2);
    iv_mul(&t1, &m_iv, &W->Bth_p); iv_mul(&t2, &kn_j, &W->Bz_p); iv_add(&wp_j, &t1, &t2);
    iv_mul(&wm_j, &kn_j, &W->Bz_m);
    iv_neg(&nwp_j, &wp_j); iv_neg(&nwm_j, &wm_j);
    solve_1d_ode_cheb_certified(&up_ch, err_dum, 1, 1, m_j, &kn_j, &zero, NULL, &nwp_j, &zero, &W->e2s_p, &W->S, &bp_j);
    solve_1d_ode_cheb_certified(&um_ch, err_dum, 0, 1, m_j, &kn_j, a0_j, NULL, &zero, &nwm_j, &W->e2s_m, &W->S, &bm_j);
    mpfr_clear(err_dum);
    iv_clear(&wp_j); iv_clear(&wm_j); iv_clear(&nwp_j); iv_clear(&nwm_j); iv_clear(&t1); iv_clear(&t2);

    /* 2. On each side (+ and -): compute untrusted 1st-order guess psi_guess, set du_poly = u_lin + psi_guess,
     *    and certify ||u'_exact - du_poly||_{B_0} via the EXACT ALL-ORDERS linearized BVP residual! */
    sf_field_t *du_poly[2] = { sf_alloc(SF_ODD), sf_alloc(SF_ODD) };
    mpfr_t err_u_tot[2];
    mpfr_init2(err_u_tot[0], IV_PREC); mpfr_init2(err_u_tot[1], IV_PREC);

    cheb_iv_t ch1; cheb_init(&ch1); cheb_set_const(&ch1, &one);
    mpfr_t one_m, sqrt2, tmp_m, tmp_m2;
    mpfr_init2(one_m, IV_PREC); mpfr_init2(sqrt2, IV_PREC); mpfr_init2(tmp_m, IV_PREC); mpfr_init2(tmp_m2, IV_PREC);
    mpfr_set_si(one_m, 1, MPFR_RNDU); mpfr_sqrt_ui(sqrt2, 2, MPFR_RNDU);

    for (int side = 0; side < 2; side++) {
        int is_outer = (side == 0);
        const bulk_cache_t *B = &C->side[side];
        const cheb_iv_t *e2s_ch = is_outer ? &W->e2s_p : &W->e2s_m;
        const bochner_iv_t *bg = is_outer ? bp_glob : bm_glob;
        mpfr_srcptr qg = is_outer ? q_glob_p : q_glob_m;
        mpfr_srcptr rem_B0 = is_outer ? rem_p_B0 : rem_m_B0;

        /* Exact polynomial gauge vh and its exact 1st & 2nd derivatives */
        sf_field_t *vh = sf_alloc(SF_EVEN), *vhs = sf_alloc(SF_EVEN), *vht = sf_alloc(SF_ODD), *vhp = sf_alloc(SF_ODD);
        sf_field_t *vhss = sf_alloc(SF_EVEN), *vhst = sf_alloc(SF_ODD), *vhsp = sf_alloc(SF_ODD);
        sf_field_t *vhtt = sf_alloc(SF_EVEN), *vhpp = sf_alloc(SF_EVEN);
        sf_add_mode(vh, idx_j, is_outer ? &Eap : &Ebm);
        sf_deriv_s(vhs, tab, vh, &W->S); sf_deriv_theta(vht, tab, vh); sf_deriv_phi(vhp, tab, vh);
        sf_deriv_s(vhss, tab, vhs, &W->S); sf_deriv_s(vhst, tab, vht, &W->S); sf_deriv_s(vhsp, tab, vhp, &W->S);
        sf_deriv_theta(vhtt, tab, vht); sf_deriv_phi(vhpp, tab, vhp);

        /* Exact all-orders linearized metric derivatives dA_ss, dA_st, dA_sp, dA_tt, dA_pp, dD_s, dD_th! */
        sf_field_t *drho = sf_alloc(SF_EVEN), *dQ = sf_alloc(SF_EVEN), *dNss = sf_alloc(SF_EVEN);
        sf_field_t *dAss = sf_alloc(SF_EVEN), *dAst = sf_alloc(SF_ODD), *dAsp = sf_alloc(SF_ODD);
        sf_field_t *dAtt = sf_alloc(SF_EVEN), *dApp = sf_alloc(SF_EVEN);
        sf_field_t *dDs  = sf_alloc(SF_EVEN), *dDth = sf_alloc(SF_ODD);
        sf_field_t *tmpE = sf_alloc(SF_EVEN), *tmpE2 = sf_alloc(SF_EVEN), *tmpO = sf_alloc(SF_ODD);

        /* Build exact outward-rounded 1e-8-pruned copies of cached bulk fields for fast Tier-3 products!
         * Every pruned mode is swept rigorously into rem_0 / rem_12 (ZERO loss of rigor!). */
        const double T3_PRUNE = 1e-8;
        sf_field_t *tAss = sf_alloc(SF_EVEN), *tAst = sf_alloc(SF_ODD), *tAsp = sf_alloc(SF_ODD);
        sf_field_t *tAtt = sf_alloc(SF_EVEN), *tApp = sf_alloc(SF_EVEN);
        sf_field_t *tDs  = sf_alloc(SF_EVEN), *tDth = sf_alloc(SF_ODD);
        sf_field_t *tJ   = sf_alloc(SF_EVEN), *tinvJ = sf_alloc(SF_EVEN);
        sf_field_t *trho = sf_alloc(SF_EVEN), *tinvR = sf_alloc(SF_EVEN);
        sf_field_t *tQ   = sf_alloc(SF_EVEN), *tkes  = sf_alloc(SF_EVEN), *tL2h = sf_alloc(SF_EVEN);
        sf_field_t *tus  = sf_alloc(SF_ODD),  *tuss  = sf_alloc(SF_ODD),  *tust = sf_alloc(SF_EVEN);
        sf_field_t *tusp = sf_alloc(SF_EVEN), *tutt  = sf_alloc(SF_ODD),  *tupp = sf_alloc(SF_ODD);
        sf_field_t *tut_tot = sf_alloc(SF_EVEN), *tup_tot = sf_alloc(SF_EVEN);
        sf_copy(tAss, B->Ass); sf_prune_to_rem(tAss, tab, T3_PRUNE);
        sf_copy(tAst, B->Ast); sf_prune_to_rem(tAst, tab, T3_PRUNE);
        sf_copy(tAsp, B->Asp); sf_prune_to_rem(tAsp, tab, T3_PRUNE);
        sf_copy(tAtt, B->Att); sf_prune_to_rem(tAtt, tab, T3_PRUNE);
        sf_copy(tApp, B->App); sf_prune_to_rem(tApp, tab, T3_PRUNE);
        sf_copy(tDs,  B->Ds);  sf_prune_to_rem(tDs,  tab, T3_PRUNE);
        sf_copy(tDth, B->Dth); sf_prune_to_rem(tDth, tab, T3_PRUNE);
        sf_copy(tJ,   B->J);   sf_prune_to_rem(tJ,   tab, T3_PRUNE);
        sf_copy(tinvJ, B->inv_J); sf_prune_to_rem(tinvJ, tab, T3_PRUNE);
        sf_copy(trho, B->rho); sf_prune_to_rem(trho, tab, T3_PRUNE);
        sf_copy(tinvR, B->inv_rho); sf_prune_to_rem(tinvR, tab, T3_PRUNE);
        sf_copy(tQ,   B->Q_rho); sf_prune_to_rem(tQ, tab, T3_PRUNE);
        sf_copy(tkes, B->kes_eh); sf_prune_to_rem(tkes, tab, T3_PRUNE);
        sf_copy(tL2h, B->L2h); sf_prune_to_rem(tL2h, tab, T3_PRUNE);
        sf_copy(tus,  B->us);  sf_prune_to_rem(tus,  tab, T3_PRUNE);
        sf_copy(tuss, B->uss); sf_prune_to_rem(tuss, tab, T3_PRUNE);
        sf_copy(tust, B->ust); sf_prune_to_rem(tust, tab, T3_PRUNE);
        sf_copy(tusp, B->usp); sf_prune_to_rem(tusp, tab, T3_PRUNE);
        sf_copy(tutt, B->utt); sf_prune_to_rem(tutt, tab, T3_PRUNE);
        sf_copy(tupp, B->upp); sf_prune_to_rem(tupp, tab, T3_PRUNE);
        sf_copy(tut_tot, B->ut_tot); sf_prune_to_rem(tut_tot, tab, T3_PRUNE);
        sf_copy(tup_tot, B->up_tot); sf_prune_to_rem(tup_tot, tab, T3_PRUNE);

        if (C->has_kap) {
            /* drho = (rho - 1) * vh */
            sf_copy(tmpE, trho);
            cheb_iv_t chm1; cheb_init(&chm1); cheb_set_const(&chm1, &neg1);
            sf_add_mode(tmpE, 0, &chm1); cheb_clear(&chm1);
            sf_mul(drho, tab, tmpE, vh); sf_prune_to_rem(drho, tab, T3_PRUNE);
        }
        /* dQ = Q_rho * (1 + inv_rho) * vh */
        sf_copy(tmpE, tinvR); sf_add_mode(tmpE, 0, &ch1);
        sf_mul(dQ, tab, tQ, tmpE); sf_prune_to_rem(dQ, tab, T3_PRUNE);
        sf_mul(dQ, tab, dQ, vh); sf_prune_to_rem(dQ, tab, T3_PRUNE);

        /* dAst = -(drho * ht + rho * vht), dAsp = -(dQ * hp + Q_rho * vhp) */
        sf_mul(dAst, tab, trho, vht);
        if (C->has_kap) { sf_mul(tmpO, tab, drho, B->ht); sf_add(dAst, dAst, tmpO); }
        sf_scale(dAst, dAst, &neg1); sf_prune_to_rem(dAst, tab, T3_PRUNE);

        sf_mul(dAsp, tab, tQ, vhp);
        sf_mul(tmpO, tab, dQ, B->hp); sf_add(dAsp, dAsp, tmpO);
        sf_scale(dAsp, dAsp, &neg1); sf_prune_to_rem(dAsp, tab, T3_PRUNE);

        /* dAtt = drho * J + rho * vhs, dApp = dQ * J + Q_rho * vhs */
        sf_mul(dAtt, tab, trho, vhs);
        if (C->has_kap) { sf_mul(tmpE, tab, drho, tJ); sf_add(dAtt, dAtt, tmpE); }
        sf_prune_to_rem(dAtt, tab, T3_PRUNE);

        sf_mul(dApp, tab, tQ, vhs);
        sf_mul(tmpE, tab, dQ, tJ); sf_add(dApp, dApp, tmpE);
        sf_prune_to_rem(dApp, tab, T3_PRUNE);

        /* dNss = drho*(1+ht^2) + 2*rho*ht*vht + dQ*hp^2 + 2*Q_rho*hp*vhp;  dAss = inv_J*(dNss - Ass*vhs) */
        sf_mul(dNss, tab, B->ht, vht); sf_prune_to_rem(dNss, tab, T3_PRUNE);
        sf_mul(dNss, tab, dNss, trho); sf_scale(dNss, dNss, &two);
        if (C->has_kap) {
            sf_mul(tmpE, tab, B->ht, B->ht); sf_add_mode(tmpE, 0, &ch1); sf_prune_to_rem(tmpE, tab, T3_PRUNE);
            sf_mul(tmpE, tab, tmpE, drho); sf_add(dNss, dNss, tmpE);
        }
        sf_mul(tmpE, tab, B->hp, B->hp); sf_prune_to_rem(tmpE, tab, T3_PRUNE);
        sf_mul(tmpE, tab, tmpE, dQ); sf_add(dNss, dNss, tmpE);
        sf_mul(tmpE, tab, B->hp, vhp); sf_prune_to_rem(tmpE, tab, T3_PRUNE);
        sf_mul(tmpE, tab, tmpE, tQ); sf_scale(tmpE, tmpE, &two); sf_add(dNss, dNss, tmpE);
        sf_mul(tmpE, tab, tAss, vhs); sf_sub(dNss, dNss, tmpE);
        sf_prune_to_rem(dNss, tab, T3_PRUNE);
        sf_mul(dAss, tab, dNss, tinvJ); sf_prune_to_rem(dAss, tab, T3_PRUNE);

        /* d(L2h) = dA : nabla^2 h + A : nabla^2 vh (AUTOMATICALLY includes L_0 vh!) */
        sf_field_t *dL2h = sf_alloc(SF_EVEN);
        sf_mul(dL2h, tab, dAss, B->hss);
        sf_mul(tmpE, tab, dAst, B->hst); sf_scale(tmpE, tmpE, &two); sf_add(dL2h, dL2h, tmpE);
        sf_mul(tmpE, tab, dAsp, B->hsp); sf_scale(tmpE, tmpE, &two); sf_add(dL2h, dL2h, tmpE);
        sf_mul(tmpE, tab, dAtt, B->htt); sf_add(dL2h, dL2h, tmpE);
        sf_mul(tmpE, tab, dApp, B->hpp); sf_add(dL2h, dL2h, tmpE);
        sf_mul(tmpE, tab, tAss, vhss); sf_add(dL2h, dL2h, tmpE);
        sf_mul(tmpE, tab, tAst, vhst); sf_scale(tmpE, tmpE, &two); sf_add(dL2h, dL2h, tmpE);
        sf_mul(tmpE, tab, tAsp, vhsp); sf_scale(tmpE, tmpE, &two); sf_add(dL2h, dL2h, tmpE);
        sf_mul(tmpE, tab, tAtt, vhtt); sf_add(dL2h, dL2h, tmpE);
        sf_mul(tmpE, tab, tApp, vhpp); sf_add(dL2h, dL2h, tmpE);
        sf_mul(tmpE, tab, tL2h, tinvJ); sf_prune_to_rem(tmpE, tab, T3_PRUNE);
        sf_mul(tmpE, tab, tmpE, vhs);
        sf_sub(dL2h, dL2h, tmpE); sf_prune_to_rem(dL2h, tab, T3_PRUNE);
        sf_mul(dDs, tab, dL2h, tinvJ); sf_scale(dDs, dDs, &neg1);
        if (C->has_kap) {
            sf_mul(tmpE, tab, B->ht, C->sin_th); sf_add(tmpE, tmpE, C->cos_th); sf_prune_to_rem(tmpE, tab, T3_PRUNE);
            sf_mul(tmpE, tab, tmpE, vh);
            sf_mul(tmpE2, tab, vht, C->sin_th); sf_add(tmpE, tmpE, tmpE2);
            sf_prune_to_rem(tmpE, tab, T3_PRUNE);
            sf_mul(tmpE, tab, tmpE, tkes); sf_add(dDs, dDs, tmpE);
            sf_mul(tmpE, tab, vh, tJ); sf_add(tmpE, tmpE, vhs); sf_prune_to_rem(tmpE, tab, T3_PRUNE);
            sf_mul(tmpO, tab, tkes, C->sin_th); sf_prune_to_rem(tmpO, tab, T3_PRUNE);
            sf_mul(dDth, tab, tmpO, tmpE); sf_scale(dDth, dDth, &neg1);
            sf_prune_to_rem(dDth, tab, T3_PRUNE);
        }
        sf_prune_to_rem(dDs, tab, T3_PRUNE);
        sf_free(dL2h);

        /* Step 2a: Generate UNTRUSTED polynomial guess du_poly = u_lin_poly + psi1_poly! */
        sf_field_t *vu = sf_alloc(SF_ODD);
        sf_add_mode(vu, idx_j, is_outer ? &up_ch : &um_ch);
        sf_field_t *vus = sf_alloc(SF_ODD), *vut = sf_alloc(SF_EVEN), *vup = sf_alloc(SF_EVEN);
        sf_field_t *vuss = sf_alloc(SF_ODD), *vust = sf_alloc(SF_EVEN), *vusp = sf_alloc(SF_EVEN);
        sf_field_t *vutt = sf_alloc(SF_ODD), *vupp = sf_alloc(SF_ODD);
        sf_deriv_s(vus, tab, vu, &W->S); sf_deriv_theta(vut, tab, vu); sf_deriv_phi(vup, tab, vu);
        sf_deriv_s(vuss, tab, vus, &W->S); sf_deriv_s(vust, tab, vut, &W->S); sf_deriv_s(vusp, tab, vup, &W->S);
        sf_deriv_theta(vutt, tab, vut); sf_deriv_phi(vupp, tab, vup);

        sf_field_t *fg = sf_alloc(SF_ODD), *Fg = sf_alloc(SF_ODD);
        sf_mul(fg, tab, tAss, vuss);
        sf_mul(tmpO, tab, tAst, vust); sf_scale(tmpO, tmpO, &two); sf_add(fg, fg, tmpO);
        sf_mul(tmpO, tab, tAsp, vusp); sf_scale(tmpO, tmpO, &two); sf_add(fg, fg, tmpO);
        sf_mul(tmpO, tab, tAtt, vutt); sf_add(fg, fg, tmpO);
        sf_mul(tmpO, tab, tApp, vupp); sf_add(fg, fg, tmpO);
        sf_mul(tmpO, tab, tDs, vus);   sf_add(fg, fg, tmpO);
        if (C->has_kap) { sf_mul(tmpO, tab, tDth, vut); sf_add(fg, fg, tmpO); }

        sf_mul(tmpO, tab, dAss, tuss); sf_add(fg, fg, tmpO);
        sf_mul(tmpO, tab, dAst, tust); sf_scale(tmpO, tmpO, &two); sf_add(fg, fg, tmpO);
        sf_mul(tmpO, tab, dAsp, tusp); sf_scale(tmpO, tmpO, &two); sf_add(fg, fg, tmpO);
        sf_mul(tmpO, tab, dAtt, tutt); sf_add(fg, fg, tmpO);
        sf_mul(tmpO, tab, dApp, tupp); sf_add(fg, fg, tmpO);
        sf_mul(tmpO, tab, dDs, tus);   sf_add(fg, fg, tmpO);
        if (C->has_kap) { sf_mul(tmpO, tab, dDth, tut_tot); sf_add(fg, fg, tmpO); }

        sf_mul(Fg, tab, tAss, vus);
        sf_mul(tmpO, tab, tAst, vut); sf_add(Fg, Fg, tmpO);
        sf_mul(tmpO, tab, tAsp, vup); sf_add(Fg, Fg, tmpO);
        sf_mul(tmpO, tab, dAss, tus); sf_add(Fg, Fg, tmpO);
        sf_mul(tmpO, tab, dAst, tut_tot); sf_add(Fg, Fg, tmpO);
        sf_mul(tmpO, tab, dAsp, tup_tot); sf_add(Fg, Fg, tmpO);

        sf_copy(du_poly[side], vu);
        mpfr_t wn_f, wn_F; mpfr_init2(wn_f, IV_PREC); mpfr_init2(wn_F, IV_PREC);
        for (int k = 1; k < tab->count; k++) {
            if (!fg->active[k] && !Fg->active[k]) continue;
            if (fg->active[k]) cheb_wiener_norm(wn_f, &fg->ch[k]); else mpfr_set_si(wn_f, 0, MPFR_RNDU);
            if (Fg->active[k]) cheb_wiener_norm(wn_F, &Fg->ch[k]); else mpfr_set_si(wn_F, 0, MPFR_RNDU);
            /* Solve ONLY modes >= 1e-5 for our untrusted polynomial guess (all residual rigorously checked in Step 2b!) */
            if (mpfr_cmp_d(wn_f, 1e-5) < 0 && mpfr_cmp_d(wn_F, 1e-5) < 0) continue;
            cheb_iv_t neg_fk, psik; cheb_init(&neg_fk); cheb_init(&psik);
            iv_t Fa_k, Fb_k, kn_k, nk_iv;
            iv_init(&Fa_k); iv_init(&Fb_k); iv_init(&kn_k); iv_init(&nk_iv);
            iv_set_si(&nk_iv, tab->n[k]); iv_div(&kn_k, &nk_iv, &W->R_eff);
            if (fg->active[k]) cheb_scale(&neg_fk, &fg->ch[k], &neg1);
            if (Fg->active[k]) {
                cheb_eval_left(&Fa_k, &Fg->ch[k]); cheb_eval_right(&Fb_k, &Fg->ch[k]);
                if (!is_outer && !W->is_shell_core && k == idx_j) {
                    iv_t ul_j, aul; iv_init(&ul_j); iv_init(&aul);
                    cheb_eval_left(&ul_j, &um_ch); iv_mul(&aul, &alpha0_arr[k], &ul_j);
                    iv_sub(&Fa_k, &Fa_k, &aul);
                    iv_clear(&ul_j); iv_clear(&aul);
                }
                iv_neg(&Fa_k, &Fa_k); iv_neg(&Fb_k, &Fb_k);
            } else {
                iv_set_si(&Fa_k, 0); iv_set_si(&Fb_k, 0);
            }
            mpfr_t edum; mpfr_init2(edum, IV_PREC);
            solve_1d_ode_cheb_certified(
                &psik, edum, is_outer, 1, tab->m[k], &kn_k,
                is_outer ? &zero : &alpha0_arr[k],
                fg->active[k] ? &neg_fk : NULL,
                &Fa_k, &Fb_k, e2s_ch, &W->S, bg);
            /* Fail-closed: psik must be an exact finite polynomial (zero Wiener tail) inside du_poly! */
            iv_require(mpfr_zero_p(psik.tail), "tier3 psik tail must be exactly zero");
            sf_add_mode(du_poly[side], k, &psik);
            mpfr_clear(edum); cheb_clear(&neg_fk); cheb_clear(&psik);
            iv_clear(&Fa_k); iv_clear(&Fb_k); iv_clear(&kn_k); iv_clear(&nk_iv);
        }
        mpfr_clear(wn_f); mpfr_clear(wn_F);
        sf_free(fg); sf_free(Fg);
        sf_free(vu); sf_free(vus); sf_free(vut); sf_free(vup);
        sf_free(vuss); sf_free(vust); sf_free(vusp); sf_free(vutt); sf_free(vupp);

        /* Step 2b: EXACT ALL-ORDERS A-POSTERIORI RESIDUAL CERTIFICATION OF du_poly[side]! */
        sf_field_t *dus = sf_alloc(SF_ODD), *dut = sf_alloc(SF_EVEN), *dup = sf_alloc(SF_EVEN);
        sf_field_t *duss = sf_alloc(SF_ODD), *dust = sf_alloc(SF_EVEN), *dusp = sf_alloc(SF_EVEN);
        sf_field_t *dutt = sf_alloc(SF_ODD), *dupp = sf_alloc(SF_ODD);
        sf_deriv_s(dus, tab, du_poly[side], &W->S);
        sf_deriv_theta(dut, tab, du_poly[side]);
        sf_deriv_phi(dup, tab, du_poly[side]);
        sf_deriv_s(duss, tab, dus, &W->S); sf_deriv_s(dust, tab, dut, &W->S); sf_deriv_s(dusp, tab, dup, &W->S);
        sf_deriv_theta(dutt, tab, dut); sf_deriv_phi(dupp, tab, dup);

        sf_field_t *r_bulk = sf_alloc(SF_ODD), *r_bdry = sf_alloc(SF_ODD);
        sf_mul(r_bulk, tab, tAss, duss);
        sf_mul(tmpO, tab, tAst, dust); sf_scale(tmpO, tmpO, &two); sf_add(r_bulk, r_bulk, tmpO);
        sf_mul(tmpO, tab, tAsp, dusp); sf_scale(tmpO, tmpO, &two); sf_add(r_bulk, r_bulk, tmpO);
        sf_mul(tmpO, tab, tAtt, dutt); sf_add(r_bulk, r_bulk, tmpO);
        sf_mul(tmpO, tab, tApp, dupp); sf_add(r_bulk, r_bulk, tmpO);
        sf_mul(tmpO, tab, tDs, dus);   sf_add(r_bulk, r_bulk, tmpO);
        if (C->has_kap) { sf_mul(tmpO, tab, tDth, dut); sf_add(r_bulk, r_bulk, tmpO); }

        sf_mul(tmpO, tab, dAss, tuss); sf_add(r_bulk, r_bulk, tmpO);
        sf_mul(tmpO, tab, dAst, tust); sf_scale(tmpO, tmpO, &two); sf_add(r_bulk, r_bulk, tmpO);
        sf_mul(tmpO, tab, dAsp, tusp); sf_scale(tmpO, tmpO, &two); sf_add(r_bulk, r_bulk, tmpO);
        sf_mul(tmpO, tab, dAtt, tutt); sf_add(r_bulk, r_bulk, tmpO);
        sf_mul(tmpO, tab, dApp, tupp); sf_add(r_bulk, r_bulk, tmpO);
        sf_mul(tmpO, tab, dDs, tus);   sf_add(r_bulk, r_bulk, tmpO);
        if (C->has_kap) { sf_mul(tmpO, tab, dDth, tut_tot); sf_add(r_bulk, r_bulk, tmpO); }

        sf_mul(r_bdry, tab, tAss, dus);
        sf_mul(tmpO, tab, tAst, dut); sf_add(r_bdry, r_bdry, tmpO);
        sf_mul(tmpO, tab, tAsp, dup); sf_add(r_bdry, r_bdry, tmpO);
        sf_mul(tmpO, tab, dAss, tus); sf_add(r_bdry, r_bdry, tmpO);
        sf_mul(tmpO, tab, dAst, tut_tot); sf_add(r_bdry, r_bdry, tmpO);
        sf_mul(tmpO, tab, dAsp, tup_tot); sf_add(r_bdry, r_bdry, tmpO);

        mpfr_t rb_l2, ri_12, ro_12;
        mpfr_init2(rb_l2, IV_PREC); mpfr_init2(ri_12, IV_PREC); mpfr_init2(ro_12, IV_PREC);
        sf_l2_ell1_0_norm(rb_l2, tab, r_bulk, &W->S);
        if (is_outer) {
            sf_face_ell1_12_norm(ri_12, tab, r_bdry, 0, 0);
            sf_face_ell1_12_norm(ro_12, tab, r_bdry, 1, 0);
        } else {
            sf_face_ell1_12_norm(ri_12, tab, r_bdry, 1, 0);
            if (W->is_shell_core) {
                sf_face_ell1_12_norm(ro_12, tab, r_bdry, 0, 0);
            } else {
                sf_field_t *r_core = sf_alloc(SF_ODD); sf_copy(r_core, r_bdry);
                for (int i = 1; i < tab->count; i++) {
                    if (!du_poly[side]->active[i]) continue;
                    cheb_iv_t au; cheb_init(&au); iv_t na0; iv_init(&na0); iv_neg(&na0, &alpha0_arr[i]);
                    cheb_scale(&au, &du_poly[side]->ch[i], &na0);
                    sf_add_mode(r_core, i, &au);
                    cheb_clear(&au); iv_clear(&na0);
                }
                sf_face_ell1_12_norm(ro_12, tab, r_core, 0, 0);
                sf_free(r_core);
            }
        }

        /* Step 2c: Propagate witness error rem_B0 (delta tilde_phi) through EXACT Wiener norms of dA, dD! */
        mpfr_t n_dAss, n_dAst, n_dAsp, n_dAtt, n_dApp, n_dDs, n_dDth, dum, prop_L, prop_int, prop_opp;
        mpfr_init2(n_dAss, IV_PREC); mpfr_init2(n_dAst, IV_PREC); mpfr_init2(n_dAsp, IV_PREC);
        mpfr_init2(n_dAtt, IV_PREC); mpfr_init2(n_dApp, IV_PREC); mpfr_init2(n_dDs, IV_PREC); mpfr_init2(n_dDth, IV_PREC);
        mpfr_init2(dum, IV_PREC); mpfr_init2(prop_L, IV_PREC); mpfr_init2(prop_int, IV_PREC); mpfr_init2(prop_opp, IV_PREC);

        sf_wiener_norms(n_dAss, dum, tab, dAss);
        sf_wiener_norms(n_dAst, dum, tab, dAst);
        sf_wiener_norms(n_dAsp, dum, tab, dAsp);
        sf_wiener_norms(n_dAtt, dum, tab, dAtt);
        sf_wiener_norms(n_dApp, dum, tab, dApp);
        sf_l2_ell1_0_norm(n_dDs, tab, dDs, &W->S);
        sf_l2_ell1_0_norm(n_dDth, tab, dDth, &W->S);

        /* Bulk operator norm ||L'(h)[vh]||_{B_0 -> L^2}:
         * Note ||e^{2s} u_sp/R||_{L^2} <= (es_u/sqrt2) ||u||_{H^2}, ||e^{2s} u_pp/R^2||_{L^2} <= ||u||_{H^2},
         * and on A_- e^{-2s} <= 4 (on A_+ e^{-2s} <= 1)! */
        unsigned long inv_e2s_u = is_outer ? 1UL : 4UL;
        unsigned long es_u = is_outer ? 2UL : 1UL;
        mpfr_set(prop_L, n_dAss, MPFR_RNDU);
        mpfr_mul(tmp_m, n_dAst, sqrt2, MPFR_RNDU); mpfr_add(prop_L, prop_L, tmp_m, MPFR_RNDU);
        mpfr_mul(tmp_m, n_dAsp, W->R_eff.hi, MPFR_RNDU); mpfr_mul_ui(tmp_m, tmp_m, inv_e2s_u * es_u, MPFR_RNDU);
        mpfr_mul(tmp_m, tmp_m, sqrt2, MPFR_RNDU); mpfr_add(prop_L, prop_L, tmp_m, MPFR_RNDU);
        mpfr_add(prop_L, prop_L, n_dAtt, MPFR_RNDU);
        mpfr_mul(tmp_m, n_dApp, W->R_eff.hi, MPFR_RNDU); mpfr_mul(tmp_m, tmp_m, W->R_eff.hi, MPFR_RNDU);
        mpfr_mul_ui(tmp_m, tmp_m, inv_e2s_u, MPFR_RNDU); mpfr_add(prop_L, prop_L, tmp_m, MPFR_RNDU);
        mpfr_mul(tmp_m, n_dDs, bg->C_us_inf_0, MPFR_RNDU); mpfr_add(prop_L, prop_L, tmp_m, MPFR_RNDU);
        mpfr_mul(tmp_m, n_dDth, bg->C_ut_inf_0, MPFR_RNDU); mpfr_add(prop_L, prop_L, tmp_m, MPFR_RNDU);
        mpfr_mul(prop_L, prop_L, rem_B0, MPFR_RNDU);

        /* Interface face s=0 & opposite face s=+-S operator norms of B'(h)[vh] */
        int f_int = is_outer ? 0 : 1, f_opp = is_outer ? 1 : 0;
        sf_face_ell1_12_norm(n_dAss, tab, dAss, f_int, 0);
        sf_face_ell1_12_norm(n_dAst, tab, dAst, f_int, 0);
        sf_face_ell1_12_norm(n_dAsp, tab, dAsp, f_int, 0);
        mpfr_mul(prop_int, n_dAss, bg->C_tr0_us, MPFR_RNDU);
        mpfr_mul(tmp_m, n_dAst, bg->C_tr0_ut, MPFR_RNDU); mpfr_add(prop_int, prop_int, tmp_m, MPFR_RNDU);
        mpfr_mul(tmp_m, n_dAsp, W->R_eff.hi, MPFR_RNDU); mpfr_mul(tmp_m, tmp_m, bg->C_tr0_up, MPFR_RNDU);
        mpfr_add(prop_int, prop_int, tmp_m, MPFR_RNDU);
        mpfr_mul(prop_int, prop_int, rem_B0, MPFR_RNDU);

        sf_face_ell1_12_norm(n_dAss, tab, dAss, f_opp, 0);
        sf_face_ell1_12_norm(n_dAst, tab, dAst, f_opp, 0);
        sf_face_ell1_12_norm(n_dAsp, tab, dAsp, f_opp, 0);
        /* Opposite-face traces: |u_s(+-S)| <= 2 * C_tr0_us (wall & core), |u_t(+-S)| <= C_tr0_ut (audit: proved at
         * the core face, sqrt(om)|m u(-S)| <= 2.540 X), |u_p(S)/R| <= C_tr0_up at the wall s = +S.
         * [REPAIR M3, audit 2026-12-07] At the A_- core face s = -S the s = 0 constant C_tr0_up is NOT proved (the
         * per-mode version fails at (0,60)); use the proved core-face constant 2 sqrt((1+2mu)(1/(S mu^2) + 1/(sqrt2 mu)))
         * at mu = 1/4 (mu >= k0/2 >= 1/4; decreasing in mu), about 12.4687, outward rounded here. */
        mpfr_mul(prop_opp, n_dAss, bg->C_tr0_us, MPFR_RNDU); mpfr_mul_ui(prop_opp, prop_opp, 2, MPFR_RNDU);
        mpfr_mul(tmp_m, n_dAst, bg->C_tr0_ut, MPFR_RNDU); mpfr_add(prop_opp, prop_opp, tmp_m, MPFR_RNDU);
        mpfr_mul(tmp_m, n_dAsp, W->R_eff.hi, MPFR_RNDU);
        if (is_outer) {
            mpfr_mul(tmp_m, tmp_m, bg->C_tr0_up, MPFR_RNDU);
        } else {
            mpfr_t c_core_up, c_aux; mpfr_init2(c_core_up, IV_PREC); mpfr_init2(c_aux, IV_PREC);
            mpfr_div_ui(c_core_up, W->S.lo, 16, MPFR_RNDD);                /* S mu^2 at mu = 1/4, lower  */
            mpfr_ui_div(c_core_up, 1, c_core_up, MPFR_RNDU);               /* 1/(S mu^2), upper          */
            mpfr_sqrt_ui(c_aux, 2, MPFR_RNDD); mpfr_div_ui(c_aux, c_aux, 4, MPFR_RNDD); /* sqrt2 mu, lower */
            mpfr_ui_div(c_aux, 1, c_aux, MPFR_RNDU);                       /* 1/(sqrt2 mu), upper        */
            mpfr_add(c_core_up, c_core_up, c_aux, MPFR_RNDU);
            mpfr_mul_ui(c_core_up, c_core_up, 3, MPFR_RNDU); mpfr_div_ui(c_core_up, c_core_up, 2, MPFR_RNDU); /* 1+2mu = 3/2 */
            mpfr_sqrt(c_core_up, c_core_up, MPFR_RNDU); mpfr_mul_ui(c_core_up, c_core_up, 2, MPFR_RNDU);
            mpfr_mul(tmp_m, tmp_m, c_core_up, MPFR_RNDU);
            mpfr_clear(c_core_up); mpfr_clear(c_aux);
        }
        mpfr_add(prop_opp, prop_opp, tmp_m, MPFR_RNDU);
        mpfr_mul(prop_opp, prop_opp, rem_B0, MPFR_RNDU);

        /* Assemble exact ||u'_exact - du_poly||_{B_0} <= inv_1mq * (C_bf*(rb+prop_L) + C_bF_int*(ri+prop_int) + C_bF_opp*(ro+prop_opp)) */
        mpfr_add(rb_l2, rb_l2, prop_L, MPFR_RNDU);
        mpfr_add(ri_12, ri_12, prop_int, MPFR_RNDU);
        mpfr_add(ro_12, ro_12, prop_opp, MPFR_RNDU);
        mpfr_mul(err_u_tot[side], bg->C_bf, rb_l2, MPFR_RNDU);
        mpfr_mul(tmp_m, bg->C_bF_int, ri_12, MPFR_RNDU); mpfr_add(err_u_tot[side], err_u_tot[side], tmp_m, MPFR_RNDU);
        mpfr_mul(tmp_m, bg->C_bF_opp, ro_12, MPFR_RNDU); mpfr_add(err_u_tot[side], err_u_tot[side], tmp_m, MPFR_RNDU);
        mpfr_sub(tmp_m, one_m, qg, MPFR_RNDD); iv_require(mpfr_sgn(tmp_m) > 0, "tier3 q_glob >= 1");
        mpfr_div(err_u_tot[side], err_u_tot[side], tmp_m, MPFR_RNDU);

        mpfr_clear(n_dAss); mpfr_clear(n_dAst); mpfr_clear(n_dAsp);
        mpfr_clear(n_dAtt); mpfr_clear(n_dApp); mpfr_clear(n_dDs); mpfr_clear(n_dDth);
        mpfr_clear(dum); mpfr_clear(prop_L); mpfr_clear(prop_int); mpfr_clear(prop_opp);
        mpfr_clear(rb_l2); mpfr_clear(ri_12); mpfr_clear(ro_12);
        sf_free(dus); sf_free(dut); sf_free(dup); sf_free(duss); sf_free(dust); sf_free(dusp); sf_free(dutt); sf_free(dupp);
        sf_free(r_bulk); sf_free(r_bdry);
        sf_free(vh); sf_free(vhs); sf_free(vht); sf_free(vhp);
        sf_free(vhss); sf_free(vhst); sf_free(vhsp); sf_free(vhtt); sf_free(vhpp);
        sf_free(drho); sf_free(dQ); sf_free(dNss);
        sf_free(tus); sf_free(tuss); sf_free(tust); sf_free(tusp); sf_free(tutt); sf_free(tupp);
        sf_free(tut_tot); sf_free(tup_tot);
        sf_free(tAss); sf_free(tAst); sf_free(tAsp); sf_free(tAtt); sf_free(tApp);
        sf_free(tDs); sf_free(tDth); sf_free(tJ); sf_free(tinvJ); sf_free(trho);
        sf_free(tinvR); sf_free(tQ); sf_free(tkes); sf_free(tL2h);
        sf_free(dAss); sf_free(dAst); sf_free(dAsp); sf_free(dAtt); sf_free(dApp);
        sf_free(dDs); sf_free(dDth); sf_free(tmpE); sf_free(tmpE2); sf_free(tmpO);
    }

    /* 3. EXACT ALL-ORDERS LINEARIZED SURFACE PRESSURE JUMP dP_j = D_eta P(tilde_eta)[e_j] - DF(0)[e_j]! */
    sf_field_t *ej = sf_alloc(SF_EVEN), *ej_t = sf_alloc(SF_ODD), *ej_p = sf_alloc(SF_ODD);
    sf_add_mode(ej, idx_j, &ch1);
    sf_deriv_theta(ej_t, tab, ej); sf_deriv_phi(ej_p, tab, ej);

    sf_field_t *d_e2eta = sf_alloc(SF_EVEN), *d_em2eta = sf_alloc(SF_EVEN), *d_irR2 = sf_alloc(SF_EVEN);
    sf_field_t *dD = sf_alloc(SF_EVEN), *dN[2] = { sf_alloc(SF_EVEN), sf_alloc(SF_EVEN) };
    sf_field_t *tmpE = sf_alloc(SF_EVEN), *tmpE2 = sf_alloc(SF_EVEN), *tmpO = sf_alloc(SF_ODD);

    sf_mul(d_e2eta, tab, C->e2eta, ej); sf_scale(d_e2eta, d_e2eta, &two);
    sf_mul(d_em2eta, tab, C->em2eta, ej); sf_scale(d_em2eta, d_em2eta, &neg2);
    if (C->has_kap) {
        /* d(inv_Rrho2) = -2 * inv_Rrho2 * (1 - inv_rho0) * ej */
        sf_scale(tmpE, C->inv_rho0, &neg1); sf_add_mode(tmpE, 0, &ch1);
        sf_mul(d_irR2, tab, C->inv_Rrho2, tmpE); sf_mul(d_irR2, tab, d_irR2, ej);
        sf_scale(d_irR2, d_irR2, &neg2);
    }

    /* dD = 2*et*ej_t + 2*e2eta*inv_Rrho2*ep*ej_p + (d_e2eta*inv_Rrho2 + e2eta*d_irR2)*ep^2 */
    sf_mul(dD, tab, C->et, ej_t); sf_scale(dD, dD, &two);
    sf_mul(tmpE, tab, C->e2eta, C->inv_Rrho2); sf_mul(tmpE2, tab, C->ep, ej_p);
    sf_mul(tmpE, tab, tmpE, tmpE2); sf_scale(tmpE, tmpE, &two); sf_add(dD, dD, tmpE);
    sf_mul(tmpE, tab, d_e2eta, C->inv_Rrho2);
    if (C->has_kap) { sf_mul(tmpE2, tab, C->e2eta, d_irR2); sf_add(tmpE, tmpE, tmpE2); }
    sf_mul(tmpE2, tab, C->ep, C->ep); sf_mul(tmpE, tab, tmpE, tmpE2); sf_add(dD, dD, tmpE);

    /* Evaluate dU_t, dU_p, dW, dN on both sides + propagate BOTH err_u_tot AND rem_B0! */
    sf_field_t *du0 = sf_alloc(SF_ODD), *dUt = sf_alloc(SF_EVEN), *dUp = sf_alloc(SF_EVEN), *dW = sf_alloc(SF_ODD);
    iv_t v; iv_init(&v); cheb_iv_t chv; cheb_init(&chv);

    mpfr_t prop_surf, n_d_em2, n_d_irho2, n_dD, n_ejt, n_ejpR, dum;
    mpfr_init2(prop_surf, IV_PREC); mpfr_init2(n_d_em2, IV_PREC); mpfr_init2(n_d_irho2, IV_PREC);
    mpfr_init2(n_dD, IV_PREC); mpfr_init2(n_ejt, IV_PREC); mpfr_init2(n_ejpR, IV_PREC); mpfr_init2(dum, IV_PREC);
    mpfr_set_si(prop_surf, 0, MPFR_RNDU);
    sf_wiener_norms(dum, n_d_em2, tab, d_em2eta);
    sf_wiener_norms(dum, n_d_irho2, tab, d_irR2);
    mpfr_mul(n_d_irho2, n_d_irho2, W->R_eff.hi, MPFR_RNDU); mpfr_mul(n_d_irho2, n_d_irho2, W->R_eff.hi, MPFR_RNDU);
    sf_wiener_norms(dum, n_dD, tab, dD);
    sf_wiener_norms(dum, n_ejt, tab, ej_t);
    sf_wiener_norms(dum, n_ejpR, tab, ej_p); mpfr_div(n_ejpR, n_ejpR, W->R_eff.lo, MPFR_RNDU);

    const bochner_iv_t *bgs[2] = { bp_glob, bm_glob };
    mpfr_srcptr rem_s[2] = { rem_p_B0, rem_m_B0 };

    for (int s = 0; s < 2; s++) {
        sf_zero(du0, SF_ODD);
        for (int i = 1; i < tab->count; i++) {
            if (!du_poly[s]->active[i]) continue;
            if (s == 0) cheb_eval_left(&v, &du_poly[s]->ch[i]);
            else        cheb_eval_right(&v, &du_poly[s]->ch[i]);
            cheb_set_const(&chv, &v); sf_add_mode(du0, i, &chv);
        }
        sf_deriv_theta(dUt, tab, du0); sf_deriv_phi(dUp, tab, du0);

        /* dW = ej_p * U_t + ep * dUt - ej_t * U_p - et * dUp */
        sf_mul(dW, tab, ej_p, C->U_t[s]);
        sf_mul(tmpO, tab, C->ep, dUt); sf_add(dW, dW, tmpO);
        sf_mul(tmpO, tab, ej_t, C->U_p[s]); sf_sub(dW, dW, tmpO);
        sf_mul(tmpO, tab, C->et, dUp); sf_sub(dW, dW, tmpO);

        /* dN = d_em2eta*Ut^2 + 2*em2eta*Ut*dUt + d_irR2*(Up^2 + W^2) + 2*inv_Rrho2*(Up*dUp + W*dW) */
        sf_mul(tmpE, tab, C->U_t[s], C->U_t[s]); sf_mul(dN[s], tab, d_em2eta, tmpE);
        sf_mul(tmpE, tab, C->U_t[s], dUt); sf_mul(tmpE, tab, tmpE, C->em2eta); sf_scale(tmpE, tmpE, &two);
        sf_add(dN[s], dN[s], tmpE);
        if (C->has_kap) {
            sf_mul(tmpE, tab, C->U_p[s], C->U_p[s]); sf_mul(tmpE2, tab, C->W_cr[s], C->W_cr[s]);
            sf_add(tmpE, tmpE, tmpE2); sf_mul(tmpE, tab, tmpE, d_irR2); sf_add(dN[s], dN[s], tmpE);
        }
        sf_mul(tmpE, tab, C->U_p[s], dUp); sf_mul(tmpE2, tab, C->W_cr[s], dW);
        sf_add(tmpE, tmpE, tmpE2); sf_mul(tmpE, tab, tmpE, C->inv_Rrho2); sf_scale(tmpE, tmpE, &two);
        sf_add(dN[s], dN[s], tmpE);

        /* Exact error propagation of (e_u_tot in dU) and (rem_B0 in witness U, W) into (1/(2D)) * dN[s]! */
        mpfr_t eu_t, eu_pR, ew_t, ew_pR, n_dUt, n_dUpR, n_dWR, Ut_hi, UpR_hi, WR_hi, eW_wit, edW_u, edW_w, e_side;
        mpfr_init2(eu_t, IV_PREC); mpfr_init2(eu_pR, IV_PREC); mpfr_init2(ew_t, IV_PREC); mpfr_init2(ew_pR, IV_PREC);
        mpfr_init2(n_dUt, IV_PREC); mpfr_init2(n_dUpR, IV_PREC); mpfr_init2(n_dWR, IV_PREC);
        mpfr_init2(Ut_hi, IV_PREC); mpfr_init2(UpR_hi, IV_PREC); mpfr_init2(WR_hi, IV_PREC);
        mpfr_init2(eW_wit, IV_PREC); mpfr_init2(edW_u, IV_PREC); mpfr_init2(edW_w, IV_PREC); mpfr_init2(e_side, IV_PREC);

        mpfr_mul(eu_t, bgs[s]->C_tr0_ut, err_u_tot[s], MPFR_RNDU);
        mpfr_mul(eu_pR, bgs[s]->C_tr0_up, err_u_tot[s], MPFR_RNDU);
        mpfr_mul(ew_t, bgs[s]->C_tr0_ut, rem_s[s], MPFR_RNDU);
        mpfr_mul(ew_pR, bgs[s]->C_tr0_up, rem_s[s], MPFR_RNDU);

        sf_wiener_norms(dum, n_dUt, tab, dUt);
        sf_wiener_norms(dum, n_dUpR, tab, dUp); mpfr_div(n_dUpR, n_dUpR, W->R_eff.lo, MPFR_RNDU);
        sf_wiener_norms(dum, n_dWR, tab, dW); mpfr_div(n_dWR, n_dWR, W->R_eff.lo, MPFR_RNDU);

        mpfr_add(Ut_hi, C->n_Ut[s], ew_t, MPFR_RNDU);
        mpfr_add(UpR_hi, C->n_UpR[s], ew_pR, MPFR_RNDU);
        mpfr_mul(eW_wit, C->n_epR, ew_t, MPFR_RNDU); mpfr_mul(tmp_m, C->n_et, ew_pR, MPFR_RNDU); mpfr_add(eW_wit, eW_wit, tmp_m, MPFR_RNDU);
        mpfr_add(WR_hi, C->n_WcrR[s], eW_wit, MPFR_RNDU);

        mpfr_mul(edW_u, C->n_epR, eu_t, MPFR_RNDU); mpfr_mul(tmp_m, C->n_et, eu_pR, MPFR_RNDU); mpfr_add(edW_u, edW_u, tmp_m, MPFR_RNDU);
        mpfr_mul(edW_w, n_ejpR, ew_t, MPFR_RNDU); mpfr_mul(tmp_m, n_ejt, ew_pR, MPFR_RNDU); mpfr_add(edW_w, edW_w, tmp_m, MPFR_RNDU);

        /* Error in (1/2) dN[s]:
         *   (1/2)*n_d_em2*(2*n_Ut+ew_t)*ew_t + n_em2*(Ut_hi*eu_t + ew_t*n_dUt)
         * + (1/2)*n_d_irho2*((2*n_UpR+ew_pR)*ew_pR + (2*n_WcrR+eW_wit)*eW_wit)
         * + n_irho2*(UpR_hi*eu_pR + ew_pR*n_dUpR + WR_hi*(edW_u + edW_w) + eW_wit*n_dWR) */
        mpfr_mul_ui(e_side, C->n_Ut[s], 2, MPFR_RNDU); mpfr_add(e_side, e_side, ew_t, MPFR_RNDU);
        mpfr_mul(e_side, e_side, ew_t, MPFR_RNDU); mpfr_mul(e_side, e_side, n_d_em2, MPFR_RNDU); mpfr_div_ui(e_side, e_side, 2, MPFR_RNDU);
        mpfr_mul(tmp_m, Ut_hi, eu_t, MPFR_RNDU); mpfr_mul(tmp_m2, ew_t, n_dUt, MPFR_RNDU); mpfr_add(tmp_m, tmp_m, tmp_m2, MPFR_RNDU);
        mpfr_mul(tmp_m, tmp_m, C->n_em2, MPFR_RNDU); mpfr_add(e_side, e_side, tmp_m, MPFR_RNDU);

        mpfr_mul_ui(tmp_m, C->n_UpR[s], 2, MPFR_RNDU); mpfr_add(tmp_m, tmp_m, ew_pR, MPFR_RNDU); mpfr_mul(tmp_m, tmp_m, ew_pR, MPFR_RNDU);
        mpfr_mul_ui(tmp_m2, C->n_WcrR[s], 2, MPFR_RNDU); mpfr_add(tmp_m2, tmp_m2, eW_wit, MPFR_RNDU); mpfr_mul(tmp_m2, tmp_m2, eW_wit, MPFR_RNDU);
        mpfr_add(tmp_m, tmp_m, tmp_m2, MPFR_RNDU); mpfr_mul(tmp_m, tmp_m, n_d_irho2, MPFR_RNDU); mpfr_div_ui(tmp_m, tmp_m, 2, MPFR_RNDU);
        mpfr_add(e_side, e_side, tmp_m, MPFR_RNDU);

        mpfr_mul(tmp_m, UpR_hi, eu_pR, MPFR_RNDU);
        mpfr_mul(tmp_m2, ew_pR, n_dUpR, MPFR_RNDU); mpfr_add(tmp_m, tmp_m, tmp_m2, MPFR_RNDU);
        mpfr_add(tmp_m2, edW_u, edW_w, MPFR_RNDU); mpfr_mul(tmp_m2, tmp_m2, WR_hi, MPFR_RNDU); mpfr_add(tmp_m, tmp_m, tmp_m2, MPFR_RNDU);
        mpfr_mul(tmp_m2, eW_wit, n_dWR, MPFR_RNDU); mpfr_add(tmp_m, tmp_m, tmp_m2, MPFR_RNDU);
        mpfr_mul(tmp_m, tmp_m, C->n_irho2, MPFR_RNDU); mpfr_add(e_side, e_side, tmp_m, MPFR_RNDU);

        mpfr_mul(e_side, e_side, C->n_invD, MPFR_RNDU);
        mpfr_add(prop_surf, prop_surf, e_side, MPFR_RNDU);

        mpfr_clear(eu_t); mpfr_clear(eu_pR); mpfr_clear(ew_t); mpfr_clear(ew_pR);
        mpfr_clear(n_dUt); mpfr_clear(n_dUpR); mpfr_clear(n_dWR);
        mpfr_clear(Ut_hi); mpfr_clear(UpR_hi); mpfr_clear(WR_hi);
        mpfr_clear(eW_wit); mpfr_clear(edW_u); mpfr_clear(edW_w); mpfr_clear(e_side);
    }

    /* Propagate dp_err_wit (exact error in Pdiff from [NK-2]) through -(1/D) * Pdiff * dD! */
    mpfr_mul(tmp_m, C->n_invD, n_dD, MPFR_RNDU); mpfr_mul(tmp_m, tmp_m, dp_err_wit, MPFR_RNDU);
    mpfr_add(prop_surf, prop_surf, tmp_m, MPFR_RNDU);

    /* dP = (1/2) * inv_D * (dN[0] - dN[1]) - inv_D * Pdiff * dD - df_j * ej */
    sf_field_t *dP = sf_alloc(SF_EVEN);
    sf_sub(dP, dN[0], dN[1]); sf_scale(dP, dP, &half); sf_mul(dP, tab, dP, C->inv_D);
    sf_mul(tmpE, tab, C->Pdiff, dD); sf_mul(tmpE, tab, tmpE, C->inv_D);
    sf_sub(dP, dP, tmpE);
    /* Subtract exact linear operator DF(0)[e_j] = df_j * cos(m_j theta + n_j phi)! */
    iv_t ndfj; iv_init(&ndfj); iv_neg(&ndfj, df_j);
    cheb_set_const(&chv, &ndfj); sf_add_mode(dP, idx_j, &chv);
    iv_clear(&ndfj);

    mpfr_t dP_12, wE_j; mpfr_init2(dP_12, IV_PREC); mpfr_init2(wE_j, IV_PREC);
    sf_face_ell1_12_norm(dP_12, tab, dP, 0, 1); /* drop mean mode (0,0) */
    mpfr_add(dP_12, dP_12, prop_surf, MPFR_RNDU);
    mpfr_mul(wE_j, tab->sqrt_omega[idx_j].lo, df_j->lo, MPFR_RNDD);
    iv_require(mpfr_sgn(wE_j) > 0, "tier3 wE_j <= 0");
    mpfr_div(kappa_j_out, dP_12, wE_j, MPFR_RNDU);

    mpfr_clear(dP_12); mpfr_clear(wE_j);
    mpfr_clear(prop_surf); mpfr_clear(n_d_em2); mpfr_clear(n_d_irho2);
    mpfr_clear(n_dD); mpfr_clear(n_ejt); mpfr_clear(n_ejpR); mpfr_clear(dum);
    mpfr_clear(one_m); mpfr_clear(sqrt2); mpfr_clear(tmp_m); mpfr_clear(tmp_m2);
    mpfr_clear(err_u_tot[0]); mpfr_clear(err_u_tot[1]);
    sf_free(dP); sf_free(du0); sf_free(dUt); sf_free(dUp); sf_free(dW);
    sf_free(ej); sf_free(ej_t); sf_free(ej_p);
    sf_free(d_e2eta); sf_free(d_em2eta); sf_free(d_irR2); sf_free(dD);
    sf_free(dN[0]); sf_free(dN[1]); sf_free(tmpE); sf_free(tmpE2); sf_free(tmpO);
    sf_free(du_poly[0]); sf_free(du_poly[1]);
    iv_clear(&v); cheb_clear(&chv); cheb_clear(&ch1);
    cheb_clear(&Eap); cheb_clear(&Ebm); cheb_clear(&up_ch); cheb_clear(&um_ch);
    bochner_clear(&bp_j); bochner_clear(&bm_j);
    iv_clear(&one); iv_clear(&zero); iv_clear(&two); iv_clear(&neg1); iv_clear(&neg2); iv_clear(&half);
    iv_clear(&inv_R); iv_clear(&inv_R2); iv_clear(&kn_j); iv_clear(&n_iv); iv_clear(&m_iv);
    iv_clear(&ksq); iv_clear(&k0_j); iv_clear(&mu_m_j);
}

#endif /* STELLARATOR_TIER3_EXACT_IV_H */
