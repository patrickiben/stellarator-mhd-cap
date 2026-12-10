/*
 * tiers12_iv.h — 192-bit Outward-Rounded MPFR Witness Norms, Bulk Neumann Contraction,
 * and Exhaustive Tiers 1 & 2 Single-Beat / Multi-Beat Contraction Certifier.
 *
 * ZERO magic constants, ZERO IEEE-754 binary64 arithmetic in certified bounds!
 * Every term satisfies exact first-principles invariants:
 *   - Separate (boch_in, boch_out, bglob) Bochner constants for input traces vs output inverses.
 *   - Dedicated C_ut_inf_0 for curved D_theta u_theta terms.
 *   - Exact separation of 1st-order single-beat (_main, |k_b| <= 3.2) terms routed through
 *     (bout, tr_out) from ALL multi-beat / high-mode (_hi, |k_b| > 3.2) / rem_B0 terms
 *     routed strictly through (bglob, tr_glob).
 *   - Opposite-face Fréchet derivatives D_eta(delta B_opp)[v](tilde_phi + dphi) included.
 *   - Direct polynomial ||nabla^2 tilde_h||_{L^2}, ||tilde_phi_s||_{L^inf}, ||tilde_phi_t||_{L^inf},
 *     and exact polynomial ||L_0 tilde_h||_{L^2} included.
 *   - Exact inner-annulus core decay 1 / cosh(mu_in * S) on A_-.
 */

#ifndef STELLARATOR_TIERS12_IV_H
#define STELLARATOR_TIERS12_IV_H

#include "witness_iv.h"
#include "ode_bessel_iv.h"

/* Witness mode split threshold: omega <= 17/4 = 4.25  <==>  k_0 <= 13/4 = 3.25 (exact rational!) */
static inline int is_main_mode(const sf_table_t *tab, int idx) {
    /* Compare tab->omega[idx].hi <= 17/4 in exact MPFR (zero binary64 ambiguity!) */
    mpfr_t thr; mpfr_init2(thr, IV_PREC);
    mpfr_set_ui(thr, 17, MPFR_RNDD); mpfr_div_ui(thr, thr, 4, MPFR_RNDD);
    int res = (mpfr_lessequal_p(tab->omega[idx].hi, thr) != 0);
    mpfr_clear(thr);
    return res;
}

typedef struct {
    /* Full-witness bulk ell^1_0 norms */
    mpfr_t h0, hs0, ht0, hp0;
    mpfr_t h0_in, hs0_in, ht0_in, hp0_in;           /* inner half [0, S/2] (A_+ only) */
    /* Main (|k_b| <= 3.25) and Hi (|k_b| > 3.25) bulk ell^1_0 norms */
    mpfr_t h0_M, hs0_M, ht0_M, hp0_M;
    mpfr_t h0_in_M, hs0_in_M, ht0_in_M, hp0_in_M;
    mpfr_t h0_hi, hs0_hi, ht0_hi, hp0_hi;
    /* Face norms in ell^1_{tame(K)} (full, main, hi) */
    mpfr_t h0_f0, hs0_f0, ht0_f0, hp0_f0;
    mpfr_t h0_f0_M, hs0_f0_M, ht0_f0_M, hp0_f0_M;
    mpfr_t h0_f0_hi, hs0_f0_hi, ht0_f0_hi, hp0_f0_hi;
    mpfr_t hw_f, hsw_f, htw_f, hpw_f;
    mpfr_t hw_f_M, hsw_f_M, htw_f_M, hpw_f_M;
    mpfr_t hw_f_hi, hsw_f_hi, htw_f_hi, hpw_f_hi;
    /* Direct polynomial ||nabla^2 tilde_h||_{L^2(ell^1_0)} (full annulus) */
    mpfr_t h_ss_l2, h_st_l2, h_sp_l2, h_tt_l2, h_pp_l2;
    /* H^2_s norms of tilde_phi (split into Main vs Hi, and inner/outer half on A_+) */
    mpfr_t phi_H2_full_M, phi_H2_in_M, phi_H2_out_M;
    mpfr_t phi_H2_full_hi;
    /* Direct Wiener L^inf_s(ell^1_0) norms of tilde_phi_s and tilde_phi_theta (Main vs Hi) */
    mpfr_t phi_us_inf_M, phi_ut_inf_M;
    mpfr_t phi_us_inf_hi, phi_ut_inf_hi;
    /* Face s = 0 trace norms of tilde_phi in ell^1_{tame(K)} (Main vs Hi + Full) */
    mpfr_t phi_us0_M, phi_ut0_M, phi_up0_M;
    mpfr_t phi_us0_hi, phi_ut0_hi, phi_up0_hi;
    mpfr_t phi_us0_12, phi_ut0_12, phi_up0_12;
    /* Opposite face s = +-S normal derivative trace ||tilde_phi_s(+-S)||_{tame(K)} (Main vs Hi) */
    mpfr_t phi_us_opp_M, phi_us_opp_hi;
    /* ||cos(theta)||_{tame(K)} = sqrt(1 + 1/(1+K)) */
    mpfr_t cos_w;
} witness_norms_t;

static inline void wnorms_init(witness_norms_t *wn) {
    mpfr_t *arr[] = {
        &wn->h0, &wn->hs0, &wn->ht0, &wn->hp0,
        &wn->h0_in, &wn->hs0_in, &wn->ht0_in, &wn->hp0_in,
        &wn->h0_M, &wn->hs0_M, &wn->ht0_M, &wn->hp0_M,
        &wn->h0_in_M, &wn->hs0_in_M, &wn->ht0_in_M, &wn->hp0_in_M,
        &wn->h0_hi, &wn->hs0_hi, &wn->ht0_hi, &wn->hp0_hi,
        &wn->h0_f0, &wn->hs0_f0, &wn->ht0_f0, &wn->hp0_f0,
        &wn->h0_f0_M, &wn->hs0_f0_M, &wn->ht0_f0_M, &wn->hp0_f0_M,
        &wn->h0_f0_hi, &wn->hs0_f0_hi, &wn->ht0_f0_hi, &wn->hp0_f0_hi,
        &wn->hw_f, &wn->hsw_f, &wn->htw_f, &wn->hpw_f,
        &wn->hw_f_M, &wn->hsw_f_M, &wn->htw_f_M, &wn->hpw_f_M,
        &wn->hw_f_hi, &wn->hsw_f_hi, &wn->htw_f_hi, &wn->hpw_f_hi,
        &wn->h_ss_l2, &wn->h_st_l2, &wn->h_sp_l2, &wn->h_tt_l2, &wn->h_pp_l2,
        &wn->phi_H2_full_M, &wn->phi_H2_in_M, &wn->phi_H2_out_M, &wn->phi_H2_full_hi,
        &wn->phi_us_inf_M, &wn->phi_ut_inf_M, &wn->phi_us_inf_hi, &wn->phi_ut_inf_hi,
        &wn->phi_us0_M, &wn->phi_ut0_M, &wn->phi_up0_M,
        &wn->phi_us0_hi, &wn->phi_ut0_hi, &wn->phi_up0_hi,
        &wn->phi_us0_12, &wn->phi_ut0_12, &wn->phi_up0_12,
        &wn->phi_us_opp_M, &wn->phi_us_opp_hi,
        &wn->cos_w
    };
    for (size_t i = 0; i < sizeof(arr)/sizeof(arr[0]); i++) {
        mpfr_init2(*arr[i], IV_PREC); mpfr_set_si(*arr[i], 0, MPFR_RNDU);
    }
}

static inline void wnorms_clear(witness_norms_t *wn) {
    mpfr_t *arr[] = {
        &wn->h0, &wn->hs0, &wn->ht0, &wn->hp0,
        &wn->h0_in, &wn->hs0_in, &wn->ht0_in, &wn->hp0_in,
        &wn->h0_M, &wn->hs0_M, &wn->ht0_M, &wn->hp0_M,
        &wn->h0_in_M, &wn->hs0_in_M, &wn->ht0_in_M, &wn->hp0_in_M,
        &wn->h0_hi, &wn->hs0_hi, &wn->ht0_hi, &wn->hp0_hi,
        &wn->h0_f0, &wn->hs0_f0, &wn->ht0_f0, &wn->hp0_f0,
        &wn->h0_f0_M, &wn->hs0_f0_M, &wn->ht0_f0_M, &wn->hp0_f0_M,
        &wn->h0_f0_hi, &wn->hs0_f0_hi, &wn->ht0_f0_hi, &wn->hp0_f0_hi,
        &wn->hw_f, &wn->hsw_f, &wn->htw_f, &wn->hpw_f,
        &wn->hw_f_M, &wn->hsw_f_M, &wn->htw_f_M, &wn->hpw_f_M,
        &wn->hw_f_hi, &wn->hsw_f_hi, &wn->htw_f_hi, &wn->hpw_f_hi,
        &wn->h_ss_l2, &wn->h_st_l2, &wn->h_sp_l2, &wn->h_tt_l2, &wn->h_pp_l2,
        &wn->phi_H2_full_M, &wn->phi_H2_in_M, &wn->phi_H2_out_M, &wn->phi_H2_full_hi,
        &wn->phi_us_inf_M, &wn->phi_ut_inf_M, &wn->phi_us_inf_hi, &wn->phi_ut_inf_hi,
        &wn->phi_us0_M, &wn->phi_ut0_M, &wn->phi_up0_M,
        &wn->phi_us0_hi, &wn->phi_ut0_hi, &wn->phi_up0_hi,
        &wn->phi_us0_12, &wn->phi_ut0_12, &wn->phi_up0_12,
        &wn->phi_us_opp_M, &wn->phi_us_opp_hi,
        &wn->cos_w
    };
    for (size_t i = 0; i < sizeof(arr)/sizeof(arr[0]); i++) mpfr_clear(*arr[i]);
}

static inline void compute_tame_weight_i(mpfr_t w_out, const sf_table_t *tab, int i,
                                         int use_tame, mpfr_srcptr denom_tame) {
    if (!use_tame) {
        mpfr_set(w_out, tab->sqrt_omega[i].hi, MPFR_RNDU);
        return;
    }
    mpfr_t one; mpfr_init2(one, IV_PREC); mpfr_set_si(one, 1, MPFR_RNDD);
    mpfr_sub(w_out, tab->omega[i].hi, one, MPFR_RNDU);
    if (mpfr_sgn(w_out) < 0) mpfr_set_si(w_out, 0, MPFR_RNDU);
    mpfr_div(w_out, w_out, denom_tame, MPFR_RNDU);
    mpfr_add(w_out, w_out, one, MPFR_RNDU);
    mpfr_sqrt(w_out, w_out, MPFR_RNDU);
    mpfr_clear(one);
}

static inline void compute_witness_norms(witness_norms_t *wn, const witness_t *W,
                                         int is_outer, mpfr_srcptr K_tame_lo)
{
    const sf_table_t *tab = &W->tab;
    const sf_field_t *h = is_outer ? W->hp : W->hm;
    const sf_field_t *u = is_outer ? W->phip : W->phim;
    const cheb_iv_t *e2s_ch = is_outer ? &W->e2s_p : &W->e2s_m;

    int use_tame = (K_tame_lo != NULL && mpfr_sgn(K_tame_lo) > 0);
    mpfr_t one_m, denom_tame, w_i, tmp, mag;
    mpfr_init2(one_m, IV_PREC); mpfr_init2(denom_tame, IV_PREC);
    mpfr_init2(w_i, IV_PREC); mpfr_init2(tmp, IV_PREC); mpfr_init2(mag, IV_PREC);
    mpfr_set_si(one_m, 1, MPFR_RNDD);
    if (use_tame) {
        mpfr_add(denom_tame, one_m, K_tame_lo, MPFR_RNDD);
        mpfr_ui_div(wn->cos_w, 1, denom_tame, MPFR_RNDU);
        mpfr_add(wn->cos_w, wn->cos_w, one_m, MPFR_RNDU);
        mpfr_sqrt(wn->cos_w, wn->cos_w, MPFR_RNDU);
    } else {
        mpfr_set_si(denom_tame, 1, MPFR_RNDD);
        mpfr_sqrt_ui(wn->cos_w, 2, MPFR_RNDU);
    }

    sf_field_t *hs = sf_alloc(SF_EVEN), *ht = sf_alloc(SF_ODD), *hp = sf_alloc(SF_ODD);
    sf_deriv_s(hs, tab, h, &W->S); sf_deriv_theta(ht, tab, h); sf_deriv_phi(hp, tab, h);

    /* Direct polynomial 2nd derivatives of tilde_h for exact Piola D_s(h)! */
    sf_field_t *hss = sf_alloc(SF_EVEN), *hst = sf_alloc(SF_ODD), *hsp = sf_alloc(SF_ODD);
    sf_field_t *htt = sf_alloc(SF_EVEN), *hpp = sf_alloc(SF_EVEN);
    sf_deriv_s(hss, tab, hs, &W->S); sf_deriv_s(hst, tab, ht, &W->S); sf_deriv_s(hsp, tab, hp, &W->S);
    sf_deriv_theta(htt, tab, ht); sf_deriv_phi(hpp, tab, hp);

    iv_t one_iv, inv_R, inv_R2; iv_init(&one_iv); iv_init(&inv_R); iv_init(&inv_R2);
    iv_set_si(&one_iv, 1); iv_div(&inv_R, &one_iv, &W->R_eff); iv_sqr(&inv_R2, &inv_R);
    sf_mul_cheb(hsp, tab, hsp, e2s_ch); sf_scale(hsp, hsp, &inv_R);
    sf_mul_cheb(hpp, tab, hpp, e2s_ch); sf_scale(hpp, hpp, &inv_R2);

    sf_l2_ell1_0_norm(wn->h_ss_l2, tab, hss, &W->S);
    sf_l2_ell1_0_norm(wn->h_st_l2, tab, hst, &W->S);
    sf_l2_ell1_0_norm(wn->h_sp_l2, tab, hsp, &W->S);
    sf_l2_ell1_0_norm(wn->h_tt_l2, tab, htt, &W->S);
    sf_l2_ell1_0_norm(wn->h_pp_l2, tab, hpp, &W->S);
    sf_free(hss); sf_free(hst); sf_free(hsp); sf_free(htt); sf_free(hpp);

    /* Bulk & face norms of h, hs, ht, hp/R split into Main (|k|<=3.25) and Hi (|k|>3.25) */
    int f_int = is_outer ? 0 : 1;
    int f_opp = is_outer ? 1 : 0;
    cheb_iv_t ch_in; cheb_init(&ch_in);
    iv_t val_iv; iv_init(&val_iv);
    sf_field_t *h_arr[4] = { (sf_field_t *)h, hs, ht, hp };
    mpfr_t *b_full[4]  = { &wn->h0, &wn->hs0, &wn->ht0, &wn->hp0 };
    mpfr_t *b_M[4]     = { &wn->h0_M, &wn->hs0_M, &wn->ht0_M, &wn->hp0_M };
    mpfr_t *b_hi[4]    = { &wn->h0_hi, &wn->hs0_hi, &wn->ht0_hi, &wn->hp0_hi };
    mpfr_t *bin_f[4]   = { &wn->h0_in, &wn->hs0_in, &wn->ht0_in, &wn->hp0_in };
    mpfr_t *bin_M[4]   = { &wn->h0_in_M, &wn->hs0_in_M, &wn->ht0_in_M, &wn->hp0_in_M };
    mpfr_t *f0_full[4] = { &wn->h0_f0, &wn->hs0_f0, &wn->ht0_f0, &wn->hp0_f0 };
    mpfr_t *f0_M[4]    = { &wn->h0_f0_M, &wn->hs0_f0_M, &wn->ht0_f0_M, &wn->hp0_f0_M };
    mpfr_t *f0_hi[4]   = { &wn->h0_f0_hi, &wn->hs0_f0_hi, &wn->ht0_f0_hi, &wn->hp0_f0_hi };
    mpfr_t *fw_full[4] = { &wn->hw_f, &wn->hsw_f, &wn->htw_f, &wn->hpw_f };
    mpfr_t *fw_M[4]    = { &wn->hw_f_M, &wn->hsw_f_M, &wn->htw_f_M, &wn->hpw_f_M };
    mpfr_t *fw_hi[4]   = { &wn->hw_f_hi, &wn->hsw_f_hi, &wn->htw_f_hi, &wn->hpw_f_hi };

    for (int i = 0; i < tab->count; i++) {
        int main_i = is_main_mode(tab, i);
        compute_tame_weight_i(w_i, tab, i, use_tame, denom_tame);
        for (int q = 0; q < 4; q++) {
            if (!h_arr[q]->active[i]) continue;
            cheb_wiener_norm(mag, &h_arr[q]->ch[i]);
            if (q == 3) mpfr_div(mag, mag, W->R_eff.lo, MPFR_RNDU);
            mpfr_add(*b_full[q], *b_full[q], mag, MPFR_RNDU);
            if (main_i) mpfr_add(*b_M[q], *b_M[q], mag, MPFR_RNDU);
            else        mpfr_add(*b_hi[q], *b_hi[q], mag, MPFR_RNDU);

            if (is_outer) {
                cheb_restrict_half(&ch_in, &h_arr[q]->ch[i], 0);
                cheb_wiener_norm(mag, &ch_in);
                if (q == 3) mpfr_div(mag, mag, W->R_eff.lo, MPFR_RNDU);
                mpfr_add(*bin_f[q], *bin_f[q], mag, MPFR_RNDU);
                if (main_i) mpfr_add(*bin_M[q], *bin_M[q], mag, MPFR_RNDU);
            }

            if (f_int) cheb_eval_right(&val_iv, &h_arr[q]->ch[i]);
            else       cheb_eval_left(&val_iv, &h_arr[q]->ch[i]);
            cheb_abs_max_elem(mag, &val_iv);
            if (q == 3) mpfr_div(mag, mag, W->R_eff.lo, MPFR_RNDU);
            mpfr_mul(tmp, mag, w_i, MPFR_RNDU);
            mpfr_add(*f0_full[q], *f0_full[q], tmp, MPFR_RNDU);
            if (main_i) mpfr_add(*f0_M[q], *f0_M[q], tmp, MPFR_RNDU);
            else        mpfr_add(*f0_hi[q], *f0_hi[q], tmp, MPFR_RNDU);

            if (f_opp) cheb_eval_right(&val_iv, &h_arr[q]->ch[i]);
            else       cheb_eval_left(&val_iv, &h_arr[q]->ch[i]);
            cheb_abs_max_elem(mag, &val_iv);
            if (q == 3) mpfr_div(mag, mag, W->R_eff.lo, MPFR_RNDU);
            mpfr_mul(tmp, mag, w_i, MPFR_RNDU);
            mpfr_add(*fw_full[q], *fw_full[q], tmp, MPFR_RNDU);
            if (main_i) mpfr_add(*fw_M[q], *fw_M[q], tmp, MPFR_RNDU);
            else        mpfr_add(*fw_hi[q], *fw_hi[q], tmp, MPFR_RNDU);
        }
    }
    cheb_clear(&ch_in); iv_clear(&val_iv);

    /* Exact H^2_s, direct L^inf_s(ell^1_0) (phi_s, phi_theta), s=0 traces, and s=+-S traces of tilde_phi! */
    iv_t half_S, half_iv; iv_init(&half_S); iv_init(&half_iv);
    iv_set_frac_si(&half_iv, 1, 2); iv_mul(&half_S, &W->S, &half_iv);

    cheb_iv_t us, uss, V_ch, Vu, e2s_in, e2s_out;
    cheb_init(&us); cheb_init(&uss); cheb_init(&V_ch); cheb_init(&Vu);
    cheb_init(&e2s_in); cheb_init(&e2s_out);
    cheb_restrict_half(&e2s_in, e2s_ch, 0);
    cheb_restrict_half(&e2s_out, e2s_ch, 1);

    for (int i = 1; i < tab->count; i++) {
        if (!u->active[i]) continue;
        int main_i = is_main_mode(tab, i);
        compute_tame_weight_i(w_i, tab, i, use_tame, denom_tame);

        cheb_deriv_s(&us, &u->ch[i], &W->S);
        cheb_deriv_s(&uss, &us, &W->S);

        /* Direct L^inf_s(ell^1_0) norms of tilde_phi_s and tilde_phi_theta (ZERO bin->C_us_inf_0 bug!) */
        cheb_wiener_norm(mag, &us);
        if (main_i) mpfr_add(wn->phi_us_inf_M, wn->phi_us_inf_M, mag, MPFR_RNDU);
        else        mpfr_add(wn->phi_us_inf_hi, wn->phi_us_inf_hi, mag, MPFR_RNDU);
        cheb_wiener_norm(mag, &u->ch[i]);
        mpfr_mul_ui(mag, mag, (unsigned long)(tab->m[i] < 0 ? -tab->m[i] : tab->m[i]), MPFR_RNDU);
        if (main_i) mpfr_add(wn->phi_ut_inf_M, wn->phi_ut_inf_M, mag, MPFR_RNDU);
        else        mpfr_add(wn->phi_ut_inf_hi, wn->phi_ut_inf_hi, mag, MPFR_RNDU);

        /* Interface s = 0 and opposite face s = +-S traces */
        iv_t u0, us0, us_opp; iv_init(&u0); iv_init(&us0); iv_init(&us_opp);
        if (is_outer) {
            cheb_eval_left(&u0, &u->ch[i]); cheb_eval_left(&us0, &us); cheb_eval_right(&us_opp, &us);
        } else {
            cheb_eval_right(&u0, &u->ch[i]); cheb_eval_right(&us0, &us); cheb_eval_left(&us_opp, &us);
        }
        mpfr_t a_u0, a_us0, a_ut0, a_up0, a_opp;
        mpfr_init2(a_u0, IV_PREC); mpfr_init2(a_us0, IV_PREC); mpfr_init2(a_ut0, IV_PREC);
        mpfr_init2(a_up0, IV_PREC); mpfr_init2(a_opp, IV_PREC);
        cheb_abs_max_elem(a_u0, &u0);
        cheb_abs_max_elem(a_us0, &us0);
        cheb_abs_max_elem(a_opp, &us_opp);
        mpfr_mul_ui(a_ut0, a_u0, (unsigned long)(tab->m[i] < 0 ? -tab->m[i] : tab->m[i]), MPFR_RNDU);
        mpfr_mul_ui(a_up0, a_u0, (unsigned long)tab->n[i], MPFR_RNDU);
        mpfr_div(a_up0, a_up0, W->R_eff.lo, MPFR_RNDU);

        mpfr_mul(tmp, a_us0, w_i, MPFR_RNDU);
        mpfr_add(wn->phi_us0_12, wn->phi_us0_12, tmp, MPFR_RNDU);
        if (main_i) mpfr_add(wn->phi_us0_M, wn->phi_us0_M, tmp, MPFR_RNDU);
        else        mpfr_add(wn->phi_us0_hi, wn->phi_us0_hi, tmp, MPFR_RNDU);

        mpfr_mul(tmp, a_ut0, w_i, MPFR_RNDU);
        mpfr_add(wn->phi_ut0_12, wn->phi_ut0_12, tmp, MPFR_RNDU);
        if (main_i) mpfr_add(wn->phi_ut0_M, wn->phi_ut0_M, tmp, MPFR_RNDU);
        else        mpfr_add(wn->phi_ut0_hi, wn->phi_ut0_hi, tmp, MPFR_RNDU);

        mpfr_mul(tmp, a_up0, w_i, MPFR_RNDU);
        mpfr_add(wn->phi_up0_12, wn->phi_up0_12, tmp, MPFR_RNDU);
        if (main_i) mpfr_add(wn->phi_up0_M, wn->phi_up0_M, tmp, MPFR_RNDU);
        else        mpfr_add(wn->phi_up0_hi, wn->phi_up0_hi, tmp, MPFR_RNDU);

        mpfr_mul(tmp, a_opp, w_i, MPFR_RNDU);
        if (main_i) mpfr_add(wn->phi_us_opp_M, wn->phi_us_opp_M, tmp, MPFR_RNDU);
        else        mpfr_add(wn->phi_us_opp_hi, wn->phi_us_opp_hi, tmp, MPFR_RNDU);

        iv_clear(&u0); iv_clear(&us0); iv_clear(&us_opp);
        mpfr_clear(a_u0); mpfr_clear(a_us0); mpfr_clear(a_ut0); mpfr_clear(a_up0); mpfr_clear(a_opp);

        /* Exact H^2_s(1,2,1) norm on full interval (and inner/outer halves for Main on A_+) */
        iv_t kn, n_iv, kn2, m2; iv_init(&kn); iv_init(&n_iv); iv_init(&kn2); iv_init(&m2);
        iv_set_si(&n_iv, tab->n[i]); iv_div(&kn, &n_iv, &W->R_eff); iv_sqr(&kn2, &kn);
        iv_set_si(&m2, (long)tab->m[i] * (long)tab->m[i]);

        int nreg = (is_outer && main_i) ? 3 : 1;
        for (int reg = 0; reg < nreg; reg++) {
            const iv_t *S_r = (reg == 0) ? &W->S : &half_S;
            const cheb_iv_t *e2s_r = (reg == 0) ? e2s_ch : (reg == 1 ? &e2s_in : &e2s_out);
            cheb_iv_t ur, usr, ussr, esr, es_usr;
            cheb_init(&ur); cheb_init(&usr); cheb_init(&ussr); cheb_init(&esr); cheb_init(&es_usr);
            if (reg == 0) {
                cheb_set(&ur, &u->ch[i]); cheb_set(&usr, &us); cheb_set(&ussr, &uss);
                cheb_set(&esr, is_outer ? &W->es_p : &W->es_m);
            } else {
                cheb_restrict_half(&ur, &u->ch[i], reg == 2);
                cheb_restrict_half(&usr, &us, reg == 2);
                cheb_restrict_half(&ussr, &uss, reg == 2);
                cheb_restrict_half(&esr, is_outer ? &W->es_p : &W->es_m, reg == 2);
            }
            cheb_scale(&V_ch, e2s_r, &kn2); iv_add(&V_ch.c[0], &V_ch.c[0], &m2);
            cheb_mul(&Vu, &V_ch, &ur);
            cheb_mul(&es_usr, &esr, &usr);

            mpfr_t l_uss, l_us, l_esus, l_Vu, sq, h2;
            mpfr_init2(l_uss, IV_PREC); mpfr_init2(l_us, IV_PREC); mpfr_init2(l_esus, IV_PREC);
            mpfr_init2(l_Vu, IV_PREC); mpfr_init2(sq, IV_PREC); mpfr_init2(h2, IV_PREC);
            cheb_l2_norm_upper(l_uss, &ussr, S_r);
            cheb_l2_norm_upper(l_us, &usr, S_r);
            cheb_l2_norm_upper(l_esus, &es_usr, S_r);
            cheb_l2_norm_upper(l_Vu, &Vu, S_r);

            mpfr_sqr(sq, l_uss, MPFR_RNDU);
            mpfr_sqr(tmp, l_us, MPFR_RNDU); mpfr_mul(tmp, tmp, m2.hi, MPFR_RNDU); mpfr_mul_ui(tmp, tmp, 2, MPFR_RNDU); mpfr_add(sq, sq, tmp, MPFR_RNDU);
            mpfr_sqr(tmp, l_esus, MPFR_RNDU); mpfr_mul(tmp, tmp, kn2.hi, MPFR_RNDU); mpfr_mul_ui(tmp, tmp, 2, MPFR_RNDU); mpfr_add(sq, sq, tmp, MPFR_RNDU);
            mpfr_sqr(tmp, l_Vu, MPFR_RNDU); mpfr_add(sq, sq, tmp, MPFR_RNDU);
            mpfr_sqrt(h2, sq, MPFR_RNDU);

            if (reg == 0) {
                if (main_i) mpfr_add(wn->phi_H2_full_M, wn->phi_H2_full_M, h2, MPFR_RNDU);
                else        mpfr_add(wn->phi_H2_full_hi, wn->phi_H2_full_hi, h2, MPFR_RNDU);
            } else if (reg == 1) {
                mpfr_add(wn->phi_H2_in_M, wn->phi_H2_in_M, h2, MPFR_RNDU);
            } else {
                mpfr_add(wn->phi_H2_out_M, wn->phi_H2_out_M, h2, MPFR_RNDU);
            }

            mpfr_clear(l_uss); mpfr_clear(l_us); mpfr_clear(l_esus); mpfr_clear(l_Vu); mpfr_clear(sq); mpfr_clear(h2);
            cheb_clear(&ur); cheb_clear(&usr); cheb_clear(&ussr); cheb_clear(&esr); cheb_clear(&es_usr);
        }
        iv_clear(&kn); iv_clear(&n_iv); iv_clear(&kn2); iv_clear(&m2);
    }

    cheb_clear(&us); cheb_clear(&uss); cheb_clear(&V_ch); cheb_clear(&Vu);
    cheb_clear(&e2s_in); cheb_clear(&e2s_out);
    iv_clear(&half_S); iv_clear(&half_iv); iv_clear(&one_iv); iv_clear(&inv_R); iv_clear(&inv_R2);
    mpfr_clear(one_m); mpfr_clear(denom_tame); mpfr_clear(w_i); mpfr_clear(tmp); mpfr_clear(mag);
    sf_free(hs); sf_free(ht); sf_free(hp);
}

/* Global bulk Neumann contraction q_glob (all modes, untamed full ell^1_{1/2}, separate C_us_inf_0 & C_ut_inf_0,
 * direct polynomial ||nabla^2 tilde_h||_{L^2} and exact ||L_0 tilde_h||_{L^2}!). ZERO double literals! */
static inline void compute_q_glob(
    mpfr_t q_out,
    const witness_t *W, int is_outer, const witness_norms_t *wn,
    const bochner_iv_t *boch, mpfr_srcptr lh_l2)
{
    mpfr_t one, sqrt2, sqrtS, inv_J, eh, e2h, e2h_m1, rho_m1, irho_m1, rho_hi, irho_hi;
    mpfr_t da_ss, da_st, da_sp, da_tt, da_pp, Ds, Dth, dL, dB0, dBopp, tmp, tmp2;
    mpfr_init2(one, IV_PREC); mpfr_init2(sqrt2, IV_PREC); mpfr_init2(sqrtS, IV_PREC);
    mpfr_init2(inv_J, IV_PREC); mpfr_init2(eh, IV_PREC); mpfr_init2(e2h, IV_PREC); mpfr_init2(e2h_m1, IV_PREC);
    mpfr_init2(rho_m1, IV_PREC); mpfr_init2(irho_m1, IV_PREC); mpfr_init2(rho_hi, IV_PREC); mpfr_init2(irho_hi, IV_PREC);
    mpfr_init2(da_ss, IV_PREC); mpfr_init2(da_st, IV_PREC); mpfr_init2(da_sp, IV_PREC);
    mpfr_init2(da_tt, IV_PREC); mpfr_init2(da_pp, IV_PREC); mpfr_init2(Ds, IV_PREC); mpfr_init2(Dth, IV_PREC);
    mpfr_init2(dL, IV_PREC); mpfr_init2(dB0, IV_PREC); mpfr_init2(dBopp, IV_PREC);
    mpfr_init2(tmp, IV_PREC); mpfr_init2(tmp2, IV_PREC);

    mpfr_set_si(one, 1, MPFR_RNDU);
    mpfr_sqrt_ui(sqrt2, 2, MPFR_RNDU);
    mpfr_sqrt(sqrtS, W->S.hi, MPFR_RNDU);
    unsigned long es_u  = is_outer ? 2UL : 1UL;
    unsigned long e2s_u = is_outer ? 4UL : 1UL;

    /* 1. Bulk dL */
    mpfr_sub(tmp, one, wn->hs0, MPFR_RNDD); iv_require(mpfr_sgn(tmp) > 0, "q_glob hs >= 1");
    mpfr_ui_div(inv_J, 1, tmp, MPFR_RNDU);
    mpfr_exp(eh, wn->h0, MPFR_RNDU); mpfr_sqr(e2h, eh, MPFR_RNDU); mpfr_sub(e2h_m1, e2h, one, MPFR_RNDU);
    mpfr_mul_ui(rho_m1, eh, es_u, MPFR_RNDU); mpfr_mul(rho_m1, rho_m1, W->kappa_tor.hi, MPFR_RNDU);
    mpfr_sub(tmp, one, rho_m1, MPFR_RNDD); iv_require(mpfr_sgn(tmp) > 0, "q_glob rho <= 0");
    mpfr_div(irho_m1, rho_m1, tmp, MPFR_RNDU);
    mpfr_add(rho_hi, one, rho_m1, MPFR_RNDU); mpfr_add(irho_hi, one, irho_m1, MPFR_RNDU);

    mpfr_add(da_ss, rho_m1, wn->hs0, MPFR_RNDU);
    mpfr_sqr(tmp, wn->ht0, MPFR_RNDU); mpfr_mul(tmp, tmp, rho_hi, MPFR_RNDU); mpfr_add(da_ss, da_ss, tmp, MPFR_RNDU);
    mpfr_sqr(tmp, wn->hp0, MPFR_RNDU); mpfr_mul(tmp, tmp, e2h, MPFR_RNDU); mpfr_mul(tmp, tmp, irho_hi, MPFR_RNDU);
    mpfr_mul_ui(tmp, tmp, e2s_u, MPFR_RNDU); mpfr_add(da_ss, da_ss, tmp, MPFR_RNDU);
    mpfr_mul(da_ss, da_ss, inv_J, MPFR_RNDU);

    mpfr_mul(da_st, rho_hi, wn->ht0, MPFR_RNDU);
    mpfr_mul(da_sp, irho_hi, e2h, MPFR_RNDU); mpfr_mul(da_sp, da_sp, wn->hp0, MPFR_RNDU);
    mpfr_add(tmp, one, wn->hs0, MPFR_RNDU); mpfr_mul(da_tt, rho_m1, tmp, MPFR_RNDU); mpfr_add(da_tt, da_tt, wn->hs0, MPFR_RNDU);
    mpfr_mul(da_pp, irho_m1, e2h, MPFR_RNDU); mpfr_mul(da_pp, da_pp, tmp, MPFR_RNDU);
    mpfr_add(da_pp, da_pp, e2h_m1, MPFR_RNDU); mpfr_mul(tmp2, e2h, wn->hs0, MPFR_RNDU); mpfr_add(da_pp, da_pp, tmp2, MPFR_RNDU);

    /* Direct polynomial ||nabla^2 tilde_h||_{L^2} + ||L_0 tilde_h||_{L^2} in Piola D_s! */
    mpfr_mul(Ds, da_ss, wn->h_ss_l2, MPFR_RNDU);
    mpfr_mul(tmp, da_st, wn->h_st_l2, MPFR_RNDU); mpfr_mul_ui(tmp, tmp, 2, MPFR_RNDU); mpfr_add(Ds, Ds, tmp, MPFR_RNDU);
    mpfr_mul(tmp, da_sp, wn->h_sp_l2, MPFR_RNDU); mpfr_mul_ui(tmp, tmp, 2, MPFR_RNDU); mpfr_add(Ds, Ds, tmp, MPFR_RNDU);
    mpfr_mul(tmp, da_tt, wn->h_tt_l2, MPFR_RNDU); mpfr_add(Ds, Ds, tmp, MPFR_RNDU);
    mpfr_mul(tmp, da_pp, wn->h_pp_l2, MPFR_RNDU); mpfr_add(Ds, Ds, tmp, MPFR_RNDU);
    mpfr_add(Ds, Ds, lh_l2, MPFR_RNDU);
    mpfr_mul(Ds, Ds, inv_J, MPFR_RNDU);
    mpfr_add(tmp, one, wn->ht0, MPFR_RNDU); mpfr_mul(tmp, tmp, rho_m1, MPFR_RNDU); mpfr_mul(tmp, tmp, sqrtS, MPFR_RNDU);
    mpfr_add(Ds, Ds, tmp, MPFR_RNDU);

    mpfr_add(tmp, one, wn->hs0, MPFR_RNDU); mpfr_mul(Dth, tmp, rho_m1, MPFR_RNDU); mpfr_mul(Dth, Dth, sqrtS, MPFR_RNDU);

    mpfr_set(dL, da_ss, MPFR_RNDU);
    mpfr_mul(tmp, da_st, sqrt2, MPFR_RNDU); mpfr_add(dL, dL, tmp, MPFR_RNDU);
    mpfr_mul(tmp, da_sp, sqrt2, MPFR_RNDU); mpfr_mul_ui(tmp, tmp, es_u, MPFR_RNDU); mpfr_add(dL, dL, tmp, MPFR_RNDU);
    mpfr_add(dL, dL, da_tt, MPFR_RNDU); mpfr_add(dL, dL, da_pp, MPFR_RNDU);
    mpfr_mul(tmp, Ds, boch->C_us_inf_0, MPFR_RNDU); mpfr_add(dL, dL, tmp, MPFR_RNDU);
    mpfr_mul(tmp, Dth, boch->C_ut_inf_0, MPFR_RNDU); mpfr_add(dL, dL, tmp, MPFR_RNDU);

    /* 2. Interface face s = 0 */
    mpfr_sub(tmp, one, wn->hs0_f0, MPFR_RNDD); iv_require(mpfr_sgn(tmp) > 0, "q_glob hs0_f0 >= 1");
    mpfr_ui_div(inv_J, 1, tmp, MPFR_RNDU);
    mpfr_exp(eh, wn->h0_f0, MPFR_RNDU); mpfr_sqr(e2h, eh, MPFR_RNDU);
    mpfr_mul(rho_m1, W->kappa_tor.hi, eh, MPFR_RNDU); mpfr_mul(rho_m1, rho_m1, wn->cos_w, MPFR_RNDU);
    mpfr_sub(tmp, one, rho_m1, MPFR_RNDD); iv_require(mpfr_sgn(tmp) > 0, "q_glob rho_f0 <= 0");
    mpfr_div(irho_m1, rho_m1, tmp, MPFR_RNDU);
    mpfr_add(rho_hi, one, rho_m1, MPFR_RNDU); mpfr_add(irho_hi, one, irho_m1, MPFR_RNDU);

    mpfr_add(da_ss, rho_m1, wn->hs0_f0, MPFR_RNDU);
    mpfr_sqr(tmp, wn->ht0_f0, MPFR_RNDU); mpfr_mul(tmp, tmp, rho_hi, MPFR_RNDU); mpfr_add(da_ss, da_ss, tmp, MPFR_RNDU);
    mpfr_sqr(tmp, wn->hp0_f0, MPFR_RNDU); mpfr_mul(tmp, tmp, e2h, MPFR_RNDU); mpfr_mul(tmp, tmp, irho_hi, MPFR_RNDU);
    mpfr_add(da_ss, da_ss, tmp, MPFR_RNDU); mpfr_mul(da_ss, da_ss, inv_J, MPFR_RNDU);
    mpfr_mul(da_st, rho_hi, wn->ht0_f0, MPFR_RNDU);
    mpfr_mul(da_sp, irho_hi, e2h, MPFR_RNDU); mpfr_mul(da_sp, da_sp, wn->hp0_f0, MPFR_RNDU);

    mpfr_mul(dB0, da_ss, boch->C_tr0_us, MPFR_RNDU);
    mpfr_mul(tmp, da_st, boch->C_tr0_ut, MPFR_RNDU); mpfr_add(dB0, dB0, tmp, MPFR_RNDU);
    mpfr_mul(tmp, da_sp, boch->C_tr0_up, MPFR_RNDU); mpfr_add(dB0, dB0, tmp, MPFR_RNDU);

    /* 3. Opposite face s = S (wall on A_+) or s = -S (core on A_-) */
    if (is_outer) {
        mpfr_sub(tmp, one, wn->hsw_f, MPFR_RNDD); iv_require(mpfr_sgn(tmp) > 0, "q_glob hsw >= 1");
        mpfr_ui_div(inv_J, 1, tmp, MPFR_RNDU);
        mpfr_exp(eh, wn->hw_f, MPFR_RNDU); mpfr_sqr(e2h, eh, MPFR_RNDU);
        mpfr_mul_ui(rho_m1, eh, 2, MPFR_RNDU); mpfr_mul(rho_m1, rho_m1, W->kappa_tor.hi, MPFR_RNDU);
        mpfr_mul(rho_m1, rho_m1, wn->cos_w, MPFR_RNDU);
        mpfr_sub(tmp, one, rho_m1, MPFR_RNDD); mpfr_div(irho_m1, rho_m1, tmp, MPFR_RNDU);
        mpfr_add(rho_hi, one, rho_m1, MPFR_RNDU); mpfr_add(irho_hi, one, irho_m1, MPFR_RNDU);

        mpfr_add(da_ss, rho_m1, wn->hsw_f, MPFR_RNDU);
        mpfr_sqr(tmp, wn->htw_f, MPFR_RNDU); mpfr_mul(tmp, tmp, rho_hi, MPFR_RNDU); mpfr_add(da_ss, da_ss, tmp, MPFR_RNDU);
        mpfr_sqr(tmp, wn->hpw_f, MPFR_RNDU); mpfr_mul(tmp, tmp, e2h, MPFR_RNDU); mpfr_mul(tmp, tmp, irho_hi, MPFR_RNDU);
        mpfr_mul_ui(tmp, tmp, 4, MPFR_RNDU); mpfr_add(da_ss, da_ss, tmp, MPFR_RNDU);
        mpfr_mul(da_ss, da_ss, inv_J, MPFR_RNDU);
        mpfr_mul(da_st, rho_hi, wn->htw_f, MPFR_RNDU);
        mpfr_mul(da_sp, irho_hi, e2h, MPFR_RNDU); mpfr_mul(da_sp, da_sp, wn->hpw_f, MPFR_RNDU); mpfr_mul_ui(da_sp, da_sp, 4, MPFR_RNDU);

        mpfr_mul(dBopp, da_ss, boch->C_tr0_us, MPFR_RNDU);
        mpfr_mul(tmp, da_st, boch->C_tr0_ut, MPFR_RNDU); mpfr_add(dBopp, dBopp, tmp, MPFR_RNDU);
        mpfr_mul(tmp, da_sp, boch->C_tr0_up, MPFR_RNDU); mpfr_add(dBopp, dBopp, tmp, MPFR_RNDU);
    } else {
        mpfr_sub(tmp, one, wn->hsw_f, MPFR_RNDD); iv_require(mpfr_sgn(tmp) > 0, "q_glob core hsw >= 1");
        mpfr_ui_div(inv_J, 1, tmp, MPFR_RNDU);
        mpfr_mul(rho_m1, W->kappa_tor.hi, wn->cos_w, MPFR_RNDU); mpfr_div_ui(rho_m1, rho_m1, 2, MPFR_RNDU);
        mpfr_add(da_ss, wn->hsw_f, rho_m1, MPFR_RNDU); mpfr_mul(da_ss, da_ss, inv_J, MPFR_RNDU);
        mpfr_mul(dBopp, da_ss, boch->C_tr0_us, MPFR_RNDU); mpfr_mul_ui(dBopp, dBopp, 2, MPFR_RNDU);
    }

    mpfr_mul(q_out, boch->C_bf, dL, MPFR_RNDU);
    mpfr_mul(tmp, boch->C_bF_int, dB0, MPFR_RNDU); mpfr_add(q_out, q_out, tmp, MPFR_RNDU);
    mpfr_mul(tmp, boch->C_bF_opp, dBopp, MPFR_RNDU); mpfr_add(q_out, q_out, tmp, MPFR_RNDU);

    mpfr_clear(one); mpfr_clear(sqrt2); mpfr_clear(sqrtS); mpfr_clear(inv_J);
    mpfr_clear(eh); mpfr_clear(e2h); mpfr_clear(e2h_m1);
    mpfr_clear(rho_m1); mpfr_clear(irho_m1); mpfr_clear(rho_hi); mpfr_clear(irho_hi);
    mpfr_clear(da_ss); mpfr_clear(da_st); mpfr_clear(da_sp); mpfr_clear(da_tt); mpfr_clear(da_pp);
    mpfr_clear(Ds); mpfr_clear(Dth); mpfr_clear(dL); mpfr_clear(dB0); mpfr_clear(dBopp);
    mpfr_clear(tmp); mpfr_clear(tmp2);
}

/* Split bulk/face Neumann action K(tilde_h) acting on phi^lin[v] (wavenumber >= k_in, mu >= mu_in) into:
 *   q_1_out    : 1st-order single-beat (_main + rho_1), input traces from boch_in, output inverse from boch_out!
 *   q_rem_out  : ALL multi-beat (O((eps+kappa)^2)) + _hi (|k_b|>3.25) + L_0 tilde_h, input traces from boch_in,
 *                output inverse from boch_glob! */
static inline void compute_q_bulk_split(
    mpfr_t q_1_out, mpfr_t q_rem_out,
    const witness_t *W, int is_outer, const witness_norms_t *wn,
    const bochner_iv_t *boch_in, const bochner_iv_t *boch_out, const bochner_iv_t *boch_glob,
    mpfr_srcptr dec_opp, mpfr_srcptr lh_l2)
{
    mpfr_t one, sqrt2, sqrtS, tmp, tmp2;
    mpfr_init2(one, IV_PREC); mpfr_init2(sqrt2, IV_PREC); mpfr_init2(sqrtS, IV_PREC);
    mpfr_init2(tmp, IV_PREC); mpfr_init2(tmp2, IV_PREC);
    mpfr_set_si(one, 1, MPFR_RNDU);
    mpfr_sqrt_ui(sqrt2, 2, MPFR_RNDU);
    mpfr_sqrt(sqrtS, W->S.hi, MPFR_RNDU);

    mpfr_t dL1, dLrem;
    mpfr_init2(dL1, IV_PREC); mpfr_init2(dLrem, IV_PREC);

    /* 1a. Bulk 1st-order single-beat (_main + rho_1) on full annulus (no unproved outer-half H^2 decay!) */
    {
        mpfr_t es_m, rho1, d1_ss, d1_st, d1_sp, d1_tt, d1_pp, d1;
        mpfr_init2(es_m, IV_PREC); mpfr_init2(rho1, IV_PREC);
        mpfr_init2(d1_ss, IV_PREC); mpfr_init2(d1_st, IV_PREC); mpfr_init2(d1_sp, IV_PREC);
        mpfr_init2(d1_tt, IV_PREC); mpfr_init2(d1_pp, IV_PREC); mpfr_init2(d1, IV_PREC);
        mpfr_set_ui(es_m, is_outer ? 2UL : 1UL, MPFR_RNDU);
        mpfr_mul(rho1, W->kappa_tor.hi, es_m, MPFR_RNDU);

        mpfr_add(d1_ss, rho1, wn->hs0_M, MPFR_RNDU);
        mpfr_set(d1_st, wn->ht0_M, MPFR_RNDU);
        mpfr_set(d1_sp, wn->hp0_M, MPFR_RNDU);
        mpfr_add(d1_tt, rho1, wn->hs0_M, MPFR_RNDU);
        mpfr_mul_ui(d1_pp, wn->h0_M, 2, MPFR_RNDU); mpfr_add(d1_pp, d1_pp, wn->hs0_M, MPFR_RNDU); mpfr_add(d1_pp, d1_pp, rho1, MPFR_RNDU);

        mpfr_set(d1, d1_ss, MPFR_RNDU);
        mpfr_mul(tmp, d1_st, sqrt2, MPFR_RNDU); mpfr_add(d1, d1, tmp, MPFR_RNDU);
        mpfr_mul(tmp, d1_sp, sqrt2, MPFR_RNDU); mpfr_mul(tmp, tmp, es_m, MPFR_RNDU); mpfr_add(d1, d1, tmp, MPFR_RNDU);
        mpfr_add(d1, d1, d1_tt, MPFR_RNDU); mpfr_add(d1, d1, d1_pp, MPFR_RNDU);
        /* 1st-order curved Ds_1 = sqrt(S)*rho1 * C_us_inf_0 + Dth_1 = sqrt(S)*rho1 * C_ut_inf_0 (using boch_in!) */
        mpfr_mul(tmp, rho1, sqrtS, MPFR_RNDU);
        mpfr_add(tmp2, boch_in->C_us_inf_0, boch_in->C_ut_inf_0, MPFR_RNDU);
        mpfr_mul(tmp, tmp, tmp2, MPFR_RNDU); mpfr_add(d1, d1, tmp, MPFR_RNDU);

        mpfr_set(dL1, d1, MPFR_RNDU);
        mpfr_clear(es_m); mpfr_clear(rho1); mpfr_clear(d1_ss); mpfr_clear(d1_st);
        mpfr_clear(d1_sp); mpfr_clear(d1_tt); mpfr_clear(d1_pp); mpfr_clear(d1);
    }

    /* 1b. Exact multi-beat + _hi + L_0 tilde_h bulk remainder dLrem (routed through boch_glob!) */
    unsigned long es_u = is_outer ? 2UL : 1UL, e2s_u = is_outer ? 4UL : 1UL;
    mpfr_t invJ, eh, eh_m1, e2h, e2h_m1, e2h_rem, rho1, rho_m1, rho_rem, rho_hi, irho_hi, irho_m1, irho_rem;
    mpfr_t da_ss, da_st, da_sp, da_tt, da_pp;
    mpfr_t r_ss, r_st, r_sp, r_tt, r_pp, Ds_rem, Dth_rem;
    mpfr_init2(invJ, IV_PREC); mpfr_init2(eh, IV_PREC); mpfr_init2(eh_m1, IV_PREC);
    mpfr_init2(e2h, IV_PREC); mpfr_init2(e2h_m1, IV_PREC); mpfr_init2(e2h_rem, IV_PREC);
    mpfr_init2(rho1, IV_PREC); mpfr_init2(rho_m1, IV_PREC); mpfr_init2(rho_rem, IV_PREC);
    mpfr_init2(rho_hi, IV_PREC); mpfr_init2(irho_hi, IV_PREC); mpfr_init2(irho_m1, IV_PREC); mpfr_init2(irho_rem, IV_PREC);
    mpfr_init2(da_ss, IV_PREC); mpfr_init2(da_st, IV_PREC); mpfr_init2(da_sp, IV_PREC);
    mpfr_init2(da_tt, IV_PREC); mpfr_init2(da_pp, IV_PREC);
    mpfr_init2(r_ss, IV_PREC); mpfr_init2(r_st, IV_PREC); mpfr_init2(r_sp, IV_PREC);
    mpfr_init2(r_tt, IV_PREC); mpfr_init2(r_pp, IV_PREC); mpfr_init2(Ds_rem, IV_PREC); mpfr_init2(Dth_rem, IV_PREC);

    mpfr_sub(tmp, one, wn->hs0, MPFR_RNDD); iv_require(mpfr_sgn(tmp) > 0, "q_split hs0 >= 1");
    mpfr_ui_div(invJ, 1, tmp, MPFR_RNDU);
    mpfr_exp(eh, wn->h0, MPFR_RNDU); mpfr_expm1(eh_m1, wn->h0, MPFR_RNDU);
    mpfr_sqr(e2h, eh, MPFR_RNDU); mpfr_mul_ui(tmp, wn->h0, 2, MPFR_RNDU); mpfr_expm1(e2h_m1, tmp, MPFR_RNDU);
    /* e^{2H} - 1 - 2H >= 0 exact remainder of e^{2h} - 1 - 2h (2*H is exact in base 2) */
    mpfr_sub(e2h_rem, e2h_m1, tmp, MPFR_RNDU); iv_require(mpfr_sgn(e2h_rem) >= 0, "q_split e2h_rem < 0");

    mpfr_mul_ui(rho1, W->kappa_tor.hi, es_u, MPFR_RNDU);
    mpfr_mul(rho_m1, rho1, eh, MPFR_RNDU);
    mpfr_mul(rho_rem, rho1, eh_m1, MPFR_RNDU); /* ||rho - 1 - rho1|| <= rho1 * (e^H - 1) */
    mpfr_add(rho_hi, one, rho_m1, MPFR_RNDU);
    mpfr_sub(tmp, one, rho_m1, MPFR_RNDD); iv_require(mpfr_sgn(tmp) > 0, "q_split rho <= 0");
    mpfr_ui_div(irho_hi, 1, tmp, MPFR_RNDU); mpfr_sub(irho_m1, irho_hi, one, MPFR_RNDU);
    /* ||rho^{-1} - 1 + rho1|| <= irho_hi * (rho_rem + rho1 * rho_m1) */
    mpfr_mul(irho_rem, rho1, rho_m1, MPFR_RNDU); mpfr_add(irho_rem, irho_rem, rho_rem, MPFR_RNDU);
    mpfr_mul(irho_rem, irho_rem, irho_hi, MPFR_RNDU);

    /* Full deviations (for Piola D_s_rem) */
    mpfr_add(da_ss, rho_m1, wn->hs0, MPFR_RNDU);
    mpfr_sqr(tmp, wn->ht0, MPFR_RNDU); mpfr_mul(tmp, tmp, rho_hi, MPFR_RNDU); mpfr_add(da_ss, da_ss, tmp, MPFR_RNDU);
    mpfr_sqr(tmp, wn->hp0, MPFR_RNDU); mpfr_mul(tmp, tmp, e2h, MPFR_RNDU); mpfr_mul(tmp, tmp, irho_hi, MPFR_RNDU);
    mpfr_mul_ui(tmp, tmp, e2s_u, MPFR_RNDU); mpfr_add(da_ss, da_ss, tmp, MPFR_RNDU);
    mpfr_mul(da_ss, da_ss, invJ, MPFR_RNDU);
    mpfr_mul(da_st, rho_hi, wn->ht0, MPFR_RNDU);
    mpfr_mul(da_sp, irho_hi, e2h, MPFR_RNDU); mpfr_mul(da_sp, da_sp, wn->hp0, MPFR_RNDU);
    mpfr_add(tmp, one, wn->hs0, MPFR_RNDU); mpfr_mul(da_tt, rho_m1, tmp, MPFR_RNDU); mpfr_add(da_tt, da_tt, wn->hs0, MPFR_RNDU);
    mpfr_mul(da_pp, irho_m1, e2h, MPFR_RNDU); mpfr_mul(da_pp, da_pp, tmp, MPFR_RNDU);
    mpfr_add(da_pp, da_pp, e2h_m1, MPFR_RNDU); mpfr_mul(tmp2, e2h, wn->hs0, MPFR_RNDU); mpfr_add(da_pp, da_pp, tmp2, MPFR_RNDU);

    /* Exact remainders r_ij = ||delta a_ij - delta a_ij^(1,main)||_0 */
    /* r_ss = hs_hi + rho_rem + invJ * (hs*(rho_m1 + hs) + rho_hi*ht^2 + e2s*irho_hi*e2h*hp^2) */
    mpfr_add(r_ss, rho_m1, wn->hs0, MPFR_RNDU); mpfr_mul(r_ss, r_ss, wn->hs0, MPFR_RNDU);
    mpfr_sqr(tmp, wn->ht0, MPFR_RNDU); mpfr_mul(tmp, tmp, rho_hi, MPFR_RNDU); mpfr_add(r_ss, r_ss, tmp, MPFR_RNDU);
    mpfr_sqr(tmp, wn->hp0, MPFR_RNDU); mpfr_mul(tmp, tmp, e2h, MPFR_RNDU); mpfr_mul(tmp, tmp, irho_hi, MPFR_RNDU);
    mpfr_mul_ui(tmp, tmp, e2s_u, MPFR_RNDU); mpfr_add(r_ss, r_ss, tmp, MPFR_RNDU);
    mpfr_mul(r_ss, r_ss, invJ, MPFR_RNDU);
    mpfr_add(r_ss, r_ss, wn->hs0_hi, MPFR_RNDU); mpfr_add(r_ss, r_ss, rho_rem, MPFR_RNDU);

    /* r_st = ht_hi + rho_m1 * ht */
    mpfr_mul(r_st, rho_m1, wn->ht0, MPFR_RNDU); mpfr_add(r_st, r_st, wn->ht0_hi, MPFR_RNDU);
    /* r_sp = hp_hi + (irho_hi * e2h - 1) * hp */
    mpfr_mul(tmp, irho_hi, e2h, MPFR_RNDU); mpfr_sub(tmp, tmp, one, MPFR_RNDU);
    mpfr_mul(r_sp, tmp, wn->hp0, MPFR_RNDU); mpfr_add(r_sp, r_sp, wn->hp0_hi, MPFR_RNDU);
    /* r_tt = hs_hi + rho_rem + rho_m1 * hs */
    mpfr_mul(r_tt, rho_m1, wn->hs0, MPFR_RNDU); mpfr_add(r_tt, r_tt, wn->hs0_hi, MPFR_RNDU); mpfr_add(r_tt, r_tt, rho_rem, MPFR_RNDU);
    /* r_pp = 2*h_hi + hs_hi + irho_rem + e2h_rem + irho_m1*e2h_m1 + (irho_hi*e2h - 1)*hs */
    mpfr_mul_ui(r_pp, wn->h0_hi, 2, MPFR_RNDU); mpfr_add(r_pp, r_pp, wn->hs0_hi, MPFR_RNDU);
    mpfr_add(r_pp, r_pp, irho_rem, MPFR_RNDU); mpfr_add(r_pp, r_pp, e2h_rem, MPFR_RNDU);
    mpfr_mul(tmp2, irho_m1, e2h_m1, MPFR_RNDU); mpfr_add(r_pp, r_pp, tmp2, MPFR_RNDU);
    mpfr_mul(tmp2, tmp, wn->hs0, MPFR_RNDU); mpfr_add(r_pp, r_pp, tmp2, MPFR_RNDU);

    /* Ds_rem = invJ * (da : nabla^2 tilde_h + lh_l2) + sqrt(S) * (rho_rem + rho_m1 * ht) */
    mpfr_mul(Ds_rem, da_ss, wn->h_ss_l2, MPFR_RNDU);
    mpfr_mul(tmp, da_st, wn->h_st_l2, MPFR_RNDU); mpfr_mul_ui(tmp, tmp, 2, MPFR_RNDU); mpfr_add(Ds_rem, Ds_rem, tmp, MPFR_RNDU);
    mpfr_mul(tmp, da_sp, wn->h_sp_l2, MPFR_RNDU); mpfr_mul_ui(tmp, tmp, 2, MPFR_RNDU); mpfr_add(Ds_rem, Ds_rem, tmp, MPFR_RNDU);
    mpfr_mul(tmp, da_tt, wn->h_tt_l2, MPFR_RNDU); mpfr_add(Ds_rem, Ds_rem, tmp, MPFR_RNDU);
    mpfr_mul(tmp, da_pp, wn->h_pp_l2, MPFR_RNDU); mpfr_add(Ds_rem, Ds_rem, tmp, MPFR_RNDU);
    mpfr_add(Ds_rem, Ds_rem, lh_l2, MPFR_RNDU); mpfr_mul(Ds_rem, Ds_rem, invJ, MPFR_RNDU);
    mpfr_mul(tmp, rho_m1, wn->ht0, MPFR_RNDU); mpfr_add(tmp, tmp, rho_rem, MPFR_RNDU);
    mpfr_mul(tmp, tmp, sqrtS, MPFR_RNDU); mpfr_add(Ds_rem, Ds_rem, tmp, MPFR_RNDU);

    /* Dth_rem = sqrt(S) * (rho_rem + rho_m1 * hs) */
    mpfr_mul(Dth_rem, rho_m1, wn->hs0, MPFR_RNDU); mpfr_add(Dth_rem, Dth_rem, rho_rem, MPFR_RNDU);
    mpfr_mul(Dth_rem, Dth_rem, sqrtS, MPFR_RNDU);

    mpfr_set(dLrem, r_ss, MPFR_RNDU);
    mpfr_mul(tmp, r_st, sqrt2, MPFR_RNDU); mpfr_add(dLrem, dLrem, tmp, MPFR_RNDU);
    mpfr_mul(tmp, r_sp, sqrt2, MPFR_RNDU); mpfr_mul_ui(tmp, tmp, es_u, MPFR_RNDU); mpfr_add(dLrem, dLrem, tmp, MPFR_RNDU);
    mpfr_add(dLrem, dLrem, r_tt, MPFR_RNDU); mpfr_add(dLrem, dLrem, r_pp, MPFR_RNDU);
    mpfr_mul(tmp, Ds_rem, boch_in->C_us_inf_0, MPFR_RNDU); mpfr_add(dLrem, dLrem, tmp, MPFR_RNDU);
    mpfr_mul(tmp, Dth_rem, boch_in->C_ut_inf_0, MPFR_RNDU); mpfr_add(dLrem, dLrem, tmp, MPFR_RNDU);

    /* 2. Interface face s = 0 (split into 1st-order main dB0_1 and remainder dB0_rem, tamed at K_in!) */
    mpfr_t dB0_1, dB0_rem, dBopp_1, dBopp_rem;
    mpfr_init2(dB0_1, IV_PREC); mpfr_init2(dB0_rem, IV_PREC);
    mpfr_init2(dBopp_1, IV_PREC); mpfr_init2(dBopp_rem, IV_PREC);

    mpfr_sub(tmp, one, wn->hs0_f0, MPFR_RNDD); iv_require(mpfr_sgn(tmp) > 0, "q_split hs0_f0 >= 1");
    mpfr_ui_div(invJ, 1, tmp, MPFR_RNDU);
    mpfr_exp(eh, wn->h0_f0, MPFR_RNDU); mpfr_expm1(eh_m1, wn->h0_f0, MPFR_RNDU); mpfr_sqr(e2h, eh, MPFR_RNDU);
    mpfr_mul(rho1, W->kappa_tor.hi, wn->cos_w, MPFR_RNDU);
    mpfr_mul(rho_m1, rho1, eh, MPFR_RNDU); mpfr_mul(rho_rem, rho1, eh_m1, MPFR_RNDU);
    mpfr_add(rho_hi, one, rho_m1, MPFR_RNDU);
    mpfr_sub(tmp, one, rho_m1, MPFR_RNDD); iv_require(mpfr_sgn(tmp) > 0, "q_split rho_f0 <= 0");
    mpfr_ui_div(irho_hi, 1, tmp, MPFR_RNDU);

    /* 1st-order main on s=0 */
    mpfr_add(tmp, rho1, wn->hs0_f0_M, MPFR_RNDU); mpfr_mul(dB0_1, tmp, boch_in->C_tr0_us, MPFR_RNDU);
    mpfr_mul(tmp, wn->ht0_f0_M, boch_in->C_tr0_ut, MPFR_RNDU); mpfr_add(dB0_1, dB0_1, tmp, MPFR_RNDU);
    mpfr_mul(tmp, wn->hp0_f0_M, boch_in->C_tr0_up, MPFR_RNDU); mpfr_add(dB0_1, dB0_1, tmp, MPFR_RNDU);

    /* Remainder on s=0 */
    mpfr_add(r_ss, rho_m1, wn->hs0_f0, MPFR_RNDU); mpfr_mul(r_ss, r_ss, wn->hs0_f0, MPFR_RNDU);
    mpfr_sqr(tmp, wn->ht0_f0, MPFR_RNDU); mpfr_mul(tmp, tmp, rho_hi, MPFR_RNDU); mpfr_add(r_ss, r_ss, tmp, MPFR_RNDU);
    mpfr_sqr(tmp, wn->hp0_f0, MPFR_RNDU); mpfr_mul(tmp, tmp, e2h, MPFR_RNDU); mpfr_mul(tmp, tmp, irho_hi, MPFR_RNDU);
    mpfr_add(r_ss, r_ss, tmp, MPFR_RNDU); mpfr_mul(r_ss, r_ss, invJ, MPFR_RNDU);
    mpfr_add(r_ss, r_ss, wn->hs0_f0_hi, MPFR_RNDU); mpfr_add(r_ss, r_ss, rho_rem, MPFR_RNDU);
    mpfr_mul(r_st, rho_m1, wn->ht0_f0, MPFR_RNDU); mpfr_add(r_st, r_st, wn->ht0_f0_hi, MPFR_RNDU);
    mpfr_mul(tmp, irho_hi, e2h, MPFR_RNDU); mpfr_sub(tmp, tmp, one, MPFR_RNDU);
    mpfr_mul(r_sp, tmp, wn->hp0_f0, MPFR_RNDU); mpfr_add(r_sp, r_sp, wn->hp0_f0_hi, MPFR_RNDU);

    mpfr_mul(dB0_rem, r_ss, boch_in->C_tr0_us, MPFR_RNDU);
    mpfr_mul(tmp, r_st, boch_in->C_tr0_ut, MPFR_RNDU); mpfr_add(dB0_rem, dB0_rem, tmp, MPFR_RNDU);
    mpfr_mul(tmp, r_sp, boch_in->C_tr0_up, MPFR_RNDU); mpfr_add(dB0_rem, dB0_rem, tmp, MPFR_RNDU);

    /* 3. Opposite face s = +-S (u_s(S) === 0 on A_+; u_s(-S) === 0 on shell core A_-; exact dec_opp!) */
    if (is_outer) {
        mpfr_exp(eh, wn->hw_f, MPFR_RNDU); mpfr_sqr(e2h, eh, MPFR_RNDU);
        mpfr_mul_ui(rho_m1, eh, 2, MPFR_RNDU); mpfr_mul(rho_m1, rho_m1, W->kappa_tor.hi, MPFR_RNDU);
        mpfr_mul(rho_m1, rho_m1, wn->cos_w, MPFR_RNDU);
        mpfr_sub(tmp, one, rho_m1, MPFR_RNDD); mpfr_ui_div(irho_hi, 1, tmp, MPFR_RNDU);

        mpfr_mul(dBopp_1, wn->htw_f_M, boch_in->C_tr0_ut, MPFR_RNDU);
        mpfr_mul(tmp, wn->hpw_f_M, boch_in->C_tr0_up, MPFR_RNDU); mpfr_mul_ui(tmp, tmp, 4, MPFR_RNDU);
        mpfr_add(dBopp_1, dBopp_1, tmp, MPFR_RNDU); mpfr_mul(dBopp_1, dBopp_1, dec_opp, MPFR_RNDU);

        mpfr_mul(r_st, rho_m1, wn->htw_f, MPFR_RNDU); mpfr_add(r_st, r_st, wn->htw_f_hi, MPFR_RNDU);
        mpfr_mul(tmp, irho_hi, e2h, MPFR_RNDU); mpfr_sub(tmp, tmp, one, MPFR_RNDU);
        mpfr_mul(r_sp, tmp, wn->hpw_f, MPFR_RNDU); mpfr_add(r_sp, r_sp, wn->hpw_f_hi, MPFR_RNDU);
        mpfr_mul(dBopp_rem, r_st, boch_in->C_tr0_ut, MPFR_RNDU);
        mpfr_mul(tmp, r_sp, boch_in->C_tr0_up, MPFR_RNDU); mpfr_mul_ui(tmp, tmp, 4, MPFR_RNDU);
        mpfr_add(dBopp_rem, dBopp_rem, tmp, MPFR_RNDU); mpfr_mul(dBopp_rem, dBopp_rem, dec_opp, MPFR_RNDU);
    } else if (W->is_shell_core) {
        mpfr_set_si(dBopp_1, 0, MPFR_RNDU);
        mpfr_set_si(dBopp_rem, 0, MPFR_RNDU);
    } else {
        /* Solid core s = -S: h=0, ONLY (rho(-S)/(1+hs(-S)) - 1) * u_s(-S), with dec_opp = 1/cosh(mu_in * S)! */
        mpfr_sub(tmp, one, wn->hsw_f, MPFR_RNDD); mpfr_ui_div(invJ, 1, tmp, MPFR_RNDU);
        mpfr_mul(rho1, W->kappa_tor.hi, wn->cos_w, MPFR_RNDU); mpfr_div_ui(rho1, rho1, 2, MPFR_RNDU);

        mpfr_add(tmp, wn->hsw_f_M, rho1, MPFR_RNDU);
        mpfr_mul(dBopp_1, tmp, boch_in->C_tr0_us, MPFR_RNDU); mpfr_mul_ui(dBopp_1, dBopp_1, 2, MPFR_RNDU);
        mpfr_mul(dBopp_1, dBopp_1, dec_opp, MPFR_RNDU);

        mpfr_add(r_ss, wn->hsw_f, rho1, MPFR_RNDU); mpfr_mul(r_ss, r_ss, wn->hsw_f, MPFR_RNDU);
        mpfr_mul(r_ss, r_ss, invJ, MPFR_RNDU); mpfr_add(r_ss, r_ss, wn->hsw_f_hi, MPFR_RNDU);
        mpfr_mul(dBopp_rem, r_ss, boch_in->C_tr0_us, MPFR_RNDU); mpfr_mul_ui(dBopp_rem, dBopp_rem, 2, MPFR_RNDU);
        mpfr_mul(dBopp_rem, dBopp_rem, dec_opp, MPFR_RNDU);
    }

    mpfr_mul(q_1_out, boch_out->C_bf, dL1, MPFR_RNDU);
    mpfr_mul(tmp, boch_out->C_bF_int, dB0_1, MPFR_RNDU); mpfr_add(q_1_out, q_1_out, tmp, MPFR_RNDU);
    mpfr_mul(tmp, boch_out->C_bF_opp, dBopp_1, MPFR_RNDU); mpfr_add(q_1_out, q_1_out, tmp, MPFR_RNDU);

    mpfr_mul(q_rem_out, boch_glob->C_bf, dLrem, MPFR_RNDU);
    mpfr_mul(tmp, boch_glob->C_bF_int, dB0_rem, MPFR_RNDU); mpfr_add(q_rem_out, q_rem_out, tmp, MPFR_RNDU);
    mpfr_mul(tmp, boch_glob->C_bF_opp, dBopp_rem, MPFR_RNDU); mpfr_add(q_rem_out, q_rem_out, tmp, MPFR_RNDU);

    mpfr_clear(dB0_1); mpfr_clear(dB0_rem); mpfr_clear(dBopp_1); mpfr_clear(dBopp_rem);
    mpfr_clear(invJ); mpfr_clear(eh); mpfr_clear(eh_m1); mpfr_clear(e2h); mpfr_clear(e2h_m1); mpfr_clear(e2h_rem);
    mpfr_clear(rho1); mpfr_clear(rho_m1); mpfr_clear(rho_rem); mpfr_clear(rho_hi);
    mpfr_clear(irho_hi); mpfr_clear(irho_m1); mpfr_clear(irho_rem);
    mpfr_clear(da_ss); mpfr_clear(da_st); mpfr_clear(da_sp); mpfr_clear(da_tt); mpfr_clear(da_pp);
    mpfr_clear(r_ss); mpfr_clear(r_st); mpfr_clear(r_sp); mpfr_clear(r_tt); mpfr_clear(r_pp);
    mpfr_clear(Ds_rem); mpfr_clear(Dth_rem);
    mpfr_clear(dL1); mpfr_clear(dLrem);
    mpfr_clear(one); mpfr_clear(sqrt2); mpfr_clear(sqrtS); mpfr_clear(tmp); mpfr_clear(tmp2);
}

/* [NK-3 Tier 1 & Tier 2] Exact first-principles single-beat / multi-beat analytic contraction bound! */
static inline void eval_analytic_contraction_bound(
    mpfr_t kappa_out,
    const witness_t *W,
    const iv_t *k_in, const iv_t *mu_in_m, const iv_t *C_inv_in, const iv_t *C_wp_in, const iv_t *C_wm_in,
    const bochner_iv_t *bp_in, const bochner_iv_t *bm_in,
    const bochner_iv_t *bp_out, const bochner_iv_t *bm_out,
    const bochner_iv_t *bp_glob, const bochner_iv_t *bm_glob,
    const witness_norms_t *wn_p_full, const witness_norms_t *wn_m_full,
    const witness_norms_t *wn_p, const witness_norms_t *wn_m,
    mpfr_srcptr q_glob_p, mpfr_srcptr q_glob_m,
    mpfr_srcptr rem_p_B0, mpfr_srcptr rem_m_B0,
    mpfr_srcptr lh_p, mpfr_srcptr lh_m,
    int print_diag)
{
    mpfr_t one, sqrt2, sqrtS, om_in, sqrt_om_in, c_hs0, c_d1, c_0, tmp, tmp2;
    mpfr_init2(one, IV_PREC); mpfr_init2(sqrt2, IV_PREC); mpfr_init2(sqrtS, IV_PREC);
    mpfr_init2(om_in, IV_PREC); mpfr_init2(sqrt_om_in, IV_PREC);
    mpfr_init2(c_hs0, IV_PREC); mpfr_init2(c_d1, IV_PREC); mpfr_init2(c_0, IV_PREC);
    mpfr_init2(tmp, IV_PREC); mpfr_init2(tmp2, IV_PREC);
    mpfr_set_si(one, 1, MPFR_RNDU); mpfr_sqrt_ui(sqrt2, 2, MPFR_RNDU); mpfr_sqrt(sqrtS, W->S.hi, MPFR_RNDU);
    mpfr_add(om_in, one, k_in->lo, MPFR_RNDD);
    mpfr_sqrt(sqrt_om_in, om_in, MPFR_RNDD);

    /* Exact norms of unit ||v||_{3/2} = 1 harmonic extension */
    mpfr_mul(tmp, om_in, sqrt_om_in, MPFR_RNDD); mpfr_ui_div(c_0, 1, tmp, MPFR_RNDU);
    if (mpfr_cmp_si(k_in->lo, 2) <= 0) {
        mpfr_sqrt_ui(tmp, 3, MPFR_RNDD); mpfr_mul_ui(tmp, tmp, 3, MPFR_RNDD);
        mpfr_ui_div(c_d1, 2, tmp, MPFR_RNDU);
    } else {
        mpfr_div(c_d1, k_in->lo, tmp, MPFR_RNDU);
    }
    /* Whole-annulus A_+ harmonic-extension derivative bound sup_{[0,S]} |E'|/om (Lemma 4.1 in paper / Lemma 4.0 in PROOF_DOCUMENT.md):
     * for k0 >= 2, <= coth(k0 S) + k0/(2(k0-1)(1+k0)); for k0 in [1/2, 2] at S = ln 2, <= 68/45 < 18/11. */
    mpfr_t c_ea_12_p; mpfr_init2(c_ea_12_p, IV_PREC);
    if (mpfr_cmp_si(k_in->lo, 2) >= 0) {
        mpfr_mul(tmp, k_in->lo, W->S.lo, MPFR_RNDD); mpfr_mul_ui(tmp, tmp, 2, MPFR_RNDD);
        mpfr_expm1(tmp2, tmp, MPFR_RNDD); mpfr_ui_div(c_ea_12_p, 2, tmp2, MPFR_RNDU); mpfr_add(c_ea_12_p, one, c_ea_12_p, MPFR_RNDU);
        mpfr_sub(tmp, k_in->lo, one, MPFR_RNDD); mpfr_mul(tmp, tmp, om_in, MPFR_RNDD); mpfr_mul_ui(tmp, tmp, 2, MPFR_RNDD);
        mpfr_div(tmp2, k_in->hi, tmp, MPFR_RNDU); mpfr_add(c_ea_12_p, c_ea_12_p, tmp2, MPFR_RNDU);
    } else {
        mpfr_set_ui(c_ea_12_p, 18, MPFR_RNDU); mpfr_div_ui(c_ea_12_p, c_ea_12_p, 11, MPFR_RNDU);
    }
    mpfr_div(c_hs0, c_ea_12_p, sqrt_om_in, MPFR_RNDU);

    /* Exact decays: half-interval on A_+, wall 1/cosh(k_in*S) on A_+, core 1/cosh(mu_in*S) on A_-,
     * and opposite-face harmonic extension derivatives v_opp_p, v_opp_m! */
    mpfr_t kS, half_kS, muS, dec_half_E, dec_wall, dec_core, v_opp_p, v_opp_m;
    mpfr_init2(kS, IV_PREC); mpfr_init2(half_kS, IV_PREC); mpfr_init2(muS, IV_PREC);
    mpfr_init2(dec_half_E, IV_PREC);
    mpfr_init2(dec_wall, IV_PREC); mpfr_init2(dec_core, IV_PREC);
    mpfr_init2(v_opp_p, IV_PREC); mpfr_init2(v_opp_m, IV_PREC);

    mpfr_mul(kS, k_in->lo, W->S.lo, MPFR_RNDD);
    mpfr_div_ui(half_kS, kS, 2, MPFR_RNDD);
    mpfr_mul(muS, mu_in_m->lo, W->S.lo, MPFR_RNDD);

    mpfr_neg(tmp, half_kS, MPFR_RNDU); mpfr_exp(dec_half_E, tmp, MPFR_RNDU);
    mpfr_cosh(tmp, kS, MPFR_RNDD); mpfr_ui_div(dec_wall, 1, tmp, MPFR_RNDU);
    mpfr_cosh(tmp, muS, MPFR_RNDD); mpfr_ui_div(dec_core, 1, tmp, MPFR_RNDU);

    /* Exact opposite-face extension normal deriv |E'(+-S)| / om <= mu / (om * sinh(mu * S)) (decreasing in mu!) */
    mpfr_sinh(tmp, kS, MPFR_RNDD); mpfr_mul(tmp, tmp, om_in, MPFR_RNDD); mpfr_div(v_opp_p, k_in->lo, tmp, MPFR_RNDU);
    mpfr_sinh(tmp, muS, MPFR_RNDD); mpfr_mul(tmp, tmp, om_in, MPFR_RNDD); mpfr_div(v_opp_m, mu_in_m->lo, tmp, MPFR_RNDU);

    /* Exact 2nd+ Neumann tail multiplier q_glob / (1 - q_glob) */
    mpfr_t tail_mult_p, tail_mult_m;
    mpfr_init2(tail_mult_p, IV_PREC); mpfr_init2(tail_mult_m, IV_PREC);
    mpfr_sub(tmp, one, q_glob_p, MPFR_RNDD); iv_require(mpfr_sgn(tmp) > 0, "q_glob_p >= 1"); mpfr_div(tail_mult_p, q_glob_p, tmp, MPFR_RNDU);
    mpfr_sub(tmp, one, q_glob_m, MPFR_RNDD); iv_require(mpfr_sgn(tmp) > 0, "q_glob_m >= 1"); mpfr_div(tail_mult_m, q_glob_m, tmp, MPFR_RNDU);

    /* Term 2 split: q_1 (single-beat main -> bout) + q_rem (multi-beat + hi + L0 h -> bglob) */
    mpfr_t qp_1, qp_rem, qm_1, qm_rem;
    mpfr_init2(qp_1, IV_PREC); mpfr_init2(qp_rem, IV_PREC);
    mpfr_init2(qm_1, IV_PREC); mpfr_init2(qm_rem, IV_PREC);
    compute_q_bulk_split(qp_1, qp_rem, W, 1, wn_p, bp_in, bp_out, bp_glob, dec_wall, lh_p);
    compute_q_bulk_split(qm_1, qm_rem, W, 0, wn_m, bm_in, bm_out, bm_glob, dec_core, lh_m);

    /* First-hit potentials split cleanly into psi1_out (strictly |k| >= K_out) and psi1_glob (general modes!) */
    mpfr_t psi1_p_out, psi1_p_glob, psi1_m_out, psi1_m_glob;
    mpfr_init2(psi1_p_out, IV_PREC); mpfr_init2(psi1_p_glob, IV_PREC);
    mpfr_init2(psi1_m_out, IV_PREC); mpfr_init2(psi1_m_glob, IV_PREC);

    const witness_norms_t *wns[2] = { wn_p, wn_m };
    const bochner_iv_t *bin[2] = { bp_in, bm_in };
    const bochner_iv_t *bout[2] = { bp_out, bm_out };
    const bochner_iv_t *bglob[2] = { bp_glob, bm_glob };
    const iv_t *C_w_in[2] = { C_wp_in, C_wm_in };
    mpfr_srcptr q1s[2] = { qp_1, qm_1 };
    mpfr_srcptr qrems[2] = { qp_rem, qm_rem };
    mpfr_srcptr rem_B0s[2] = { rem_p_B0, rem_m_B0 };
    mpfr_srcptr lh_s[2] = { lh_p, lh_m };
    mpfr_srcptr v_opps[2] = { v_opp_p, v_opp_m };
    mpfr_t *psi_out_arr[2] = { &psi1_p_out, &psi1_m_out };
    mpfr_t *psi_glob_arr[2] = { &psi1_p_glob, &psi1_m_glob };

    for (int side = 0; side < 2; side++) {
        int is_outer = (side == 0);
        const witness_norms_t *wn = wns[side];
        unsigned long es_u = is_outer ? 2UL : 1UL, e2s_u = is_outer ? 4UL : 1UL;
        mpfr_t c_hi, c_lo, c_sp_e;
        mpfr_init2(c_hi, IV_PREC); mpfr_init2(c_lo, IV_PREC); mpfr_init2(c_sp_e, IV_PREC);
        if (is_outer) { mpfr_set(c_lo, sqrt2, MPFR_RNDU); mpfr_mul_ui(c_hi, sqrt2, 2, MPFR_RNDU); }
        else          { mpfr_set_ui(c_lo, 1, MPFR_RNDU);  mpfr_set_ui(c_hi, 1, MPFR_RNDU); }
        mpfr_mul_ui(c_sp_e, c_hi, es_u, MPFR_RNDU);

        mpfr_t vhs0, vhs12, invJ, invJ2, eh, eh_m1, e2h, e2h_m1, rho1, rho_m1, rho_hi, irho_hi, irho2, drho_v, d_ir_e2h;
        mpfr_init2(vhs0, IV_PREC); mpfr_init2(vhs12, IV_PREC);
        mpfr_init2(invJ, IV_PREC); mpfr_init2(invJ2, IV_PREC);
        mpfr_init2(eh, IV_PREC); mpfr_init2(eh_m1, IV_PREC); mpfr_init2(e2h, IV_PREC); mpfr_init2(e2h_m1, IV_PREC);
        mpfr_init2(rho1, IV_PREC); mpfr_init2(rho_m1, IV_PREC); mpfr_init2(rho_hi, IV_PREC);
        mpfr_init2(irho_hi, IV_PREC); mpfr_init2(irho2, IV_PREC); mpfr_init2(drho_v, IV_PREC); mpfr_init2(d_ir_e2h, IV_PREC);

        if (is_outer) { mpfr_set(vhs0, c_hs0, MPFR_RNDU); mpfr_set(vhs12, c_ea_12_p, MPFR_RNDU); }
        else          { mpfr_ui_div(vhs0, 1, sqrt_om_in, MPFR_RNDU); mpfr_set_si(vhs12, 1, MPFR_RNDU); }

        /* Bulk full Fréchet derivatives (for multi-beat / hi / rem_B0 remainder!) */
        mpfr_sub(tmp, one, wn->hs0, MPFR_RNDD); iv_require(mpfr_sgn(tmp) > 0, "deriv hs0 < 1 required");
        mpfr_ui_div(invJ, 1, tmp, MPFR_RNDU); mpfr_sqr(invJ2, invJ, MPFR_RNDU);
        mpfr_exp(eh, wn->h0, MPFR_RNDU); mpfr_expm1(eh_m1, wn->h0, MPFR_RNDU);
        mpfr_sqr(e2h, eh, MPFR_RNDU); mpfr_mul_ui(tmp, wn->h0, 2, MPFR_RNDU); mpfr_expm1(e2h_m1, tmp, MPFR_RNDU);
        mpfr_mul_ui(rho1, W->kappa_tor.hi, es_u, MPFR_RNDU);
        mpfr_mul(rho_m1, rho1, eh, MPFR_RNDU); mpfr_add(rho_hi, one, rho_m1, MPFR_RNDU);
        mpfr_sub(tmp, one, rho_m1, MPFR_RNDD); iv_require(mpfr_sgn(tmp) > 0, "deriv rho > 0 required");
        mpfr_ui_div(irho_hi, 1, tmp, MPFR_RNDU); mpfr_sqr(irho2, irho_hi, MPFR_RNDU);
        mpfr_t irho_m1; mpfr_init2(irho_m1, IV_PREC);
        mpfr_mul(irho_m1, rho_m1, irho_hi, MPFR_RNDU); /* exact 1/(1-rho_m1) - 1 = rho_m1/(1-rho_m1) */
        mpfr_mul(drho_v, rho_m1, c_0, MPFR_RNDU);

        mpfr_mul(d_ir_e2h, drho_v, irho2, MPFR_RNDU);
        mpfr_mul(tmp, irho_hi, c_0, MPFR_RNDU); mpfr_mul_ui(tmp, tmp, 2, MPFR_RNDU);
        mpfr_add(d_ir_e2h, d_ir_e2h, tmp, MPFR_RNDU); mpfr_mul(d_ir_e2h, d_ir_e2h, e2h, MPFR_RNDU);

        mpfr_t D_ass, D_ast, D_asp, D_att, D_app, ht2_p1, hp2_e, num_ss, D_num_ss;
        mpfr_init2(D_ass, IV_PREC); mpfr_init2(D_ast, IV_PREC); mpfr_init2(D_asp, IV_PREC);
        mpfr_init2(D_att, IV_PREC); mpfr_init2(D_app, IV_PREC);
        mpfr_init2(ht2_p1, IV_PREC); mpfr_init2(hp2_e, IV_PREC); mpfr_init2(num_ss, IV_PREC); mpfr_init2(D_num_ss, IV_PREC);

        mpfr_sqr(ht2_p1, wn->ht0, MPFR_RNDU); mpfr_add(ht2_p1, ht2_p1, one, MPFR_RNDU);
        mpfr_sqr(hp2_e, wn->hp0, MPFR_RNDU); mpfr_mul_ui(hp2_e, hp2_e, e2s_u, MPFR_RNDU);
        mpfr_mul(num_ss, rho_hi, ht2_p1, MPFR_RNDU);
        mpfr_mul(tmp, irho_hi, e2h, MPFR_RNDU); mpfr_mul(tmp, tmp, hp2_e, MPFR_RNDU); mpfr_add(num_ss, num_ss, tmp, MPFR_RNDU);

        mpfr_mul(D_num_ss, drho_v, ht2_p1, MPFR_RNDU);
        mpfr_mul(tmp, rho_hi, wn->ht0, MPFR_RNDU); mpfr_mul(tmp, tmp, c_d1, MPFR_RNDU); mpfr_mul_ui(tmp, tmp, 2, MPFR_RNDU); mpfr_add(D_num_ss, D_num_ss, tmp, MPFR_RNDU);
        mpfr_mul(tmp, d_ir_e2h, hp2_e, MPFR_RNDU); mpfr_add(D_num_ss, D_num_ss, tmp, MPFR_RNDU);
        mpfr_mul(tmp, irho_hi, e2h, MPFR_RNDU); mpfr_mul_ui(tmp, tmp, 2UL * e2s_u, MPFR_RNDU);
        mpfr_mul(tmp, tmp, wn->hp0, MPFR_RNDU); mpfr_mul(tmp, tmp, c_d1, MPFR_RNDU); mpfr_add(D_num_ss, D_num_ss, tmp, MPFR_RNDU);

        mpfr_mul(D_ass, D_num_ss, invJ, MPFR_RNDU);
        mpfr_mul(tmp, num_ss, vhs0, MPFR_RNDU); mpfr_mul(tmp, tmp, invJ2, MPFR_RNDU); mpfr_add(D_ass, D_ass, tmp, MPFR_RNDU);
        mpfr_mul(D_ast, drho_v, wn->ht0, MPFR_RNDU); mpfr_mul(tmp, rho_hi, c_d1, MPFR_RNDU); mpfr_add(D_ast, D_ast, tmp, MPFR_RNDU);
        mpfr_mul(D_asp, d_ir_e2h, wn->hp0, MPFR_RNDU); mpfr_mul(tmp, irho_hi, e2h, MPFR_RNDU); mpfr_mul(tmp, tmp, c_d1, MPFR_RNDU); mpfr_add(D_asp, D_asp, tmp, MPFR_RNDU);
        mpfr_add(tmp, one, wn->hs0, MPFR_RNDU);
        mpfr_mul(D_att, drho_v, tmp, MPFR_RNDU); mpfr_mul(tmp2, rho_hi, vhs0, MPFR_RNDU); mpfr_add(D_att, D_att, tmp2, MPFR_RNDU);
        mpfr_mul(D_app, d_ir_e2h, tmp, MPFR_RNDU); mpfr_mul(tmp2, irho_hi, e2h, MPFR_RNDU); mpfr_mul(tmp2, tmp2, vhs0, MPFR_RNDU); mpfr_add(D_app, D_app, tmp2, MPFR_RNDU);

        /* Exact 0th-order (linear-in-v) bulk operator D1_0 L[v] vs remainder (D_L_2nd - D1_0 L)! */
        mpfr_t DL_0, DL_2nd, DL_diff; mpfr_init2(DL_0, IV_PREC); mpfr_init2(DL_2nd, IV_PREC); mpfr_init2(DL_diff, IV_PREC);
        /* DL_0 = vhs0 + sqrt2*c_d1 + sqrt2*es*c_d1 + vhs0 + (2*c_0 + vhs0) */
        mpfr_mul_ui(DL_0, vhs0, 3, MPFR_RNDU);
        mpfr_mul_ui(tmp, c_0, 2, MPFR_RNDU); mpfr_add(DL_0, DL_0, tmp, MPFR_RNDU);
        mpfr_mul(tmp, c_d1, sqrt2, MPFR_RNDU); mpfr_mul_ui(tmp, tmp, 1UL + es_u, MPFR_RNDU); mpfr_add(DL_0, DL_0, tmp, MPFR_RNDU);

        /* DL_2nd = D_ass + sqrt2*D_ast + sqrt2*es*D_asp + D_att + D_app */
        mpfr_set(DL_2nd, D_ass, MPFR_RNDU);
        mpfr_mul(tmp, D_ast, sqrt2, MPFR_RNDU); mpfr_add(DL_2nd, DL_2nd, tmp, MPFR_RNDU);
        mpfr_mul(tmp, D_asp, sqrt2, MPFR_RNDU); mpfr_mul_ui(tmp, tmp, es_u, MPFR_RNDU); mpfr_add(DL_2nd, DL_2nd, tmp, MPFR_RNDU);
        mpfr_add(DL_2nd, DL_2nd, D_att, MPFR_RNDU); mpfr_add(DL_2nd, DL_2nd, D_app, MPFR_RNDU);

        /* [REPAIR D1] Exact cancellation-free nonnegative sum for
         *   DL_diff = (D_ass - vhs0 + 2*hs0^2*invJ2*vhs0) + sqrt2*(D_ast - c_d1)
         *           + sqrt2*es*(D_asp - c_d1) + (D_att - vhs0) + (D_app - 2*c_0 - vhs0).
         * Every term is strictly nonnegative and rounded upward (MPFR_RNDU); zero subtrahend rounding. */
        {
            mpfr_t num_ss_m1, ire2h_m1, d_term;
            mpfr_init2(num_ss_m1, IV_PREC); mpfr_init2(ire2h_m1, IV_PREC); mpfr_init2(d_term, IV_PREC);

            /* num_ss - 1 = rho_m1 + rho_hi*ht0^2 + irho_hi*e2h*hp2_e */
            mpfr_sqr(tmp, wn->ht0, MPFR_RNDU); mpfr_mul(tmp, tmp, rho_hi, MPFR_RNDU);
            mpfr_add(num_ss_m1, rho_m1, tmp, MPFR_RNDU);
            mpfr_mul(tmp, irho_hi, e2h, MPFR_RNDU); mpfr_mul(tmp, tmp, hp2_e, MPFR_RNDU);
            mpfr_add(num_ss_m1, num_ss_m1, tmp, MPFR_RNDU);

            /* ire2h_m1 = irho_hi*e2h - 1 = irho_m1*e2h + e2h_m1 */
            mpfr_mul(ire2h_m1, irho_m1, e2h, MPFR_RNDU);
            mpfr_add(ire2h_m1, ire2h_m1, e2h_m1, MPFR_RNDU);

            /* T_ss = D_num_ss*invJ + (num_ss_m1 + 2*hs0 + hs0^2)*invJ2*vhs0 */
            mpfr_mul_ui(tmp, wn->hs0, 2, MPFR_RNDU); mpfr_add(tmp, tmp, num_ss_m1, MPFR_RNDU);
            mpfr_sqr(tmp2, wn->hs0, MPFR_RNDU); mpfr_add(tmp, tmp, tmp2, MPFR_RNDU);
            mpfr_mul(tmp, tmp, invJ2, MPFR_RNDU); mpfr_mul(tmp, tmp, vhs0, MPFR_RNDU);
            mpfr_mul(DL_diff, D_num_ss, invJ, MPFR_RNDU);
            mpfr_add(DL_diff, DL_diff, tmp, MPFR_RNDU);

            /* + sqrt2 * T_st, where T_st = drho_v*ht0 + rho_m1*c_d1 */
            mpfr_mul(d_term, drho_v, wn->ht0, MPFR_RNDU);
            mpfr_mul(tmp, rho_m1, c_d1, MPFR_RNDU); mpfr_add(d_term, d_term, tmp, MPFR_RNDU);
            mpfr_mul(d_term, d_term, sqrt2, MPFR_RNDU); mpfr_add(DL_diff, DL_diff, d_term, MPFR_RNDU);

            /* + sqrt2 * es * T_sp, where T_sp = d_ir_e2h*hp0 + ire2h_m1*c_d1 */
            mpfr_mul(d_term, d_ir_e2h, wn->hp0, MPFR_RNDU);
            mpfr_mul(tmp, ire2h_m1, c_d1, MPFR_RNDU); mpfr_add(d_term, d_term, tmp, MPFR_RNDU);
            mpfr_mul(d_term, d_term, sqrt2, MPFR_RNDU); mpfr_mul_ui(d_term, d_term, es_u, MPFR_RNDU);
            mpfr_add(DL_diff, DL_diff, d_term, MPFR_RNDU);

            /* + T_tt, where T_tt = drho_v*(1 + hs0) + rho_m1*vhs0 */
            mpfr_add(tmp, one, wn->hs0, MPFR_RNDU); mpfr_mul(d_term, drho_v, tmp, MPFR_RNDU);
            mpfr_mul(tmp, rho_m1, vhs0, MPFR_RNDU); mpfr_add(d_term, d_term, tmp, MPFR_RNDU);
            mpfr_add(DL_diff, DL_diff, d_term, MPFR_RNDU);

            /* + T_pp, where T_pp = d_ir_e2h*hs0 + drho_v*irho2*e2h + ire2h_m1*(2*c_0 + vhs0) */
            mpfr_mul(d_term, d_ir_e2h, wn->hs0, MPFR_RNDU);
            mpfr_mul(tmp, drho_v, irho2, MPFR_RNDU); mpfr_mul(tmp, tmp, e2h, MPFR_RNDU);
            mpfr_add(d_term, d_term, tmp, MPFR_RNDU);
            mpfr_mul_ui(tmp, c_0, 2, MPFR_RNDU); mpfr_add(tmp, tmp, vhs0, MPFR_RNDU);
            mpfr_mul(tmp, tmp, ire2h_m1, MPFR_RNDU); mpfr_add(d_term, d_term, tmp, MPFR_RNDU);
            mpfr_add(DL_diff, DL_diff, d_term, MPFR_RNDU);

            mpfr_clear(num_ss_m1); mpfr_clear(ire2h_m1); mpfr_clear(d_term);
        }

        /* Exact Fréchet derivative of Piola D_s(h) (including direct ||nabla^2 tilde_h||_{L^2} + lh_l2!) & D_th */
        mpfr_t da_ss, da_st, da_sp, da_tt, da_pp, Q0, Q1, D_Ds, D_th, D_th_0, D_th_rem;
        mpfr_init2(da_ss, IV_PREC); mpfr_init2(da_st, IV_PREC); mpfr_init2(da_sp, IV_PREC);
        mpfr_init2(da_tt, IV_PREC); mpfr_init2(da_pp, IV_PREC);
        mpfr_init2(Q0, IV_PREC); mpfr_init2(Q1, IV_PREC); mpfr_init2(D_Ds, IV_PREC);
        mpfr_init2(D_th, IV_PREC); mpfr_init2(D_th_0, IV_PREC); mpfr_init2(D_th_rem, IV_PREC);

        mpfr_add(da_ss, rho_m1, wn->hs0, MPFR_RNDU);
        mpfr_sqr(tmp, wn->ht0, MPFR_RNDU); mpfr_mul(tmp, tmp, rho_hi, MPFR_RNDU); mpfr_add(da_ss, da_ss, tmp, MPFR_RNDU);
        mpfr_mul(tmp, irho_hi, e2h, MPFR_RNDU); mpfr_mul(tmp, tmp, hp2_e, MPFR_RNDU); mpfr_add(da_ss, da_ss, tmp, MPFR_RNDU);
        mpfr_mul(da_ss, da_ss, invJ, MPFR_RNDU);
        mpfr_mul(da_st, rho_hi, wn->ht0, MPFR_RNDU);
        mpfr_mul(da_sp, irho_hi, e2h, MPFR_RNDU); mpfr_mul(da_sp, da_sp, wn->hp0, MPFR_RNDU);
        mpfr_add(tmp, one, wn->hs0, MPFR_RNDU); mpfr_mul(da_tt, rho_m1, tmp, MPFR_RNDU); mpfr_add(da_tt, da_tt, wn->hs0, MPFR_RNDU);
        mpfr_mul(da_pp, irho_m1, e2h, MPFR_RNDU); mpfr_mul(da_pp, da_pp, tmp, MPFR_RNDU);
        mpfr_add(da_pp, da_pp, e2h_m1, MPFR_RNDU); mpfr_mul(tmp2, e2h, wn->hs0, MPFR_RNDU); mpfr_add(da_pp, da_pp, tmp2, MPFR_RNDU);

        mpfr_mul(Q0, da_ss, wn->h_ss_l2, MPFR_RNDU);
        mpfr_mul(tmp, da_st, wn->h_st_l2, MPFR_RNDU); mpfr_mul_ui(tmp, tmp, 2, MPFR_RNDU); mpfr_add(Q0, Q0, tmp, MPFR_RNDU);
        mpfr_mul(tmp, da_sp, wn->h_sp_l2, MPFR_RNDU); mpfr_mul_ui(tmp, tmp, 2, MPFR_RNDU); mpfr_add(Q0, Q0, tmp, MPFR_RNDU);
        mpfr_mul(tmp, da_tt, wn->h_tt_l2, MPFR_RNDU); mpfr_add(Q0, Q0, tmp, MPFR_RNDU);
        mpfr_mul(tmp, da_pp, wn->h_pp_l2, MPFR_RNDU); mpfr_add(Q0, Q0, tmp, MPFR_RNDU);
        mpfr_add(Q0, Q0, lh_s[side], MPFR_RNDU);

        mpfr_mul(Q1, D_ass, wn->h_ss_l2, MPFR_RNDU);
        mpfr_mul(tmp, D_ast, wn->h_st_l2, MPFR_RNDU); mpfr_mul_ui(tmp, tmp, 2, MPFR_RNDU); mpfr_add(Q1, Q1, tmp, MPFR_RNDU);
        mpfr_mul(tmp, D_asp, wn->h_sp_l2, MPFR_RNDU); mpfr_mul_ui(tmp, tmp, 2, MPFR_RNDU); mpfr_add(Q1, Q1, tmp, MPFR_RNDU);
        mpfr_mul(tmp, D_att, wn->h_tt_l2, MPFR_RNDU); mpfr_add(Q1, Q1, tmp, MPFR_RNDU);
        mpfr_mul(tmp, D_app, wn->h_pp_l2, MPFR_RNDU); mpfr_add(Q1, Q1, tmp, MPFR_RNDU);
        mpfr_mul(tmp, da_ss, c_hi, MPFR_RNDU); mpfr_add(Q1, Q1, tmp, MPFR_RNDU);
        mpfr_mul(tmp, da_st, c_lo, MPFR_RNDU); mpfr_mul_ui(tmp, tmp, 2, MPFR_RNDU); mpfr_add(Q1, Q1, tmp, MPFR_RNDU);
        mpfr_mul(tmp, da_sp, c_sp_e, MPFR_RNDU); mpfr_mul_ui(tmp, tmp, 2, MPFR_RNDU); mpfr_add(Q1, Q1, tmp, MPFR_RNDU);
        mpfr_mul(tmp, da_tt, c_lo, MPFR_RNDU); mpfr_add(Q1, Q1, tmp, MPFR_RNDU);
        mpfr_mul(tmp, da_pp, c_hi, MPFR_RNDU); mpfr_add(Q1, Q1, tmp, MPFR_RNDU);

        mpfr_mul(D_Ds, Q1, invJ, MPFR_RNDU);
        mpfr_mul(tmp, Q0, vhs0, MPFR_RNDU); mpfr_mul(tmp, tmp, invJ2, MPFR_RNDU); mpfr_add(D_Ds, D_Ds, tmp, MPFR_RNDU);
        mpfr_add(tmp, one, wn->ht0, MPFR_RNDU); mpfr_mul(tmp, tmp, c_0, MPFR_RNDU); mpfr_add(tmp, tmp, c_d1, MPFR_RNDU);
        mpfr_mul(tmp, tmp, rho_m1, MPFR_RNDU); mpfr_mul(tmp, tmp, sqrtS, MPFR_RNDU); mpfr_add(D_Ds, D_Ds, tmp, MPFR_RNDU);

        /* D_th = sqrt(S)*rho_m1*((1+hs)*c_0 + vhs0); 1st-order single-beat part D_th_0 = sqrt(S)*rho1*(c_0 + vhs0).
         * [REPAIR D1] Cancellation-free nonnegative remainder D_th - D_th_0
         *   = sqrt(S)*(rho_m1*hs0*c_0 + rho1*eh_m1*(c_0 + vhs0)). */
        mpfr_add(tmp, one, wn->hs0, MPFR_RNDU); mpfr_mul(tmp, tmp, c_0, MPFR_RNDU); mpfr_add(tmp, tmp, vhs0, MPFR_RNDU);
        mpfr_mul(D_th, tmp, rho_m1, MPFR_RNDU); mpfr_mul(D_th, D_th, sqrtS, MPFR_RNDU);
        mpfr_add(D_th_0, c_0, vhs0, MPFR_RNDU); mpfr_mul(D_th_0, D_th_0, rho1, MPFR_RNDU); mpfr_mul(D_th_0, D_th_0, sqrtS, MPFR_RNDU);
        mpfr_mul(D_th_rem, rho_m1, wn->hs0, MPFR_RNDU); mpfr_mul(D_th_rem, D_th_rem, c_0, MPFR_RNDU);
        mpfr_add(tmp, c_0, vhs0, MPFR_RNDU); mpfr_mul(tmp, tmp, rho1, MPFR_RNDU);
        mpfr_mul(tmp, tmp, eh_m1, MPFR_RNDU); mpfr_add(D_th_rem, D_th_rem, tmp, MPFR_RNDU);
        mpfr_mul(D_th_rem, D_th_rem, sqrtS, MPFR_RNDU);

        /* Bulk Term 1 split into bulk_t1_main (strictly single-beat -> bout!) and bulk_t1_glob (-> bglob!) */
        mpfr_t bulk_t1_main, bulk_t1_glob; mpfr_init2(bulk_t1_main, IV_PREC); mpfr_init2(bulk_t1_glob, IV_PREC);
        /* [M1 REPAIR, variant C, 2026-12-07] dec_half_E = e^{-k0 S/2} bounds E itself on [S/2,S] (lemma part (i)),
         * but the shipped code also applied it to |E'|, which it does not bound (audit M1). On the outer half of
         * A_+ it is now kept only on the parts of DL_0 that scale with E, 2 c_0 + sqrt2 (1+es) c_d1 (E and its
         * tangential derivatives); the |E'| part 3 vhs0 gets its own outer-half bound vhs0_out (lemma part (ii)):
         *   bulk = DL_0 phi_in + [dec_half_E (2 c_0 + sqrt2 (1+es) c_d1) + 3 vhs0_out] phi_out. All terms rounded up.
         * Lemma: docs/PROOF_DOCUMENT.md, Lemma 4.1 (proved and independently cold-verified). */
        if (is_outer) {
            mpfr_mul_ui(tmp, c_0, 2, MPFR_RNDU);
            mpfr_mul(tmp2, c_d1, sqrt2, MPFR_RNDU); mpfr_mul_ui(tmp2, tmp2, 1UL + es_u, MPFR_RNDU);
            mpfr_add(tmp, tmp, tmp2, MPFR_RNDU);                 /* E part of DL_0, upper   */
            mpfr_mul(tmp, tmp, dec_half_E, MPFR_RNDU);
            /* [M1 REPAIR, variant C] vhs0_out = min(vhs0, t coth(t S/2) / (2 cosh(k0 S/2) om^{3/2})), t = e^S k0.
             * t coth(tS/2) increases in t and decreases in S; cosh(k0 S/2) and om are bounded below at k_in->lo:
             * every factor is bounded at the worst end of the k0 and S intervals (Tier 2 per-mode interval). For the
             * Tier 1 tail (k_in = K_N) the bound decreases in k0 for k0 >= 2, so its value at K_N covers every k0. */
            {
                mpfr_t t_hi, vout; mpfr_init2(t_hi, IV_PREC); mpfr_init2(vout, IV_PREC);
                mpfr_exp(t_hi, W->S.hi, MPFR_RNDU); mpfr_mul(t_hi, t_hi, k_in->hi, MPFR_RNDU);   /* t = e^S k0, upper */
                mpfr_mul(tmp2, t_hi, W->S.lo, MPFR_RNDD); mpfr_div_ui(tmp2, tmp2, 2, MPFR_RNDD);  /* t S/2 at S.lo, lower */
                mpfr_coth(tmp2, tmp2, MPFR_RNDU);
                mpfr_mul(vout, t_hi, tmp2, MPFR_RNDU);                                          /* t coth(t S/2), upper */
                mpfr_mul(tmp2, k_in->lo, W->S.lo, MPFR_RNDD); mpfr_div_ui(tmp2, tmp2, 2, MPFR_RNDD);
                mpfr_cosh(tmp2, tmp2, MPFR_RNDD); mpfr_mul_ui(tmp2, tmp2, 2, MPFR_RNDD);         /* 2 cosh(k0 S/2), lower */
                mpfr_div(vout, vout, tmp2, MPFR_RNDU);
                mpfr_mul(tmp2, om_in, sqrt_om_in, MPFR_RNDD);                                    /* om^{3/2}, lower */
                mpfr_div(vout, vout, tmp2, MPFR_RNDU);
                if (mpfr_greater_p(vout, vhs0)) mpfr_set(vout, vhs0, MPFR_RNDU);                 /* whole sup also bounds it */
                mpfr_mul_ui(tmp2, vout, 3, MPFR_RNDU);           /* |E'| part, outer-half bound */
                mpfr_clear(t_hi); mpfr_clear(vout);
            }
            mpfr_add(tmp, tmp, tmp2, MPFR_RNDU);                 /* outer-half coefficient  */
            mpfr_mul(tmp, tmp, wn->phi_H2_out_M, MPFR_RNDU);
            mpfr_mul(bulk_t1_main, wn->phi_H2_in_M, DL_0, MPFR_RNDU);
            mpfr_add(bulk_t1_main, bulk_t1_main, tmp, MPFR_RNDU);
        } else {
            mpfr_mul(bulk_t1_main, wn->phi_H2_full_M, DL_0, MPFR_RNDU);
        }
        if (is_outer) {
            mpfr_mul(tmp, W->Bth_p.hi, D_th_0, MPFR_RNDU); mpfr_add(bulk_t1_main, bulk_t1_main, tmp, MPFR_RNDU);
        }

        /* bulk_t1_glob:
         *   DL_diff * phi_H2_full_M + D_Ds * phi_us_inf_M + D_th * phi_ut_inf_M
         * + DL_2nd * phi_H2_full_hi + D_Ds * phi_us_inf_hi + D_th * phi_ut_inf_hi
         * + (DL_2nd + D_Ds * bglob->C_us_inf_0 + D_th * bglob->C_ut_inf_0) * rem_B0
         * + (is_outer ? I_p * D_th_rem : 0)! */
        mpfr_mul(bulk_t1_glob, DL_diff, wn->phi_H2_full_M, MPFR_RNDU);
        mpfr_mul(tmp, DL_2nd, wn->phi_H2_full_hi, MPFR_RNDU); mpfr_add(bulk_t1_glob, bulk_t1_glob, tmp, MPFR_RNDU);
        mpfr_add(tmp, wn->phi_us_inf_M, wn->phi_us_inf_hi, MPFR_RNDU); mpfr_mul(tmp, tmp, D_Ds, MPFR_RNDU); mpfr_add(bulk_t1_glob, bulk_t1_glob, tmp, MPFR_RNDU);
        mpfr_add(tmp, wn->phi_ut_inf_M, wn->phi_ut_inf_hi, MPFR_RNDU); mpfr_mul(tmp, tmp, D_th, MPFR_RNDU); mpfr_add(bulk_t1_glob, bulk_t1_glob, tmp, MPFR_RNDU);
        mpfr_mul(tmp, D_Ds, bglob[side]->C_us_inf_0, MPFR_RNDU); mpfr_add(tmp, tmp, DL_2nd, MPFR_RNDU);
        mpfr_mul(tmp2, D_th, bglob[side]->C_ut_inf_0, MPFR_RNDU); mpfr_add(tmp, tmp, tmp2, MPFR_RNDU);
        mpfr_mul(tmp, tmp, rem_B0s[side], MPFR_RNDU); mpfr_add(bulk_t1_glob, bulk_t1_glob, tmp, MPFR_RNDU);
        if (is_outer) {
            mpfr_mul(tmp, W->Bth_p.hi, D_th_rem, MPFR_RNDU); mpfr_add(bulk_t1_glob, bulk_t1_glob, tmp, MPFR_RNDU);
        }

        /* Interface s = 0 boundary Term 1 (split into bdry_t1_main -> bout and bdry_t1_glob -> bglob!) */
        mpfr_t invJ0, invJ02, eh0, eh0_m1, e2h0, e2h0_m1, e2h0_rem, rho0_1, rho0_m1, rho0_rem, rho0_hi;
        mpfr_t irho0_hi, irho0_m1, irho0_rem, irho02, drho0, dir_e2h0, D_ass0, D_ast0, D_asp0;
        mpfr_init2(invJ0, IV_PREC); mpfr_init2(invJ02, IV_PREC);
        mpfr_init2(eh0, IV_PREC); mpfr_init2(eh0_m1, IV_PREC); mpfr_init2(e2h0, IV_PREC);
        mpfr_init2(e2h0_m1, IV_PREC); mpfr_init2(e2h0_rem, IV_PREC);
        mpfr_init2(rho0_1, IV_PREC); mpfr_init2(rho0_m1, IV_PREC); mpfr_init2(rho0_rem, IV_PREC); mpfr_init2(rho0_hi, IV_PREC);
        mpfr_init2(irho0_hi, IV_PREC); mpfr_init2(irho0_m1, IV_PREC); mpfr_init2(irho0_rem, IV_PREC); mpfr_init2(irho02, IV_PREC);
        mpfr_init2(drho0, IV_PREC); mpfr_init2(dir_e2h0, IV_PREC);
        mpfr_init2(D_ass0, IV_PREC); mpfr_init2(D_ast0, IV_PREC); mpfr_init2(D_asp0, IV_PREC);

        mpfr_sub(tmp, one, wn->hs0_f0, MPFR_RNDD); mpfr_ui_div(invJ0, 1, tmp, MPFR_RNDU); mpfr_sqr(invJ02, invJ0, MPFR_RNDU);
        mpfr_exp(eh0, wn->h0_f0, MPFR_RNDU); mpfr_expm1(eh0_m1, wn->h0_f0, MPFR_RNDU);
        mpfr_sqr(e2h0, eh0, MPFR_RNDU); mpfr_mul_ui(tmp, wn->h0_f0, 2, MPFR_RNDU); mpfr_expm1(e2h0_m1, tmp, MPFR_RNDU);
        mpfr_sub(e2h0_rem, e2h0_m1, tmp, MPFR_RNDU); iv_require(mpfr_sgn(e2h0_rem) >= 0, "e2h0_rem < 0");
        mpfr_mul(rho0_1, W->kappa_tor.hi, wn->cos_w, MPFR_RNDU);
        mpfr_mul(rho0_m1, rho0_1, eh0, MPFR_RNDU); mpfr_mul(rho0_rem, rho0_1, eh0_m1, MPFR_RNDU);
        mpfr_add(rho0_hi, one, rho0_m1, MPFR_RNDU);
        mpfr_sub(tmp, one, rho0_m1, MPFR_RNDD); mpfr_ui_div(irho0_hi, 1, tmp, MPFR_RNDU);
        mpfr_mul(irho0_m1, rho0_m1, irho0_hi, MPFR_RNDU); mpfr_sqr(irho02, irho0_hi, MPFR_RNDU);
        mpfr_mul(irho0_rem, rho0_1, rho0_m1, MPFR_RNDU); mpfr_add(irho0_rem, irho0_rem, rho0_rem, MPFR_RNDU);
        mpfr_mul(irho0_rem, irho0_rem, irho0_hi, MPFR_RNDU);

        mpfr_div(drho0, rho0_m1, om_in, MPFR_RNDU);
        mpfr_mul(dir_e2h0, drho0, irho02, MPFR_RNDU);
        mpfr_mul_ui(tmp, irho0_hi, 2, MPFR_RNDU); mpfr_div(tmp, tmp, om_in, MPFR_RNDU);
        mpfr_add(dir_e2h0, dir_e2h0, tmp, MPFR_RNDU); mpfr_mul(dir_e2h0, dir_e2h0, e2h0, MPFR_RNDU);

        mpfr_sqr(ht2_p1, wn->ht0_f0, MPFR_RNDU); mpfr_add(ht2_p1, ht2_p1, one, MPFR_RNDU);
        mpfr_sqr(hp2_e, wn->hp0_f0, MPFR_RNDU);
        mpfr_mul(num_ss, rho0_hi, ht2_p1, MPFR_RNDU);
        mpfr_mul(tmp, irho0_hi, e2h0, MPFR_RNDU); mpfr_mul(tmp, tmp, hp2_e, MPFR_RNDU); mpfr_add(num_ss, num_ss, tmp, MPFR_RNDU);
        mpfr_mul(D_num_ss, drho0, ht2_p1, MPFR_RNDU);
        mpfr_mul(tmp, rho0_hi, wn->ht0_f0, MPFR_RNDU); mpfr_mul_ui(tmp, tmp, 2, MPFR_RNDU); mpfr_add(D_num_ss, D_num_ss, tmp, MPFR_RNDU);
        mpfr_mul(tmp, dir_e2h0, hp2_e, MPFR_RNDU); mpfr_add(D_num_ss, D_num_ss, tmp, MPFR_RNDU);
        mpfr_mul(tmp, irho0_hi, e2h0, MPFR_RNDU); mpfr_mul(tmp, tmp, wn->hp0_f0, MPFR_RNDU); mpfr_mul_ui(tmp, tmp, 2, MPFR_RNDU); mpfr_add(D_num_ss, D_num_ss, tmp, MPFR_RNDU);
        mpfr_mul(D_ass0, D_num_ss, invJ0, MPFR_RNDU);
        mpfr_mul(tmp, num_ss, vhs12, MPFR_RNDU); mpfr_mul(tmp, tmp, invJ02, MPFR_RNDU); mpfr_add(D_ass0, D_ass0, tmp, MPFR_RNDU);
        mpfr_mul(D_ast0, drho0, wn->ht0_f0, MPFR_RNDU); mpfr_add(D_ast0, D_ast0, rho0_hi, MPFR_RNDU);
        mpfr_mul(D_asp0, dir_e2h0, wn->hp0_f0, MPFR_RNDU); mpfr_mul(tmp, irho0_hi, e2h0, MPFR_RNDU); mpfr_add(D_asp0, D_asp0, tmp, MPFR_RNDU);

        mpfr_t bdry_t1_main, bdry_t1_glob, opp_t1_main, opp_t1_glob;
        mpfr_init2(bdry_t1_main, IV_PREC); mpfr_init2(bdry_t1_glob, IV_PREC);
        mpfr_init2(opp_t1_main, IV_PREC); mpfr_init2(opp_t1_glob, IV_PREC);

        /* 1st-order single-beat s=0 boundary: vhs12*phi_us0_M + phi_ut0_M + phi_up0_M */
        mpfr_mul(bdry_t1_main, vhs12, wn->phi_us0_M, MPFR_RNDU);
        mpfr_add(bdry_t1_main, bdry_t1_main, wn->phi_ut0_M, MPFR_RNDU);
        mpfr_add(bdry_t1_main, bdry_t1_main, wn->phi_up0_M, MPFR_RNDU);

        /* Multi-beat + hi + rem_B0 s=0 boundary (cancellation-free nonnegative sums, incl. +2*hs0_f0^2*invJ0^2*vhs12!) */
        {
            mpfr_t num_ss0_m1; mpfr_init2(num_ss0_m1, IV_PREC);
            mpfr_sqr(tmp, wn->ht0_f0, MPFR_RNDU); mpfr_mul(tmp, tmp, rho0_hi, MPFR_RNDU);
            mpfr_add(num_ss0_m1, rho0_m1, tmp, MPFR_RNDU);
            mpfr_mul(tmp, irho0_hi, e2h0, MPFR_RNDU); mpfr_mul(tmp, tmp, hp2_e, MPFR_RNDU);
            mpfr_add(num_ss0_m1, num_ss0_m1, tmp, MPFR_RNDU);
            mpfr_mul_ui(tmp2, wn->hs0_f0, 2, MPFR_RNDU); mpfr_add(tmp2, tmp2, num_ss0_m1, MPFR_RNDU);
            mpfr_sqr(tmp, wn->hs0_f0, MPFR_RNDU); mpfr_add(tmp2, tmp2, tmp, MPFR_RNDU);
            mpfr_mul(tmp2, tmp2, invJ02, MPFR_RNDU); mpfr_mul(tmp2, tmp2, vhs12, MPFR_RNDU);
            mpfr_mul(tmp, D_num_ss, invJ0, MPFR_RNDU); mpfr_add(tmp, tmp, tmp2, MPFR_RNDU);
            mpfr_clear(num_ss0_m1);
        }
        mpfr_mul(bdry_t1_glob, tmp, wn->phi_us0_M, MPFR_RNDU);
        mpfr_mul(tmp, drho0, wn->ht0_f0, MPFR_RNDU); mpfr_add(tmp, tmp, rho0_m1, MPFR_RNDU);
        mpfr_mul(tmp, tmp, wn->phi_ut0_M, MPFR_RNDU); mpfr_add(bdry_t1_glob, bdry_t1_glob, tmp, MPFR_RNDU);
        mpfr_mul(tmp, dir_e2h0, wn->hp0_f0, MPFR_RNDU);
        mpfr_mul(tmp2, irho0_m1, e2h0, MPFR_RNDU); mpfr_add(tmp, tmp, tmp2, MPFR_RNDU);
        mpfr_add(tmp, tmp, e2h0_m1, MPFR_RNDU);
        mpfr_mul(tmp, tmp, wn->phi_up0_M, MPFR_RNDU); mpfr_add(bdry_t1_glob, bdry_t1_glob, tmp, MPFR_RNDU);
        mpfr_mul(tmp, D_ass0, wn->phi_us0_hi, MPFR_RNDU); mpfr_add(bdry_t1_glob, bdry_t1_glob, tmp, MPFR_RNDU);
        mpfr_mul(tmp, D_ast0, wn->phi_ut0_hi, MPFR_RNDU); mpfr_add(bdry_t1_glob, bdry_t1_glob, tmp, MPFR_RNDU);
        mpfr_mul(tmp, D_asp0, wn->phi_up0_hi, MPFR_RNDU); mpfr_add(bdry_t1_glob, bdry_t1_glob, tmp, MPFR_RNDU);
        mpfr_mul(tmp, D_ass0, bglob[side]->C_tr0_us, MPFR_RNDU);
        mpfr_mul(tmp2, D_ast0, bglob[side]->C_tr0_ut, MPFR_RNDU); mpfr_add(tmp, tmp, tmp2, MPFR_RNDU);
        mpfr_mul(tmp2, D_asp0, bglob[side]->C_tr0_up, MPFR_RNDU); mpfr_add(tmp, tmp, tmp2, MPFR_RNDU);
        mpfr_mul(tmp, tmp, rem_B0s[side], MPFR_RNDU); mpfr_add(bdry_t1_glob, bdry_t1_glob, tmp, MPFR_RNDU);

        /* Opposite-face Fréchet derivative D_eta(delta B_opp)[v](tilde_phi + dphi) (fixes C-3, cancellation-free!) */
        mpfr_t D_ass_opp, Nw_m1, invJ_opp2;
        mpfr_init2(D_ass_opp, IV_PREC); mpfr_init2(Nw_m1, IV_PREC); mpfr_init2(invJ_opp2, IV_PREC);
        mpfr_sub(invJ_opp2, one, wn->hsw_f, MPFR_RNDD); iv_require(mpfr_sgn(invJ_opp2) > 0, "opp_t1 hsw >= 1");
        mpfr_ui_div(invJ_opp2, 1, invJ_opp2, MPFR_RNDU); mpfr_sqr(invJ_opp2, invJ_opp2, MPFR_RNDU); /* invJ_opp^2 */
        if (is_outer) {
            mpfr_t ehw, e2hw, rhow_m, rhow, irhow, Nw;
            mpfr_init2(ehw, IV_PREC); mpfr_init2(e2hw, IV_PREC); mpfr_init2(rhow_m, IV_PREC);
            mpfr_init2(rhow, IV_PREC); mpfr_init2(irhow, IV_PREC); mpfr_init2(Nw, IV_PREC);
            mpfr_exp(ehw, wn->hw_f, MPFR_RNDU); mpfr_sqr(e2hw, ehw, MPFR_RNDU);
            mpfr_mul_ui(rhow_m, ehw, 2, MPFR_RNDU); mpfr_mul(rhow_m, rhow_m, W->kappa_tor.hi, MPFR_RNDU);
            mpfr_mul(rhow_m, rhow_m, wn->cos_w, MPFR_RNDU);
            mpfr_add(rhow, one, rhow_m, MPFR_RNDU);
            mpfr_sub(tmp2, one, rhow_m, MPFR_RNDD); iv_require(mpfr_sgn(tmp2) > 0, "opp_t1 rhow <= 0");
            mpfr_ui_div(irhow, 1, tmp2, MPFR_RNDU);
            mpfr_sqr(tmp, wn->htw_f, MPFR_RNDU); mpfr_mul(tmp, tmp, rhow, MPFR_RNDU);
            mpfr_add(Nw_m1, rhow_m, tmp, MPFR_RNDU);
            mpfr_sqr(tmp2, wn->hpw_f, MPFR_RNDU); mpfr_mul(tmp2, tmp2, irhow, MPFR_RNDU);
            mpfr_mul(tmp2, tmp2, e2hw, MPFR_RNDU); mpfr_mul_ui(tmp2, tmp2, 4, MPFR_RNDU);
            mpfr_add(Nw_m1, Nw_m1, tmp2, MPFR_RNDU);
            mpfr_add(Nw, one, Nw_m1, MPFR_RNDU);
            mpfr_mul(D_ass_opp, Nw, invJ_opp2, MPFR_RNDU); mpfr_mul(D_ass_opp, D_ass_opp, v_opps[side], MPFR_RNDU);
            mpfr_clear(ehw); mpfr_clear(e2hw); mpfr_clear(rhow_m); mpfr_clear(rhow); mpfr_clear(irhow); mpfr_clear(Nw);
        } else {
            mpfr_mul(Nw_m1, W->kappa_tor.hi, wn->cos_w, MPFR_RNDU); mpfr_div_ui(Nw_m1, Nw_m1, 2, MPFR_RNDU);
            mpfr_add(tmp2, one, Nw_m1, MPFR_RNDU);
            mpfr_mul(D_ass_opp, tmp2, invJ_opp2, MPFR_RNDU); mpfr_mul(D_ass_opp, D_ass_opp, v_opps[side], MPFR_RNDU);
        }
        mpfr_mul(opp_t1_main, v_opps[side], wn->phi_us_opp_M, MPFR_RNDU);
        /* Exact nonnegative remainder (D_ass_opp - v_opp + 2*hsw_f^2*invJ_opp^2*v_opp)
         *   = (Nw_m1 + 2*hsw_f + hsw_f^2) * invJ_opp2 * v_opp */
        mpfr_mul_ui(tmp2, wn->hsw_f, 2, MPFR_RNDU); mpfr_add(tmp2, tmp2, Nw_m1, MPFR_RNDU);
        mpfr_sqr(tmp, wn->hsw_f, MPFR_RNDU); mpfr_add(tmp2, tmp2, tmp, MPFR_RNDU);
        mpfr_mul(tmp2, tmp2, invJ_opp2, MPFR_RNDU); mpfr_mul(tmp2, tmp2, v_opps[side], MPFR_RNDU);
        mpfr_mul(opp_t1_glob, tmp2, wn->phi_us_opp_M, MPFR_RNDU);
        mpfr_mul(tmp, D_ass_opp, wn->phi_us_opp_hi, MPFR_RNDU); mpfr_add(opp_t1_glob, opp_t1_glob, tmp, MPFR_RNDU);
        mpfr_mul(tmp, D_ass_opp, bglob[side]->C_tr0_us, MPFR_RNDU); mpfr_mul_ui(tmp, tmp, 2, MPFR_RNDU);
        mpfr_mul(tmp, tmp, rem_B0s[side], MPFR_RNDU); mpfr_add(opp_t1_glob, opp_t1_glob, tmp, MPFR_RNDU);
        mpfr_clear(D_ass_opp); mpfr_clear(Nw_m1); mpfr_clear(invJ_opp2);

        /* Assemble Term 1 (single-beat t1_out -> bout, remainder t1_glob -> bglob) */
        mpfr_t t1_out, t1_glob, t2_out, t2_glob, t3_out, t3_glob;
        mpfr_init2(t1_out, IV_PREC); mpfr_init2(t1_glob, IV_PREC);
        mpfr_init2(t2_out, IV_PREC); mpfr_init2(t2_glob, IV_PREC);
        mpfr_init2(t3_out, IV_PREC); mpfr_init2(t3_glob, IV_PREC);

        mpfr_mul(t1_out, bout[side]->C_bf, bulk_t1_main, MPFR_RNDU);
        mpfr_mul(tmp, bout[side]->C_bF_int, bdry_t1_main, MPFR_RNDU); mpfr_add(t1_out, t1_out, tmp, MPFR_RNDU);
        mpfr_mul(tmp, bout[side]->C_bF_opp, opp_t1_main, MPFR_RNDU); mpfr_add(t1_out, t1_out, tmp, MPFR_RNDU);
        mpfr_mul(t1_out, t1_out, C_inv_in->hi, MPFR_RNDU);

        mpfr_mul(t1_glob, bglob[side]->C_bf, bulk_t1_glob, MPFR_RNDU);
        mpfr_mul(tmp, bglob[side]->C_bF_int, bdry_t1_glob, MPFR_RNDU); mpfr_add(t1_glob, t1_glob, tmp, MPFR_RNDU);
        mpfr_mul(tmp, bglob[side]->C_bF_opp, opp_t1_glob, MPFR_RNDU); mpfr_add(t1_glob, t1_glob, tmp, MPFR_RNDU);
        mpfr_mul(t1_glob, t1_glob, C_inv_in->hi, MPFR_RNDU);

        /* Term 2: single-beat q1s -> bout, remainder qrems -> bglob (both times ||phi^lin[v]||_{B_0} <= bin->C_bF_int * C_w_in!) */
        mpfr_mul(tmp, bin[side]->C_bF_int, C_w_in[side]->hi, MPFR_RNDU);
        mpfr_mul(t2_out, q1s[side], tmp, MPFR_RNDU);
        mpfr_mul(t2_glob, qrems[side], tmp, MPFR_RNDU);

        /* Term 3: exact split of D_eta(g_NL + F_kappa)[v] into 1st-order single-beat (t3_out) + remainder (t3_glob)! */
        mpfr_t f3_1, f3_rem, two_over_om;
        mpfr_init2(f3_1, IV_PREC); mpfr_init2(f3_rem, IV_PREC); mpfr_init2(two_over_om, IV_PREC);
        mpfr_ui_div(two_over_om, 2, om_in, MPFR_RNDU);

        /* Single-beat 1st-order: c*(2*h0_M + rho0_1 + (2/om)*hp0_M) + (is_outer ? I_p*rho0_1 : 0) */
        mpfr_mul_ui(f3_1, wn->h0_f0_M, 2, MPFR_RNDU); mpfr_add(f3_1, f3_1, rho0_1, MPFR_RNDU);
        mpfr_mul(tmp, two_over_om, wn->hp0_f0_M, MPFR_RNDU); mpfr_add(f3_1, f3_1, tmp, MPFR_RNDU);
        mpfr_mul(f3_1, f3_1, is_outer ? W->Bz_p.hi : W->Bz_m.hi, MPFR_RNDU);
        if (is_outer) { mpfr_mul(tmp, W->Bth_p.hi, rho0_1, MPFR_RNDU); mpfr_add(f3_1, f3_1, tmp, MPFR_RNDU); }

        /* Remainder:
         *   c * [ 2*h0_hi + irho0_rem + e2h0_rem + irho0_m1*e2h0_m1
         *         + (dir_e2h0 - 2/om)*hp0_f0 + (2/om)*hp0_hi ]
         * + (is_outer ? I_p * (drho0*ht0_f0 + rho0_rem) : 0) */
        mpfr_mul_ui(f3_rem, wn->h0_f0_hi, 2, MPFR_RNDU);
        mpfr_add(f3_rem, f3_rem, irho0_rem, MPFR_RNDU); mpfr_add(f3_rem, f3_rem, e2h0_rem, MPFR_RNDU);
        mpfr_mul(tmp, irho0_m1, e2h0_m1, MPFR_RNDU); mpfr_add(f3_rem, f3_rem, tmp, MPFR_RNDU);
        /* [REPAIR D1] Cancellation-free nonnegative remainder dir_e2h0 - 2/om_in
         *   = drho0 * irho02 * e2h0 + (2/om_in) * (irho0_m1 * e2h0 + e2h0_m1). */
        mpfr_mul(tmp, irho0_m1, e2h0, MPFR_RNDU); mpfr_add(tmp, tmp, e2h0_m1, MPFR_RNDU);
        mpfr_mul(tmp, tmp, two_over_om, MPFR_RNDU);
        mpfr_mul(tmp2, drho0, irho02, MPFR_RNDU); mpfr_mul(tmp2, tmp2, e2h0, MPFR_RNDU);
        mpfr_add(tmp, tmp, tmp2, MPFR_RNDU);
        mpfr_mul(tmp, tmp, wn->hp0_f0, MPFR_RNDU); mpfr_add(f3_rem, f3_rem, tmp, MPFR_RNDU);
        mpfr_mul(tmp, two_over_om, wn->hp0_f0_hi, MPFR_RNDU); mpfr_add(f3_rem, f3_rem, tmp, MPFR_RNDU);
        mpfr_mul(f3_rem, f3_rem, is_outer ? W->Bz_p.hi : W->Bz_m.hi, MPFR_RNDU);
        if (is_outer) {
            mpfr_mul(tmp, drho0, wn->ht0_f0, MPFR_RNDU); mpfr_add(tmp, tmp, rho0_rem, MPFR_RNDU);
            mpfr_mul(tmp, tmp, W->Bth_p.hi, MPFR_RNDU); mpfr_add(f3_rem, f3_rem, tmp, MPFR_RNDU);
        }

        mpfr_mul(t3_out, f3_1, bout[side]->C_bF_int, MPFR_RNDU); mpfr_mul(t3_out, t3_out, C_inv_in->hi, MPFR_RNDU);
        mpfr_mul(t3_glob, f3_rem, bglob[side]->C_bF_int, MPFR_RNDU); mpfr_mul(t3_glob, t3_glob, C_inv_in->hi, MPFR_RNDU);
        mpfr_clear(f3_1); mpfr_clear(f3_rem); mpfr_clear(two_over_om);

        mpfr_add(*psi_out_arr[side], t1_out, t2_out, MPFR_RNDU);
        mpfr_add(*psi_out_arr[side], *psi_out_arr[side], t3_out, MPFR_RNDU);
        mpfr_add(*psi_glob_arr[side], t1_glob, t2_glob, MPFR_RNDU);
        mpfr_add(*psi_glob_arr[side], *psi_glob_arr[side], t3_glob, MPFR_RNDU);

        if (print_diag) {
            mpfr_printf("         [tail diag %s] psi_out=%.4RUe (t1=%.3RUe t2=%.3RUe t3=%.3RUe) | psi_glob=%.3RUe (t1=%.2RUe t2=%.2RUe t3=%.2RUe)\n",
                        is_outer ? "A+" : "A-",
                        *psi_out_arr[side], t1_out, t2_out, t3_out,
                        *psi_glob_arr[side], t1_glob, t2_glob, t3_glob);
        }

        mpfr_clear(t1_out); mpfr_clear(t1_glob); mpfr_clear(t2_out); mpfr_clear(t2_glob); mpfr_clear(t3_out); mpfr_clear(t3_glob);
        mpfr_clear(bdry_t1_main); mpfr_clear(bdry_t1_glob); mpfr_clear(opp_t1_main); mpfr_clear(opp_t1_glob);
        mpfr_clear(invJ0); mpfr_clear(invJ02); mpfr_clear(eh0); mpfr_clear(eh0_m1);
        mpfr_clear(e2h0); mpfr_clear(e2h0_m1); mpfr_clear(e2h0_rem);
        mpfr_clear(rho0_1); mpfr_clear(rho0_m1); mpfr_clear(rho0_rem); mpfr_clear(rho0_hi);
        mpfr_clear(irho0_hi); mpfr_clear(irho0_m1); mpfr_clear(irho0_rem); mpfr_clear(irho02);
        mpfr_clear(drho0); mpfr_clear(dir_e2h0); mpfr_clear(D_ass0); mpfr_clear(D_ast0); mpfr_clear(D_asp0);
        mpfr_clear(bulk_t1_main); mpfr_clear(bulk_t1_glob);
        mpfr_clear(da_ss); mpfr_clear(da_st); mpfr_clear(da_sp); mpfr_clear(da_tt); mpfr_clear(da_pp); mpfr_clear(irho_m1);
        mpfr_clear(Q0); mpfr_clear(Q1); mpfr_clear(D_Ds); mpfr_clear(D_th); mpfr_clear(D_th_0); mpfr_clear(D_th_rem);
        mpfr_clear(DL_0); mpfr_clear(DL_2nd); mpfr_clear(DL_diff);
        mpfr_clear(D_ass); mpfr_clear(D_ast); mpfr_clear(D_asp); mpfr_clear(D_att); mpfr_clear(D_app);
        mpfr_clear(ht2_p1); mpfr_clear(hp2_e); mpfr_clear(num_ss); mpfr_clear(D_num_ss);
        mpfr_clear(vhs0); mpfr_clear(vhs12); mpfr_clear(invJ); mpfr_clear(invJ2);
        mpfr_clear(eh); mpfr_clear(eh_m1); mpfr_clear(e2h); mpfr_clear(e2h_m1);
        mpfr_clear(rho1); mpfr_clear(rho_m1); mpfr_clear(rho_hi); mpfr_clear(irho_hi); mpfr_clear(irho2);
        mpfr_clear(drho_v); mpfr_clear(d_ir_e2h);
        mpfr_clear(c_hi); mpfr_clear(c_lo); mpfr_clear(c_sp_e);
    }

    /* Exact surface trace propagation:
     *   psi_out uses tr_out; psi_glob AND 2nd+ Neumann tail use tr_glob! */
    mpfr_t tr_p_out, tr_p_glob, tr_m_out, tr_m_glob, DQ_p, DQ_m;
    mpfr_init2(tr_p_out, IV_PREC); mpfr_init2(tr_p_glob, IV_PREC);
    mpfr_init2(tr_m_out, IV_PREC); mpfr_init2(tr_m_glob, IV_PREC);
    mpfr_init2(DQ_p, IV_PREC); mpfr_init2(DQ_m, IV_PREC);

    mpfr_mul(tr_p_out, W->Bth_p.hi, bp_out->C_tr0_ut, MPFR_RNDU);
    mpfr_mul(tmp, W->Bz_p.hi, bp_out->C_tr0_up, MPFR_RNDU); mpfr_add(tr_p_out, tr_p_out, tmp, MPFR_RNDU);
    mpfr_mul(tr_p_glob, W->Bth_p.hi, bp_glob->C_tr0_ut, MPFR_RNDU);
    mpfr_mul(tmp, W->Bz_p.hi, bp_glob->C_tr0_up, MPFR_RNDU); mpfr_add(tr_p_glob, tr_p_glob, tmp, MPFR_RNDU);
    mpfr_mul(tr_m_out, W->Bz_m.hi, bm_out->C_tr0_up, MPFR_RNDU);
    mpfr_mul(tr_m_glob, W->Bz_m.hi, bm_glob->C_tr0_up, MPFR_RNDU);

    mpfr_add(tmp, psi1_p_out, psi1_p_glob, MPFR_RNDU);
    mpfr_mul(tmp, tmp, tail_mult_p, MPFR_RNDU); mpfr_add(tmp, tmp, psi1_p_glob, MPFR_RNDU);
    mpfr_mul(DQ_p, tmp, tr_p_glob, MPFR_RNDU);
    mpfr_mul(tmp, psi1_p_out, tr_p_out, MPFR_RNDU); mpfr_add(DQ_p, DQ_p, tmp, MPFR_RNDU);

    mpfr_add(tmp, psi1_m_out, psi1_m_glob, MPFR_RNDU);
    mpfr_mul(tmp, tmp, tail_mult_m, MPFR_RNDU); mpfr_add(tmp, tmp, psi1_m_glob, MPFR_RNDU);
    mpfr_mul(DQ_m, tmp, tr_m_glob, MPFR_RNDU);
    mpfr_mul(tmp, psi1_m_out, tr_m_out, MPFR_RNDU); mpfr_add(DQ_m, DQ_m, tmp, MPFR_RNDU);

    /* Exact direct surface-metric derivative with common-denominator D & c_+ == c_- cancellation! */
    iv_require(mpfr_equal_p(W->Bz_p.lo, W->Bz_m.lo) && mpfr_equal_p(W->Bz_p.hi, W->Bz_m.hi),
               "common-denominator cancellation requires Bz_p == Bz_m");
    mpfr_t eh0, e2h0, e2h0_m1, rho0_m1, irho0, irho02, drho0, S_surf, invD, invD2, DS_surf;
    mpfr_init2(eh0, IV_PREC); mpfr_init2(e2h0, IV_PREC); mpfr_init2(e2h0_m1, IV_PREC);
    mpfr_init2(rho0_m1, IV_PREC); mpfr_init2(irho0, IV_PREC); mpfr_init2(irho02, IV_PREC); mpfr_init2(drho0, IV_PREC);
    mpfr_init2(S_surf, IV_PREC); mpfr_init2(invD, IV_PREC); mpfr_init2(invD2, IV_PREC); mpfr_init2(DS_surf, IV_PREC);

    mpfr_exp(eh0, wn_p->h0_f0, MPFR_RNDU); mpfr_sqr(e2h0, eh0, MPFR_RNDU); mpfr_sub(e2h0_m1, e2h0, one, MPFR_RNDU);
    mpfr_mul(rho0_m1, W->kappa_tor.hi, eh0, MPFR_RNDU); mpfr_mul(rho0_m1, rho0_m1, wn_p->cos_w, MPFR_RNDU);
    mpfr_sub(tmp, one, rho0_m1, MPFR_RNDD); mpfr_ui_div(irho0, 1, tmp, MPFR_RNDU); mpfr_sqr(irho02, irho0, MPFR_RNDU);
    mpfr_div(drho0, rho0_m1, om_in, MPFR_RNDU);

    /* Compute invD, invD2 in FULL untamed ell^1_{1/2} (wn_p_full) so 1/D acts conservatively on ALL modes! */
    mpfr_t eh0_f, e2h0_f, rho0_f, irho02_f;
    mpfr_init2(eh0_f, IV_PREC); mpfr_init2(e2h0_f, IV_PREC); mpfr_init2(rho0_f, IV_PREC); mpfr_init2(irho02_f, IV_PREC);
    mpfr_exp(eh0_f, wn_p_full->h0_f0, MPFR_RNDU); mpfr_sqr(e2h0_f, eh0_f, MPFR_RNDU);
    mpfr_mul(rho0_f, W->kappa_tor.hi, eh0_f, MPFR_RNDU); mpfr_mul(rho0_f, rho0_f, wn_p_full->cos_w, MPFR_RNDU);
    mpfr_sub(tmp, one, rho0_f, MPFR_RNDD); mpfr_ui_div(irho02_f, 1, tmp, MPFR_RNDU); mpfr_sqr(irho02_f, irho02_f, MPFR_RNDU);
    mpfr_sqr(S_surf, wn_p_full->ht0_f0, MPFR_RNDU);
    mpfr_sqr(tmp, wn_p_full->hp0_f0, MPFR_RNDU); mpfr_mul(tmp, tmp, e2h0_f, MPFR_RNDU); mpfr_mul(tmp, tmp, irho02_f, MPFR_RNDU);
    mpfr_add(S_surf, S_surf, tmp, MPFR_RNDU);
    mpfr_sub(tmp, one, S_surf, MPFR_RNDD); iv_require(mpfr_sgn(tmp) > 0, "S_surf >= 1");
    mpfr_ui_div(invD, 1, tmp, MPFR_RNDU); mpfr_sqr(invD2, invD, MPFR_RNDU);
    mpfr_clear(eh0_f); mpfr_clear(e2h0_f); mpfr_clear(rho0_f); mpfr_clear(irho02_f);

    mpfr_mul_ui(DS_surf, wn_p->ht0_f0, 2, MPFR_RNDU);
    mpfr_mul_ui(tmp, wn_p->hp0_f0, 2, MPFR_RNDU); mpfr_mul(tmp, tmp, e2h0, MPFR_RNDU); mpfr_mul(tmp, tmp, irho02, MPFR_RNDU);
    mpfr_add(DS_surf, DS_surf, tmp, MPFR_RNDU);
    mpfr_ui_div(tmp, 2, om_in, MPFR_RNDU); mpfr_mul(tmp2, drho0, irho0, MPFR_RNDU); mpfr_mul_ui(tmp2, tmp2, 2, MPFR_RNDU);
    mpfr_add(tmp, tmp, tmp2, MPFR_RNDU); mpfr_mul(tmp, tmp, e2h0, MPFR_RNDU); mpfr_mul(tmp, tmp, irho02, MPFR_RNDU);
    mpfr_sqr(tmp2, wn_p->hp0_f0, MPFR_RNDU); mpfr_mul(tmp, tmp, tmp2, MPFR_RNDU);
    mpfr_add(DS_surf, DS_surf, tmp, MPFR_RNDU);
    mpfr_mul(DS_surf, DS_surf, C_inv_in->hi, MPFR_RNDU);

    mpfr_t Dphi_p, Dphi_m, Dpt_p, Dpp_p, Dpt_m, Dpp_m, pt_p, pp_p, pt_m, pp_m, surf_tot;
    mpfr_init2(Dphi_p, IV_PREC); mpfr_init2(Dphi_m, IV_PREC);
    mpfr_init2(Dpt_p, IV_PREC); mpfr_init2(Dpp_p, IV_PREC); mpfr_init2(Dpt_m, IV_PREC); mpfr_init2(Dpp_m, IV_PREC);
    mpfr_init2(pt_p, IV_PREC); mpfr_init2(pp_p, IV_PREC); mpfr_init2(pt_m, IV_PREC); mpfr_init2(pp_m, IV_PREC);
    mpfr_init2(surf_tot, IV_PREC);

    mpfr_mul(Dphi_p, bp_in->C_bF_int, C_wp_in->hi, MPFR_RNDU);
    mpfr_mul(Dphi_m, bm_in->C_bF_int, C_wm_in->hi, MPFR_RNDU);
    mpfr_mul(Dpt_p, bp_in->C_tr0_ut, Dphi_p, MPFR_RNDU); mpfr_mul(Dpp_p, bp_in->C_tr0_up, Dphi_p, MPFR_RNDU);
    mpfr_mul(Dpt_m, bm_in->C_tr0_ut, Dphi_m, MPFR_RNDU); mpfr_mul(Dpp_m, bm_in->C_tr0_up, Dphi_m, MPFR_RNDU);

    /* Include EXACT witness error bglob->C_tr0 * rem_B0 in surface traces pt, pp (fixes C-3!) */
    mpfr_mul(tmp, bp_glob->C_tr0_ut, rem_p_B0, MPFR_RNDU); mpfr_add(pt_p, wn_p->phi_ut0_12, tmp, MPFR_RNDU);
    mpfr_mul(tmp, bp_glob->C_tr0_up, rem_p_B0, MPFR_RNDU); mpfr_add(pp_p, wn_p->phi_up0_12, tmp, MPFR_RNDU);
    mpfr_mul(tmp, bm_glob->C_tr0_ut, rem_m_B0, MPFR_RNDU); mpfr_add(pt_m, wn_m->phi_ut0_12, tmp, MPFR_RNDU);
    mpfr_mul(tmp, bm_glob->C_tr0_up, rem_m_B0, MPFR_RNDU); mpfr_add(pp_m, wn_m->phi_up0_12, tmp, MPFR_RNDU);

    /* 1. Nonlinear part of D_eta(e^{-2 eta} ((I+pt_p)^2 - pt_m^2) / 2) */
    mpfr_sqr(surf_tot, W->Bth_p.hi, MPFR_RNDU); mpfr_mul(surf_tot, surf_tot, e2h0_m1, MPFR_RNDU);
    mpfr_div(surf_tot, surf_tot, om_in, MPFR_RNDU); mpfr_mul(surf_tot, surf_tot, C_inv_in->hi, MPFR_RNDU);

    mpfr_mul(tmp, Dpt_p, e2h0_m1, MPFR_RNDU);
    mpfr_mul_ui(tmp2, e2h0, 2, MPFR_RNDU); mpfr_mul(tmp2, tmp2, pt_p, MPFR_RNDU);
    mpfr_div(tmp2, tmp2, om_in, MPFR_RNDU); mpfr_mul(tmp2, tmp2, C_inv_in->hi, MPFR_RNDU);
    mpfr_add(tmp, tmp, tmp2, MPFR_RNDU); mpfr_mul(tmp, tmp, W->Bth_p.hi, MPFR_RNDU); mpfr_add(surf_tot, surf_tot, tmp, MPFR_RNDU);

    mpfr_mul(tmp, pt_p, Dpt_p, MPFR_RNDU); mpfr_mul(tmp2, pt_m, Dpt_m, MPFR_RNDU); mpfr_add(tmp, tmp, tmp2, MPFR_RNDU);
    mpfr_sqr(tmp2, pt_p, MPFR_RNDU); mpfr_mul(tmp2, tmp2, C_inv_in->hi, MPFR_RNDU); mpfr_div(tmp2, tmp2, om_in, MPFR_RNDU); mpfr_add(tmp, tmp, tmp2, MPFR_RNDU);
    mpfr_sqr(tmp2, pt_m, MPFR_RNDU); mpfr_mul(tmp2, tmp2, C_inv_in->hi, MPFR_RNDU); mpfr_div(tmp2, tmp2, om_in, MPFR_RNDU); mpfr_add(tmp, tmp, tmp2, MPFR_RNDU);
    mpfr_mul(tmp, tmp, e2h0, MPFR_RNDU); mpfr_add(surf_tot, surf_tot, tmp, MPFR_RNDU);

    /* 2. Nonlinear part of D_eta((1/rho0^2) * (c*(pp_p - pp_m) + (pp_p^2 - pp_m^2)/2)) */
    mpfr_sub(tmp, irho02, one, MPFR_RNDU); mpfr_mul(tmp, tmp, W->Bz_p.hi, MPFR_RNDU);
    mpfr_add(tmp2, Dpp_p, Dpp_m, MPFR_RNDU); mpfr_mul(tmp, tmp, tmp2, MPFR_RNDU); mpfr_add(surf_tot, surf_tot, tmp, MPFR_RNDU);
    mpfr_mul(tmp, pp_p, Dpp_p, MPFR_RNDU); mpfr_mul(tmp2, pp_m, Dpp_m, MPFR_RNDU); mpfr_add(tmp, tmp, tmp2, MPFR_RNDU);
    mpfr_mul(tmp, tmp, irho02, MPFR_RNDU); mpfr_add(surf_tot, surf_tot, tmp, MPFR_RNDU);
    mpfr_add(tmp, pp_p, pp_m, MPFR_RNDU); mpfr_mul(tmp, tmp, W->Bz_p.hi, MPFR_RNDU);
    mpfr_sqr(tmp2, pp_p, MPFR_RNDU); mpfr_div_ui(tmp2, tmp2, 2, MPFR_RNDU); mpfr_add(tmp, tmp, tmp2, MPFR_RNDU);
    mpfr_sqr(tmp2, pp_m, MPFR_RNDU); mpfr_div_ui(tmp2, tmp2, 2, MPFR_RNDU); mpfr_add(tmp, tmp, tmp2, MPFR_RNDU);
    mpfr_mul(tmp, tmp, drho0, MPFR_RNDU); mpfr_mul(tmp, tmp, irho02, MPFR_RNDU); mpfr_mul(tmp, tmp, irho0, MPFR_RNDU);
    mpfr_mul_ui(tmp, tmp, 2, MPFR_RNDU); mpfr_mul(tmp, tmp, C_inv_in->hi, MPFR_RNDU); mpfr_add(surf_tot, surf_tot, tmp, MPFR_RNDU);

    /* 3. Cross term (1/(2 rho0^2)) * (W_+ - W_-)(W_+ + W_-) with exact c_+ === c_- cancellation! */
    mpfr_t Wdiff, Wsum, DWdiff, DWsum, d_cross, Delta_N, u_th_sum, u_ph_sum, u_ph_tot;
    mpfr_init2(Wdiff, IV_PREC); mpfr_init2(Wsum, IV_PREC); mpfr_init2(DWdiff, IV_PREC);
    mpfr_init2(DWsum, IV_PREC); mpfr_init2(d_cross, IV_PREC); mpfr_init2(Delta_N, IV_PREC);
    mpfr_init2(u_th_sum, IV_PREC); mpfr_init2(u_ph_sum, IV_PREC); mpfr_init2(u_ph_tot, IV_PREC);

    mpfr_add(u_th_sum, W->Bth_p.hi, pt_p, MPFR_RNDU); mpfr_add(u_th_sum, u_th_sum, pt_m, MPFR_RNDU);
    mpfr_add(u_ph_sum, pp_p, pp_m, MPFR_RNDU);
    mpfr_mul_ui(u_ph_tot, W->Bz_p.hi, 2, MPFR_RNDU); mpfr_add(u_ph_tot, u_ph_tot, u_ph_sum, MPFR_RNDU);

    mpfr_mul(Wdiff, wn_p->hp0_f0, u_th_sum, MPFR_RNDU);
    mpfr_mul(tmp, wn_p->ht0_f0, u_ph_sum, MPFR_RNDU); mpfr_add(Wdiff, Wdiff, tmp, MPFR_RNDU);
    mpfr_mul(Wsum, wn_p->hp0_f0, u_th_sum, MPFR_RNDU);
    mpfr_mul(tmp, wn_p->ht0_f0, u_ph_tot, MPFR_RNDU); mpfr_add(Wsum, Wsum, tmp, MPFR_RNDU);

    mpfr_add(tmp, u_th_sum, u_ph_sum, MPFR_RNDU); mpfr_mul(DWdiff, tmp, C_inv_in->hi, MPFR_RNDU);
    mpfr_add(tmp, Dpt_p, Dpt_m, MPFR_RNDU); mpfr_mul(tmp, tmp, wn_p->hp0_f0, MPFR_RNDU); mpfr_add(DWdiff, DWdiff, tmp, MPFR_RNDU);
    mpfr_add(tmp, Dpp_p, Dpp_m, MPFR_RNDU); mpfr_mul(tmp, tmp, wn_p->ht0_f0, MPFR_RNDU); mpfr_add(DWdiff, DWdiff, tmp, MPFR_RNDU);

    mpfr_add(tmp, u_th_sum, u_ph_tot, MPFR_RNDU); mpfr_mul(DWsum, tmp, C_inv_in->hi, MPFR_RNDU);
    mpfr_add(tmp, Dpt_p, Dpt_m, MPFR_RNDU); mpfr_mul(tmp, tmp, wn_p->hp0_f0, MPFR_RNDU); mpfr_add(DWsum, DWsum, tmp, MPFR_RNDU);
    mpfr_add(tmp, Dpp_p, Dpp_m, MPFR_RNDU); mpfr_mul(tmp, tmp, wn_p->ht0_f0, MPFR_RNDU); mpfr_add(DWsum, DWsum, tmp, MPFR_RNDU);

    mpfr_mul(d_cross, DWdiff, Wsum, MPFR_RNDU); mpfr_mul(tmp, Wdiff, DWsum, MPFR_RNDU); mpfr_add(d_cross, d_cross, tmp, MPFR_RNDU);
    mpfr_mul(d_cross, d_cross, irho02, MPFR_RNDU); mpfr_div_ui(d_cross, d_cross, 2, MPFR_RNDU);
    mpfr_mul(tmp, Wdiff, Wsum, MPFR_RNDU); mpfr_mul(tmp, tmp, drho0, MPFR_RNDU); mpfr_mul(tmp, tmp, irho02, MPFR_RNDU);
    mpfr_mul(tmp, tmp, irho0, MPFR_RNDU); mpfr_mul(tmp, tmp, C_inv_in->hi, MPFR_RNDU); mpfr_add(d_cross, d_cross, tmp, MPFR_RNDU);
    mpfr_add(surf_tot, surf_tot, d_cross, MPFR_RNDU);

    /* 4. Common denominator factor (1/D - 1)*D_lin + (Delta_N / D^2) * DS_surf! */
    mpfr_add(tmp, W->Bth_p.hi, pt_p, MPFR_RNDU); mpfr_sqr(Delta_N, tmp, MPFR_RNDU);
    mpfr_sqr(tmp, pt_m, MPFR_RNDU); mpfr_add(Delta_N, Delta_N, tmp, MPFR_RNDU);
    mpfr_mul(Delta_N, Delta_N, e2h0, MPFR_RNDU); mpfr_div_ui(Delta_N, Delta_N, 2, MPFR_RNDU);
    mpfr_mul(tmp, W->Bz_p.hi, u_ph_sum, MPFR_RNDU);
    mpfr_sqr(tmp2, pp_p, MPFR_RNDU); mpfr_div_ui(tmp2, tmp2, 2, MPFR_RNDU); mpfr_add(tmp, tmp, tmp2, MPFR_RNDU);
    mpfr_sqr(tmp2, pp_m, MPFR_RNDU); mpfr_div_ui(tmp2, tmp2, 2, MPFR_RNDU); mpfr_add(tmp, tmp, tmp2, MPFR_RNDU);
    mpfr_mul(tmp2, Wdiff, Wsum, MPFR_RNDU); mpfr_div_ui(tmp2, tmp2, 2, MPFR_RNDU); mpfr_add(tmp, tmp, tmp2, MPFR_RNDU);
    mpfr_mul(tmp, tmp, irho02, MPFR_RNDU); mpfr_add(Delta_N, Delta_N, tmp, MPFR_RNDU);

    /* [REPAIR C1, audit 2026-12-07] Bound of the term [d_u N(eta~) - d_u N(0)][psi] that the shipped
     * kit omitted. psi = u'(eta~)[v] - phi^lin[v] is the general-mode potential correction; DQ above
     * bounds only d_u N(0)[psi] (flat coefficients Bth_p, Bz_p, Bz_m). With N = G1 + G2 + G3:
     *   G1 = e^{-2eta}((I+tau_+)^2 - tau_-^2)/2,  G2 = (c(p_+-p_-) + (p_+^2-p_-^2)/2)/rho^2,
     *   G3 = (W_+^2 - W_-^2)/(2 rho^2),  W_pm = (eta_p/R) Phi_t^pm - eta_t (c + p_pm),
     * the coefficient deviations multiplying the psi traces are (Lemma 5.1)
     *   psi_t^+ : I(e^{-2eta}-1) + e^{-2eta} tau_+ + (W_+/rho^2)(eta_p/R)
     *   psi_p^+ : c(1/rho^2-1) + p_+/rho^2      - (W_+/rho^2)(eta_t)
     *   psi_t^- : -(e^{-2eta} tau_-             + (W_-/rho^2)(eta_p/R))
     *   psi_p^- : -(c(1/rho^2-1) + p_-/rho^2    - (W_-/rho^2)(eta_t))
     * bounded in UNTAMED l1_{1/2} (psi carries general modes) with |W_+| <= hp0(I+pt_+) + ht0(c+pp_+),
     * |W_-| <= hp0 pt_- + ht0(c+pp_-), and multiplied by the psi trace bounds split exactly as in DQ.
     * The sum enters inside the 1/D factor, like DQ and surf_tot. */
    mpfr_t dv_e2f, dv_e2f_m1, dv_rf, dv_irf2, dv_ptp, dv_ppp, dv_ptm, dv_ppm;
    mpfr_t dv_tp, dv_pp, dv_tm, dv_pm, dv_Wb, dv_a, dv_b, dev_psi;
    mpfr_t *dv_all[] = { &dv_e2f, &dv_e2f_m1, &dv_rf, &dv_irf2, &dv_ptp, &dv_ppp, &dv_ptm, &dv_ppm,
                         &dv_tp, &dv_pp, &dv_tm, &dv_pm, &dv_Wb, &dv_a, &dv_b, &dev_psi };
    for (size_t z = 0; z < sizeof(dv_all) / sizeof(dv_all[0]); z++) mpfr_init2(*dv_all[z], IV_PREC);
    mpfr_mul_ui(dv_a, wn_p_full->h0_f0, 2, MPFR_RNDU);
    mpfr_exp(dv_e2f, dv_a, MPFR_RNDU); mpfr_expm1(dv_e2f_m1, dv_a, MPFR_RNDU);
    mpfr_exp(dv_a, wn_p_full->h0_f0, MPFR_RNDU); mpfr_mul(dv_rf, W->kappa_tor.hi, dv_a, MPFR_RNDU);
    mpfr_mul(dv_rf, dv_rf, wn_p_full->cos_w, MPFR_RNDU);
    mpfr_sub(dv_a, one, dv_rf, MPFR_RNDD); iv_require(mpfr_sgn(dv_a) > 0, "repair C1: 1/rho bound");
    mpfr_ui_div(dv_irf2, 1, dv_a, MPFR_RNDU); mpfr_sqr(dv_irf2, dv_irf2, MPFR_RNDU);
    mpfr_mul(dv_a, bp_glob->C_tr0_ut, rem_p_B0, MPFR_RNDU); mpfr_add(dv_ptp, wn_p_full->phi_ut0_12, dv_a, MPFR_RNDU);
    mpfr_mul(dv_a, bp_glob->C_tr0_up, rem_p_B0, MPFR_RNDU); mpfr_add(dv_ppp, wn_p_full->phi_up0_12, dv_a, MPFR_RNDU);
    mpfr_mul(dv_a, bm_glob->C_tr0_ut, rem_m_B0, MPFR_RNDU); mpfr_add(dv_ptm, wn_m_full->phi_ut0_12, dv_a, MPFR_RNDU);
    mpfr_mul(dv_a, bm_glob->C_tr0_up, rem_m_B0, MPFR_RNDU); mpfr_add(dv_ppm, wn_m_full->phi_up0_12, dv_a, MPFR_RNDU);
    /* plus side: dv_tp (psi_t^+), dv_pp (psi_p^+) */
    mpfr_mul(dv_tp, dv_e2f_m1, W->Bth_p.hi, MPFR_RNDU); mpfr_mul(dv_a, dv_e2f, dv_ptp, MPFR_RNDU); mpfr_add(dv_tp, dv_tp, dv_a, MPFR_RNDU);
    mpfr_sub(dv_b, dv_irf2, one, MPFR_RNDU); mpfr_mul(dv_pp, dv_b, W->Bz_p.hi, MPFR_RNDU);
    mpfr_mul(dv_a, dv_irf2, dv_ppp, MPFR_RNDU); mpfr_add(dv_pp, dv_pp, dv_a, MPFR_RNDU);
    mpfr_add(dv_a, W->Bth_p.hi, dv_ptp, MPFR_RNDU); mpfr_mul(dv_Wb, wn_p_full->hp0_f0, dv_a, MPFR_RNDU);
    mpfr_add(dv_a, W->Bz_p.hi, dv_ppp, MPFR_RNDU); mpfr_mul(dv_a, dv_a, wn_p_full->ht0_f0, MPFR_RNDU); mpfr_add(dv_Wb, dv_Wb, dv_a, MPFR_RNDU);
    mpfr_mul(dv_b, dv_irf2, dv_Wb, MPFR_RNDU);
    mpfr_mul(dv_a, dv_b, wn_p_full->hp0_f0, MPFR_RNDU); mpfr_add(dv_tp, dv_tp, dv_a, MPFR_RNDU);
    mpfr_mul(dv_a, dv_b, wn_p_full->ht0_f0, MPFR_RNDU); mpfr_add(dv_pp, dv_pp, dv_a, MPFR_RNDU);
    /* minus side: dv_tm (psi_t^-), dv_pm (psi_p^-) */
    mpfr_mul(dv_tm, dv_e2f, dv_ptm, MPFR_RNDU);
    mpfr_sub(dv_b, dv_irf2, one, MPFR_RNDU); mpfr_mul(dv_pm, dv_b, W->Bz_m.hi, MPFR_RNDU);
    mpfr_mul(dv_a, dv_irf2, dv_ppm, MPFR_RNDU); mpfr_add(dv_pm, dv_pm, dv_a, MPFR_RNDU);
    mpfr_mul(dv_Wb, wn_p_full->hp0_f0, dv_ptm, MPFR_RNDU);
    mpfr_add(dv_a, W->Bz_m.hi, dv_ppm, MPFR_RNDU); mpfr_mul(dv_a, dv_a, wn_p_full->ht0_f0, MPFR_RNDU); mpfr_add(dv_Wb, dv_Wb, dv_a, MPFR_RNDU);
    mpfr_mul(dv_b, dv_irf2, dv_Wb, MPFR_RNDU);
    mpfr_mul(dv_a, dv_b, wn_p_full->hp0_f0, MPFR_RNDU); mpfr_add(dv_tm, dv_tm, dv_a, MPFR_RNDU);
    mpfr_mul(dv_a, dv_b, wn_p_full->ht0_f0, MPFR_RNDU); mpfr_add(dv_pm, dv_pm, dv_a, MPFR_RNDU);
    /* psi traces, split as in DQ: psi_out with bout traces; psi_glob and the 2nd+ Neumann tail with bglob traces */
    mpfr_add(dv_a, psi1_p_out, psi1_p_glob, MPFR_RNDU); mpfr_mul(dv_a, dv_a, tail_mult_p, MPFR_RNDU);
    mpfr_add(dv_a, dv_a, psi1_p_glob, MPFR_RNDU);
    mpfr_mul(dv_b, dv_tp, bp_glob->C_tr0_ut, MPFR_RNDU); mpfr_mul(dv_rf, dv_pp, bp_glob->C_tr0_up, MPFR_RNDU);
    mpfr_add(dv_b, dv_b, dv_rf, MPFR_RNDU); mpfr_mul(dev_psi, dv_a, dv_b, MPFR_RNDU);
    mpfr_mul(dv_b, dv_tp, bp_out->C_tr0_ut, MPFR_RNDU); mpfr_mul(dv_rf, dv_pp, bp_out->C_tr0_up, MPFR_RNDU);
    mpfr_add(dv_b, dv_b, dv_rf, MPFR_RNDU); mpfr_mul(dv_b, dv_b, psi1_p_out, MPFR_RNDU); mpfr_add(dev_psi, dev_psi, dv_b, MPFR_RNDU);
    mpfr_add(dv_a, psi1_m_out, psi1_m_glob, MPFR_RNDU); mpfr_mul(dv_a, dv_a, tail_mult_m, MPFR_RNDU);
    mpfr_add(dv_a, dv_a, psi1_m_glob, MPFR_RNDU);
    mpfr_mul(dv_b, dv_tm, bm_glob->C_tr0_ut, MPFR_RNDU); mpfr_mul(dv_rf, dv_pm, bm_glob->C_tr0_up, MPFR_RNDU);
    mpfr_add(dv_b, dv_b, dv_rf, MPFR_RNDU); mpfr_mul(dv_b, dv_a, dv_b, MPFR_RNDU); mpfr_add(dev_psi, dev_psi, dv_b, MPFR_RNDU);
    mpfr_mul(dv_b, dv_tm, bm_out->C_tr0_ut, MPFR_RNDU); mpfr_mul(dv_rf, dv_pm, bm_out->C_tr0_up, MPFR_RNDU);
    mpfr_add(dv_b, dv_b, dv_rf, MPFR_RNDU); mpfr_mul(dv_b, dv_b, psi1_m_out, MPFR_RNDU); mpfr_add(dev_psi, dev_psi, dv_b, MPFR_RNDU);

    mpfr_add(kappa_out, DQ_p, DQ_m, MPFR_RNDU);
    mpfr_add(kappa_out, kappa_out, surf_tot, MPFR_RNDU);
    mpfr_add(kappa_out, kappa_out, dev_psi, MPFR_RNDU);   /* [REPAIR C1] */
    mpfr_mul(kappa_out, kappa_out, invD, MPFR_RNDU);
    mpfr_sub(tmp, invD, one, MPFR_RNDU); mpfr_add(kappa_out, kappa_out, tmp, MPFR_RNDU);
    mpfr_mul(tmp2, invD2, Delta_N, MPFR_RNDU); mpfr_mul(tmp2, tmp2, DS_surf, MPFR_RNDU); mpfr_add(kappa_out, kappa_out, tmp2, MPFR_RNDU);
    if (print_diag) {
        mpfr_printf("         [tail diag sum] DQ_p=%.4RUf, DQ_m=%.4RUf, surf=%.4RUf, dev_psi=%.3RUe, invD-1=%.3RUe, dD=%.4RUf => tot=%.5RUf\n",
                    DQ_p, DQ_m, surf_tot, dev_psi, tmp, tmp2, kappa_out);
    }
    for (size_t z = 0; z < sizeof(dv_all) / sizeof(dv_all[0]); z++) mpfr_clear(*dv_all[z]);

    mpfr_clear(Wdiff); mpfr_clear(Wsum); mpfr_clear(DWdiff); mpfr_clear(DWsum); mpfr_clear(d_cross); mpfr_clear(Delta_N);
    mpfr_clear(u_th_sum); mpfr_clear(u_ph_sum); mpfr_clear(u_ph_tot);
    mpfr_clear(Dphi_p); mpfr_clear(Dphi_m); mpfr_clear(Dpt_p); mpfr_clear(Dpp_p); mpfr_clear(Dpt_m); mpfr_clear(Dpp_m);
    mpfr_clear(pt_p); mpfr_clear(pp_p); mpfr_clear(pt_m); mpfr_clear(pp_m); mpfr_clear(surf_tot);
    mpfr_clear(eh0); mpfr_clear(e2h0); mpfr_clear(e2h0_m1); mpfr_clear(rho0_m1); mpfr_clear(irho0); mpfr_clear(irho02);
    mpfr_clear(drho0); mpfr_clear(S_surf); mpfr_clear(invD); mpfr_clear(invD2); mpfr_clear(DS_surf);
    mpfr_clear(tr_p_out); mpfr_clear(tr_p_glob); mpfr_clear(tr_m_out); mpfr_clear(tr_m_glob);
    mpfr_clear(DQ_p); mpfr_clear(DQ_m);
    mpfr_clear(psi1_p_out); mpfr_clear(psi1_p_glob); mpfr_clear(psi1_m_out); mpfr_clear(psi1_m_glob);
    mpfr_clear(qp_1); mpfr_clear(qp_rem); mpfr_clear(qm_1); mpfr_clear(qm_rem);
    mpfr_clear(tail_mult_p); mpfr_clear(tail_mult_m); mpfr_clear(c_ea_12_p);
    mpfr_clear(kS); mpfr_clear(half_kS); mpfr_clear(muS);
    mpfr_clear(dec_half_E); mpfr_clear(dec_wall); mpfr_clear(dec_core);
    mpfr_clear(v_opp_p); mpfr_clear(v_opp_m);
    mpfr_clear(one); mpfr_clear(sqrt2); mpfr_clear(sqrtS); mpfr_clear(om_in); mpfr_clear(sqrt_om_in);
    mpfr_clear(c_hs0); mpfr_clear(c_d1); mpfr_clear(c_0); mpfr_clear(tmp); mpfr_clear(tmp2);
}

#endif /* STELLARATOR_TIERS12_IV_H */
