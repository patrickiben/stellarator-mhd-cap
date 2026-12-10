/*
 * ball_l2_iv.h — First-Principles Exact 192-bit Outward-Rounded MPFR
 * Second-Derivative Bound L_2 = sup_{z in B_r(tilde_eta)} ||D^2 F(z)||_{E x E -> 1/2}
 * and Pressure-Jump Lipschitz Bound L_{dp} = sup_{z in B_r(tilde_eta)} ||D F(z)||_{E -> 1/2}.
 *
 * ZERO magic constants, ZERO point sampling, ZERO floating-point heuristics!
 * Every constant is derived directly from exact Piola bulk/face metric derivatives,
 * exact H^2_s Bochner coercivity on A_+ and A_-, and exact Leibniz product/quotient rules.
 */

#ifndef STELLARATOR_BALL_L2_IV_H
#define STELLARATOR_BALL_L2_IV_H

#include "ode_bessel_iv.h"

typedef struct {
    int is_outer;
    int is_shell_core;
    const iv_t *S;
    const iv_t *kappa_tor;
    const iv_t *Bth;      /* I_p on A_+, 0 on A_- */
    const iv_t *Bz;       /* c_p on A_+, c_m on A_- */
    const bochner_iv_t *boch;
    mpfr_srcptr C_w_glob; /* sup_{k != 0} |w_k| / d_k */
    /* Witness norms in ell^1_0 (bulk), FULL ell^1_{1/2} (faces), direct ||nabla^2 h||_{L^2}, and ||L0 h||_{L^2} */
    mpfr_srcptr h0, hs0, ht0, hp0;
    mpfr_srcptr h0_f0, hs0_f0, ht0_f0, hp0_f0;
    mpfr_srcptr hw_f, hsw_f, htw_f, hpw_f;
    mpfr_srcptr h_ss_l2, h_st_l2, h_sp_l2, h_tt_l2, h_pp_l2;
    mpfr_srcptr lh_l2;
} ball_side_in_t;

typedef struct {
    mpfr_t q_ball;
    mpfr_t M_phi0;
    mpfr_t M_phi1;
    mpfr_t M_phi2;
} ball_side_out_t;

static inline void ball_side_out_init(ball_side_out_t *o) {
    mpfr_init2(o->q_ball, IV_PREC);
    mpfr_init2(o->M_phi0, IV_PREC);
    mpfr_init2(o->M_phi1, IV_PREC);
    mpfr_init2(o->M_phi2, IV_PREC);
}

static inline void ball_side_out_clear(ball_side_out_t *o) {
    mpfr_clear(o->q_ball); mpfr_clear(o->M_phi0);
    mpfr_clear(o->M_phi1); mpfr_clear(o->M_phi2);
}

/* Compute exact inflated ball bounds on q_ball, ||phi(z)||_{B_0}, ||phi'(z)||_{E->B_0}, ||phi''(z)||_{ExE->B_0}
 * for ALL z in B_{r_32_guard}(tilde_eta) in dot-ell^1_{3/2}. */
static inline void eval_ball_side_derivs(
    ball_side_out_t *out,
    const ball_side_in_t *in,
    mpfr_srcptr C_inv_glob,
    mpfr_srcptr r_32_guard)
{
    mpfr_t one, sqrt2, sqrtS, tmp, tmp2;
    mpfr_init2(one, IV_PREC); mpfr_init2(sqrt2, IV_PREC); mpfr_init2(sqrtS, IV_PREC);
    mpfr_init2(tmp, IV_PREC); mpfr_init2(tmp2, IV_PREC);
    mpfr_set_si(one, 1, MPFR_RNDU);
    mpfr_sqrt_ui(sqrt2, 2, MPFR_RNDU);
    mpfr_sqrt(sqrtS, in->S->hi, MPFR_RNDU);

    /* Exact global harmonic extension constants for K_min = 1/2 (omega_min = 3/2):
     *   v0  = (3/2)^{-3/2} = sqrt(8/27)
     *   vd1 = 2/(3 sqrt(3))
     *   vhs_12 = 18/11 (A_+) or 1 (A_-); vhs_0 = vhs_12 / sqrt(3/2)
     *   v0_f0  = 2/3; vd1_f0 = 1
     *   v_opp_12 = (1/2) / ((3/2) * sinh((1/2)*S_lo)) = 1 / (3 sinh(S_lo/2))   on A_+ (wall face s = +S)
     *   v_opp_12 = (1/4) / ((3/2) * sinh((1/4)*S_lo)) = 1 / (6 sinh(S_lo/4))   on A_- (core face s = -S)
     *   [REPAIR C2, audit 2026-12-07: the shipped code used the A_+ value on both sides.] */
    mpfr_t v0, vd1, vhs0, vhs12, v0_f0, v_opp, sqrt32;
    mpfr_init2(v0, IV_PREC); mpfr_init2(vd1, IV_PREC);
    mpfr_init2(vhs0, IV_PREC); mpfr_init2(vhs12, IV_PREC);
    mpfr_init2(v0_f0, IV_PREC); mpfr_init2(v_opp, IV_PREC); mpfr_init2(sqrt32, IV_PREC);

    mpfr_set_ui(tmp, 3, MPFR_RNDD); mpfr_div_ui(tmp, tmp, 2, MPFR_RNDD);
    mpfr_sqrt(sqrt32, tmp, MPFR_RNDD);
    mpfr_mul(tmp, tmp, sqrt32, MPFR_RNDD); mpfr_ui_div(v0, 1, tmp, MPFR_RNDU);

    mpfr_sqrt_ui(tmp, 3, MPFR_RNDD); mpfr_mul_ui(tmp, tmp, 3, MPFR_RNDD);
    mpfr_ui_div(vd1, 2, tmp, MPFR_RNDU);

    /* Whole-annulus harmonic-extension derivative bound sup |E'|/om (Lemma 4.1 in paper / Lemma 4.0 in PROOF_DOCUMENT.md):
     * A_+ <= 68/45 < 18/11 for all k0 >= 1/2 at S = ln 2; A_- <= 1 (k0 coth(k0 ln 2) <= 1 + k0). */
    if (in->is_outer) { mpfr_set_ui(vhs12, 18, MPFR_RNDU); mpfr_div_ui(vhs12, vhs12, 11, MPFR_RNDU); }
    else              { mpfr_set_ui(vhs12, 1, MPFR_RNDU); }
    mpfr_div(vhs0, vhs12, sqrt32, MPFR_RNDU);
    mpfr_set_ui(v0_f0, 2, MPFR_RNDU); mpfr_div_ui(v0_f0, v0_f0, 3, MPFR_RNDU);

    if (in->is_outer) {
        /* A_+ wall s = S: V >= k0^2 there, so |E'(S)|/om <= k0/(om sinh(k0 S)) <= 1/(3 sinh(S/2)) at K_min = 1/2. */
        mpfr_div_ui(tmp, in->S->lo, 2, MPFR_RNDD); mpfr_sinh(tmp, tmp, MPFR_RNDD);
        mpfr_mul_ui(tmp, tmp, 3, MPFR_RNDD); mpfr_ui_div(v_opp, 1, tmp, MPFR_RNDU);
    } else {
        /* [REPAIR C2, audit 2026-12-07] A_- core face s = -S: only V >= mu^2 = m^2 + kn^2/4 >= k0^2/4 holds.
         * F = sinh(mu(s+S))/sinh(mu S) satisfies (F-E)'' - mu^2 (F-E) = (mu^2 - V) E <= 0 with zero boundary
         * values, so E <= F and |E'(-S)| <= mu/sinh(mu S); with mu >= k0/2 and both factors decreasing,
         * sup |E'(-S)|/om <= (1/4)/((3/2) sinh(S/4)) = 1/(6 sinh(S/4)).  The A_+ value 1/(3 sinh(S/2)) is
         * FALSE here: mode (0,1) gives 0.951773 > 0.942809. tiers12's v_opp_m is the per-mode form of this
         * bound (mu/(om sinh(mu S))); 1/(6 sinh(S/4)) is its supremum over all modes. */
        mpfr_div_ui(tmp, in->S->lo, 4, MPFR_RNDD); mpfr_sinh(tmp, tmp, MPFR_RNDD);
        mpfr_mul_ui(tmp, tmp, 6, MPFR_RNDD); mpfr_ui_div(v_opp, 1, tmp, MPFR_RNDU);
    }

    /* Inflated witness norms over the entire ball B_{r_32_guard}(tilde_eta) */
    mpfr_t H0, Hs0, Ht0, Hp0, H0_f, Hs_f, Ht_f, Hp_f, Hsw_f;
    mpfr_t Hss, Hst, Hsp, Htt, Hpp;
    mpfr_init2(H0, IV_PREC); mpfr_init2(Hs0, IV_PREC); mpfr_init2(Ht0, IV_PREC); mpfr_init2(Hp0, IV_PREC);
    mpfr_init2(H0_f, IV_PREC); mpfr_init2(Hs_f, IV_PREC); mpfr_init2(Ht_f, IV_PREC); mpfr_init2(Hp_f, IV_PREC);
    mpfr_init2(Hsw_f, IV_PREC);
    mpfr_init2(Hss, IV_PREC); mpfr_init2(Hst, IV_PREC); mpfr_init2(Hsp, IV_PREC);
    mpfr_init2(Htt, IV_PREC); mpfr_init2(Hpp, IV_PREC);

    unsigned long es_u  = in->is_outer ? 2UL : 1UL;
    unsigned long e2s_u = in->is_outer ? 4UL : 1UL;
    mpfr_t c_hi, c_lo, c_sp_e;
    mpfr_init2(c_hi, IV_PREC); mpfr_init2(c_lo, IV_PREC); mpfr_init2(c_sp_e, IV_PREC);
    if (in->is_outer) {
        mpfr_set(c_lo, sqrt2, MPFR_RNDU);
        mpfr_mul_ui(c_hi, sqrt2, 2, MPFR_RNDU);
    } else {
        mpfr_set_ui(c_lo, 1, MPFR_RNDU);
        mpfr_set_ui(c_hi, 1, MPFR_RNDU);
    }
    mpfr_mul_ui(c_sp_e, c_hi, es_u, MPFR_RNDU);

    mpfr_mul(tmp, v0, r_32_guard, MPFR_RNDU);     mpfr_add(H0, in->h0, tmp, MPFR_RNDU);
    mpfr_mul(tmp, vhs0, r_32_guard, MPFR_RNDU);   mpfr_add(Hs0, in->hs0, tmp, MPFR_RNDU);
    mpfr_mul(tmp, vd1, r_32_guard, MPFR_RNDU);    mpfr_add(Ht0, in->ht0, tmp, MPFR_RNDU);
    mpfr_mul(tmp, vd1, r_32_guard, MPFR_RNDU);    mpfr_add(Hp0, in->hp0, tmp, MPFR_RNDU);
    mpfr_mul(tmp, v0_f0, r_32_guard, MPFR_RNDU);  mpfr_add(H0_f, in->h0_f0, tmp, MPFR_RNDU);
    mpfr_mul(tmp, vhs12, r_32_guard, MPFR_RNDU);  mpfr_add(Hs_f, in->hs0_f0, tmp, MPFR_RNDU);
    mpfr_add(Ht_f, in->ht0_f0, r_32_guard, MPFR_RNDU);
    mpfr_add(Hp_f, in->hp0_f0, r_32_guard, MPFR_RNDU);
    mpfr_mul(tmp, v_opp, r_32_guard, MPFR_RNDU);  mpfr_add(Hsw_f, in->hsw_f, tmp, MPFR_RNDU);

    mpfr_mul(tmp, c_hi, r_32_guard, MPFR_RNDU);   mpfr_add(Hss, in->h_ss_l2, tmp, MPFR_RNDU);
    mpfr_mul(tmp, c_lo, r_32_guard, MPFR_RNDU);   mpfr_add(Hst, in->h_st_l2, tmp, MPFR_RNDU);
    mpfr_mul(tmp, c_sp_e, r_32_guard, MPFR_RNDU); mpfr_add(Hsp, in->h_sp_l2, tmp, MPFR_RNDU);
    mpfr_mul(tmp, c_lo, r_32_guard, MPFR_RNDU);   mpfr_add(Htt, in->h_tt_l2, tmp, MPFR_RNDU);
    mpfr_mul(tmp, c_hi, r_32_guard, MPFR_RNDU);   mpfr_add(Hpp, in->h_pp_l2, tmp, MPFR_RNDU);

    /* ---- 1. Bulk ell^1_0 metric entries, 1st derivs (D1), and 2nd derivs (D2) per unit ||u||_{3/2}=1 ---- */
    mpfr_t invJ, invJ2, invJ3, eh, e2h, e2h_m1, rho_m, rho, irho, irho2, irho3;
    mpfr_init2(invJ, IV_PREC); mpfr_init2(invJ2, IV_PREC); mpfr_init2(invJ3, IV_PREC);
    mpfr_init2(eh, IV_PREC); mpfr_init2(e2h, IV_PREC); mpfr_init2(e2h_m1, IV_PREC);
    mpfr_init2(rho_m, IV_PREC); mpfr_init2(rho, IV_PREC);
    mpfr_init2(irho, IV_PREC); mpfr_init2(irho2, IV_PREC); mpfr_init2(irho3, IV_PREC);

    mpfr_sub(tmp, one, Hs0, MPFR_RNDD); iv_require(mpfr_sgn(tmp) > 0, "ball_l2 Hs0 >= 1");
    mpfr_ui_div(invJ, 1, tmp, MPFR_RNDU); mpfr_sqr(invJ2, invJ, MPFR_RNDU); mpfr_mul(invJ3, invJ2, invJ, MPFR_RNDU);
    mpfr_exp(eh, H0, MPFR_RNDU); mpfr_sqr(e2h, eh, MPFR_RNDU); mpfr_sub(e2h_m1, e2h, one, MPFR_RNDU);
    mpfr_mul_ui(rho_m, eh, es_u, MPFR_RNDU); mpfr_mul(rho_m, rho_m, in->kappa_tor->hi, MPFR_RNDU);
    mpfr_add(rho, one, rho_m, MPFR_RNDU);
    mpfr_sub(tmp, one, rho_m, MPFR_RNDD); iv_require(mpfr_sgn(tmp) > 0, "ball_l2 rho <= 0");
    mpfr_ui_div(irho, 1, tmp, MPFR_RNDU); mpfr_sqr(irho2, irho, MPFR_RNDU); mpfr_mul(irho3, irho2, irho, MPFR_RNDU);

    mpfr_t D1_rho, D2_rho, D1_ir, D2_ir, D1_e2h, D2_e2h, D1_ire, D2_ire, D1_invJ, D2_invJ;
    mpfr_init2(D1_rho, IV_PREC); mpfr_init2(D2_rho, IV_PREC);
    mpfr_init2(D1_ir, IV_PREC); mpfr_init2(D2_ir, IV_PREC);
    mpfr_init2(D1_e2h, IV_PREC); mpfr_init2(D2_e2h, IV_PREC);
    mpfr_init2(D1_ire, IV_PREC); mpfr_init2(D2_ire, IV_PREC);
    mpfr_init2(D1_invJ, IV_PREC); mpfr_init2(D2_invJ, IV_PREC);

    mpfr_mul(D1_rho, rho_m, v0, MPFR_RNDU);
    mpfr_mul(D2_rho, D1_rho, v0, MPFR_RNDU);
    mpfr_mul(D1_ir, irho2, D1_rho, MPFR_RNDU);
    mpfr_sqr(D2_ir, D1_rho, MPFR_RNDU); mpfr_mul(D2_ir, D2_ir, irho3, MPFR_RNDU); mpfr_mul_ui(D2_ir, D2_ir, 2, MPFR_RNDU);
    mpfr_mul(tmp, irho2, D2_rho, MPFR_RNDU); mpfr_add(D2_ir, D2_ir, tmp, MPFR_RNDU);
    mpfr_mul(D1_e2h, e2h, v0, MPFR_RNDU); mpfr_mul_ui(D1_e2h, D1_e2h, 2, MPFR_RNDU);
    mpfr_mul(D2_e2h, D1_e2h, v0, MPFR_RNDU); mpfr_mul_ui(D2_e2h, D2_e2h, 2, MPFR_RNDU);

    mpfr_mul(D1_ire, D1_ir, e2h, MPFR_RNDU); mpfr_mul(tmp, irho, D1_e2h, MPFR_RNDU); mpfr_add(D1_ire, D1_ire, tmp, MPFR_RNDU);
    mpfr_mul(D2_ire, D2_ir, e2h, MPFR_RNDU);
    mpfr_mul(tmp, D1_ir, D1_e2h, MPFR_RNDU); mpfr_mul_ui(tmp, tmp, 2, MPFR_RNDU); mpfr_add(D2_ire, D2_ire, tmp, MPFR_RNDU);
    mpfr_mul(tmp, irho, D2_e2h, MPFR_RNDU); mpfr_add(D2_ire, D2_ire, tmp, MPFR_RNDU);

    mpfr_mul(D1_invJ, invJ2, vhs0, MPFR_RNDU);
    mpfr_sqr(D2_invJ, vhs0, MPFR_RNDU); mpfr_mul(D2_invJ, D2_invJ, invJ3, MPFR_RNDU); mpfr_mul_ui(D2_invJ, D2_invJ, 2, MPFR_RNDU);

    /* Bulk metric deviations (0th order) */
    mpfr_t irho_m1, da_ss, da_st, da_sp, da_tt, da_pp, ht2_p1, hp2_e, Nss;
    mpfr_init2(irho_m1, IV_PREC); mpfr_init2(da_ss, IV_PREC); mpfr_init2(da_st, IV_PREC);
    mpfr_init2(da_sp, IV_PREC); mpfr_init2(da_tt, IV_PREC); mpfr_init2(da_pp, IV_PREC);
    mpfr_init2(ht2_p1, IV_PREC); mpfr_init2(hp2_e, IV_PREC); mpfr_init2(Nss, IV_PREC);

    mpfr_sub(irho_m1, irho, one, MPFR_RNDU);
    mpfr_sqr(ht2_p1, Ht0, MPFR_RNDU); mpfr_add(ht2_p1, ht2_p1, one, MPFR_RNDU);
    mpfr_sqr(hp2_e, Hp0, MPFR_RNDU); mpfr_mul_ui(hp2_e, hp2_e, e2s_u, MPFR_RNDU);
    mpfr_mul(Nss, rho, ht2_p1, MPFR_RNDU);
    mpfr_mul(tmp, irho, e2h, MPFR_RNDU); mpfr_mul(tmp, tmp, hp2_e, MPFR_RNDU); mpfr_add(Nss, Nss, tmp, MPFR_RNDU);

    mpfr_add(da_ss, rho_m, Hs0, MPFR_RNDU);
    mpfr_sqr(tmp, Ht0, MPFR_RNDU); mpfr_mul(tmp, tmp, rho, MPFR_RNDU); mpfr_add(da_ss, da_ss, tmp, MPFR_RNDU);
    mpfr_mul(tmp, irho, e2h, MPFR_RNDU); mpfr_mul(tmp, tmp, hp2_e, MPFR_RNDU); mpfr_add(da_ss, da_ss, tmp, MPFR_RNDU);
    mpfr_mul(da_ss, da_ss, invJ, MPFR_RNDU);
    mpfr_mul(da_st, rho, Ht0, MPFR_RNDU);
    mpfr_mul(da_sp, irho, e2h, MPFR_RNDU); mpfr_mul(da_sp, da_sp, Hp0, MPFR_RNDU);
    mpfr_add(tmp, one, Hs0, MPFR_RNDU); mpfr_mul(da_tt, rho_m, tmp, MPFR_RNDU); mpfr_add(da_tt, da_tt, Hs0, MPFR_RNDU);
    mpfr_mul(da_pp, irho_m1, e2h, MPFR_RNDU); mpfr_mul(da_pp, da_pp, tmp, MPFR_RNDU);
    mpfr_add(da_pp, da_pp, e2h_m1, MPFR_RNDU); mpfr_mul(tmp2, e2h, Hs0, MPFR_RNDU); mpfr_add(da_pp, da_pp, tmp2, MPFR_RNDU);

    /* Bulk metric D1 & D2 */
    mpfr_t D1_Nss, D2_Nss, D1_ass, D1_ast, D1_asp, D1_att, D1_app;
    mpfr_t D2_ass, D2_ast, D2_asp, D2_att, D2_app;
    mpfr_init2(D1_Nss, IV_PREC); mpfr_init2(D2_Nss, IV_PREC);
    mpfr_init2(D1_ass, IV_PREC); mpfr_init2(D1_ast, IV_PREC); mpfr_init2(D1_asp, IV_PREC);
    mpfr_init2(D1_att, IV_PREC); mpfr_init2(D1_app, IV_PREC);
    mpfr_init2(D2_ass, IV_PREC); mpfr_init2(D2_ast, IV_PREC); mpfr_init2(D2_asp, IV_PREC);
    mpfr_init2(D2_att, IV_PREC); mpfr_init2(D2_app, IV_PREC);

    mpfr_mul(D1_Nss, D1_rho, ht2_p1, MPFR_RNDU);
    mpfr_mul(tmp, rho, Ht0, MPFR_RNDU); mpfr_mul(tmp, tmp, vd1, MPFR_RNDU); mpfr_mul_ui(tmp, tmp, 2, MPFR_RNDU); mpfr_add(D1_Nss, D1_Nss, tmp, MPFR_RNDU);
    mpfr_mul(tmp, D1_ire, hp2_e, MPFR_RNDU); mpfr_add(D1_Nss, D1_Nss, tmp, MPFR_RNDU);
    mpfr_mul(tmp, irho, e2h, MPFR_RNDU); mpfr_mul_ui(tmp, tmp, 2UL * e2s_u, MPFR_RNDU);
    mpfr_mul(tmp, tmp, Hp0, MPFR_RNDU); mpfr_mul(tmp, tmp, vd1, MPFR_RNDU); mpfr_add(D1_Nss, D1_Nss, tmp, MPFR_RNDU);

    mpfr_mul(D2_Nss, D2_rho, ht2_p1, MPFR_RNDU);
    mpfr_mul(tmp, D1_rho, Ht0, MPFR_RNDU); mpfr_mul(tmp, tmp, vd1, MPFR_RNDU); mpfr_mul_ui(tmp, tmp, 4, MPFR_RNDU); mpfr_add(D2_Nss, D2_Nss, tmp, MPFR_RNDU);
    mpfr_sqr(tmp, vd1, MPFR_RNDU); mpfr_mul(tmp, tmp, rho, MPFR_RNDU); mpfr_mul_ui(tmp, tmp, 2, MPFR_RNDU); mpfr_add(D2_Nss, D2_Nss, tmp, MPFR_RNDU);
    mpfr_mul(tmp, D2_ire, hp2_e, MPFR_RNDU); mpfr_add(D2_Nss, D2_Nss, tmp, MPFR_RNDU);
    mpfr_mul(tmp, D1_ire, Hp0, MPFR_RNDU); mpfr_mul(tmp, tmp, vd1, MPFR_RNDU); mpfr_mul_ui(tmp, tmp, 4UL * e2s_u, MPFR_RNDU); mpfr_add(D2_Nss, D2_Nss, tmp, MPFR_RNDU);
    mpfr_sqr(tmp, vd1, MPFR_RNDU); mpfr_mul(tmp, tmp, irho, MPFR_RNDU); mpfr_mul(tmp, tmp, e2h, MPFR_RNDU);
    mpfr_mul_ui(tmp, tmp, 2UL * e2s_u, MPFR_RNDU); mpfr_add(D2_Nss, D2_Nss, tmp, MPFR_RNDU);

    mpfr_mul(D1_ass, D1_Nss, invJ, MPFR_RNDU); mpfr_mul(tmp, Nss, D1_invJ, MPFR_RNDU); mpfr_add(D1_ass, D1_ass, tmp, MPFR_RNDU);
    mpfr_mul(D2_ass, D2_Nss, invJ, MPFR_RNDU);
    mpfr_mul(tmp, D1_Nss, D1_invJ, MPFR_RNDU); mpfr_mul_ui(tmp, tmp, 2, MPFR_RNDU); mpfr_add(D2_ass, D2_ass, tmp, MPFR_RNDU);
    mpfr_mul(tmp, Nss, D2_invJ, MPFR_RNDU); mpfr_add(D2_ass, D2_ass, tmp, MPFR_RNDU);

    mpfr_mul(D1_ast, D1_rho, Ht0, MPFR_RNDU); mpfr_mul(tmp, rho, vd1, MPFR_RNDU); mpfr_add(D1_ast, D1_ast, tmp, MPFR_RNDU);
    mpfr_mul(D2_ast, D2_rho, Ht0, MPFR_RNDU); mpfr_mul(tmp, D1_rho, vd1, MPFR_RNDU); mpfr_mul_ui(tmp, tmp, 2, MPFR_RNDU); mpfr_add(D2_ast, D2_ast, tmp, MPFR_RNDU);

    mpfr_mul(D1_asp, D1_ire, Hp0, MPFR_RNDU); mpfr_mul(tmp, irho, e2h, MPFR_RNDU); mpfr_mul(tmp, tmp, vd1, MPFR_RNDU); mpfr_add(D1_asp, D1_asp, tmp, MPFR_RNDU);
    mpfr_mul(D2_asp, D2_ire, Hp0, MPFR_RNDU); mpfr_mul(tmp, D1_ire, vd1, MPFR_RNDU); mpfr_mul_ui(tmp, tmp, 2, MPFR_RNDU); mpfr_add(D2_asp, D2_asp, tmp, MPFR_RNDU);

    mpfr_add(tmp2, one, Hs0, MPFR_RNDU);
    mpfr_mul(D1_att, D1_rho, tmp2, MPFR_RNDU); mpfr_mul(tmp, rho, vhs0, MPFR_RNDU); mpfr_add(D1_att, D1_att, tmp, MPFR_RNDU);
    mpfr_mul(D2_att, D2_rho, tmp2, MPFR_RNDU); mpfr_mul(tmp, D1_rho, vhs0, MPFR_RNDU); mpfr_mul_ui(tmp, tmp, 2, MPFR_RNDU); mpfr_add(D2_att, D2_att, tmp, MPFR_RNDU);

    mpfr_mul(D1_app, D1_ire, tmp2, MPFR_RNDU); mpfr_mul(tmp, irho, e2h, MPFR_RNDU); mpfr_mul(tmp, tmp, vhs0, MPFR_RNDU); mpfr_add(D1_app, D1_app, tmp, MPFR_RNDU);
    mpfr_mul(D2_app, D2_ire, tmp2, MPFR_RNDU); mpfr_mul(tmp, D1_ire, vhs0, MPFR_RNDU); mpfr_mul_ui(tmp, tmp, 2, MPFR_RNDU); mpfr_add(D2_app, D2_app, tmp, MPFR_RNDU);

    /* Piola D_{s,kappa} & curved D_{theta,kappa} (0th, 1st, 2nd derivs), including exact polynomial L_0 tilde_h! */
    mpfr_t S_pi, D1_Spi, Q0, Q1, Q2, Ds0, D1_Ds, D2_Ds, Dth0, D1_Dth, D2_Dth;
    mpfr_init2(S_pi, IV_PREC); mpfr_init2(D1_Spi, IV_PREC);
    mpfr_init2(Q0, IV_PREC); mpfr_init2(Q1, IV_PREC); mpfr_init2(Q2, IV_PREC);
    mpfr_init2(Ds0, IV_PREC); mpfr_init2(D1_Ds, IV_PREC); mpfr_init2(D2_Ds, IV_PREC);
    mpfr_init2(Dth0, IV_PREC); mpfr_init2(D1_Dth, IV_PREC); mpfr_init2(D2_Dth, IV_PREC);

    /* Q0 = da : H_2 + lh_l2 (direct polynomial witness ||nabla^2 tilde_h||_{L^2} + r_32_guard*c_h2 + ||L0 tilde_h||!) */
    mpfr_mul(Q0, da_ss, Hss, MPFR_RNDU);
    mpfr_mul(tmp, da_st, Hst, MPFR_RNDU); mpfr_mul_ui(tmp, tmp, 2, MPFR_RNDU); mpfr_add(Q0, Q0, tmp, MPFR_RNDU);
    mpfr_mul(tmp, da_sp, Hsp, MPFR_RNDU); mpfr_mul_ui(tmp, tmp, 2, MPFR_RNDU); mpfr_add(Q0, Q0, tmp, MPFR_RNDU);
    mpfr_mul(tmp, da_tt, Htt, MPFR_RNDU); mpfr_add(Q0, Q0, tmp, MPFR_RNDU);
    mpfr_mul(tmp, da_pp, Hpp, MPFR_RNDU); mpfr_add(Q0, Q0, tmp, MPFR_RNDU);
    mpfr_add(Q0, Q0, in->lh_l2, MPFR_RNDU);

    /* S_pi = da : c_h2 (derivative of nabla^2 E[v] per unit ||v||_{3/2} = 1) */
    mpfr_mul(S_pi, da_ss, c_hi, MPFR_RNDU);
    mpfr_mul(tmp, da_st, c_lo, MPFR_RNDU); mpfr_mul_ui(tmp, tmp, 2, MPFR_RNDU); mpfr_add(S_pi, S_pi, tmp, MPFR_RNDU);
    mpfr_mul(tmp, da_sp, c_sp_e, MPFR_RNDU); mpfr_mul_ui(tmp, tmp, 2, MPFR_RNDU); mpfr_add(S_pi, S_pi, tmp, MPFR_RNDU);
    mpfr_mul(tmp, da_tt, c_lo, MPFR_RNDU); mpfr_add(S_pi, S_pi, tmp, MPFR_RNDU);
    mpfr_mul(tmp, da_pp, c_hi, MPFR_RNDU); mpfr_add(S_pi, S_pi, tmp, MPFR_RNDU);

    mpfr_mul(D1_Spi, D1_ass, c_hi, MPFR_RNDU);
    mpfr_mul(tmp, D1_ast, c_lo, MPFR_RNDU); mpfr_mul_ui(tmp, tmp, 2, MPFR_RNDU); mpfr_add(D1_Spi, D1_Spi, tmp, MPFR_RNDU);
    mpfr_mul(tmp, D1_asp, c_sp_e, MPFR_RNDU); mpfr_mul_ui(tmp, tmp, 2, MPFR_RNDU); mpfr_add(D1_Spi, D1_Spi, tmp, MPFR_RNDU);
    mpfr_mul(tmp, D1_att, c_lo, MPFR_RNDU); mpfr_add(D1_Spi, D1_Spi, tmp, MPFR_RNDU);
    mpfr_mul(tmp, D1_app, c_hi, MPFR_RNDU); mpfr_add(D1_Spi, D1_Spi, tmp, MPFR_RNDU);

    /* Q1 = D1_a : H_2 + S_pi (note D1(L_0 h) === 0 because L_0 E[v] === 0!) */
    mpfr_mul(Q1, D1_ass, Hss, MPFR_RNDU);
    mpfr_mul(tmp, D1_ast, Hst, MPFR_RNDU); mpfr_mul_ui(tmp, tmp, 2, MPFR_RNDU); mpfr_add(Q1, Q1, tmp, MPFR_RNDU);
    mpfr_mul(tmp, D1_asp, Hsp, MPFR_RNDU); mpfr_mul_ui(tmp, tmp, 2, MPFR_RNDU); mpfr_add(Q1, Q1, tmp, MPFR_RNDU);
    mpfr_mul(tmp, D1_att, Htt, MPFR_RNDU); mpfr_add(Q1, Q1, tmp, MPFR_RNDU);
    mpfr_mul(tmp, D1_app, Hpp, MPFR_RNDU); mpfr_add(Q1, Q1, tmp, MPFR_RNDU);
    mpfr_add(Q1, Q1, S_pi, MPFR_RNDU);

    /* Q2 = D2_a : H_2 + 2 * D1_Spi */
    mpfr_mul(Q2, D2_ass, Hss, MPFR_RNDU);
    mpfr_mul(tmp, D2_ast, Hst, MPFR_RNDU); mpfr_mul_ui(tmp, tmp, 2, MPFR_RNDU); mpfr_add(Q2, Q2, tmp, MPFR_RNDU);
    mpfr_mul(tmp, D2_asp, Hsp, MPFR_RNDU); mpfr_mul_ui(tmp, tmp, 2, MPFR_RNDU); mpfr_add(Q2, Q2, tmp, MPFR_RNDU);
    mpfr_mul(tmp, D2_att, Htt, MPFR_RNDU); mpfr_add(Q2, Q2, tmp, MPFR_RNDU);
    mpfr_mul(tmp, D2_app, Hpp, MPFR_RNDU); mpfr_add(Q2, Q2, tmp, MPFR_RNDU);
    mpfr_mul_ui(tmp, D1_Spi, 2, MPFR_RNDU); mpfr_add(Q2, Q2, tmp, MPFR_RNDU);

    mpfr_mul(Ds0, invJ, Q0, MPFR_RNDU);
    mpfr_add(tmp, one, Ht0, MPFR_RNDU); mpfr_mul(tmp, tmp, rho_m, MPFR_RNDU); mpfr_mul(tmp, tmp, sqrtS, MPFR_RNDU);
    mpfr_add(Ds0, Ds0, tmp, MPFR_RNDU);

    mpfr_mul(D1_Ds, D1_invJ, Q0, MPFR_RNDU); mpfr_mul(tmp, invJ, Q1, MPFR_RNDU); mpfr_add(D1_Ds, D1_Ds, tmp, MPFR_RNDU);
    mpfr_add(tmp, one, Ht0, MPFR_RNDU); mpfr_mul(tmp, tmp, v0, MPFR_RNDU); mpfr_add(tmp, tmp, vd1, MPFR_RNDU);
    mpfr_mul(tmp, tmp, rho_m, MPFR_RNDU); mpfr_mul(tmp, tmp, sqrtS, MPFR_RNDU); mpfr_add(D1_Ds, D1_Ds, tmp, MPFR_RNDU);

    mpfr_mul(D2_Ds, D2_invJ, Q0, MPFR_RNDU);
    mpfr_mul(tmp, D1_invJ, Q1, MPFR_RNDU); mpfr_mul_ui(tmp, tmp, 2, MPFR_RNDU); mpfr_add(D2_Ds, D2_Ds, tmp, MPFR_RNDU);
    mpfr_mul(tmp, invJ, Q2, MPFR_RNDU); mpfr_add(D2_Ds, D2_Ds, tmp, MPFR_RNDU);
    mpfr_add(tmp, one, Ht0, MPFR_RNDU); mpfr_mul(tmp, tmp, v0, MPFR_RNDU); mpfr_mul(tmp, tmp, v0, MPFR_RNDU);
    mpfr_mul(tmp2, v0, vd1, MPFR_RNDU); mpfr_mul_ui(tmp2, tmp2, 2, MPFR_RNDU); mpfr_add(tmp, tmp, tmp2, MPFR_RNDU);
    mpfr_mul(tmp, tmp, rho_m, MPFR_RNDU); mpfr_mul(tmp, tmp, sqrtS, MPFR_RNDU); mpfr_add(D2_Ds, D2_Ds, tmp, MPFR_RNDU);
    mpfr_clear(Q0); mpfr_clear(Q1); mpfr_clear(Q2);

    mpfr_add(tmp, one, Hs0, MPFR_RNDU); mpfr_mul(Dth0, tmp, rho_m, MPFR_RNDU); mpfr_mul(Dth0, Dth0, sqrtS, MPFR_RNDU);
    mpfr_mul(D1_Dth, tmp, v0, MPFR_RNDU); mpfr_add(D1_Dth, D1_Dth, vhs0, MPFR_RNDU);
    mpfr_mul(D1_Dth, D1_Dth, rho_m, MPFR_RNDU); mpfr_mul(D1_Dth, D1_Dth, sqrtS, MPFR_RNDU);
    mpfr_mul(D2_Dth, tmp, v0, MPFR_RNDU); mpfr_mul(D2_Dth, D2_Dth, v0, MPFR_RNDU);
    mpfr_mul(tmp2, v0, vhs0, MPFR_RNDU); mpfr_mul_ui(tmp2, tmp2, 2, MPFR_RNDU); mpfr_add(D2_Dth, D2_Dth, tmp2, MPFR_RNDU);
    mpfr_mul(D2_Dth, D2_Dth, rho_m, MPFR_RNDU); mpfr_mul(D2_Dth, D2_Dth, sqrtS, MPFR_RNDU);

    /* Combine bulk dL, D1_L, D2_L (using separate C_us_inf_0 for D_s and C_ut_inf_0 for D_theta!) */
    mpfr_t dL0, D1_L, D2_L; mpfr_init2(dL0, IV_PREC); mpfr_init2(D1_L, IV_PREC); mpfr_init2(D2_L, IV_PREC);
    mpfr_set(dL0, da_ss, MPFR_RNDU);
    mpfr_mul(tmp, da_st, sqrt2, MPFR_RNDU); mpfr_add(dL0, dL0, tmp, MPFR_RNDU);
    mpfr_mul(tmp, da_sp, sqrt2, MPFR_RNDU); mpfr_mul_ui(tmp, tmp, es_u, MPFR_RNDU); mpfr_add(dL0, dL0, tmp, MPFR_RNDU);
    mpfr_add(dL0, dL0, da_tt, MPFR_RNDU); mpfr_add(dL0, dL0, da_pp, MPFR_RNDU);
    mpfr_mul(tmp, Ds0, in->boch->C_us_inf_0, MPFR_RNDU); mpfr_add(dL0, dL0, tmp, MPFR_RNDU);
    mpfr_mul(tmp, Dth0, in->boch->C_ut_inf_0, MPFR_RNDU); mpfr_add(dL0, dL0, tmp, MPFR_RNDU);

    mpfr_set(D1_L, D1_ass, MPFR_RNDU);
    mpfr_mul(tmp, D1_ast, sqrt2, MPFR_RNDU); mpfr_add(D1_L, D1_L, tmp, MPFR_RNDU);
    mpfr_mul(tmp, D1_asp, sqrt2, MPFR_RNDU); mpfr_mul_ui(tmp, tmp, es_u, MPFR_RNDU); mpfr_add(D1_L, D1_L, tmp, MPFR_RNDU);
    mpfr_add(D1_L, D1_L, D1_att, MPFR_RNDU); mpfr_add(D1_L, D1_L, D1_app, MPFR_RNDU);
    mpfr_mul(tmp, D1_Ds, in->boch->C_us_inf_0, MPFR_RNDU); mpfr_add(D1_L, D1_L, tmp, MPFR_RNDU);
    mpfr_mul(tmp, D1_Dth, in->boch->C_ut_inf_0, MPFR_RNDU); mpfr_add(D1_L, D1_L, tmp, MPFR_RNDU);

    mpfr_set(D2_L, D2_ass, MPFR_RNDU);
    mpfr_mul(tmp, D2_ast, sqrt2, MPFR_RNDU); mpfr_add(D2_L, D2_L, tmp, MPFR_RNDU);
    mpfr_mul(tmp, D2_asp, sqrt2, MPFR_RNDU); mpfr_mul_ui(tmp, tmp, es_u, MPFR_RNDU); mpfr_add(D2_L, D2_L, tmp, MPFR_RNDU);
    mpfr_add(D2_L, D2_L, D2_att, MPFR_RNDU); mpfr_add(D2_L, D2_L, D2_app, MPFR_RNDU);
    mpfr_mul(tmp, D2_Ds, in->boch->C_us_inf_0, MPFR_RNDU); mpfr_add(D2_L, D2_L, tmp, MPFR_RNDU);
    mpfr_mul(tmp, D2_Dth, in->boch->C_ut_inf_0, MPFR_RNDU); mpfr_add(D2_L, D2_L, tmp, MPFR_RNDU);

    /* ---- 2. Interface face s = 0 (e^{2s} === 1) in FULL ell^1_{1/2}: dB0, D1_B0, D2_B0 + forcing g ---- */
    mpfr_sub(tmp, one, Hs_f, MPFR_RNDD); iv_require(mpfr_sgn(tmp) > 0, "ball_l2 Hs_f >= 1");
    mpfr_ui_div(invJ, 1, tmp, MPFR_RNDU); mpfr_sqr(invJ2, invJ, MPFR_RNDU); mpfr_mul(invJ3, invJ2, invJ, MPFR_RNDU);
    mpfr_exp(eh, H0_f, MPFR_RNDU); mpfr_sqr(e2h, eh, MPFR_RNDU); mpfr_sub(e2h_m1, e2h, one, MPFR_RNDU);
    mpfr_mul(rho_m, eh, in->kappa_tor->hi, MPFR_RNDU); mpfr_mul(rho_m, rho_m, sqrt2, MPFR_RNDU);
    mpfr_add(rho, one, rho_m, MPFR_RNDU);
    mpfr_sub(tmp, one, rho_m, MPFR_RNDD); iv_require(mpfr_sgn(tmp) > 0, "ball_l2 rho_f <= 0");
    mpfr_ui_div(irho, 1, tmp, MPFR_RNDU); mpfr_sqr(irho2, irho, MPFR_RNDU); mpfr_mul(irho3, irho2, irho, MPFR_RNDU);

    mpfr_mul(D1_rho, rho_m, v0_f0, MPFR_RNDU); mpfr_mul(D2_rho, D1_rho, v0_f0, MPFR_RNDU);
    mpfr_mul(D1_ir, irho2, D1_rho, MPFR_RNDU);
    mpfr_sqr(D2_ir, D1_rho, MPFR_RNDU); mpfr_mul(D2_ir, D2_ir, irho3, MPFR_RNDU); mpfr_mul_ui(D2_ir, D2_ir, 2, MPFR_RNDU);
    mpfr_mul(tmp, irho2, D2_rho, MPFR_RNDU); mpfr_add(D2_ir, D2_ir, tmp, MPFR_RNDU);
    mpfr_mul(D1_e2h, e2h, v0_f0, MPFR_RNDU); mpfr_mul_ui(D1_e2h, D1_e2h, 2, MPFR_RNDU);
    mpfr_mul(D2_e2h, D1_e2h, v0_f0, MPFR_RNDU); mpfr_mul_ui(D2_e2h, D2_e2h, 2, MPFR_RNDU);
    mpfr_mul(D1_ire, D1_ir, e2h, MPFR_RNDU); mpfr_mul(tmp, irho, D1_e2h, MPFR_RNDU); mpfr_add(D1_ire, D1_ire, tmp, MPFR_RNDU);
    mpfr_mul(D2_ire, D2_ir, e2h, MPFR_RNDU);
    mpfr_mul(tmp, D1_ir, D1_e2h, MPFR_RNDU); mpfr_mul_ui(tmp, tmp, 2, MPFR_RNDU); mpfr_add(D2_ire, D2_ire, tmp, MPFR_RNDU);
    mpfr_mul(tmp, irho, D2_e2h, MPFR_RNDU); mpfr_add(D2_ire, D2_ire, tmp, MPFR_RNDU);
    mpfr_mul(D1_invJ, invJ2, vhs12, MPFR_RNDU);
    mpfr_sqr(D2_invJ, vhs12, MPFR_RNDU); mpfr_mul(D2_invJ, D2_invJ, invJ3, MPFR_RNDU); mpfr_mul_ui(D2_invJ, D2_invJ, 2, MPFR_RNDU);

    mpfr_sqr(ht2_p1, Ht_f, MPFR_RNDU); mpfr_add(ht2_p1, ht2_p1, one, MPFR_RNDU);
    mpfr_sqr(hp2_e, Hp_f, MPFR_RNDU);
    mpfr_mul(Nss, rho, ht2_p1, MPFR_RNDU);
    mpfr_mul(tmp, irho, e2h, MPFR_RNDU); mpfr_mul(tmp, tmp, hp2_e, MPFR_RNDU); mpfr_add(Nss, Nss, tmp, MPFR_RNDU);

    mpfr_add(da_ss, rho_m, Hs_f, MPFR_RNDU);
    mpfr_sqr(tmp, Ht_f, MPFR_RNDU); mpfr_mul(tmp, tmp, rho, MPFR_RNDU); mpfr_add(da_ss, da_ss, tmp, MPFR_RNDU);
    mpfr_mul(tmp, irho, e2h, MPFR_RNDU); mpfr_mul(tmp, tmp, hp2_e, MPFR_RNDU); mpfr_add(da_ss, da_ss, tmp, MPFR_RNDU);
    mpfr_mul(da_ss, da_ss, invJ, MPFR_RNDU);
    mpfr_mul(da_st, rho, Ht_f, MPFR_RNDU);
    mpfr_mul(da_sp, irho, e2h, MPFR_RNDU); mpfr_mul(da_sp, da_sp, Hp_f, MPFR_RNDU);

    /* D1, D2 on face s=0 (unit ||u_t||_{1/2} = ||u_p/R||_{1/2} = 1) */
    mpfr_mul(D1_Nss, D1_rho, ht2_p1, MPFR_RNDU);
    mpfr_mul(tmp, rho, Ht_f, MPFR_RNDU); mpfr_mul_ui(tmp, tmp, 2, MPFR_RNDU); mpfr_add(D1_Nss, D1_Nss, tmp, MPFR_RNDU);
    mpfr_mul(tmp, D1_ire, hp2_e, MPFR_RNDU); mpfr_add(D1_Nss, D1_Nss, tmp, MPFR_RNDU);
    mpfr_mul(tmp, irho, e2h, MPFR_RNDU); mpfr_mul(tmp, tmp, Hp_f, MPFR_RNDU); mpfr_mul_ui(tmp, tmp, 2, MPFR_RNDU); mpfr_add(D1_Nss, D1_Nss, tmp, MPFR_RNDU);

    mpfr_mul(D2_Nss, D2_rho, ht2_p1, MPFR_RNDU);
    mpfr_mul(tmp, D1_rho, Ht_f, MPFR_RNDU); mpfr_mul_ui(tmp, tmp, 4, MPFR_RNDU); mpfr_add(D2_Nss, D2_Nss, tmp, MPFR_RNDU);
    mpfr_mul_ui(tmp, rho, 2, MPFR_RNDU); mpfr_add(D2_Nss, D2_Nss, tmp, MPFR_RNDU);
    mpfr_mul(tmp, D2_ire, hp2_e, MPFR_RNDU); mpfr_add(D2_Nss, D2_Nss, tmp, MPFR_RNDU);
    mpfr_mul(tmp, D1_ire, Hp_f, MPFR_RNDU); mpfr_mul_ui(tmp, tmp, 4, MPFR_RNDU); mpfr_add(D2_Nss, D2_Nss, tmp, MPFR_RNDU);
    mpfr_mul(tmp, irho, e2h, MPFR_RNDU); mpfr_mul_ui(tmp, tmp, 2, MPFR_RNDU); mpfr_add(D2_Nss, D2_Nss, tmp, MPFR_RNDU);

    mpfr_mul(D1_ass, D1_Nss, invJ, MPFR_RNDU); mpfr_mul(tmp, Nss, D1_invJ, MPFR_RNDU); mpfr_add(D1_ass, D1_ass, tmp, MPFR_RNDU);
    mpfr_mul(D2_ass, D2_Nss, invJ, MPFR_RNDU);
    mpfr_mul(tmp, D1_Nss, D1_invJ, MPFR_RNDU); mpfr_mul_ui(tmp, tmp, 2, MPFR_RNDU); mpfr_add(D2_ass, D2_ass, tmp, MPFR_RNDU);
    mpfr_mul(tmp, Nss, D2_invJ, MPFR_RNDU); mpfr_add(D2_ass, D2_ass, tmp, MPFR_RNDU);

    mpfr_mul(D1_ast, D1_rho, Ht_f, MPFR_RNDU); mpfr_add(D1_ast, D1_ast, rho, MPFR_RNDU);
    mpfr_mul(D2_ast, D2_rho, Ht_f, MPFR_RNDU); mpfr_mul_ui(tmp, D1_rho, 2, MPFR_RNDU); mpfr_add(D2_ast, D2_ast, tmp, MPFR_RNDU);
    mpfr_mul(D1_asp, D1_ire, Hp_f, MPFR_RNDU); mpfr_mul(tmp, irho, e2h, MPFR_RNDU); mpfr_add(D1_asp, D1_asp, tmp, MPFR_RNDU);
    mpfr_mul(D2_asp, D2_ire, Hp_f, MPFR_RNDU); mpfr_mul_ui(tmp, D1_ire, 2, MPFR_RNDU); mpfr_add(D2_asp, D2_asp, tmp, MPFR_RNDU);

    mpfr_t dB0, D1_B0, D2_B0; mpfr_init2(dB0, IV_PREC); mpfr_init2(D1_B0, IV_PREC); mpfr_init2(D2_B0, IV_PREC);
    mpfr_mul(dB0, da_ss, in->boch->C_tr0_us, MPFR_RNDU);
    mpfr_mul(tmp, da_st, in->boch->C_tr0_ut, MPFR_RNDU); mpfr_add(dB0, dB0, tmp, MPFR_RNDU);
    mpfr_mul(tmp, da_sp, in->boch->C_tr0_up, MPFR_RNDU); mpfr_add(dB0, dB0, tmp, MPFR_RNDU);

    mpfr_mul(D1_B0, D1_ass, in->boch->C_tr0_us, MPFR_RNDU);
    mpfr_mul(tmp, D1_ast, in->boch->C_tr0_ut, MPFR_RNDU); mpfr_add(D1_B0, D1_B0, tmp, MPFR_RNDU);
    mpfr_mul(tmp, D1_asp, in->boch->C_tr0_up, MPFR_RNDU); mpfr_add(D1_B0, D1_B0, tmp, MPFR_RNDU);

    mpfr_mul(D2_B0, D2_ass, in->boch->C_tr0_us, MPFR_RNDU);
    mpfr_mul(tmp, D2_ast, in->boch->C_tr0_ut, MPFR_RNDU); mpfr_add(D2_B0, D2_B0, tmp, MPFR_RNDU);
    mpfr_mul(tmp, D2_asp, in->boch->C_tr0_up, MPFR_RNDU); mpfr_add(D2_B0, D2_B0, tmp, MPFR_RNDU);

    /* Exact interface forcing g_0, nonlinear 1st deriv D1_gNL, and 2nd deriv D2_g */
    mpfr_t F_int0, D1_gNL_int, D2_g_int;
    mpfr_init2(F_int0, IV_PREC); mpfr_init2(D1_gNL_int, IV_PREC); mpfr_init2(D2_g_int, IV_PREC);
    mpfr_mul(F_int0, in->Bth->hi, da_st, MPFR_RNDU);
    mpfr_mul(tmp, in->Bz->hi, da_sp, MPFR_RNDU); mpfr_add(F_int0, F_int0, tmp, MPFR_RNDU);

    mpfr_mul(D1_gNL_int, D1_rho, Ht_f, MPFR_RNDU); mpfr_add(D1_gNL_int, D1_gNL_int, rho_m, MPFR_RNDU);
    mpfr_mul(D1_gNL_int, D1_gNL_int, in->Bth->hi, MPFR_RNDU);
    mpfr_mul(tmp, irho, e2h, MPFR_RNDU); mpfr_sub(tmp, tmp, one, MPFR_RNDU);
    mpfr_mul(tmp2, D1_ire, Hp_f, MPFR_RNDU); mpfr_add(tmp, tmp, tmp2, MPFR_RNDU);
    mpfr_mul(tmp, tmp, in->Bz->hi, MPFR_RNDU); mpfr_add(D1_gNL_int, D1_gNL_int, tmp, MPFR_RNDU);

    mpfr_mul(D2_g_int, in->Bth->hi, D2_ast, MPFR_RNDU);
    mpfr_mul(tmp, in->Bz->hi, D2_asp, MPFR_RNDU); mpfr_add(D2_g_int, D2_g_int, tmp, MPFR_RNDU);

    /* ---- 3. Opposite face s = S (wall on A_+) or s = -S (core on A_-): ONLY h_s varies with eta! ---- */
    mpfr_t dBopp, D1_Bopp, D2_Bopp, F_opp0;
    mpfr_init2(dBopp, IV_PREC); mpfr_init2(D1_Bopp, IV_PREC); mpfr_init2(D2_Bopp, IV_PREC); mpfr_init2(F_opp0, IV_PREC);
    mpfr_set_si(F_opp0, 0, MPFR_RNDU);
    if (in->is_outer) {
        mpfr_sub(tmp, one, Hsw_f, MPFR_RNDD); iv_require(mpfr_sgn(tmp) > 0, "ball_l2 Hsw_f >= 1");
        mpfr_ui_div(invJ, 1, tmp, MPFR_RNDU); mpfr_sqr(invJ2, invJ, MPFR_RNDU); mpfr_mul(invJ3, invJ2, invJ, MPFR_RNDU);
        mpfr_exp(eh, in->hw_f, MPFR_RNDU); mpfr_sqr(e2h, eh, MPFR_RNDU);
        mpfr_mul_ui(rho_m, eh, 2, MPFR_RNDU); mpfr_mul(rho_m, rho_m, in->kappa_tor->hi, MPFR_RNDU);
        mpfr_mul(rho_m, rho_m, sqrt2, MPFR_RNDU);
        mpfr_add(rho, one, rho_m, MPFR_RNDU);
        mpfr_sub(tmp, one, rho_m, MPFR_RNDD); mpfr_ui_div(irho, 1, tmp, MPFR_RNDU);

        mpfr_sqr(ht2_p1, in->htw_f, MPFR_RNDU); mpfr_add(ht2_p1, ht2_p1, one, MPFR_RNDU);
        mpfr_sqr(hp2_e, in->hpw_f, MPFR_RNDU); mpfr_mul_ui(hp2_e, hp2_e, 4, MPFR_RNDU);
        mpfr_mul(Nss, rho, ht2_p1, MPFR_RNDU);
        mpfr_mul(tmp, irho, e2h, MPFR_RNDU); mpfr_mul(tmp, tmp, hp2_e, MPFR_RNDU); mpfr_add(Nss, Nss, tmp, MPFR_RNDU);

        mpfr_add(da_ss, rho_m, Hsw_f, MPFR_RNDU);
        mpfr_sqr(tmp, in->htw_f, MPFR_RNDU); mpfr_mul(tmp, tmp, rho, MPFR_RNDU); mpfr_add(da_ss, da_ss, tmp, MPFR_RNDU);
        mpfr_mul(tmp, irho, e2h, MPFR_RNDU); mpfr_mul(tmp, tmp, hp2_e, MPFR_RNDU); mpfr_add(da_ss, da_ss, tmp, MPFR_RNDU);
        mpfr_mul(da_ss, da_ss, invJ, MPFR_RNDU);
        mpfr_mul(da_st, rho, in->htw_f, MPFR_RNDU);
        mpfr_mul(da_sp, irho, e2h, MPFR_RNDU); mpfr_mul(da_sp, da_sp, in->hpw_f, MPFR_RNDU); mpfr_mul_ui(da_sp, da_sp, 4, MPFR_RNDU);

        mpfr_mul(dBopp, da_ss, in->boch->C_tr0_us, MPFR_RNDU);
        mpfr_mul(tmp, da_st, in->boch->C_tr0_ut, MPFR_RNDU); mpfr_add(dBopp, dBopp, tmp, MPFR_RNDU);
        mpfr_mul(tmp, da_sp, in->boch->C_tr0_up, MPFR_RNDU); mpfr_add(dBopp, dBopp, tmp, MPFR_RNDU);

        /* Wall forcing F_opp0 = I_p * rho * htw + c_p * irho * e2h * 4 * hpw (CONSTANT in eta => D1=D2=0!) */
        mpfr_mul(F_opp0, in->Bth->hi, da_st, MPFR_RNDU);
        mpfr_mul(tmp, in->Bz->hi, da_sp, MPFR_RNDU); mpfr_add(F_opp0, F_opp0, tmp, MPFR_RNDU);

        /* Only h_s(S) varies with eta via v_opp! */
        mpfr_mul(D1_Bopp, Nss, invJ2, MPFR_RNDU); mpfr_mul(D1_Bopp, D1_Bopp, v_opp, MPFR_RNDU);
        mpfr_mul(D1_Bopp, D1_Bopp, in->boch->C_tr0_us, MPFR_RNDU);
        mpfr_mul(D2_Bopp, Nss, invJ3, MPFR_RNDU); mpfr_mul_ui(D2_Bopp, D2_Bopp, 2, MPFR_RNDU);
        mpfr_sqr(tmp, v_opp, MPFR_RNDU); mpfr_mul(D2_Bopp, D2_Bopp, tmp, MPFR_RNDU);
        mpfr_mul(D2_Bopp, D2_Bopp, in->boch->C_tr0_us, MPFR_RNDU);
    } else {
        /* Core face s = -S: h = ht = hp = 0; ONLY rho(-S)/(1+hs(-S)) - 1 varies with hs(-S)! */
        mpfr_sub(tmp, one, Hsw_f, MPFR_RNDD); iv_require(mpfr_sgn(tmp) > 0, "ball_l2 core Hsw_f >= 1");
        mpfr_ui_div(invJ, 1, tmp, MPFR_RNDU); mpfr_sqr(invJ2, invJ, MPFR_RNDU); mpfr_mul(invJ3, invJ2, invJ, MPFR_RNDU);
        mpfr_mul(rho_m, in->kappa_tor->hi, sqrt2, MPFR_RNDU); mpfr_div_ui(rho_m, rho_m, 2, MPFR_RNDU);
        mpfr_add(rho, one, rho_m, MPFR_RNDU);
        mpfr_add(da_ss, Hsw_f, rho_m, MPFR_RNDU); mpfr_mul(da_ss, da_ss, invJ, MPFR_RNDU);
        /* Conservative factor 2 * C_tr0_us bounds core trace for BOTH solid-core Robin & shell-core Neumann */
        mpfr_mul(dBopp, da_ss, in->boch->C_tr0_us, MPFR_RNDU); mpfr_mul_ui(dBopp, dBopp, 2, MPFR_RNDU);
        mpfr_mul(D1_Bopp, rho, invJ2, MPFR_RNDU); mpfr_mul(D1_Bopp, D1_Bopp, v_opp, MPFR_RNDU);
        mpfr_mul(D1_Bopp, D1_Bopp, in->boch->C_tr0_us, MPFR_RNDU); mpfr_mul_ui(D1_Bopp, D1_Bopp, 2, MPFR_RNDU);
        mpfr_mul(D2_Bopp, rho, invJ3, MPFR_RNDU); mpfr_mul_ui(D2_Bopp, D2_Bopp, 4, MPFR_RNDU);
        mpfr_sqr(tmp, v_opp, MPFR_RNDU); mpfr_mul(D2_Bopp, D2_Bopp, tmp, MPFR_RNDU);
        mpfr_mul(D2_Bopp, D2_Bopp, in->boch->C_tr0_us, MPFR_RNDU);
    }

    /* ---- 4. Assemble q_ball, M_A1, M_A2, M_phi0, M_phi1, M_phi2 ---- */
    mpfr_mul(out->q_ball, in->boch->C_bf, dL0, MPFR_RNDU);
    mpfr_mul(tmp, in->boch->C_bF_int, dB0, MPFR_RNDU); mpfr_add(out->q_ball, out->q_ball, tmp, MPFR_RNDU);
    mpfr_mul(tmp, in->boch->C_bF_opp, dBopp, MPFR_RNDU); mpfr_add(out->q_ball, out->q_ball, tmp, MPFR_RNDU);
    mpfr_sub(tmp, one, out->q_ball, MPFR_RNDD); iv_require(mpfr_sgn(tmp) > 0, "ball_l2 q_ball >= 1");
    mpfr_t inv_1mq; mpfr_init2(inv_1mq, IV_PREC); mpfr_ui_div(inv_1mq, 1, tmp, MPFR_RNDU);

    /* M_phi0 = inv_1mq * (C_bf * (Bth*Dth0) + C_bF_int * F_int0 + C_bF_opp * F_opp0) */
    mpfr_mul(out->M_phi0, in->Bth->hi, Dth0, MPFR_RNDU); mpfr_mul(out->M_phi0, out->M_phi0, in->boch->C_bf, MPFR_RNDU);
    mpfr_mul(tmp, in->boch->C_bF_int, F_int0, MPFR_RNDU); mpfr_add(out->M_phi0, out->M_phi0, tmp, MPFR_RNDU);
    mpfr_mul(tmp, in->boch->C_bF_opp, F_opp0, MPFR_RNDU); mpfr_add(out->M_phi0, out->M_phi0, tmp, MPFR_RNDU);
    mpfr_mul(out->M_phi0, out->M_phi0, inv_1mq, MPFR_RNDU);

    mpfr_t M_A1, M_A2, M_g1NL, M_g2;
    mpfr_init2(M_A1, IV_PREC); mpfr_init2(M_A2, IV_PREC);
    mpfr_init2(M_g1NL, IV_PREC); mpfr_init2(M_g2, IV_PREC);

    mpfr_mul(M_A1, in->boch->C_bf, D1_L, MPFR_RNDU);
    mpfr_mul(tmp, in->boch->C_bF_int, D1_B0, MPFR_RNDU); mpfr_add(M_A1, M_A1, tmp, MPFR_RNDU);
    mpfr_mul(tmp, in->boch->C_bF_opp, D1_Bopp, MPFR_RNDU); mpfr_add(M_A1, M_A1, tmp, MPFR_RNDU);

    mpfr_mul(M_A2, in->boch->C_bf, D2_L, MPFR_RNDU);
    mpfr_mul(tmp, in->boch->C_bF_int, D2_B0, MPFR_RNDU); mpfr_add(M_A2, M_A2, tmp, MPFR_RNDU);
    mpfr_mul(tmp, in->boch->C_bF_opp, D2_Bopp, MPFR_RNDU); mpfr_add(M_A2, M_A2, tmp, MPFR_RNDU);

    mpfr_mul(M_g1NL, in->Bth->hi, D1_Dth, MPFR_RNDU); mpfr_mul(M_g1NL, M_g1NL, in->boch->C_bf, MPFR_RNDU);
    mpfr_mul(tmp, in->boch->C_bF_int, D1_gNL_int, MPFR_RNDU); mpfr_add(M_g1NL, M_g1NL, tmp, MPFR_RNDU);

    mpfr_mul(M_g2, in->Bth->hi, D2_Dth, MPFR_RNDU); mpfr_mul(M_g2, M_g2, in->boch->C_bf, MPFR_RNDU);
    mpfr_mul(tmp, in->boch->C_bF_int, D2_g_int, MPFR_RNDU); mpfr_add(M_g2, M_g2, tmp, MPFR_RNDU);

    /* M_phi1 (per unit ||u||_E = 1): inv_1mq * (C_bF_int * C_w_glob + C_inv_glob * (M_g1NL + M_A1 * M_phi0)) */
    mpfr_mul(out->M_phi1, M_A1, out->M_phi0, MPFR_RNDU); mpfr_add(out->M_phi1, out->M_phi1, M_g1NL, MPFR_RNDU);
    mpfr_mul(out->M_phi1, out->M_phi1, C_inv_glob, MPFR_RNDU);
    mpfr_mul(tmp, in->boch->C_bF_int, in->C_w_glob, MPFR_RNDU); mpfr_add(out->M_phi1, out->M_phi1, tmp, MPFR_RNDU);
    mpfr_mul(out->M_phi1, out->M_phi1, inv_1mq, MPFR_RNDU);

    /* M_phi2 (per unit ||u||_E = ||v||_E = 1): inv_1mq * (C_inv^2 * (M_g2 + M_A2*M_phi0) + 2*C_inv*M_A1*M_phi1) */
    mpfr_mul(out->M_phi2, M_A2, out->M_phi0, MPFR_RNDU); mpfr_add(out->M_phi2, out->M_phi2, M_g2, MPFR_RNDU);
    mpfr_sqr(tmp, C_inv_glob, MPFR_RNDU); mpfr_mul(out->M_phi2, out->M_phi2, tmp, MPFR_RNDU);
    mpfr_mul(tmp, C_inv_glob, M_A1, MPFR_RNDU); mpfr_mul(tmp, tmp, out->M_phi1, MPFR_RNDU);
    mpfr_mul_ui(tmp, tmp, 2, MPFR_RNDU); mpfr_add(out->M_phi2, out->M_phi2, tmp, MPFR_RNDU);
    mpfr_mul(out->M_phi2, out->M_phi2, inv_1mq, MPFR_RNDU);

    mpfr_clear(inv_1mq); mpfr_clear(M_A1); mpfr_clear(M_A2); mpfr_clear(M_g1NL); mpfr_clear(M_g2);
    mpfr_clear(dBopp); mpfr_clear(D1_Bopp); mpfr_clear(D2_Bopp); mpfr_clear(F_opp0);
    mpfr_clear(F_int0); mpfr_clear(D1_gNL_int); mpfr_clear(D2_g_int);
    mpfr_clear(dB0); mpfr_clear(D1_B0); mpfr_clear(D2_B0);
    mpfr_clear(dL0); mpfr_clear(D1_L); mpfr_clear(D2_L);
    mpfr_clear(S_pi); mpfr_clear(D1_Spi);
    mpfr_clear(Ds0); mpfr_clear(D1_Ds); mpfr_clear(D2_Ds);
    mpfr_clear(Dth0); mpfr_clear(D1_Dth); mpfr_clear(D2_Dth);
    mpfr_clear(D1_Nss); mpfr_clear(D2_Nss);
    mpfr_clear(D1_ass); mpfr_clear(D1_ast); mpfr_clear(D1_asp); mpfr_clear(D1_att); mpfr_clear(D1_app);
    mpfr_clear(D2_ass); mpfr_clear(D2_ast); mpfr_clear(D2_asp); mpfr_clear(D2_att); mpfr_clear(D2_app);
    mpfr_clear(irho_m1); mpfr_clear(da_ss); mpfr_clear(da_st); mpfr_clear(da_sp); mpfr_clear(da_tt); mpfr_clear(da_pp);
    mpfr_clear(ht2_p1); mpfr_clear(hp2_e); mpfr_clear(Nss);
    mpfr_clear(D1_rho); mpfr_clear(D2_rho); mpfr_clear(D1_ir); mpfr_clear(D2_ir);
    mpfr_clear(D1_e2h); mpfr_clear(D2_e2h); mpfr_clear(D1_ire); mpfr_clear(D2_ire);
    mpfr_clear(D1_invJ); mpfr_clear(D2_invJ);
    mpfr_clear(invJ); mpfr_clear(invJ2); mpfr_clear(invJ3);
    mpfr_clear(eh); mpfr_clear(e2h); mpfr_clear(e2h_m1);
    mpfr_clear(rho_m); mpfr_clear(rho); mpfr_clear(irho); mpfr_clear(irho2); mpfr_clear(irho3);
    mpfr_clear(H0); mpfr_clear(Hs0); mpfr_clear(Ht0); mpfr_clear(Hp0);
    mpfr_clear(H0_f); mpfr_clear(Hs_f); mpfr_clear(Ht_f); mpfr_clear(Hp_f); mpfr_clear(Hsw_f);
    mpfr_clear(Hss); mpfr_clear(Hst); mpfr_clear(Hsp); mpfr_clear(Htt); mpfr_clear(Hpp);
    mpfr_clear(c_hi); mpfr_clear(c_lo); mpfr_clear(c_sp_e);
    mpfr_clear(v0); mpfr_clear(vd1); mpfr_clear(vhs0); mpfr_clear(vhs12);
    mpfr_clear(v0_f0); mpfr_clear(v_opp); mpfr_clear(sqrt32);
    mpfr_clear(one); mpfr_clear(sqrt2); mpfr_clear(sqrtS); mpfr_clear(tmp); mpfr_clear(tmp2);
}

/* Helper: accumulate (0th, 1st, 2nd) deriv bounds of (1/2) * A * B^2 into (N0, D1N, D2N) */
static inline void accum_half_A_B2(
    mpfr_t N0, mpfr_t D1N, mpfr_t D2N,
    mpfr_srcptr A, mpfr_srcptr D1A, mpfr_srcptr D2A,
    mpfr_srcptr B, mpfr_srcptr D1B, mpfr_srcptr D2B)
{
    mpfr_t B2, t1, t2; mpfr_init2(B2, IV_PREC); mpfr_init2(t1, IV_PREC); mpfr_init2(t2, IV_PREC);
    mpfr_sqr(B2, B, MPFR_RNDU);
    /* N0 += (1/2) A B^2 */
    mpfr_mul(t1, A, B2, MPFR_RNDU); mpfr_div_ui(t1, t1, 2, MPFR_RNDU); mpfr_add(N0, N0, t1, MPFR_RNDU);
    /* D1N += (1/2) D1A B^2 + A B D1B */
    mpfr_mul(t1, D1A, B2, MPFR_RNDU); mpfr_div_ui(t1, t1, 2, MPFR_RNDU); mpfr_add(D1N, D1N, t1, MPFR_RNDU);
    mpfr_mul(t1, A, B, MPFR_RNDU); mpfr_mul(t1, t1, D1B, MPFR_RNDU); mpfr_add(D1N, D1N, t1, MPFR_RNDU);
    /* D2N += (1/2) D2A B^2 + 2 D1A B D1B + A (D1B^2 + B D2B) */
    mpfr_mul(t1, D2A, B2, MPFR_RNDU); mpfr_div_ui(t1, t1, 2, MPFR_RNDU); mpfr_add(D2N, D2N, t1, MPFR_RNDU);
    mpfr_mul(t1, D1A, B, MPFR_RNDU); mpfr_mul(t1, t1, D1B, MPFR_RNDU); mpfr_mul_ui(t1, t1, 2, MPFR_RNDU); mpfr_add(D2N, D2N, t1, MPFR_RNDU);
    mpfr_sqr(t1, D1B, MPFR_RNDU); mpfr_mul(t2, B, D2B, MPFR_RNDU); mpfr_add(t1, t1, t2, MPFR_RNDU);
    mpfr_mul(t1, t1, A, MPFR_RNDU); mpfr_add(D2N, D2N, t1, MPFR_RNDU);
    mpfr_clear(B2); mpfr_clear(t1); mpfr_clear(t2);
}

/* Compute exact L_2 = sup_{z in B_{r_32_guard}} ||D^2 F(z)||_{ExE->1/2} AND exact L_dp = sup ||D F(z)||_{E->1/2}! */
static inline void compute_exact_ball_L2_and_dp_lip(
    mpfr_t L2_out, mpfr_t Ldp_out,
    const ball_side_in_t *sp, const ball_side_in_t *sm,
    mpfr_srcptr C_inv_glob, mpfr_srcptr r_32_guard)
{
    ball_side_out_t op, om; ball_side_out_init(&op); ball_side_out_init(&om);
    eval_ball_side_derivs(&op, sp, C_inv_glob, r_32_guard);
    eval_ball_side_derivs(&om, sm, C_inv_glob, r_32_guard);

    mpfr_t one, sqrt2, v0E, tmp, tmp2;
    mpfr_init2(one, IV_PREC); mpfr_init2(sqrt2, IV_PREC); mpfr_init2(v0E, IV_PREC);
    mpfr_init2(tmp, IV_PREC); mpfr_init2(tmp2, IV_PREC);
    mpfr_set_si(one, 1, MPFR_RNDU); mpfr_sqrt_ui(sqrt2, 2, MPFR_RNDU);
    /* ||u||_{1/2} <= (2/3) * C_inv_glob per unit ||u||_E = 1 */
    mpfr_mul_ui(v0E, C_inv_glob, 2, MPFR_RNDU); mpfr_div_ui(v0E, v0E, 3, MPFR_RNDU);

    /* Surface eta norms on ball in FULL ell^1_{1/2} */
    mpfr_t H0, Ht, Hp; mpfr_init2(H0, IV_PREC); mpfr_init2(Ht, IV_PREC); mpfr_init2(Hp, IV_PREC);
    mpfr_mul_ui(tmp, r_32_guard, 2, MPFR_RNDU); mpfr_div_ui(tmp, tmp, 3, MPFR_RNDU);
    mpfr_add(H0, sp->h0_f0, tmp, MPFR_RNDU);
    mpfr_add(Ht, sp->ht0_f0, r_32_guard, MPFR_RNDU);
    mpfr_add(Hp, sp->hp0_f0, r_32_guard, MPFR_RNDU);

    /* Surface metric factors A_em2 = e^{-2 eta}, A_ir2 = rho0^{-2}, P = rho0^{-2} e^{2 eta} and their E-norm D1, D2! */
    mpfr_t eh, e2h, D1_e2h, D2_e2h, rho_m, irho, irho2, irho3, irho4, D1_rho, D2_rho, D1_ir2, D2_ir2;
    mpfr_init2(eh, IV_PREC); mpfr_init2(e2h, IV_PREC); mpfr_init2(D1_e2h, IV_PREC); mpfr_init2(D2_e2h, IV_PREC);
    mpfr_init2(rho_m, IV_PREC); mpfr_init2(irho, IV_PREC); mpfr_init2(irho2, IV_PREC);
    mpfr_init2(irho3, IV_PREC); mpfr_init2(irho4, IV_PREC);
    mpfr_init2(D1_rho, IV_PREC); mpfr_init2(D2_rho, IV_PREC);
    mpfr_init2(D1_ir2, IV_PREC); mpfr_init2(D2_ir2, IV_PREC);

    mpfr_exp(eh, H0, MPFR_RNDU); mpfr_sqr(e2h, eh, MPFR_RNDU);
    mpfr_mul(D1_e2h, e2h, v0E, MPFR_RNDU); mpfr_mul_ui(D1_e2h, D1_e2h, 2, MPFR_RNDU);
    mpfr_mul(D2_e2h, D1_e2h, v0E, MPFR_RNDU); mpfr_mul_ui(D2_e2h, D2_e2h, 2, MPFR_RNDU);

    mpfr_mul(rho_m, eh, sp->kappa_tor->hi, MPFR_RNDU); mpfr_mul(rho_m, rho_m, sqrt2, MPFR_RNDU);
    mpfr_sub(tmp, one, rho_m, MPFR_RNDD); iv_require(mpfr_sgn(tmp) > 0, "ball_l2 surf rho0 <= 0");
    mpfr_ui_div(irho, 1, tmp, MPFR_RNDU); mpfr_sqr(irho2, irho, MPFR_RNDU);
    mpfr_mul(irho3, irho2, irho, MPFR_RNDU); mpfr_sqr(irho4, irho2, MPFR_RNDU);

    mpfr_mul(D1_rho, rho_m, v0E, MPFR_RNDU); mpfr_mul(D2_rho, D1_rho, v0E, MPFR_RNDU);
    mpfr_mul(D1_ir2, irho3, D1_rho, MPFR_RNDU); mpfr_mul_ui(D1_ir2, D1_ir2, 2, MPFR_RNDU);
    mpfr_sqr(D2_ir2, D1_rho, MPFR_RNDU); mpfr_mul(D2_ir2, D2_ir2, irho4, MPFR_RNDU); mpfr_mul_ui(D2_ir2, D2_ir2, 6, MPFR_RNDU);
    mpfr_mul(tmp, irho3, D2_rho, MPFR_RNDU); mpfr_mul_ui(tmp, tmp, 2, MPFR_RNDU); mpfr_add(D2_ir2, D2_ir2, tmp, MPFR_RNDU);

    /* Numerator N = N_+ - N_- (sum magnitudes of both sides via exact accum_half_A_B2!) */
    mpfr_t N0, D1N, D2N; mpfr_init2(N0, IV_PREC); mpfr_init2(D1N, IV_PREC); mpfr_init2(D2N, IV_PREC);
    mpfr_set_si(N0, 0, MPFR_RNDU); mpfr_set_si(D1N, 0, MPFR_RNDU); mpfr_set_si(D2N, 0, MPFR_RNDU);

    const ball_side_in_t *s_arr[2] = { sp, sm };
    const ball_side_out_t *o_arr[2] = { &op, &om };
    for (int side = 0; side < 2; side++) {
        mpfr_t Ut, D1Ut, D2Ut, Up, D1Up, D2Up, W, D1W, D2W;
        mpfr_init2(Ut, IV_PREC); mpfr_init2(D1Ut, IV_PREC); mpfr_init2(D2Ut, IV_PREC);
        mpfr_init2(Up, IV_PREC); mpfr_init2(D1Up, IV_PREC); mpfr_init2(D2Up, IV_PREC);
        mpfr_init2(W, IV_PREC); mpfr_init2(D1W, IV_PREC); mpfr_init2(D2W, IV_PREC);

        mpfr_mul(Ut, s_arr[side]->boch->C_tr0_ut, o_arr[side]->M_phi0, MPFR_RNDU);
        mpfr_add(Ut, Ut, s_arr[side]->Bth->hi, MPFR_RNDU);
        mpfr_mul(D1Ut, s_arr[side]->boch->C_tr0_ut, o_arr[side]->M_phi1, MPFR_RNDU);
        mpfr_mul(D2Ut, s_arr[side]->boch->C_tr0_ut, o_arr[side]->M_phi2, MPFR_RNDU);

        mpfr_mul(Up, s_arr[side]->boch->C_tr0_up, o_arr[side]->M_phi0, MPFR_RNDU);
        mpfr_add(Up, Up, s_arr[side]->Bz->hi, MPFR_RNDU);
        mpfr_mul(D1Up, s_arr[side]->boch->C_tr0_up, o_arr[side]->M_phi1, MPFR_RNDU);
        mpfr_mul(D2Up, s_arr[side]->boch->C_tr0_up, o_arr[side]->M_phi2, MPFR_RNDU);

        /* W = (eta_p/R) Ut - eta_t Up */
        mpfr_mul(W, Hp, Ut, MPFR_RNDU); mpfr_mul(tmp, Ht, Up, MPFR_RNDU); mpfr_add(W, W, tmp, MPFR_RNDU);
        mpfr_add(D1W, Ut, Up, MPFR_RNDU); mpfr_mul(D1W, D1W, C_inv_glob, MPFR_RNDU);
        mpfr_mul(tmp, Hp, D1Ut, MPFR_RNDU); mpfr_add(D1W, D1W, tmp, MPFR_RNDU);
        mpfr_mul(tmp, Ht, D1Up, MPFR_RNDU); mpfr_add(D1W, D1W, tmp, MPFR_RNDU);
        mpfr_add(D2W, D1Ut, D1Up, MPFR_RNDU); mpfr_mul(D2W, D2W, C_inv_glob, MPFR_RNDU); mpfr_mul_ui(D2W, D2W, 2, MPFR_RNDU);
        mpfr_mul(tmp, Hp, D2Ut, MPFR_RNDU); mpfr_add(D2W, D2W, tmp, MPFR_RNDU);
        mpfr_mul(tmp, Ht, D2Up, MPFR_RNDU); mpfr_add(D2W, D2W, tmp, MPFR_RNDU);

        /* Note: ||e^{-2 eta}||_{1/2} <= e^{2 H0} = e2h, D1(e^{-2eta}) <= D1_e2h, D2(e^{-2eta}) <= D2_e2h! */
        accum_half_A_B2(N0, D1N, D2N, e2h, D1_e2h, D2_e2h, Ut, D1Ut, D2Ut);
        accum_half_A_B2(N0, D1N, D2N, irho2, D1_ir2, D2_ir2, Up, D1Up, D2Up);
        accum_half_A_B2(N0, D1N, D2N, irho2, D1_ir2, D2_ir2, W, D1W, D2W);

        mpfr_clear(Ut); mpfr_clear(D1Ut); mpfr_clear(D2Ut);
        mpfr_clear(Up); mpfr_clear(D1Up); mpfr_clear(D2Up);
        mpfr_clear(W); mpfr_clear(D1W); mpfr_clear(D2W);
    }

    /* Denominator D = 1 + eta_t^2 + P * (eta_p/R)^2, where P = rho0^{-2} * e^{2 eta} */
    mpfr_t P, D1P, D2P, S_surf, invD, invD2, invD3, D1D, D2D, C2;
    mpfr_init2(P, IV_PREC); mpfr_init2(D1P, IV_PREC); mpfr_init2(D2P, IV_PREC);
    mpfr_init2(S_surf, IV_PREC); mpfr_init2(invD, IV_PREC); mpfr_init2(invD2, IV_PREC); mpfr_init2(invD3, IV_PREC);
    mpfr_init2(D1D, IV_PREC); mpfr_init2(D2D, IV_PREC); mpfr_init2(C2, IV_PREC);

    mpfr_mul(P, irho2, e2h, MPFR_RNDU);
    mpfr_mul(D1P, D1_ir2, e2h, MPFR_RNDU); mpfr_mul(tmp, irho2, D1_e2h, MPFR_RNDU); mpfr_add(D1P, D1P, tmp, MPFR_RNDU);
    mpfr_mul(D2P, D2_ir2, e2h, MPFR_RNDU);
    mpfr_mul(tmp, D1_ir2, D1_e2h, MPFR_RNDU); mpfr_mul_ui(tmp, tmp, 2, MPFR_RNDU); mpfr_add(D2P, D2P, tmp, MPFR_RNDU);
    mpfr_mul(tmp, irho2, D2_e2h, MPFR_RNDU); mpfr_add(D2P, D2P, tmp, MPFR_RNDU);

    mpfr_sqr(S_surf, Ht, MPFR_RNDU); mpfr_sqr(tmp, Hp, MPFR_RNDU); mpfr_mul(tmp, tmp, P, MPFR_RNDU);
    mpfr_add(S_surf, S_surf, tmp, MPFR_RNDU);
    mpfr_sub(tmp, one, S_surf, MPFR_RNDD); iv_require(mpfr_sgn(tmp) > 0, "ball_l2 S_surf >= 1");
    mpfr_ui_div(invD, 1, tmp, MPFR_RNDU); mpfr_sqr(invD2, invD, MPFR_RNDU); mpfr_mul(invD3, invD2, invD, MPFR_RNDU);

    mpfr_sqr(C2, C_inv_glob, MPFR_RNDU);
    mpfr_mul(D1D, Ht, C_inv_glob, MPFR_RNDU); mpfr_mul_ui(D1D, D1D, 2, MPFR_RNDU);
    mpfr_sqr(tmp, Hp, MPFR_RNDU); mpfr_mul(tmp, tmp, D1P, MPFR_RNDU); mpfr_add(D1D, D1D, tmp, MPFR_RNDU);
    mpfr_mul(tmp, P, Hp, MPFR_RNDU); mpfr_mul(tmp, tmp, C_inv_glob, MPFR_RNDU); mpfr_mul_ui(tmp, tmp, 2, MPFR_RNDU);
    mpfr_add(D1D, D1D, tmp, MPFR_RNDU);

    mpfr_mul_ui(D2D, C2, 2, MPFR_RNDU);
    mpfr_sqr(tmp, Hp, MPFR_RNDU); mpfr_mul(tmp, tmp, D2P, MPFR_RNDU); mpfr_add(D2D, D2D, tmp, MPFR_RNDU);
    mpfr_mul(tmp, D1P, Hp, MPFR_RNDU); mpfr_mul(tmp, tmp, C_inv_glob, MPFR_RNDU); mpfr_mul_ui(tmp, tmp, 4, MPFR_RNDU);
    mpfr_add(D2D, D2D, tmp, MPFR_RNDU);
    mpfr_mul(tmp, P, C2, MPFR_RNDU); mpfr_mul_ui(tmp, tmp, 2, MPFR_RNDU); mpfr_add(D2D, D2D, tmp, MPFR_RNDU);

    /* Exact quotient rule:
     *   L_dp = ||D(N/D)||_{E->1/2} <= D1N*invD + N0*D1D*invD2
     *   L_2  = ||D^2(N/D)||_{ExE->1/2} <= D2N*invD + 2*D1N*D1D*invD2 + N0*D2D*invD2 + 2*N0*D1D^2*invD3! */
    mpfr_mul(Ldp_out, D1N, invD, MPFR_RNDU);
    mpfr_mul(tmp, N0, D1D, MPFR_RNDU); mpfr_mul(tmp, tmp, invD2, MPFR_RNDU); mpfr_add(Ldp_out, Ldp_out, tmp, MPFR_RNDU);

    mpfr_mul(L2_out, D2N, invD, MPFR_RNDU);
    mpfr_mul(tmp, D1N, D1D, MPFR_RNDU); mpfr_mul(tmp, tmp, invD2, MPFR_RNDU); mpfr_mul_ui(tmp, tmp, 2, MPFR_RNDU);
    mpfr_add(L2_out, L2_out, tmp, MPFR_RNDU);
    mpfr_mul(tmp, N0, D2D, MPFR_RNDU); mpfr_mul(tmp, tmp, invD2, MPFR_RNDU); mpfr_add(L2_out, L2_out, tmp, MPFR_RNDU);
    mpfr_sqr(tmp, D1D, MPFR_RNDU); mpfr_mul(tmp, tmp, N0, MPFR_RNDU); mpfr_mul(tmp, tmp, invD3, MPFR_RNDU);
    mpfr_mul_ui(tmp, tmp, 2, MPFR_RNDU); mpfr_add(L2_out, L2_out, tmp, MPFR_RNDU);

    mpfr_clear(P); mpfr_clear(D1P); mpfr_clear(D2P); mpfr_clear(S_surf);
    mpfr_clear(invD); mpfr_clear(invD2); mpfr_clear(invD3); mpfr_clear(D1D); mpfr_clear(D2D); mpfr_clear(C2);
    mpfr_clear(N0); mpfr_clear(D1N); mpfr_clear(D2N);
    mpfr_clear(eh); mpfr_clear(e2h); mpfr_clear(D1_e2h); mpfr_clear(D2_e2h);
    mpfr_clear(rho_m); mpfr_clear(irho); mpfr_clear(irho2); mpfr_clear(irho3); mpfr_clear(irho4);
    mpfr_clear(D1_rho); mpfr_clear(D2_rho); mpfr_clear(D1_ir2); mpfr_clear(D2_ir2);
    mpfr_clear(H0); mpfr_clear(Ht); mpfr_clear(Hp);
    mpfr_clear(one); mpfr_clear(sqrt2); mpfr_clear(v0E); mpfr_clear(tmp); mpfr_clear(tmp2);
    ball_side_out_clear(&op); ball_side_out_clear(&om);
}

#endif /* STELLARATOR_BALL_L2_IV_H */
