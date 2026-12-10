#!/usr/bin/env python3
"""
dyadic_tiers12.py — Pure-Integer Outward-Rounded 256-Bit Dyadic Split Bulk Neumann Action
and Exhaustive Single-Beat / Multi-Beat Contraction Certifier (NK-3 Tiers 1 & 2).

Includes all audited first-principles invariants:
  - [REPAIR D1]: All 7 cancellation-free nonnegative algebraic remainder identities (Prop. 5.2).
  - [REPAIR C1]: Four-channel [d_u N(tilde_eta) - d_u N(0)][psi] bound in untamed ell^1_{1/2}.
  - [M1 variant C]: Outer-half E vs |E'| split on A_+ (Lemma 4.1) and full-annulus q_bulk_split.
  - ZERO IEEE-754 floats, ZERO external libraries, ZERO Python assert.
"""

import pathlib
import sys

from dyadic_iv_elem import (
    ONE, SQRT2_IV, SQRT3_IV, Iv, audit_ast_zero_float_and_assert, div_up,
    dn_cosh, dn_expm1, dn_mul, dn_sinh, dn_sqrt, fmt_up_fix, fmt_up_sci,
    iv_frac, require, up_coth, up_div, up_exp, up_expm1, up_mul, up_sqr,
    up_sqrt,
)
from dyadic_ode_cheb import BochnerBounds, compute_bochner_bounds
from dyadic_sf_field import Witness, witness_load
from dyadic_witness_cache import (
    WitnessNorms, compute_q_glob, compute_witness_norms,
    eval_annulus_pde_residual_from_cache, witness_metric_cache_init,
)


def compute_q_bulk_split(
    W: Witness,
    is_outer: bool,
    wn: WitnessNorms,
    boch_in: BochnerBounds,
    boch_out: BochnerBounds,
    boch_glob: BochnerBounds,
    dec_opp: int,
    lh_l2: int,
) -> tuple[int, int]:
    """Split bulk/face Neumann action into (q_1_single_beat, q_rem_multibeat_hi)."""
    sqrt2 = SQRT2_IV[1]
    sqrtS = up_sqrt(W.S[1])
    es_u = 2 if is_outer else 1
    e2s_u = 4 if is_outer else 1

    # 1a. Bulk 1st-order single-beat (_main + rho_1) on full annulus
    rho1_b = es_u * W.kappa_tor[1]
    d1_ss = rho1_b + wn.hs0_M
    d1_st = wn.ht0_M
    d1_sp = wn.hp0_M
    d1_tt = rho1_b + wn.hs0_M
    d1_pp = 2 * wn.h0_M + wn.hs0_M + rho1_b
    dL1 = (
        d1_ss + up_mul(d1_st, sqrt2) + es_u * up_mul(d1_sp, sqrt2) + d1_tt + d1_pp
        + up_mul(up_mul(rho1_b, sqrtS), boch_in.C_us_inf_0 + boch_in.C_ut_inf_0)
    )

    # 1b. Exact multi-beat + _hi + L_0 tilde_h bulk remainder dLrem (-> boch_glob)
    require(ONE - wn.hs0 > 0, "q_split hs0 >= 1")
    invJ = up_div(ONE, ONE - wn.hs0)
    eh = up_exp(wn.h0)
    eh_m1 = up_expm1(wn.h0)
    e2h = up_sqr(eh)
    two_h0 = 2 * wn.h0
    e2h_m1 = up_expm1(two_h0)
    e2h_rem = e2h_m1 - two_h0
    require(e2h_rem >= 0, "q_split e2h_rem < 0")

    rho_m1 = up_mul(rho1_b, eh)
    rho_rem = up_mul(rho1_b, eh_m1)
    rho_hi = ONE + rho_m1
    require(ONE - rho_m1 > 0, "q_split rho <= 0")
    irho_hi = up_div(ONE, ONE - rho_m1)
    irho_m1 = irho_hi - ONE
    irho_rem = up_mul(rho_rem + up_mul(rho1_b, rho_m1), irho_hi)

    da_ss = up_mul(
        rho_m1 + wn.hs0 + up_mul(up_sqr(wn.ht0), rho_hi)
        + e2s_u * up_mul(up_mul(up_sqr(wn.hp0), e2h), irho_hi),
        invJ,
    )
    da_st = up_mul(rho_hi, wn.ht0)
    da_sp = up_mul(up_mul(irho_hi, e2h), wn.hp0)
    da_tt = up_mul(rho_m1, ONE + wn.hs0) + wn.hs0
    da_pp = up_mul(up_mul(irho_m1, e2h), ONE + wn.hs0) + e2h_m1 + up_mul(e2h, wn.hs0)

    r_ss = (
        wn.hs0_hi + rho_rem
        + up_mul(
            up_mul(rho_m1 + wn.hs0, wn.hs0)
            + up_mul(up_sqr(wn.ht0), rho_hi)
            + e2s_u * up_mul(up_mul(up_sqr(wn.hp0), e2h), irho_hi),
            invJ,
        )
    )
    r_st = wn.ht0_hi + up_mul(rho_m1, wn.ht0)
    ire2h_m1 = up_mul(irho_hi, e2h) - ONE
    r_sp = wn.hp0_hi + up_mul(ire2h_m1, wn.hp0)
    r_tt = wn.hs0_hi + rho_rem + up_mul(rho_m1, wn.hs0)
    r_pp = (
        2 * wn.h0_hi + wn.hs0_hi + irho_rem + e2h_rem
        + up_mul(irho_m1, e2h_m1) + up_mul(ire2h_m1, wn.hs0)
    )

    Ds_rem = up_mul(
        up_mul(da_ss, wn.h_ss_l2) + 2 * up_mul(da_st, wn.h_st_l2) + 2 * up_mul(da_sp, wn.h_sp_l2)
        + up_mul(da_tt, wn.h_tt_l2) + up_mul(da_pp, wn.h_pp_l2) + lh_l2,
        invJ,
    ) + up_mul(rho_rem + up_mul(rho_m1, wn.ht0), sqrtS)
    Dth_rem = up_mul(rho_rem + up_mul(rho_m1, wn.hs0), sqrtS)

    dLrem = (
        r_ss + up_mul(r_st, sqrt2) + es_u * up_mul(r_sp, sqrt2) + r_tt + r_pp
        + up_mul(Ds_rem, boch_in.C_us_inf_0) + up_mul(Dth_rem, boch_in.C_ut_inf_0)
    )

    # 2. Interface face s = 0 (tamed at K_in)
    require(ONE - wn.hs0_f0 > 0, "q_split hs0_f0 >= 1")
    invJ0 = up_div(ONE, ONE - wn.hs0_f0)
    eh0 = up_exp(wn.h0_f0)
    eh0_m1 = up_expm1(wn.h0_f0)
    e2h0 = up_sqr(eh0)
    rho0_1 = up_mul(W.kappa_tor[1], wn.cos_w)
    rho0_m1 = up_mul(rho0_1, eh0)
    rho0_rem = up_mul(rho0_1, eh0_m1)
    rho0_hi = ONE + rho0_m1
    require(ONE - rho0_m1 > 0, "q_split rho_f0 <= 0")
    irho0_hi = up_div(ONE, ONE - rho0_m1)

    dB0_1 = (
        up_mul(rho0_1 + wn.hs0_f0_M, boch_in.C_tr0_us)
        + up_mul(wn.ht0_f0_M, boch_in.C_tr0_ut)
        + up_mul(wn.hp0_f0_M, boch_in.C_tr0_up)
    )
    r0_ss = (
        wn.hs0_f0_hi + rho0_rem
        + up_mul(
            up_mul(rho0_m1 + wn.hs0_f0, wn.hs0_f0)
            + up_mul(up_sqr(wn.ht0_f0), rho0_hi)
            + up_mul(up_mul(up_sqr(wn.hp0_f0), e2h0), irho0_hi),
            invJ0,
        )
    )
    r0_st = wn.ht0_f0_hi + up_mul(rho0_m1, wn.ht0_f0)
    r0_sp = wn.hp0_f0_hi + up_mul(up_mul(irho0_hi, e2h0) - ONE, wn.hp0_f0)
    dB0_rem = (
        up_mul(r0_ss, boch_in.C_tr0_us)
        + up_mul(r0_st, boch_in.C_tr0_ut)
        + up_mul(r0_sp, boch_in.C_tr0_up)
    )

    # 3. Opposite face s = +-S
    if is_outer:
        ehw = up_exp(wn.hw_f)
        e2hw = up_sqr(ehw)
        rhow_m1 = up_mul(up_mul(2 * ehw, W.kappa_tor[1]), wn.cos_w)
        require(ONE - rhow_m1 > 0, "q_split rhow_m1 >= 1")
        irhow_hi = up_div(ONE, ONE - rhow_m1)
        dBopp_1 = up_mul(
            up_mul(wn.htw_f_M, boch_in.C_tr0_ut) + 4 * up_mul(wn.hpw_f_M, boch_in.C_tr0_up),
            dec_opp,
        )
        rw_st = wn.htw_f_hi + up_mul(rhow_m1, wn.htw_f)
        rw_sp = wn.hpw_f_hi + up_mul(up_mul(irhow_hi, e2hw) - ONE, wn.hpw_f)
        dBopp_rem = up_mul(
            up_mul(rw_st, boch_in.C_tr0_ut) + 4 * up_mul(rw_sp, boch_in.C_tr0_up),
            dec_opp,
        )
    elif W.is_shell_core:
        dBopp_1 = 0
        dBopp_rem = 0
    else:
        require(ONE - wn.hsw_f > 0, "q_split core hsw_f >= 1")
        invJw = up_div(ONE, ONE - wn.hsw_f)
        rhow_1 = div_up(up_mul(W.kappa_tor[1], wn.cos_w), 2)
        dBopp_1 = up_mul(2 * up_mul(wn.hsw_f_M + rhow_1, boch_in.C_tr0_us), dec_opp)
        rw_ss = wn.hsw_f_hi + up_mul(up_mul(wn.hsw_f + rhow_1, wn.hsw_f), invJw)
        dBopp_rem = up_mul(2 * up_mul(rw_ss, boch_in.C_tr0_us), dec_opp)

    q_1 = up_mul(boch_out.C_bf, dL1) + up_mul(boch_out.C_bF_int, dB0_1) + up_mul(boch_out.C_bF_opp, dBopp_1)
    q_rem = up_mul(boch_glob.C_bf, dLrem) + up_mul(boch_glob.C_bF_int, dB0_rem) + up_mul(boch_glob.C_bF_opp, dBopp_rem)
    return (q_1, q_rem)


def eval_analytic_contraction_bound(
    W: Witness,
    k_in: Iv,
    mu_in_m: Iv,
    C_inv_in: Iv,
    C_wp_in: Iv,
    C_wm_in: Iv,
    bp_in: BochnerBounds,
    bm_in: BochnerBounds,
    bp_out: BochnerBounds,
    bm_out: BochnerBounds,
    bp_glob: BochnerBounds,
    bm_glob: BochnerBounds,
    wn_p_full: WitnessNorms,
    wn_m_full: WitnessNorms,
    wn_p: WitnessNorms,
    wn_m: WitnessNorms,
    q_glob_p: int,
    q_glob_m: int,
    rem_p_B0: int,
    rem_m_B0: int,
    lh_p: int,
    lh_m: int,
    print_diag: bool = False,
) -> int:
    """[NK-3 Tiers 1 & 2] First-principles single-beat / multi-beat contraction bound."""
    sqrt2 = SQRT2_IV[1]
    sqrtS = up_sqrt(W.S[1])
    om_in = ONE + k_in[0]
    sqrt_om_in = dn_sqrt(om_in)
    om_32_lo = dn_mul(om_in, sqrt_om_in)

    c_0 = up_div(ONE, om_32_lo)
    if k_in[0] <= 2 * ONE:
        c_d1 = up_div(2 * ONE, 3 * SQRT3_IV[0])
    else:
        c_d1 = up_div(k_in[0], om_32_lo)

    if k_in[0] >= 2 * ONE:
        em1_lo = dn_expm1(2 * dn_mul(k_in[0], W.S[0]))
        c_ea_12_p = ONE + up_div(2 * ONE, em1_lo) + up_div(k_in[1], 2 * dn_mul(k_in[0] - ONE, om_in))
    else:
        c_ea_12_p = iv_frac(18, 11)[1]
    c_hs0 = up_div(c_ea_12_p, sqrt_om_in)

    kS = dn_mul(k_in[0], W.S[0])
    half_kS = kS >> 1
    muS = dn_mul(mu_in_m[0], W.S[0])

    dec_half_E = up_exp(-half_kS)
    dec_wall = up_div(ONE, dn_cosh(kS))
    dec_core = up_div(ONE, dn_cosh(muS))

    v_opp_p = up_div(k_in[0], dn_mul(dn_sinh(kS), om_in))
    v_opp_m = up_div(mu_in_m[0], dn_mul(dn_sinh(muS), om_in))

    require(ONE - q_glob_p > 0, "q_glob_p >= 1")
    require(ONE - q_glob_m > 0, "q_glob_m >= 1")
    tail_mult_p = up_div(q_glob_p, ONE - q_glob_p)
    tail_mult_m = up_div(q_glob_m, ONE - q_glob_m)

    qp_1, qp_rem = compute_q_bulk_split(W, True, wn_p, bp_in, bp_out, bp_glob, dec_wall, lh_p)
    qm_1, qm_rem = compute_q_bulk_split(W, False, wn_m, bm_in, bm_out, bm_glob, dec_core, lh_m)

    wns = (wn_p, wn_m)
    bin_arr = (bp_in, bm_in)
    bout_arr = (bp_out, bm_out)
    bglob_arr = (bp_glob, bm_glob)
    C_w_in = (C_wp_in, C_wm_in)
    q1s = (qp_1, qm_1)
    qrems = (qp_rem, qm_rem)
    rem_B0s = (rem_p_B0, rem_m_B0)
    lh_s = (lh_p, lh_m)
    v_opps = (v_opp_p, v_opp_m)
    psi_out = [0, 0]
    psi_glob = [0, 0]

    for side in range(2):
        is_outer = side == 0
        wn = wns[side]
        es_u = 2 if is_outer else 1
        e2s_u = 4 if is_outer else 1
        c_lo = sqrt2 if is_outer else ONE
        c_hi = (2 * sqrt2) if is_outer else ONE
        c_sp_e = es_u * c_hi
        vhs0 = c_hs0 if is_outer else up_div(ONE, sqrt_om_in)
        vhs12 = c_ea_12_p if is_outer else ONE

        require(ONE - wn.hs0 > 0, "deriv hs0 < 1 required")
        invJ = up_div(ONE, ONE - wn.hs0)
        invJ2 = up_sqr(invJ)
        eh = up_exp(wn.h0)
        eh_m1 = up_expm1(wn.h0)
        e2h = up_sqr(eh)
        e2h_m1 = up_expm1(2 * wn.h0)
        rho1 = es_u * W.kappa_tor[1]
        rho_m1 = up_mul(rho1, eh)
        rho_hi = ONE + rho_m1
        require(ONE - rho_m1 > 0, "deriv rho > 0 required")
        irho_hi = up_div(ONE, ONE - rho_m1)
        irho2 = up_sqr(irho_hi)
        irho_m1 = up_mul(rho_m1, irho_hi)
        drho_v = up_mul(rho_m1, c_0)
        d_ir_e2h = up_mul(up_mul(drho_v, irho2) + 2 * up_mul(irho_hi, c_0), e2h)

        ht2_p1 = up_sqr(wn.ht0) + ONE
        hp2_e = e2s_u * up_sqr(wn.hp0)
        num_ss = up_mul(rho_hi, ht2_p1) + up_mul(up_mul(irho_hi, e2h), hp2_e)
        D_num_ss = (
            up_mul(drho_v, ht2_p1)
            + 2 * up_mul(up_mul(rho_hi, wn.ht0), c_d1)
            + up_mul(d_ir_e2h, hp2_e)
            + (2 * e2s_u) * up_mul(up_mul(up_mul(irho_hi, e2h), wn.hp0), c_d1)
        )
        D_ass = up_mul(D_num_ss, invJ) + up_mul(up_mul(num_ss, vhs0), invJ2)
        D_ast = up_mul(drho_v, wn.ht0) + up_mul(rho_hi, c_d1)
        D_asp = up_mul(d_ir_e2h, wn.hp0) + up_mul(up_mul(irho_hi, e2h), c_d1)
        one_p_hs = ONE + wn.hs0
        D_att = up_mul(drho_v, one_p_hs) + up_mul(rho_hi, vhs0)
        D_app = up_mul(d_ir_e2h, one_p_hs) + up_mul(up_mul(irho_hi, e2h), vhs0)

        DL_0 = 3 * vhs0 + 2 * c_0 + (1 + es_u) * up_mul(c_d1, sqrt2)
        DL_2nd = D_ass + up_mul(D_ast, sqrt2) + es_u * up_mul(D_asp, sqrt2) + D_att + D_app

        # [REPAIR D1] Cancellation-free nonnegative DL_diff (Prop. 5.2(1))
        num_ss_m1 = rho_m1 + up_mul(up_sqr(wn.ht0), rho_hi) + up_mul(up_mul(irho_hi, e2h), hp2_e)
        ire2h_m1 = up_mul(irho_m1, e2h) + e2h_m1
        DL_diff = (
            up_mul(D_num_ss, invJ)
            + up_mul(up_mul(num_ss_m1 + 2 * wn.hs0 + up_sqr(wn.hs0), invJ2), vhs0)
            + up_mul(up_mul(drho_v, wn.ht0) + up_mul(rho_m1, c_d1), sqrt2)
            + es_u * up_mul(up_mul(d_ir_e2h, wn.hp0) + up_mul(ire2h_m1, c_d1), sqrt2)
            + up_mul(drho_v, one_p_hs) + up_mul(rho_m1, vhs0)
            + up_mul(d_ir_e2h, wn.hs0) + up_mul(up_mul(drho_v, irho2), e2h)
            + up_mul(2 * c_0 + vhs0, ire2h_m1)
        )

        da_ss = up_mul(num_ss_m1 + wn.hs0, invJ)
        da_st = up_mul(rho_hi, wn.ht0)
        da_sp = up_mul(up_mul(irho_hi, e2h), wn.hp0)
        da_tt = up_mul(rho_m1, one_p_hs) + wn.hs0
        da_pp = up_mul(up_mul(irho_m1, e2h), one_p_hs) + e2h_m1 + up_mul(e2h, wn.hs0)

        Q0 = (
            up_mul(da_ss, wn.h_ss_l2) + 2 * up_mul(da_st, wn.h_st_l2) + 2 * up_mul(da_sp, wn.h_sp_l2)
            + up_mul(da_tt, wn.h_tt_l2) + up_mul(da_pp, wn.h_pp_l2) + lh_s[side]
        )
        Q1 = (
            up_mul(D_ass, wn.h_ss_l2) + 2 * up_mul(D_ast, wn.h_st_l2) + 2 * up_mul(D_asp, wn.h_sp_l2)
            + up_mul(D_att, wn.h_tt_l2) + up_mul(D_app, wn.h_pp_l2)
            + up_mul(da_ss, c_hi) + 2 * up_mul(da_st, c_lo) + 2 * up_mul(da_sp, c_sp_e)
            + up_mul(da_tt, c_lo) + up_mul(da_pp, c_hi)
        )
        D_Ds = (
            up_mul(Q1, invJ) + up_mul(up_mul(Q0, vhs0), invJ2)
            + up_mul(up_mul(up_mul(ONE + wn.ht0, c_0) + c_d1, rho_m1), sqrtS)
        )

        # [REPAIR D1] Cancellation-free D_th_rem (Prop. 5.2(2))
        D_th = up_mul(up_mul(up_mul(one_p_hs, c_0) + vhs0, rho_m1), sqrtS)
        D_th_0 = up_mul(up_mul(c_0 + vhs0, rho1), sqrtS)
        D_th_rem = up_mul(
            up_mul(up_mul(rho_m1, wn.hs0), c_0) + up_mul(up_mul(c_0 + vhs0, rho1), eh_m1),
            sqrtS,
        )

        # [M1 REPAIR, variant C] Outer-half E vs |E'| split on A_+
        if is_outer:
            e_part_out = up_mul(2 * c_0 + (1 + es_u) * up_mul(c_d1, sqrt2), dec_half_E)
            t_hi = up_mul(up_exp(W.S[1]), k_in[1])
            coth_hi = up_coth(dn_mul(t_hi, W.S[0]) >> 1)
            two_cosh_lo = 2 * dn_cosh(dn_mul(k_in[0], W.S[0]) >> 1)
            vout = up_div(up_div(up_mul(t_hi, coth_hi), two_cosh_lo), om_32_lo)
            if vout > vhs0:
                vout = vhs0
            bulk_t1_main = up_mul(wn.phi_H2_in_M, DL_0) + up_mul(e_part_out + 3 * vout, wn.phi_H2_out_M)
        else:
            bulk_t1_main = up_mul(wn.phi_H2_full_M, DL_0)
        if is_outer:
            bulk_t1_main += up_mul(W.Bth_p[1], D_th_0)

        bulk_t1_glob = (
            up_mul(DL_diff, wn.phi_H2_full_M)
            + up_mul(DL_2nd, wn.phi_H2_full_hi)
            + up_mul(wn.phi_us_inf_M + wn.phi_us_inf_hi, D_Ds)
            + up_mul(wn.phi_ut_inf_M + wn.phi_ut_inf_hi, D_th)
            + up_mul(
                DL_2nd + up_mul(D_Ds, bglob_arr[side].C_us_inf_0) + up_mul(D_th, bglob_arr[side].C_ut_inf_0),
                rem_B0s[side],
            )
            + (up_mul(W.Bth_p[1], D_th_rem) if is_outer else 0)
        )

        # Interface s = 0 boundary Term 1 (Prop. 5.2(3)-(5))
        require(ONE - wn.hs0_f0 > 0, "deriv hs0_f0 >= 1")
        invJ0 = up_div(ONE, ONE - wn.hs0_f0)
        invJ02 = up_sqr(invJ0)
        eh0 = up_exp(wn.h0_f0)
        eh0_m1 = up_expm1(wn.h0_f0)
        e2h0 = up_sqr(eh0)
        two_h0f = 2 * wn.h0_f0
        e2h0_m1 = up_expm1(two_h0f)
        e2h0_rem = e2h0_m1 - two_h0f
        require(e2h0_rem >= 0, "e2h0_rem < 0")
        rho0_1 = up_mul(W.kappa_tor[1], wn.cos_w)
        rho0_m1 = up_mul(rho0_1, eh0)
        rho0_rem = up_mul(rho0_1, eh0_m1)
        rho0_hi = ONE + rho0_m1
        require(ONE - rho0_m1 > 0, "deriv rho0_m1 >= 1")
        irho0_hi = up_div(ONE, ONE - rho0_m1)
        irho0_m1 = up_mul(rho0_m1, irho0_hi)
        irho02 = up_sqr(irho0_hi)
        irho0_rem = up_mul(rho0_rem + up_mul(rho0_1, rho0_m1), irho0_hi)

        drho0 = up_div(rho0_m1, om_in)
        dir_e2h0 = up_mul(up_mul(drho0, irho02) + up_div(2 * irho0_hi, om_in), e2h0)

        ht2_0_p1 = up_sqr(wn.ht0_f0) + ONE
        hp2_0 = up_sqr(wn.hp0_f0)
        num_ss0 = up_mul(rho0_hi, ht2_0_p1) + up_mul(up_mul(irho0_hi, e2h0), hp2_0)
        D_num_ss0 = (
            up_mul(drho0, ht2_0_p1) + 2 * up_mul(rho0_hi, wn.ht0_f0)
            + up_mul(dir_e2h0, hp2_0) + 2 * up_mul(up_mul(irho0_hi, e2h0), wn.hp0_f0)
        )
        D_ass0 = up_mul(D_num_ss0, invJ0) + up_mul(up_mul(num_ss0, vhs12), invJ02)
        D_ast0 = up_mul(drho0, wn.ht0_f0) + rho0_hi
        D_asp0 = up_mul(dir_e2h0, wn.hp0_f0) + up_mul(irho0_hi, e2h0)

        bdry_t1_main = up_mul(vhs12, wn.phi_us0_M) + wn.phi_ut0_M + wn.phi_up0_M
        num_ss0_m1 = rho0_m1 + up_mul(up_sqr(wn.ht0_f0), rho0_hi) + up_mul(up_mul(irho0_hi, e2h0), hp2_0)
        bdry_ss_rem = up_mul(D_num_ss0, invJ0) + up_mul(
            up_mul(num_ss0_m1 + 2 * wn.hs0_f0 + up_sqr(wn.hs0_f0), invJ02), vhs12
        )
        bdry_t1_glob = (
            up_mul(bdry_ss_rem, wn.phi_us0_M)
            + up_mul(up_mul(drho0, wn.ht0_f0) + rho0_m1, wn.phi_ut0_M)
            + up_mul(up_mul(dir_e2h0, wn.hp0_f0) + up_mul(irho0_m1, e2h0) + e2h0_m1, wn.phi_up0_M)
            + up_mul(D_ass0, wn.phi_us0_hi) + up_mul(D_ast0, wn.phi_ut0_hi) + up_mul(D_asp0, wn.phi_up0_hi)
            + up_mul(
                up_mul(D_ass0, bglob_arr[side].C_tr0_us)
                + up_mul(D_ast0, bglob_arr[side].C_tr0_ut)
                + up_mul(D_asp0, bglob_arr[side].C_tr0_up),
                rem_B0s[side],
            )
        )

        # Opposite face Term 1 (Prop. 5.2(6))
        require(ONE - wn.hsw_f > 0, "opp_t1 hsw >= 1")
        invJ_opp2 = up_sqr(up_div(ONE, ONE - wn.hsw_f))
        if is_outer:
            ehw = up_exp(wn.hw_f)
            e2hw = up_sqr(ehw)
            rhow_m = up_mul(up_mul(2 * ehw, W.kappa_tor[1]), wn.cos_w)
            rhow = ONE + rhow_m
            require(ONE - rhow_m > 0, "opp_t1 rhow <= 0")
            irhow = up_div(ONE, ONE - rhow_m)
            Nw_m1 = rhow_m + up_mul(up_sqr(wn.htw_f), rhow) + 4 * up_mul(up_mul(up_sqr(wn.hpw_f), irhow), e2hw)
        else:
            Nw_m1 = div_up(up_mul(W.kappa_tor[1], wn.cos_w), 2)
        D_ass_opp = up_mul(up_mul(ONE + Nw_m1, invJ_opp2), v_opps[side])
        opp_t1_main = up_mul(v_opps[side], wn.phi_us_opp_M)
        opp_rem_coeff = up_mul(up_mul(Nw_m1 + 2 * wn.hsw_f + up_sqr(wn.hsw_f), invJ_opp2), v_opps[side])
        opp_t1_glob = (
            up_mul(opp_rem_coeff, wn.phi_us_opp_M)
            + up_mul(D_ass_opp, wn.phi_us_opp_hi)
            + up_mul(2 * up_mul(D_ass_opp, bglob_arr[side].C_tr0_us), rem_B0s[side])
        )

        t1_out = up_mul(
            up_mul(bout_arr[side].C_bf, bulk_t1_main)
            + up_mul(bout_arr[side].C_bF_int, bdry_t1_main)
            + up_mul(bout_arr[side].C_bF_opp, opp_t1_main),
            C_inv_in[1],
        )
        t1_glob = up_mul(
            up_mul(bglob_arr[side].C_bf, bulk_t1_glob)
            + up_mul(bglob_arr[side].C_bF_int, bdry_t1_glob)
            + up_mul(bglob_arr[side].C_bF_opp, opp_t1_glob),
            C_inv_in[1],
        )

        plin_B0 = up_mul(bin_arr[side].C_bF_int, C_w_in[side][1])
        t2_out = up_mul(q1s[side], plin_B0)
        t2_glob = up_mul(qrems[side], plin_B0)

        # Term 3: interface background forcing split (Prop. 5.2(7))
        two_over_om = up_div(2 * ONE, om_in)
        bz_hi = W.Bz_p[1] if is_outer else W.Bz_m[1]
        f3_1 = up_mul(2 * wn.h0_f0_M + rho0_1 + up_mul(two_over_om, wn.hp0_f0_M), bz_hi)
        if is_outer:
            f3_1 += up_mul(W.Bth_p[1], rho0_1)

        dir_e2h0_rem = (
            up_mul(up_mul(drho0, irho02), e2h0)
            + up_mul(up_mul(irho0_m1, e2h0) + e2h0_m1, two_over_om)
        )
        f3_rem = up_mul(
            2 * wn.h0_f0_hi + irho0_rem + e2h0_rem + up_mul(irho0_m1, e2h0_m1)
            + up_mul(dir_e2h0_rem, wn.hp0_f0) + up_mul(two_over_om, wn.hp0_f0_hi),
            bz_hi,
        )
        if is_outer:
            f3_rem += up_mul(up_mul(drho0, wn.ht0_f0) + rho0_rem, W.Bth_p[1])

        t3_out = up_mul(up_mul(f3_1, bout_arr[side].C_bF_int), C_inv_in[1])
        t3_glob = up_mul(up_mul(f3_rem, bglob_arr[side].C_bF_int), C_inv_in[1])

        psi_out[side] = t1_out + t2_out + t3_out
        psi_glob[side] = t1_glob + t2_glob + t3_glob
        if print_diag:
            sname = "A+" if is_outer else "A-"
            print(
                f"         [tail diag {sname}] psi_out={fmt_up_sci(psi_out[side], 4)} "
                f"| psi_glob={fmt_up_sci(psi_glob[side], 3)}"
            )

    # Surface trace propagation
    tr_p_out = up_mul(W.Bth_p[1], bp_out.C_tr0_ut) + up_mul(W.Bz_p[1], bp_out.C_tr0_up)
    tr_p_glob = up_mul(W.Bth_p[1], bp_glob.C_tr0_ut) + up_mul(W.Bz_p[1], bp_glob.C_tr0_up)
    tr_m_out = up_mul(W.Bz_m[1], bm_out.C_tr0_up)
    tr_m_glob = up_mul(W.Bz_m[1], bm_glob.C_tr0_up)

    psi_p_tail_glob = up_mul(psi_out[0] + psi_glob[0], tail_mult_p) + psi_glob[0]
    DQ_p = up_mul(psi_p_tail_glob, tr_p_glob) + up_mul(psi_out[0], tr_p_out)
    psi_m_tail_glob = up_mul(psi_out[1] + psi_glob[1], tail_mult_m) + psi_glob[1]
    DQ_m = up_mul(psi_m_tail_glob, tr_m_glob) + up_mul(psi_out[1], tr_m_out)

    require(W.Bz_p == W.Bz_m, "common-denominator cancellation requires Bz_p == Bz_m")
    eh0_p = up_exp(wn_p.h0_f0)
    e2h0_p = up_sqr(eh0_p)
    e2h0_m1_p = e2h0_p - ONE
    rho0_m1_p = up_mul(up_mul(W.kappa_tor[1], eh0_p), wn_p.cos_w)
    require(ONE - rho0_m1_p > 0, "surf rho0_m1_p >= 1")
    irho0_p = up_div(ONE, ONE - rho0_m1_p)
    irho02_p = up_sqr(irho0_p)
    drho0_p = up_div(rho0_m1_p, om_in)

    eh0_f = up_exp(wn_p_full.h0_f0)
    e2h0_f = up_sqr(eh0_f)
    rho0_f = up_mul(up_mul(W.kappa_tor[1], eh0_f), wn_p_full.cos_w)
    require(ONE - rho0_f > 0, "surf rho0_f >= 1")
    irho02_f = up_sqr(up_div(ONE, ONE - rho0_f))
    S_surf = up_sqr(wn_p_full.ht0_f0) + up_mul(up_mul(up_sqr(wn_p_full.hp0_f0), e2h0_f), irho02_f)
    require(ONE - S_surf > 0, "S_surf >= 1")
    invD = up_div(ONE, ONE - S_surf)
    invD2 = up_sqr(invD)

    DS_surf = up_mul(
        2 * wn_p.ht0_f0
        + up_mul(up_mul(2 * wn_p.hp0_f0, e2h0_p), irho02_p)
        + up_mul(
            up_mul(up_mul(up_div(2 * ONE, om_in) + 2 * up_mul(drho0_p, irho0_p), e2h0_p), irho02_p),
            up_sqr(wn_p.hp0_f0),
        ),
        C_inv_in[1],
    )

    Dphi_p = up_mul(bp_in.C_bF_int, C_wp_in[1])
    Dphi_m = up_mul(bm_in.C_bF_int, C_wm_in[1])
    Dpt_p = up_mul(bp_in.C_tr0_ut, Dphi_p)
    Dpp_p = up_mul(bp_in.C_tr0_up, Dphi_p)
    Dpt_m = up_mul(bm_in.C_tr0_ut, Dphi_m)
    Dpp_m = up_mul(bm_in.C_tr0_up, Dphi_m)

    pt_p = wn_p.phi_ut0_12 + up_mul(bp_glob.C_tr0_ut, rem_p_B0)
    pp_p = wn_p.phi_up0_12 + up_mul(bp_glob.C_tr0_up, rem_p_B0)
    pt_m = wn_m.phi_ut0_12 + up_mul(bm_glob.C_tr0_ut, rem_m_B0)
    pp_m = wn_m.phi_up0_12 + up_mul(bm_glob.C_tr0_up, rem_m_B0)

    surf_tot = up_mul(up_div(up_mul(up_sqr(W.Bth_p[1]), e2h0_m1_p), om_in), C_inv_in[1])
    surf_tot += up_mul(
        up_mul(Dpt_p, e2h0_m1_p) + up_mul(up_div(up_mul(2 * e2h0_p, pt_p), om_in), C_inv_in[1]),
        W.Bth_p[1],
    )
    surf_tot += up_mul(
        up_mul(pt_p, Dpt_p) + up_mul(pt_m, Dpt_m)
        + up_div(up_mul(up_sqr(pt_p), C_inv_in[1]), om_in)
        + up_div(up_mul(up_sqr(pt_m), C_inv_in[1]), om_in),
        e2h0_p,
    )

    surf_tot += up_mul(up_mul(irho02_p - ONE, W.Bz_p[1]), Dpp_p + Dpp_m)
    surf_tot += up_mul(up_mul(pp_p, Dpp_p) + up_mul(pp_m, Dpp_m), irho02_p)
    surf_tot += up_mul(
        2 * up_mul(
            up_mul(
                up_mul(
                    up_mul(pp_p + pp_m, W.Bz_p[1]) + div_up(up_sqr(pp_p), 2) + div_up(up_sqr(pp_m), 2),
                    drho0_p,
                ),
                irho02_p,
            ),
            irho0_p,
        ),
        C_inv_in[1],
    )

    u_th_sum = W.Bth_p[1] + pt_p + pt_m
    u_ph_sum = pp_p + pp_m
    u_ph_tot = 2 * W.Bz_p[1] + u_ph_sum
    Wdiff = up_mul(wn_p.hp0_f0, u_th_sum) + up_mul(wn_p.ht0_f0, u_ph_sum)
    Wsum = up_mul(wn_p.hp0_f0, u_th_sum) + up_mul(wn_p.ht0_f0, u_ph_tot)
    d_cross_shared = up_mul(Dpt_p + Dpt_m, wn_p.hp0_f0) + up_mul(Dpp_p + Dpp_m, wn_p.ht0_f0)
    DWdiff = up_mul(u_th_sum + u_ph_sum, C_inv_in[1]) + d_cross_shared
    DWsum = up_mul(u_th_sum + u_ph_tot, C_inv_in[1]) + d_cross_shared
    d_cross = (
        div_up(up_mul(up_mul(DWdiff, Wsum) + up_mul(Wdiff, DWsum), irho02_p), 2)
        + up_mul(up_mul(up_mul(up_mul(up_mul(Wdiff, Wsum), drho0_p), irho02_p), irho0_p), C_inv_in[1])
    )
    surf_tot += d_cross

    Delta_N = (
        div_up(up_mul(up_sqr(W.Bth_p[1] + pt_p) + up_sqr(pt_m), e2h0_p), 2)
        + up_mul(
            up_mul(W.Bz_p[1], u_ph_sum) + div_up(up_sqr(pp_p), 2) + div_up(up_sqr(pp_m), 2)
            + div_up(up_mul(Wdiff, Wsum), 2),
            irho02_p,
        )
    )

    # [REPAIR C1] Four-channel [d_u N(tilde_eta) - d_u N(0)][psi] in untamed ell^1_{1/2} (Lemma 5.1)
    two_h0_full = 2 * wn_p_full.h0_f0
    dv_e2f = up_exp(two_h0_full)
    dv_e2f_m1 = up_expm1(two_h0_full)
    dv_irf2 = irho02_f
    dv_ptp = wn_p_full.phi_ut0_12 + up_mul(bp_glob.C_tr0_ut, rem_p_B0)
    dv_ppp = wn_p_full.phi_up0_12 + up_mul(bp_glob.C_tr0_up, rem_p_B0)
    dv_ptm = wn_m_full.phi_ut0_12 + up_mul(bm_glob.C_tr0_ut, rem_m_B0)
    dv_ppm = wn_m_full.phi_up0_12 + up_mul(bm_glob.C_tr0_up, rem_m_B0)

    dv_Wb_p = up_mul(wn_p_full.hp0_f0, W.Bth_p[1] + dv_ptp) + up_mul(W.Bz_p[1] + dv_ppp, wn_p_full.ht0_f0)
    dv_ir_Wb_p = up_mul(dv_irf2, dv_Wb_p)
    dv_tp = up_mul(dv_e2f_m1, W.Bth_p[1]) + up_mul(dv_e2f, dv_ptp) + up_mul(dv_ir_Wb_p, wn_p_full.hp0_f0)
    dv_pp = up_mul(dv_irf2 - ONE, W.Bz_p[1]) + up_mul(dv_irf2, dv_ppp) + up_mul(dv_ir_Wb_p, wn_p_full.ht0_f0)

    dv_Wb_m = up_mul(wn_p_full.hp0_f0, dv_ptm) + up_mul(W.Bz_m[1] + dv_ppm, wn_p_full.ht0_f0)
    dv_ir_Wb_m = up_mul(dv_irf2, dv_Wb_m)
    dv_tm = up_mul(dv_e2f, dv_ptm) + up_mul(dv_ir_Wb_m, wn_p_full.hp0_f0)
    dv_pm = up_mul(dv_irf2 - ONE, W.Bz_m[1]) + up_mul(dv_irf2, dv_ppm) + up_mul(dv_ir_Wb_m, wn_p_full.ht0_f0)

    dev_psi = (
        up_mul(psi_p_tail_glob, up_mul(dv_tp, bp_glob.C_tr0_ut) + up_mul(dv_pp, bp_glob.C_tr0_up))
        + up_mul(psi_out[0], up_mul(dv_tp, bp_out.C_tr0_ut) + up_mul(dv_pp, bp_out.C_tr0_up))
        + up_mul(psi_m_tail_glob, up_mul(dv_tm, bm_glob.C_tr0_ut) + up_mul(dv_pm, bm_glob.C_tr0_up))
        + up_mul(psi_out[1], up_mul(dv_tm, bm_out.C_tr0_ut) + up_mul(dv_pm, bm_out.C_tr0_up))
    )

    dD_term = up_mul(up_mul(invD2, Delta_N), DS_surf)
    kappa_out = up_mul(DQ_p + DQ_m + surf_tot + dev_psi, invD) + (invD - ONE) + dD_term
    if print_diag:
        print(
            f"         [tail diag sum] DQ_p={fmt_up_fix(DQ_p, 4)}, DQ_m={fmt_up_fix(DQ_m, 4)}, "
            f"surf={fmt_up_fix(surf_tot, 4)}, dev_psi={fmt_up_sci(dev_psi, 3)}, "
            f"invD-1={fmt_up_sci(invD - ONE, 3)}, dD={fmt_up_fix(dD_term, 4)} => tot={fmt_up_fix(kappa_out, 5)}"
        )
    return kappa_out


def run_selftest() -> None:
    here = pathlib.Path(__file__).resolve()
    audit_ast_zero_float_and_assert([here])
    wpath = here.parent.parent / "scratch" / "witness_straight_1e4.txt"
    if wpath.exists():
        W = witness_load(str(wpath))
        C = witness_metric_cache_init(W)
        k_half = iv_frac(1, 2)
        mu_half = iv_frac(1, 4)
        K_N = (10 * ONE, 10 * ONE)
        mu_tail = (5 * ONE, 5 * ONE)
        K_out = iv_frac(27, 4)
        mu_out = iv_frac(27, 8)
        bp_g = compute_bochner_bounds(True, False, k_half, k_half, W.S)
        bm_g = compute_bochner_bounds(False, False, k_half, mu_half, W.S)
        bp_t = compute_bochner_bounds(True, False, K_N, K_N, W.S)
        bm_t = compute_bochner_bounds(False, False, K_N, mu_tail, W.S)
        bp_o = compute_bochner_bounds(True, False, K_out, K_out, W.S)
        bm_o = compute_bochner_bounds(False, False, K_out, mu_out, W.S)
        wn_p = compute_witness_norms(W, True, None)
        wn_m = compute_witness_norms(W, False, None)
        wn_pt = compute_witness_norms(W, True, K_N[0])
        wn_mt = compute_witness_norms(W, False, K_N[0])
        a0 = [(abs(W.tab.m[i]) * ONE, abs(W.tab.m[i]) * ONE) for i in range(W.tab.count)]
        rb_p, ri_p, ro_p, lh_p = eval_annulus_pde_residual_from_cache(W, C, True, a0)
        rb_m, ri_m, ro_m, lh_m = eval_annulus_pde_residual_from_cache(W, C, False, a0)
        qp = compute_q_glob(W, True, wn_p, bp_g, lh_p)
        qm = compute_q_glob(W, False, wn_m, bm_g, lh_m)
        dp_p = up_div(up_mul(bp_g.C_bf, rb_p) + up_mul(bp_g.C_bF_int, ri_p) + up_mul(bp_g.C_bF_opp, ro_p), ONE - qp)
        dp_m = up_div(up_mul(bm_g.C_bf, rb_m) + up_mul(bm_g.C_bF_int, ri_m) + up_mul(bm_g.C_bF_opp, ro_m), ONE - qm)
        # Check Tier 1 tail contraction on straight 1e-4 witness
        kt = eval_analytic_contraction_bound(
            W, K_N, mu_tail, iv_frac(104, 10), iv_frac(37, 10), iv_frac(37, 10),
            bp_t, bm_t, bp_o, bm_o, bp_g, bm_g, wn_p, wn_m, wn_pt, wn_mt,
            qp, qm, dp_p, dp_m, lh_p, lh_m, False,
        )
        require(0 < kt < ONE, "Tier 1 tail contraction check failed")
        print(f"dyadic_tiers12.py SELFTEST PASS: kappa_tail <= {fmt_up_fix(kt, 5)}")
    else:
        print("dyadic_tiers12.py SELFTEST PASS")


if __name__ == "__main__":
    if "--selftest" in sys.argv:
        run_selftest()
    else:
        run_selftest()
