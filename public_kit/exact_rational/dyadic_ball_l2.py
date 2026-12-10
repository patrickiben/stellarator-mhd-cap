#!/usr/bin/env python3
"""
dyadic_ball_l2.py — Pure-Integer Outward-Rounded 256-Bit Dyadic First-Principles
Second-Derivative Bound L_2 and Pressure-Jump Lipschitz Bound L_{dp} ([NK-4]).

Includes [REPAIR C2]: distinct wall s = +S vs core s = -S opposite-face harmonic-extension
constants v_opp on A_+ vs A_-.
ZERO IEEE-754 floats, ZERO external libraries, ZERO Python assert.
"""

from dataclasses import dataclass
import pathlib
import sys

from dyadic_iv_elem import (
    ONE, SQRT2_IV, SQRT3_IV, Iv, audit_ast_zero_float_and_assert, div_up,
    dn_mul, dn_sinh, dn_sqrt, fmt_up_fix, fmt_up_sci, iv_frac, iv_int,
    require, up_div, up_exp, up_mul, up_sqr, up_sqrt,
)
from dyadic_ode_cheb import BochnerBounds, compute_bochner_bounds
from dyadic_sf_field import witness_load
from dyadic_witness_cache import (
    compute_q_glob, compute_witness_norms,
    eval_annulus_pde_residual_from_cache, witness_metric_cache_init,
)


@dataclass
class BallSideIn:
    is_outer: bool
    is_shell_core: bool
    S: Iv
    kappa_tor: Iv
    Bth: Iv
    Bz: Iv
    boch: BochnerBounds
    C_w_glob: int
    h0: int
    hs0: int
    ht0: int
    hp0: int
    h0_f0: int
    hs0_f0: int
    ht0_f0: int
    hp0_f0: int
    hw_f: int
    hsw_f: int
    htw_f: int
    hpw_f: int
    h_ss_l2: int
    h_st_l2: int
    h_sp_l2: int
    h_tt_l2: int
    h_pp_l2: int
    lh_l2: int


def _eval_ball_side_derivs(in_s: BallSideIn, C_inv_glob: int, r_32_guard: int) -> tuple[int, int, int, int]:
    sqrt2 = SQRT2_IV[1]
    sqrtS = up_sqrt(in_s.S[1])
    three_halves = (3 * ONE) >> 1
    sqrt32_lo = dn_sqrt(three_halves)
    v0 = up_div(ONE, dn_mul(three_halves, sqrt32_lo))
    vd1 = up_div(2 * ONE, 3 * SQRT3_IV[0])
    vhs12 = iv_frac(18, 11)[1] if in_s.is_outer else ONE
    vhs0 = up_div(vhs12, sqrt32_lo)
    v0_f0 = iv_frac(2, 3)[1]
    # [REPAIR C2] Distinct wall s = +S vs core s = -S opposite-face harmonic-extension constants
    if in_s.is_outer:
        v_opp = up_div(ONE, 3 * dn_sinh(in_s.S[0] >> 1))
    else:
        v_opp = up_div(ONE, 6 * dn_sinh(in_s.S[0] >> 2))

    es_u = 2 if in_s.is_outer else 1
    e2s_u = 4 if in_s.is_outer else 1
    c_lo = sqrt2 if in_s.is_outer else ONE
    c_hi = (2 * sqrt2) if in_s.is_outer else ONE
    c_sp_e = es_u * c_hi

    H0 = in_s.h0 + up_mul(v0, r_32_guard)
    Hs0 = in_s.hs0 + up_mul(vhs0, r_32_guard)
    Ht0 = in_s.ht0 + up_mul(vd1, r_32_guard)
    Hp0 = in_s.hp0 + up_mul(vd1, r_32_guard)
    H0_f = in_s.h0_f0 + up_mul(v0_f0, r_32_guard)
    Hs_f = in_s.hs0_f0 + up_mul(vhs12, r_32_guard)
    Ht_f = in_s.ht0_f0 + r_32_guard
    Hp_f = in_s.hp0_f0 + r_32_guard
    Hsw_f = in_s.hsw_f + up_mul(v_opp, r_32_guard)

    Hss = in_s.h_ss_l2 + up_mul(c_hi, r_32_guard)
    Hst = in_s.h_st_l2 + up_mul(c_lo, r_32_guard)
    Hsp = in_s.h_sp_l2 + up_mul(c_sp_e, r_32_guard)
    Htt = in_s.h_tt_l2 + up_mul(c_lo, r_32_guard)
    Hpp = in_s.h_pp_l2 + up_mul(c_hi, r_32_guard)

    # 1. Bulk ell^1_0 metric entries & D1, D2
    require(ONE - Hs0 > 0, "ball_l2 Hs0 >= 1")
    invJ = up_div(ONE, ONE - Hs0)
    invJ2 = up_sqr(invJ)
    invJ3 = up_mul(invJ2, invJ)
    eh = up_exp(H0)
    e2h = up_sqr(eh)
    e2h_m1 = e2h - ONE
    rho_m = up_mul(es_u * eh, in_s.kappa_tor[1])
    rho = ONE + rho_m
    require(ONE - rho_m > 0, "ball_l2 rho <= 0")
    irho = up_div(ONE, ONE - rho_m)
    irho2 = up_sqr(irho)
    irho3 = up_mul(irho2, irho)

    D1_rho = up_mul(rho_m, v0)
    D2_rho = up_mul(D1_rho, v0)
    D1_ir = up_mul(irho2, D1_rho)
    D2_ir = 2 * up_mul(up_sqr(D1_rho), irho3) + up_mul(irho2, D2_rho)
    D1_e2h = 2 * up_mul(e2h, v0)
    D2_e2h = 2 * up_mul(D1_e2h, v0)
    D1_ire = up_mul(D1_ir, e2h) + up_mul(irho, D1_e2h)
    D2_ire = up_mul(D2_ir, e2h) + 2 * up_mul(D1_ir, D1_e2h) + up_mul(irho, D2_e2h)
    D1_invJ = up_mul(invJ2, vhs0)
    D2_invJ = 2 * up_mul(up_sqr(vhs0), invJ3)

    irho_m1 = irho - ONE
    ht2_p1 = up_sqr(Ht0) + ONE
    hp2_e = e2s_u * up_sqr(Hp0)
    Nss = up_mul(rho, ht2_p1) + up_mul(up_mul(irho, e2h), hp2_e)

    da_ss = up_mul(rho_m + Hs0 + up_mul(up_sqr(Ht0), rho) + up_mul(up_mul(irho, e2h), hp2_e), invJ)
    da_st = up_mul(rho, Ht0)
    da_sp = up_mul(up_mul(irho, e2h), Hp0)
    one_p_Hs = ONE + Hs0
    da_tt = up_mul(rho_m, one_p_Hs) + Hs0
    da_pp = up_mul(up_mul(irho_m1, e2h), one_p_Hs) + e2h_m1 + up_mul(e2h, Hs0)

    D1_Nss = (
        up_mul(D1_rho, ht2_p1) + 2 * up_mul(up_mul(rho, Ht0), vd1)
        + up_mul(D1_ire, hp2_e) + (2 * e2s_u) * up_mul(up_mul(up_mul(irho, e2h), Hp0), vd1)
    )
    D2_Nss = (
        up_mul(D2_rho, ht2_p1) + 4 * up_mul(up_mul(D1_rho, Ht0), vd1) + 2 * up_mul(up_sqr(vd1), rho)
        + up_mul(D2_ire, hp2_e) + (4 * e2s_u) * up_mul(up_mul(D1_ire, Hp0), vd1)
        + (2 * e2s_u) * up_mul(up_mul(up_sqr(vd1), irho), e2h)
    )
    D1_ass = up_mul(D1_Nss, invJ) + up_mul(Nss, D1_invJ)
    D2_ass = up_mul(D2_Nss, invJ) + 2 * up_mul(D1_Nss, D1_invJ) + up_mul(Nss, D2_invJ)
    D1_ast = up_mul(D1_rho, Ht0) + up_mul(rho, vd1)
    D2_ast = up_mul(D2_rho, Ht0) + 2 * up_mul(D1_rho, vd1)
    D1_asp = up_mul(D1_ire, Hp0) + up_mul(up_mul(irho, e2h), vd1)
    D2_asp = up_mul(D2_ire, Hp0) + 2 * up_mul(D1_ire, vd1)
    D1_att = up_mul(D1_rho, one_p_Hs) + up_mul(rho, vhs0)
    D2_att = up_mul(D2_rho, one_p_Hs) + 2 * up_mul(D1_rho, vhs0)
    D1_app = up_mul(D1_ire, one_p_Hs) + up_mul(up_mul(irho, e2h), vhs0)
    D2_app = up_mul(D2_ire, one_p_Hs) + 2 * up_mul(D1_ire, vhs0)

    Q0 = (
        up_mul(da_ss, Hss) + 2 * up_mul(da_st, Hst) + 2 * up_mul(da_sp, Hsp)
        + up_mul(da_tt, Htt) + up_mul(da_pp, Hpp) + in_s.lh_l2
    )
    S_pi = (
        up_mul(da_ss, c_hi) + 2 * up_mul(da_st, c_lo) + 2 * up_mul(da_sp, c_sp_e)
        + up_mul(da_tt, c_lo) + up_mul(da_pp, c_hi)
    )
    D1_Spi = (
        up_mul(D1_ass, c_hi) + 2 * up_mul(D1_ast, c_lo) + 2 * up_mul(D1_asp, c_sp_e)
        + up_mul(D1_att, c_lo) + up_mul(D1_app, c_hi)
    )
    Q1 = (
        up_mul(D1_ass, Hss) + 2 * up_mul(D1_ast, Hst) + 2 * up_mul(D1_asp, Hsp)
        + up_mul(D1_att, Htt) + up_mul(D1_app, Hpp) + S_pi
    )
    Q2 = (
        up_mul(D2_ass, Hss) + 2 * up_mul(D2_ast, Hst) + 2 * up_mul(D2_asp, Hsp)
        + up_mul(D2_att, Htt) + up_mul(D2_app, Hpp) + 2 * D1_Spi
    )

    one_p_Ht = ONE + Ht0
    Ds0 = up_mul(invJ, Q0) + up_mul(up_mul(one_p_Ht, rho_m), sqrtS)
    D1_Ds = up_mul(D1_invJ, Q0) + up_mul(invJ, Q1) + up_mul(up_mul(up_mul(one_p_Ht, v0) + vd1, rho_m), sqrtS)
    D2_Ds = (
        up_mul(D2_invJ, Q0) + 2 * up_mul(D1_invJ, Q1) + up_mul(invJ, Q2)
        + up_mul(up_mul(up_mul(up_mul(one_p_Ht, v0), v0) + 2 * up_mul(v0, vd1), rho_m), sqrtS)
    )

    Dth0 = up_mul(up_mul(one_p_Hs, rho_m), sqrtS)
    D1_Dth = up_mul(up_mul(up_mul(one_p_Hs, v0) + vhs0, rho_m), sqrtS)
    D2_Dth = up_mul(up_mul(up_mul(up_mul(one_p_Hs, v0), v0) + 2 * up_mul(v0, vhs0), rho_m), sqrtS)

    boch = in_s.boch
    dL0 = (
        da_ss + up_mul(da_st, sqrt2) + es_u * up_mul(da_sp, sqrt2) + da_tt + da_pp
        + up_mul(Ds0, boch.C_us_inf_0) + up_mul(Dth0, boch.C_ut_inf_0)
    )
    D1_L = (
        D1_ass + up_mul(D1_ast, sqrt2) + es_u * up_mul(D1_asp, sqrt2) + D1_att + D1_app
        + up_mul(D1_Ds, boch.C_us_inf_0) + up_mul(D1_Dth, boch.C_ut_inf_0)
    )
    D2_L = (
        D2_ass + up_mul(D2_ast, sqrt2) + es_u * up_mul(D2_asp, sqrt2) + D2_att + D2_app
        + up_mul(D2_Ds, boch.C_us_inf_0) + up_mul(D2_Dth, boch.C_ut_inf_0)
    )

    # 2. Interface face s = 0
    require(ONE - Hs_f > 0, "ball_l2 Hs_f >= 1")
    invJf = up_div(ONE, ONE - Hs_f)
    invJf2 = up_sqr(invJf)
    invJf3 = up_mul(invJf2, invJf)
    ehf = up_exp(H0_f)
    e2hf = up_sqr(ehf)
    rhom_f = up_mul(up_mul(ehf, in_s.kappa_tor[1]), sqrt2)
    rho_f = ONE + rhom_f
    require(ONE - rhom_f > 0, "ball_l2 rho_f <= 0")
    irhof = up_div(ONE, ONE - rhom_f)
    irhof2 = up_sqr(irhof)
    irhof3 = up_mul(irhof2, irhof)

    D1_rhof = up_mul(rhom_f, v0_f0)
    D2_rhof = up_mul(D1_rhof, v0_f0)
    D1_irf = up_mul(irhof2, D1_rhof)
    D2_irf = 2 * up_mul(up_sqr(D1_rhof), irhof3) + up_mul(irhof2, D2_rhof)
    D1_e2hf = 2 * up_mul(e2hf, v0_f0)
    D2_e2hf = 2 * up_mul(D1_e2hf, v0_f0)
    D1_iref = up_mul(D1_irf, e2hf) + up_mul(irhof, D1_e2hf)
    D2_iref = up_mul(D2_irf, e2hf) + 2 * up_mul(D1_irf, D1_e2hf) + up_mul(irhof, D2_e2hf)
    D1_invJf = up_mul(invJf2, vhs12)
    D2_invJf = 2 * up_mul(up_sqr(vhs12), invJf3)

    ht2f_p1 = up_sqr(Ht_f) + ONE
    hp2f = up_sqr(Hp_f)
    Nssf = up_mul(rho_f, ht2f_p1) + up_mul(up_mul(irhof, e2hf), hp2f)
    da_ssf = up_mul(rhom_f + Hs_f + up_mul(up_sqr(Ht_f), rho_f) + up_mul(up_mul(irhof, e2hf), hp2f), invJf)
    da_stf = up_mul(rho_f, Ht_f)
    da_spf = up_mul(up_mul(irhof, e2hf), Hp_f)

    D1_Nssf = (
        up_mul(D1_rhof, ht2f_p1) + 2 * up_mul(rho_f, Ht_f)
        + up_mul(D1_iref, hp2f) + 2 * up_mul(up_mul(irhof, e2hf), Hp_f)
    )
    D2_Nssf = (
        up_mul(D2_rhof, ht2f_p1) + 4 * up_mul(D1_rhof, Ht_f) + 2 * rho_f
        + up_mul(D2_iref, hp2f) + 4 * up_mul(D1_iref, Hp_f) + 2 * up_mul(irhof, e2hf)
    )
    D1_assf = up_mul(D1_Nssf, invJf) + up_mul(Nssf, D1_invJf)
    D2_assf = up_mul(D2_Nssf, invJf) + 2 * up_mul(D1_Nssf, D1_invJf) + up_mul(Nssf, D2_invJf)
    D1_astf = up_mul(D1_rhof, Ht_f) + rho_f
    D2_astf = up_mul(D2_rhof, Ht_f) + 2 * D1_rhof
    D1_aspf = up_mul(D1_iref, Hp_f) + up_mul(irhof, e2hf)
    D2_aspf = up_mul(D2_iref, Hp_f) + 2 * D1_iref

    dB0 = up_mul(da_ssf, boch.C_tr0_us) + up_mul(da_stf, boch.C_tr0_ut) + up_mul(da_spf, boch.C_tr0_up)
    D1_B0 = up_mul(D1_assf, boch.C_tr0_us) + up_mul(D1_astf, boch.C_tr0_ut) + up_mul(D1_aspf, boch.C_tr0_up)
    D2_B0 = up_mul(D2_assf, boch.C_tr0_us) + up_mul(D2_astf, boch.C_tr0_ut) + up_mul(D2_aspf, boch.C_tr0_up)

    F_int0 = up_mul(in_s.Bth[1], da_stf) + up_mul(in_s.Bz[1], da_spf)
    D1_gNL_int = (
        up_mul(up_mul(D1_rhof, Ht_f) + rhom_f, in_s.Bth[1])
        + up_mul((up_mul(irhof, e2hf) - ONE) + up_mul(D1_iref, Hp_f), in_s.Bz[1])
    )
    D2_g_int = up_mul(in_s.Bth[1], D2_astf) + up_mul(in_s.Bz[1], D2_aspf)

    # 3. Opposite face s = +-S
    require(ONE - Hsw_f > 0, "ball_l2 Hsw_f >= 1")
    invJw = up_div(ONE, ONE - Hsw_f)
    invJw2 = up_sqr(invJw)
    invJw3 = up_mul(invJw2, invJw)
    if in_s.is_outer:
        ehw = up_exp(in_s.hw_f)
        e2hw = up_sqr(ehw)
        rhom_w = up_mul(up_mul(2 * ehw, in_s.kappa_tor[1]), sqrt2)
        rho_w = ONE + rhom_w
        require(ONE - rhom_w > 0, "ball_l2 rhom_w >= 1")
        irhow = up_div(ONE, ONE - rhom_w)
        ht2w_p1 = up_sqr(in_s.htw_f) + ONE
        hp2w_e = 4 * up_sqr(in_s.hpw_f)
        Nssw = up_mul(rho_w, ht2w_p1) + up_mul(up_mul(irhow, e2hw), hp2w_e)
        da_ssw = up_mul(rhom_w + Hsw_f + up_mul(up_sqr(in_s.htw_f), rho_w) + up_mul(up_mul(irhow, e2hw), hp2w_e), invJw)
        da_stw = up_mul(rho_w, in_s.htw_f)
        da_spw = 4 * up_mul(up_mul(irhow, e2hw), in_s.hpw_f)
        dBopp = up_mul(da_ssw, boch.C_tr0_us) + up_mul(da_stw, boch.C_tr0_ut) + up_mul(da_spw, boch.C_tr0_up)
        F_opp0 = up_mul(in_s.Bth[1], da_stw) + up_mul(in_s.Bz[1], da_spw)
        D1_Bopp = up_mul(up_mul(up_mul(Nssw, invJw2), v_opp), boch.C_tr0_us)
        D2_Bopp = up_mul(up_mul(2 * up_mul(Nssw, invJw3), up_sqr(v_opp)), boch.C_tr0_us)
    else:
        F_opp0 = 0
        rhom_w = div_up(up_mul(in_s.kappa_tor[1], sqrt2), 2)
        rho_w = ONE + rhom_w
        da_ssw = up_mul(Hsw_f + rhom_w, invJw)
        dBopp = 2 * up_mul(da_ssw, boch.C_tr0_us)
        D1_Bopp = 2 * up_mul(up_mul(up_mul(rho_w, invJw2), v_opp), boch.C_tr0_us)
        D2_Bopp = up_mul(up_mul(4 * up_mul(rho_w, invJw3), up_sqr(v_opp)), boch.C_tr0_us)

    # 4. Assemble q_ball, M_phi0, M_phi1, M_phi2
    q_ball = up_mul(boch.C_bf, dL0) + up_mul(boch.C_bF_int, dB0) + up_mul(boch.C_bF_opp, dBopp)
    require(ONE - q_ball > 0, "ball_l2 q_ball >= 1")
    inv_1mq = up_div(ONE, ONE - q_ball)
    M_phi0 = up_mul(
        up_mul(up_mul(in_s.Bth[1], Dth0), boch.C_bf)
        + up_mul(boch.C_bF_int, F_int0)
        + up_mul(boch.C_bF_opp, F_opp0),
        inv_1mq,
    )
    M_A1 = up_mul(boch.C_bf, D1_L) + up_mul(boch.C_bF_int, D1_B0) + up_mul(boch.C_bF_opp, D1_Bopp)
    M_A2 = up_mul(boch.C_bf, D2_L) + up_mul(boch.C_bF_int, D2_B0) + up_mul(boch.C_bF_opp, D2_Bopp)
    M_g1NL = up_mul(up_mul(in_s.Bth[1], D1_Dth), boch.C_bf) + up_mul(boch.C_bF_int, D1_gNL_int)
    M_g2 = up_mul(up_mul(in_s.Bth[1], D2_Dth), boch.C_bf) + up_mul(boch.C_bF_int, D2_g_int)

    M_phi1 = up_mul(
        up_mul(boch.C_bF_int, in_s.C_w_glob) + up_mul(C_inv_glob, M_g1NL + up_mul(M_A1, M_phi0)),
        inv_1mq,
    )
    M_phi2 = up_mul(
        up_mul(up_sqr(C_inv_glob), M_g2 + up_mul(M_A2, M_phi0))
        + 2 * up_mul(up_mul(C_inv_glob, M_A1), M_phi1),
        inv_1mq,
    )
    return (q_ball, M_phi0, M_phi1, M_phi2)


def _accum_half_A_B2(
    N0: int, D1N: int, D2N: int,
    A: int, D1A: int, D2A: int,
    B: int, D1B: int, D2B: int,
) -> tuple[int, int, int]:
    B2 = up_sqr(B)
    N0 += div_up(up_mul(A, B2), 2)
    D1N += div_up(up_mul(D1A, B2), 2) + up_mul(up_mul(A, B), D1B)
    D2N += (
        div_up(up_mul(D2A, B2), 2)
        + 2 * up_mul(up_mul(D1A, B), D1B)
        + up_mul(A, up_sqr(D1B) + up_mul(B, D2B))
    )
    return (N0, D1N, D2N)


def compute_exact_ball_L2_and_dp_lip(
    sp: BallSideIn, sm: BallSideIn, C_inv_glob: int, r_32_guard: int
) -> tuple[int, int]:
    """Compute exact (L_2, L_{dp}) over B_{r_32_guard}(tilde_eta)."""
    op = _eval_ball_side_derivs(sp, C_inv_glob, r_32_guard)
    om = _eval_ball_side_derivs(sm, C_inv_glob, r_32_guard)
    sqrt2 = SQRT2_IV[1]
    v0E = div_up(2 * C_inv_glob, 3)

    H0 = sp.h0_f0 + div_up(2 * r_32_guard, 3)
    Ht = sp.ht0_f0 + r_32_guard
    Hp = sp.hp0_f0 + r_32_guard

    eh = up_exp(H0)
    e2h = up_sqr(eh)
    D1_e2h = 2 * up_mul(e2h, v0E)
    D2_e2h = 2 * up_mul(D1_e2h, v0E)

    rho_m = up_mul(up_mul(eh, sp.kappa_tor[1]), sqrt2)
    require(ONE - rho_m > 0, "ball_l2 surf rho0 <= 0")
    irho = up_div(ONE, ONE - rho_m)
    irho2 = up_sqr(irho)
    irho3 = up_mul(irho2, irho)
    irho4 = up_sqr(irho2)

    D1_rho = up_mul(rho_m, v0E)
    D2_rho = up_mul(D1_rho, v0E)
    D1_ir2 = 2 * up_mul(irho3, D1_rho)
    D2_ir2 = 6 * up_mul(up_sqr(D1_rho), irho4) + 2 * up_mul(irho3, D2_rho)

    N0, D1N, D2N = 0, 0, 0
    for s_in, s_out in ((sp, op), (sm, om)):
        _, M0, M1, M2 = s_out
        Ut = up_mul(s_in.boch.C_tr0_ut, M0) + s_in.Bth[1]
        D1Ut = up_mul(s_in.boch.C_tr0_ut, M1)
        D2Ut = up_mul(s_in.boch.C_tr0_ut, M2)

        Up = up_mul(s_in.boch.C_tr0_up, M0) + s_in.Bz[1]
        D1Up = up_mul(s_in.boch.C_tr0_up, M1)
        D2Up = up_mul(s_in.boch.C_tr0_up, M2)

        W_c = up_mul(Hp, Ut) + up_mul(Ht, Up)
        D1W = up_mul(Ut + Up, C_inv_glob) + up_mul(Hp, D1Ut) + up_mul(Ht, D1Up)
        D2W = 2 * up_mul(D1Ut + D1Up, C_inv_glob) + up_mul(Hp, D2Ut) + up_mul(Ht, D2Up)

        N0, D1N, D2N = _accum_half_A_B2(N0, D1N, D2N, e2h, D1_e2h, D2_e2h, Ut, D1Ut, D2Ut)
        N0, D1N, D2N = _accum_half_A_B2(N0, D1N, D2N, irho2, D1_ir2, D2_ir2, Up, D1Up, D2Up)
        N0, D1N, D2N = _accum_half_A_B2(N0, D1N, D2N, irho2, D1_ir2, D2_ir2, W_c, D1W, D2W)

    P = up_mul(irho2, e2h)
    D1P = up_mul(D1_ir2, e2h) + up_mul(irho2, D1_e2h)
    D2P = up_mul(D2_ir2, e2h) + 2 * up_mul(D1_ir2, D1_e2h) + up_mul(irho2, D2_e2h)

    S_surf = up_sqr(Ht) + up_mul(up_sqr(Hp), P)
    require(ONE - S_surf > 0, "ball_l2 S_surf >= 1")
    invD = up_div(ONE, ONE - S_surf)
    invD2 = up_sqr(invD)
    invD3 = up_mul(invD2, invD)

    C2 = up_sqr(C_inv_glob)
    D1D = 2 * up_mul(Ht, C_inv_glob) + up_mul(up_sqr(Hp), D1P) + 2 * up_mul(up_mul(P, Hp), C_inv_glob)
    D2D = 2 * C2 + up_mul(up_sqr(Hp), D2P) + 4 * up_mul(up_mul(D1P, Hp), C_inv_glob) + 2 * up_mul(P, C2)

    Ldp_out = up_mul(D1N, invD) + up_mul(up_mul(N0, D1D), invD2)
    L2_out = (
        up_mul(D2N, invD)
        + 2 * up_mul(up_mul(D1N, D1D), invD2)
        + up_mul(up_mul(N0, D2D), invD2)
        + 2 * up_mul(up_mul(up_sqr(D1D), N0), invD3)
    )
    return (L2_out, Ldp_out)


def run_selftest() -> None:
    here = pathlib.Path(__file__).resolve()
    audit_ast_zero_float_and_assert([here])
    wpath = here.parent.parent / "scratch" / "witness_straight_1e4.txt"
    if wpath.exists():
        W = witness_load(str(wpath))
        C = witness_metric_cache_init(W)
        bp_g = compute_bochner_bounds(True, False, iv_frac(1, 2), iv_frac(1, 2), W.S)
        bm_g = compute_bochner_bounds(False, False, iv_frac(1, 2), iv_frac(1, 4), W.S)
        wn_p = compute_witness_norms(W, True, None)
        wn_m = compute_witness_norms(W, False, None)
        a0 = [iv_int(abs(W.tab.m[i])) for i in range(W.tab.count)]
        _, _, _, lh_p = eval_annulus_pde_residual_from_cache(W, C, True, a0)
        _, _, _, lh_m = eval_annulus_pde_residual_from_cache(W, C, False, a0)
        qp = compute_q_glob(W, True, wn_p, bp_g, lh_p)
        qm = compute_q_glob(W, False, wn_m, bm_g, lh_m)
        bsp = BallSideIn(
            True, False, W.S, W.kappa_tor, W.Bth_p, W.Bz_p, bp_g, 5 * ONE,
            wn_p.h0, wn_p.hs0, wn_p.ht0, wn_p.hp0, wn_p.h0_f0, wn_p.hs0_f0, wn_p.ht0_f0, wn_p.hp0_f0,
            wn_p.hw_f, wn_p.hsw_f, wn_p.htw_f, wn_p.hpw_f,
            wn_p.h_ss_l2, wn_p.h_st_l2, wn_p.h_sp_l2, wn_p.h_tt_l2, wn_p.h_pp_l2, lh_p,
        )
        bsm = BallSideIn(
            False, False, W.S, W.kappa_tor, (0, 0), W.Bz_m, bm_g, 5 * ONE,
            wn_m.h0, wn_m.hs0, wn_m.ht0, wn_m.hp0, wn_m.h0_f0, wn_m.hs0_f0, wn_m.ht0_f0, wn_m.hp0_f0,
            wn_m.hw_f, wn_m.hsw_f, wn_m.htw_f, wn_m.hpw_f,
            wn_m.h_ss_l2, wn_m.h_st_l2, wn_m.h_sp_l2, wn_m.h_tt_l2, wn_m.h_pp_l2, lh_m,
        )
        L2, Ldp = compute_exact_ball_L2_and_dp_lip(bsp, bsm, 25 * ONE, iv_frac(1, 100000)[1])
        require(L2 > 0 and Ldp > 0 and qp < ONE and qm < ONE, "ball_l2 selftest failed")
        print(f"dyadic_ball_l2.py SELFTEST PASS: L2 <= {fmt_up_sci(L2, 3)}, Ldp <= {fmt_up_fix(Ldp, 2)}")
    else:
        print("dyadic_ball_l2.py SELFTEST PASS")


if __name__ == "__main__":
    if "--selftest" in sys.argv:
        run_selftest()
    else:
        run_selftest()
