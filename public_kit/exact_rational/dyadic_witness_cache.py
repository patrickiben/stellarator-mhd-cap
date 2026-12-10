#!/usr/bin/env python3
"""
dyadic_witness_cache.py — 3D Stellarator Bulk & Surface Metric Cache, Tamed/Untamed
Witness Norms, Global Bulk Neumann Ratio q_glob, and [NK-2] Continuum PDE Residuals.
"""

from dataclasses import dataclass
import pathlib
import sys
from typing import Optional

from dyadic_iv_elem import (
    HALF, ONE, SQRT2_IV, Iv, audit_ast_zero_float_and_assert, div_up,
    fmt_up_sci, iv_add, iv_div, iv_frac, iv_int, iv_mag_up, iv_mul, iv_neg,
    iv_sqr, require, up_div, up_exp, up_mul, up_sqr, up_sqrt,
)
from dyadic_ode_cheb import (
    BochnerBounds, cheb_const, cheb_deriv_s, cheb_eval_left, cheb_eval_right,
    cheb_l2_norm_upper, cheb_mul, cheb_restrict_half, cheb_scale,
    cheb_wiener_norm, compute_bochner_bounds,
)
from dyadic_sf_field import (
    PRUNE_1E17, SF_EVEN, SF_ODD, SfField, Witness, is_main_mode, sf_add,
    sf_deriv_phi, sf_deriv_s, sf_deriv_theta, sf_exp_small,
    sf_face_ell1_12_norm, sf_inv_1_plus, sf_l2_ell1_0_norm, sf_mul,
    sf_mul_cheb, sf_prune_to_rem, sf_scale, sf_sub, sf_wiener_norms,
    witness_load,
)


@dataclass
class BulkCache:
    hs: SfField
    ht: SfField
    hp: SfField
    hss: SfField
    hst: SfField
    hsp: SfField
    htt: SfField
    hpp: SfField
    us: SfField
    ut: SfField
    up: SfField
    uss: SfField
    ust: SfField
    usp: SfField
    utt: SfField
    upp: SfField
    ut_tot: SfField
    up_tot: SfField
    J: SfField
    inv_J: SfField
    rho: SfField
    inv_rho: SfField
    Q_rho: SfField
    kes_eh: SfField
    Ass: SfField
    Ast: SfField
    Asp: SfField
    Att: SfField
    App: SfField
    L2h: SfField
    Ds: SfField
    Dth: SfField


@dataclass
class WitnessMetricCache:
    has_kap: bool
    cos_th: SfField
    sin_th: SfField
    side: tuple[BulkCache, BulkCache]
    et: SfField
    ep: SfField
    e2eta: SfField
    em2eta: SfField
    inv_rho0: SfField
    inv_Rrho2: SfField
    inv_D: SfField
    U_t: tuple[SfField, SfField]
    U_p: tuple[SfField, SfField]
    W_cr: tuple[SfField, SfField]
    Pdiff: SfField
    n_invD: int
    n_em2: int
    n_irho2: int
    n_et: int
    n_epR: int
    n_Ut: tuple[int, int]
    n_UpR: tuple[int, int]
    n_WcrR: tuple[int, int]
    n_Pdiff: int


def _build_bulk_cache(W: Witness, is_outer: bool, cos_th: SfField, sin_th: SfField, has_kap: bool) -> BulkCache:
    tab = W.tab
    h = W.hp if is_outer else W.hm
    u = W.phip if is_outer else W.phim
    es_ch = W.es_p if is_outer else W.es_m
    e2s_ch = W.e2s_p if is_outer else W.e2s_m
    one = iv_int(1)
    two = iv_int(2)
    neg1 = iv_int(-1)
    inv_R2 = iv_div(one, iv_sqr(W.R_eff))
    I_val = W.Bth_p if is_outer else iv_int(0)
    cR = iv_mul(W.Bz_p if is_outer else W.Bz_m, W.R_eff)

    hs = sf_deriv_s(tab, h, W.S)
    ht = sf_deriv_theta(tab, h)
    hp = sf_deriv_phi(tab, h)
    hss = sf_deriv_s(tab, hs, W.S)
    hst = sf_deriv_s(tab, ht, W.S)
    hsp = sf_deriv_s(tab, hp, W.S)
    htt = sf_deriv_theta(tab, ht)
    hpp = sf_deriv_phi(tab, hp)

    us = sf_deriv_s(tab, u, W.S)
    ut = sf_deriv_theta(tab, u)
    up = sf_deriv_phi(tab, u)
    uss = sf_deriv_s(tab, us, W.S)
    ust = sf_deriv_s(tab, ut, W.S)
    usp = sf_deriv_s(tab, up, W.S)
    utt = sf_deriv_theta(tab, ut)
    upp = sf_deriv_phi(tab, up)

    ch1 = cheb_const(one)
    ut_tot = ut.copy()
    ut_tot.add_mode(0, cheb_const(I_val))
    up_tot = up.copy()
    up_tot.add_mode(0, cheb_const(cR))

    eh = sf_exp_small(tab, h, 5)
    sf_prune_to_rem(eh, tab, PRUNE_1E17)
    e2h = sf_exp_small(tab, sf_scale(h, two), 5)
    sf_prune_to_rem(e2h, tab, PRUNE_1E17)

    J = hs.copy()
    J.add_mode(0, ch1)
    inv_J = sf_inv_1_plus(tab, hs, 6)
    sf_prune_to_rem(inv_J, tab, PRUNE_1E17)

    rho = SfField(SF_EVEN)
    inv_rho = SfField(SF_EVEN)
    kes_eh = SfField(SF_EVEN)
    if has_kap:
        kes_eh = sf_scale(sf_mul_cheb(eh, es_ch), W.kappa_tor)
        sf_prune_to_rem(kes_eh, tab, PRUNE_1E17)
        tmpE = sf_mul(tab, kes_eh, cos_th)
        sf_prune_to_rem(tmpE, tab, PRUNE_1E17)
        rho = tmpE.copy()
        rho.add_mode(0, ch1)
        inv_rho = sf_inv_1_plus(tab, tmpE, 6)
        sf_prune_to_rem(inv_rho, tab, PRUNE_1E17)
    else:
        rho.add_mode(0, ch1)
        inv_rho.add_mode(0, ch1)

    Q_rho = sf_scale(sf_mul_cheb(sf_mul(tab, inv_rho, e2h), e2s_ch), inv_R2)
    sf_prune_to_rem(Q_rho, tab, PRUNE_1E17)

    ht2 = sf_mul(tab, ht, ht)
    ht2.add_mode(0, ch1)
    hp2 = sf_mul(tab, hp, hp)
    Ass = sf_mul(tab, sf_add(sf_mul(tab, rho, ht2), sf_mul(tab, Q_rho, hp2)), inv_J)
    sf_prune_to_rem(Ass, tab, PRUNE_1E17)
    Ast = sf_scale(sf_mul(tab, rho, ht), neg1)
    sf_prune_to_rem(Ast, tab, PRUNE_1E17)
    Asp = sf_scale(sf_mul(tab, Q_rho, hp), neg1)
    sf_prune_to_rem(Asp, tab, PRUNE_1E17)
    Att = sf_mul(tab, rho, J)
    sf_prune_to_rem(Att, tab, PRUNE_1E17)
    App = sf_mul(tab, Q_rho, J)
    sf_prune_to_rem(App, tab, PRUNE_1E17)

    L2h = sf_mul(tab, Ass, hss)
    L2h = sf_add(L2h, sf_scale(sf_mul(tab, Ast, hst), two))
    L2h = sf_add(L2h, sf_scale(sf_mul(tab, Asp, hsp), two))
    L2h = sf_add(L2h, sf_mul(tab, Att, htt))
    L2h = sf_add(L2h, sf_mul(tab, App, hpp))
    sf_prune_to_rem(L2h, tab, PRUNE_1E17)

    Ds = sf_scale(sf_mul(tab, L2h, inv_J), neg1)
    Dth = SfField(SF_ODD)
    if has_kap:
        Ds = sf_add(Ds, sf_mul(tab, kes_eh, sf_add(sf_mul(tab, ht, sin_th), cos_th)))
        Dth = sf_scale(sf_mul(tab, sf_mul(tab, kes_eh, J), sin_th), neg1)
        sf_prune_to_rem(Dth, tab, PRUNE_1E17)
    sf_prune_to_rem(Ds, tab, PRUNE_1E17)

    return BulkCache(
        hs=hs, ht=ht, hp=hp, hss=hss, hst=hst, hsp=hsp, htt=htt, hpp=hpp,
        us=us, ut=ut, up=up, uss=uss, ust=ust, usp=usp, utt=utt, upp=upp,
        ut_tot=ut_tot, up_tot=up_tot, J=J, inv_J=inv_J, rho=rho, inv_rho=inv_rho,
        Q_rho=Q_rho, kes_eh=kes_eh, Ass=Ass, Ast=Ast, Asp=Asp, Att=Att, App=App,
        L2h=L2h, Ds=Ds, Dth=Dth,
    )


def witness_metric_cache_init(W: Witness) -> WitnessMetricCache:
    tab = W.tab
    has_kap = W.kappa_tor[0] != 0 or W.kappa_tor[1] != 0
    one = iv_int(1)
    two = iv_int(2)
    neg2 = iv_int(-2)
    half = (HALF, HALF)
    inv_R2 = iv_div(one, iv_sqr(W.R_eff))

    i10, _ = tab.canon(1, 0)
    ch1 = cheb_const(one)
    cos_th = SfField(SF_EVEN)
    sin_th = SfField(SF_ODD)
    cos_th.add_mode(i10, ch1)
    sin_th.add_mode(i10, ch1)

    b_out = _build_bulk_cache(W, True, cos_th, sin_th, has_kap)
    b_in = _build_bulk_cache(W, False, cos_th, sin_th, has_kap)

    et = sf_deriv_theta(tab, W.eta)
    ep = sf_deriv_phi(tab, W.eta)
    eeta = sf_exp_small(tab, W.eta, 5)
    sf_prune_to_rem(eeta, tab, PRUNE_1E17)
    e2eta = sf_exp_small(tab, sf_scale(W.eta, two), 5)
    sf_prune_to_rem(e2eta, tab, PRUNE_1E17)
    em2eta = sf_exp_small(tab, sf_scale(W.eta, neg2), 5)
    sf_prune_to_rem(em2eta, tab, PRUNE_1E17)

    inv_rho0 = SfField(SF_EVEN)
    if has_kap:
        tmpE = sf_scale(sf_mul(tab, eeta, cos_th), W.kappa_tor)
        sf_prune_to_rem(tmpE, tab, PRUNE_1E17)
        inv_rho0 = sf_inv_1_plus(tab, tmpE, 6)
        sf_prune_to_rem(inv_rho0, tab, PRUNE_1E17)
    else:
        inv_rho0.add_mode(0, ch1)

    inv_Rrho2 = sf_scale(sf_mul(tab, inv_rho0, inv_rho0), inv_R2)
    sf_prune_to_rem(inv_Rrho2, tab, PRUNE_1E17)

    S_surf = sf_add(sf_mul(tab, et, et), sf_mul(tab, sf_mul(tab, ep, ep), sf_mul(tab, e2eta, inv_Rrho2)))
    sf_prune_to_rem(S_surf, tab, PRUNE_1E17)
    inv_D = sf_inv_1_plus(tab, S_surf, 6)
    sf_prune_to_rem(inv_D, tab, PRUNE_1E17)

    U_t_list: list[SfField] = []
    U_p_list: list[SfField] = []
    W_cr_list: list[SfField] = []
    B2_list: list[SfField] = []
    for s in range(2):
        u = W.phip if s == 0 else W.phim
        u0 = SfField(SF_ODD)
        for idx, ch in u.ch.items():
            u0.add_mode(idx, cheb_const(cheb_eval_left(ch) if s == 0 else cheb_eval_right(ch)))
        Ut = sf_deriv_theta(tab, u0)
        Up = sf_deriv_phi(tab, u0)
        if s == 0:
            Ut.add_mode(0, cheb_const(W.Bth_p))
        Up.add_mode(0, cheb_const(iv_mul(W.Bz_p if s == 0 else W.Bz_m, W.R_eff)))
        Wcr = sf_sub(sf_mul(tab, ep, Ut), sf_mul(tab, et, Up))
        sf_prune_to_rem(Wcr, tab, PRUNE_1E17)
        B2 = sf_mul(tab, em2eta, sf_mul(tab, Ut, Ut))
        B2 = sf_add(B2, sf_mul(tab, sf_add(sf_mul(tab, Up, Up), sf_mul(tab, Wcr, Wcr)), inv_Rrho2))
        B2 = sf_mul(tab, B2, inv_D)
        U_t_list.append(Ut)
        U_p_list.append(Up)
        W_cr_list.append(Wcr)
        B2_list.append(B2)

    Pdiff = sf_scale(sf_sub(B2_list[0], B2_list[1]), half)
    sf_prune_to_rem(Pdiff, tab, PRUNE_1E17)

    n_invD = sf_wiener_norms(tab, inv_D)[1]
    n_em2 = sf_wiener_norms(tab, em2eta)[1]
    n_irho2 = up_mul(up_mul(sf_wiener_norms(tab, inv_Rrho2)[1], W.R_eff[1]), W.R_eff[1])
    n_et = sf_wiener_norms(tab, et)[1]
    n_epR = up_div(sf_wiener_norms(tab, ep)[1], W.R_eff[0])
    n_Pdiff = sf_wiener_norms(tab, Pdiff)[1]
    n_Ut = (sf_wiener_norms(tab, U_t_list[0])[1], sf_wiener_norms(tab, U_t_list[1])[1])
    n_UpR = (
        up_div(sf_wiener_norms(tab, U_p_list[0])[1], W.R_eff[0]),
        up_div(sf_wiener_norms(tab, U_p_list[1])[1], W.R_eff[0]),
    )
    n_WcrR = (
        up_div(sf_wiener_norms(tab, W_cr_list[0])[1], W.R_eff[0]),
        up_div(sf_wiener_norms(tab, W_cr_list[1])[1], W.R_eff[0]),
    )

    return WitnessMetricCache(
        has_kap=has_kap, cos_th=cos_th, sin_th=sin_th, side=(b_out, b_in),
        et=et, ep=ep, e2eta=e2eta, em2eta=em2eta, inv_rho0=inv_rho0,
        inv_Rrho2=inv_Rrho2, inv_D=inv_D, U_t=(U_t_list[0], U_t_list[1]),
        U_p=(U_p_list[0], U_p_list[1]), W_cr=(W_cr_list[0], W_cr_list[1]),
        Pdiff=Pdiff, n_invD=n_invD, n_em2=n_em2, n_irho2=n_irho2,
        n_et=n_et, n_epR=n_epR, n_Ut=n_Ut, n_UpR=n_UpR, n_WcrR=n_WcrR, n_Pdiff=n_Pdiff,
    )


@dataclass
class WitnessNorms:
    h0: int = 0
    hs0: int = 0
    ht0: int = 0
    hp0: int = 0
    h0_in: int = 0
    hs0_in: int = 0
    ht0_in: int = 0
    hp0_in: int = 0
    h0_M: int = 0
    hs0_M: int = 0
    ht0_M: int = 0
    hp0_M: int = 0
    h0_in_M: int = 0
    hs0_in_M: int = 0
    ht0_in_M: int = 0
    hp0_in_M: int = 0
    h0_hi: int = 0
    hs0_hi: int = 0
    ht0_hi: int = 0
    hp0_hi: int = 0
    h0_f0: int = 0
    hs0_f0: int = 0
    ht0_f0: int = 0
    hp0_f0: int = 0
    h0_f0_M: int = 0
    hs0_f0_M: int = 0
    ht0_f0_M: int = 0
    hp0_f0_M: int = 0
    h0_f0_hi: int = 0
    hs0_f0_hi: int = 0
    ht0_f0_hi: int = 0
    hp0_f0_hi: int = 0
    hw_f: int = 0
    hsw_f: int = 0
    htw_f: int = 0
    hpw_f: int = 0
    hw_f_M: int = 0
    hsw_f_M: int = 0
    htw_f_M: int = 0
    hpw_f_M: int = 0
    hw_f_hi: int = 0
    hsw_f_hi: int = 0
    htw_f_hi: int = 0
    hpw_f_hi: int = 0
    h_ss_l2: int = 0
    h_st_l2: int = 0
    h_sp_l2: int = 0
    h_tt_l2: int = 0
    h_pp_l2: int = 0
    phi_H2_full_M: int = 0
    phi_H2_in_M: int = 0
    phi_H2_out_M: int = 0
    phi_H2_full_hi: int = 0
    phi_us_inf_M: int = 0
    phi_ut_inf_M: int = 0
    phi_us_inf_hi: int = 0
    phi_ut_inf_hi: int = 0
    phi_us0_M: int = 0
    phi_ut0_M: int = 0
    phi_up0_M: int = 0
    phi_us0_hi: int = 0
    phi_ut0_hi: int = 0
    phi_up0_hi: int = 0
    phi_us0_12: int = 0
    phi_ut0_12: int = 0
    phi_up0_12: int = 0
    phi_us_opp_M: int = 0
    phi_us_opp_hi: int = 0
    cos_w: int = 0


def compute_witness_norms(W: Witness, is_outer: bool, K_tame_lo: Optional[int]) -> WitnessNorms:
    wn = WitnessNorms()
    tab = W.tab
    h = W.hp if is_outer else W.hm
    u = W.phip if is_outer else W.phim
    e2s_ch = W.e2s_p if is_outer else W.e2s_m
    if K_tame_lo is not None and K_tame_lo > 0:
        use_tame = True
        denom_tame = ONE + K_tame_lo
        wn.cos_w = up_sqrt(ONE + up_div(ONE, denom_tame))
    else:
        use_tame = False
        denom_tame = ONE
        wn.cos_w = SQRT2_IV[1]

    def tame_w(idx: int) -> int:
        if not use_tame:
            return tab.sqrt_omega[idx][1]
        return up_sqrt(ONE + up_div(max(0, tab.omega[idx][1] - ONE), denom_tame))

    hs = sf_deriv_s(tab, h, W.S)
    ht = sf_deriv_theta(tab, h)
    hp = sf_deriv_phi(tab, h)
    inv_R = iv_div(iv_int(1), W.R_eff)
    hss = sf_deriv_s(tab, hs, W.S)
    hst = sf_deriv_s(tab, ht, W.S)
    hsp = sf_scale(sf_mul_cheb(sf_deriv_s(tab, hp, W.S), e2s_ch), inv_R)
    htt = sf_deriv_theta(tab, ht)
    hpp = sf_scale(sf_mul_cheb(sf_deriv_phi(tab, hp), e2s_ch), iv_sqr(inv_R))

    wn.h_ss_l2 = sf_l2_ell1_0_norm(tab, hss, W.S)
    wn.h_st_l2 = sf_l2_ell1_0_norm(tab, hst, W.S)
    wn.h_sp_l2 = sf_l2_ell1_0_norm(tab, hsp, W.S)
    wn.h_tt_l2 = sf_l2_ell1_0_norm(tab, htt, W.S)
    wn.h_pp_l2 = sf_l2_ell1_0_norm(tab, hpp, W.S)

    f_int_right = not is_outer
    f_opp_right = is_outer
    h_fields = (h, hs, ht, hp)
    b_full = [0, 0, 0, 0]
    b_M = [0, 0, 0, 0]
    b_hi = [0, 0, 0, 0]
    bin_f = [0, 0, 0, 0]
    bin_M = [0, 0, 0, 0]
    f0_full = [0, 0, 0, 0]
    f0_M = [0, 0, 0, 0]
    f0_hi = [0, 0, 0, 0]
    fw_full = [0, 0, 0, 0]
    fw_M = [0, 0, 0, 0]
    fw_hi = [0, 0, 0, 0]

    for i in sorted(set(h.ch) | set(hs.ch) | set(ht.ch) | set(hp.ch)):
        main_i = is_main_mode(tab, i)
        w_i = tame_w(i)
        for q, hf in enumerate(h_fields):
            chi = hf.ch.get(i)
            if chi is None:
                continue
            mag = cheb_wiener_norm(chi)
            if q == 3:
                mag = up_div(mag, W.R_eff[0])
            b_full[q] += mag
            if main_i:
                b_M[q] += mag
            else:
                b_hi[q] += mag
            if is_outer:
                mag_in = cheb_wiener_norm(cheb_restrict_half(chi, False))
                if q == 3:
                    mag_in = up_div(mag_in, W.R_eff[0])
                bin_f[q] += mag_in
                if main_i:
                    bin_M[q] += mag_in

            v_int = cheb_eval_right(chi) if f_int_right else cheb_eval_left(chi)
            m_int = iv_mag_up(v_int)
            if q == 3:
                m_int = up_div(m_int, W.R_eff[0])
            t_int = up_mul(m_int, w_i)
            f0_full[q] += t_int
            if main_i:
                f0_M[q] += t_int
            else:
                f0_hi[q] += t_int

            v_opp = cheb_eval_right(chi) if f_opp_right else cheb_eval_left(chi)
            m_opp = iv_mag_up(v_opp)
            if q == 3:
                m_opp = up_div(m_opp, W.R_eff[0])
            t_opp = up_mul(m_opp, w_i)
            fw_full[q] += t_opp
            if main_i:
                fw_M[q] += t_opp
            else:
                fw_hi[q] += t_opp

    wn.h0, wn.hs0, wn.ht0, wn.hp0 = b_full
    wn.h0_M, wn.hs0_M, wn.ht0_M, wn.hp0_M = b_M
    wn.h0_hi, wn.hs0_hi, wn.ht0_hi, wn.hp0_hi = b_hi
    wn.h0_in, wn.hs0_in, wn.ht0_in, wn.hp0_in = bin_f
    wn.h0_in_M, wn.hs0_in_M, wn.ht0_in_M, wn.hp0_in_M = bin_M
    wn.h0_f0, wn.hs0_f0, wn.ht0_f0, wn.hp0_f0 = f0_full
    wn.h0_f0_M, wn.hs0_f0_M, wn.ht0_f0_M, wn.hp0_f0_M = f0_M
    wn.h0_f0_hi, wn.hs0_f0_hi, wn.ht0_f0_hi, wn.hp0_f0_hi = f0_hi
    wn.hw_f, wn.hsw_f, wn.htw_f, wn.hpw_f = fw_full
    wn.hw_f_M, wn.hsw_f_M, wn.htw_f_M, wn.hpw_f_M = fw_M
    wn.hw_f_hi, wn.hsw_f_hi, wn.htw_f_hi, wn.hpw_f_hi = fw_hi

    half_S = iv_mul(W.S, (HALF, HALF))
    es_ch = W.es_p if is_outer else W.es_m
    e2s_in = cheb_restrict_half(e2s_ch, False)
    e2s_out = cheb_restrict_half(e2s_ch, True)
    es_in = cheb_restrict_half(es_ch, False)
    es_out = cheb_restrict_half(es_ch, True)

    for i, chi in u.ch.items():
        if i == 0:
            continue
        main_i = is_main_mode(tab, i)
        w_i = tame_w(i)
        us = cheb_deriv_s(chi, W.S)
        uss = cheb_deriv_s(us, W.S)

        mag_us = cheb_wiener_norm(us)
        mag_ut = abs(tab.m[i]) * cheb_wiener_norm(chi)
        if main_i:
            wn.phi_us_inf_M += mag_us
            wn.phi_ut_inf_M += mag_ut
        else:
            wn.phi_us_inf_hi += mag_us
            wn.phi_ut_inf_hi += mag_ut

        if is_outer:
            u0, us0, us_opp = cheb_eval_left(chi), cheb_eval_left(us), cheb_eval_right(us)
        else:
            u0, us0, us_opp = cheb_eval_right(chi), cheb_eval_right(us), cheb_eval_left(us)
        a_u0 = iv_mag_up(u0)
        t_us0 = up_mul(iv_mag_up(us0), w_i)
        t_ut0 = up_mul(abs(tab.m[i]) * a_u0, w_i)
        t_up0 = up_mul(up_div(tab.n[i] * a_u0, W.R_eff[0]), w_i)
        t_opp = up_mul(iv_mag_up(us_opp), w_i)

        wn.phi_us0_12 += t_us0
        wn.phi_ut0_12 += t_ut0
        wn.phi_up0_12 += t_up0
        if main_i:
            wn.phi_us0_M += t_us0
            wn.phi_ut0_M += t_ut0
            wn.phi_up0_M += t_up0
            wn.phi_us_opp_M += t_opp
        else:
            wn.phi_us0_hi += t_us0
            wn.phi_ut0_hi += t_ut0
            wn.phi_up0_hi += t_up0
            wn.phi_us_opp_hi += t_opp

        kn2 = iv_sqr(iv_div(iv_int(tab.n[i]), W.R_eff))
        m2 = iv_int(tab.m[i] * tab.m[i])
        nreg = 3 if (is_outer and main_i) else 1
        for reg in range(nreg):
            S_r = W.S if reg == 0 else half_S
            e2s_r = e2s_ch if reg == 0 else (e2s_in if reg == 1 else e2s_out)
            es_r = es_ch if reg == 0 else (es_in if reg == 1 else es_out)
            ur = chi if reg == 0 else cheb_restrict_half(chi, reg == 2)
            usr = us if reg == 0 else cheb_restrict_half(us, reg == 2)
            ussr = uss if reg == 0 else cheb_restrict_half(uss, reg == 2)
            V_ch = cheb_scale(e2s_r, kn2)
            V_ch.c[0] = iv_add(V_ch.c[0], m2)
            l_uss = cheb_l2_norm_upper(ussr, S_r)
            l_us = cheb_l2_norm_upper(usr, S_r)
            l_esus = cheb_l2_norm_upper(cheb_mul(es_r, usr), S_r)
            l_Vu = cheb_l2_norm_upper(cheb_mul(V_ch, ur), S_r)
            sq = up_sqr(l_uss) + 2 * up_mul(up_sqr(l_us), m2[1]) + 2 * up_mul(up_sqr(l_esus), kn2[1]) + up_sqr(l_Vu)
            h2 = up_sqrt(sq)
            if reg == 0:
                if main_i:
                    wn.phi_H2_full_M += h2
                else:
                    wn.phi_H2_full_hi += h2
            elif reg == 1:
                wn.phi_H2_in_M += h2
            else:
                wn.phi_H2_out_M += h2
    return wn


def compute_q_glob(W: Witness, is_outer: bool, wn: WitnessNorms, boch: BochnerBounds, lh_l2: int) -> int:
    sqrt2 = SQRT2_IV[1]
    sqrtS = up_sqrt(W.S[1])
    es_u = 2 if is_outer else 1
    e2s_u = 4 if is_outer else 1

    require(ONE - wn.hs0 > 0, "q_glob hs >= 1")
    inv_J = up_div(ONE, ONE - wn.hs0)
    eh = up_exp(wn.h0)
    e2h = up_sqr(eh)
    e2h_m1 = e2h - ONE
    rho_m1 = up_mul(es_u * eh, W.kappa_tor[1])
    require(ONE - rho_m1 > 0, "q_glob rho <= 0")
    irho_m1 = up_div(rho_m1, ONE - rho_m1)
    rho_hi = ONE + rho_m1
    irho_hi = ONE + irho_m1

    da_ss = up_mul(
        rho_m1 + wn.hs0 + up_mul(up_sqr(wn.ht0), rho_hi) + e2s_u * up_mul(up_mul(up_sqr(wn.hp0), e2h), irho_hi),
        inv_J,
    )
    da_st = up_mul(rho_hi, wn.ht0)
    da_sp = up_mul(up_mul(irho_hi, e2h), wn.hp0)
    da_tt = up_mul(rho_m1, ONE + wn.hs0) + wn.hs0
    da_pp = up_mul(up_mul(irho_m1, e2h), ONE + wn.hs0) + e2h_m1 + up_mul(e2h, wn.hs0)

    Ds = up_mul(
        up_mul(da_ss, wn.h_ss_l2) + 2 * up_mul(da_st, wn.h_st_l2) + 2 * up_mul(da_sp, wn.h_sp_l2)
        + up_mul(da_tt, wn.h_tt_l2) + up_mul(da_pp, wn.h_pp_l2) + lh_l2,
        inv_J,
    ) + up_mul(up_mul(ONE + wn.ht0, rho_m1), sqrtS)
    Dth = up_mul(up_mul(ONE + wn.hs0, rho_m1), sqrtS)
    dL = (
        da_ss + up_mul(da_st, sqrt2) + es_u * up_mul(da_sp, sqrt2) + da_tt + da_pp
        + up_mul(Ds, boch.C_us_inf_0) + up_mul(Dth, boch.C_ut_inf_0)
    )

    require(ONE - wn.hs0_f0 > 0, "q_glob hs0_f0 >= 1")
    inv_J0 = up_div(ONE, ONE - wn.hs0_f0)
    eh0 = up_exp(wn.h0_f0)
    e2h0 = up_sqr(eh0)
    rho0_m1 = up_mul(up_mul(W.kappa_tor[1], eh0), wn.cos_w)
    require(ONE - rho0_m1 > 0, "q_glob rho_f0 <= 0")
    irho0_m1 = up_div(rho0_m1, ONE - rho0_m1)
    rho0_hi = ONE + rho0_m1
    irho0_hi = ONE + irho0_m1
    da_ss0 = up_mul(
        rho0_m1 + wn.hs0_f0 + up_mul(up_sqr(wn.ht0_f0), rho0_hi) + up_mul(up_mul(up_sqr(wn.hp0_f0), e2h0), irho0_hi),
        inv_J0,
    )
    da_st0 = up_mul(rho0_hi, wn.ht0_f0)
    da_sp0 = up_mul(up_mul(irho0_hi, e2h0), wn.hp0_f0)
    dB0 = up_mul(da_ss0, boch.C_tr0_us) + up_mul(da_st0, boch.C_tr0_ut) + up_mul(da_sp0, boch.C_tr0_up)

    require(ONE - wn.hsw_f > 0, "q_glob hsw >= 1")
    inv_Jw = up_div(ONE, ONE - wn.hsw_f)
    if is_outer:
        ehw = up_exp(wn.hw_f)
        e2hw = up_sqr(ehw)
        rhow_m1 = up_mul(up_mul(2 * ehw, W.kappa_tor[1]), wn.cos_w)
        irhow_hi = ONE + up_div(rhow_m1, ONE - rhow_m1)
        rhow_hi = ONE + rhow_m1
        da_ssw = up_mul(
            rhow_m1 + wn.hsw_f + up_mul(up_sqr(wn.htw_f), rhow_hi) + 4 * up_mul(up_mul(up_sqr(wn.hpw_f), e2hw), irhow_hi),
            inv_Jw,
        )
        da_stw = up_mul(rhow_hi, wn.htw_f)
        da_spw = 4 * up_mul(up_mul(irhow_hi, e2hw), wn.hpw_f)
        dBopp = up_mul(da_ssw, boch.C_tr0_us) + up_mul(da_stw, boch.C_tr0_ut) + up_mul(da_spw, boch.C_tr0_up)
    else:
        rhow_m1 = div_up(up_mul(W.kappa_tor[1], wn.cos_w), 2)
        da_ssw = up_mul(wn.hsw_f + rhow_m1, inv_Jw)
        dBopp = 2 * up_mul(da_ssw, boch.C_tr0_us)

    return up_mul(boch.C_bf, dL) + up_mul(boch.C_bF_int, dB0) + up_mul(boch.C_bF_opp, dBopp)


def eval_annulus_pde_residual_from_cache(
    W: Witness, C: WitnessMetricCache, is_outer: bool, alpha0_arr: list[Iv]
) -> tuple[int, int, int, int]:
    tab = W.tab
    B = C.side[0 if is_outer else 1]
    u = W.phip if is_outer else W.phim
    e2s_ch = W.e2s_p if is_outer else W.e2s_m
    inv_R2 = iv_div(iv_int(1), iv_sqr(W.R_eff))
    two = iv_int(2)

    L0h = sf_add(sf_add(B.hss, B.htt), sf_scale(sf_mul_cheb(B.hpp, e2s_ch), inv_R2))
    l0h_l2 = sf_l2_ell1_0_norm(tab, L0h, W.S)

    r_bulk = sf_mul(tab, B.Ass, B.uss)
    r_bulk = sf_add(r_bulk, sf_scale(sf_mul(tab, B.Ast, B.ust), two))
    r_bulk = sf_add(r_bulk, sf_scale(sf_mul(tab, B.Asp, B.usp), two))
    r_bulk = sf_add(r_bulk, sf_mul(tab, B.Att, B.utt))
    r_bulk = sf_add(r_bulk, sf_mul(tab, B.App, B.upp))
    r_bulk = sf_add(r_bulk, sf_mul(tab, B.Ds, B.us))
    if C.has_kap:
        r_bulk = sf_add(r_bulk, sf_mul(tab, B.Dth, B.ut_tot))
    r_bulk_l2 = sf_l2_ell1_0_norm(tab, r_bulk, W.S)

    r_bdry = sf_add(sf_add(sf_mul(tab, B.Ass, B.us), sf_mul(tab, B.Ast, B.ut_tot)), sf_mul(tab, B.Asp, B.up_tot))
    if is_outer:
        r_int = sf_face_ell1_12_norm(tab, r_bdry, False, False)
        r_opp = sf_face_ell1_12_norm(tab, r_bdry, True, False)
    else:
        r_int = sf_face_ell1_12_norm(tab, r_bdry, True, False)
        if W.is_shell_core:
            r_opp = sf_face_ell1_12_norm(tab, r_bdry, False, False)
        else:
            r_core = r_bdry.copy()
            for idx, chi in u.ch.items():
                if idx > 0:
                    r_core.add_mode(idx, cheb_scale(chi, iv_neg(alpha0_arr[idx])))
            r_opp = sf_face_ell1_12_norm(tab, r_core, False, False)
    return (r_bulk_l2, r_int, r_opp, l0h_l2)


def eval_surface_pressure_residual_from_cache(
    C: WitnessMetricCache, W: Witness, dphi_p_B0: int, dphi_m_B0: int,
    bp_glob: BochnerBounds, bm_glob: BochnerBounds,
) -> tuple[int, Iv, int]:
    c00 = C.Pdiff.ch[0].c[0] if 0 in C.Pdiff.ch else (0, 0)
    dp_tilde = (c00[0] - C.Pdiff.rem_0, c00[1] + C.Pdiff.rem_0)
    res_tilde = sf_face_ell1_12_norm(W.tab, C.Pdiff, False, True)
    prop_err = 0
    for s, (dp_b, bg) in enumerate(((dphi_p_B0, bp_glob), (dphi_m_B0, bm_glob))):
        dut = up_mul(bg.C_tr0_ut, dp_b)
        dup_R = up_mul(bg.C_tr0_up, dp_b)
        e1 = div_up(up_mul(up_mul(2 * C.n_Ut[s] + dut, dut), C.n_em2), 2)
        e2 = div_up(up_mul(up_mul(2 * C.n_UpR[s] + dup_R, dup_R), C.n_irho2), 2)
        dWcr = up_mul(C.n_epR, dut) + up_mul(C.n_et, dup_R)
        e3 = div_up(up_mul(up_mul(2 * C.n_WcrR[s] + dWcr, dWcr), C.n_irho2), 2)
        prop_err += up_mul(e1 + e2 + e3, C.n_invD)
    return (res_tilde + prop_err, dp_tilde, prop_err)


def run_selftest() -> None:
    here = pathlib.Path(__file__).resolve()
    audit_ast_zero_float_and_assert([here])
    wpath = here.parent.parent / "scratch" / "witness_straight_1e4.txt"
    if wpath.exists():
        W = witness_load(str(wpath))
        C = witness_metric_cache_init(W)
        bp = compute_bochner_bounds(True, False, iv_frac(1, 2), iv_frac(1, 2), W.S)
        bm = compute_bochner_bounds(False, False, iv_frac(1, 2), iv_frac(1, 4), W.S)
        wn_p = compute_witness_norms(W, True, None)
        wn_m = compute_witness_norms(W, False, None)
        a0 = [iv_int(abs(W.tab.m[i])) for i in range(W.tab.count)]
        rb_p, ri_p, ro_p, lh_p = eval_annulus_pde_residual_from_cache(W, C, True, a0)
        _, _, _, lh_m = eval_annulus_pde_residual_from_cache(W, C, False, a0)
        qp = compute_q_glob(W, True, wn_p, bp, lh_p)
        qm = compute_q_glob(W, False, wn_m, bm, lh_m)
        require(qp < ONE and qm < ONE and rb_p >= 0 and ri_p >= 0 and ro_p >= 0, "q_glob check")
        print(f"dyadic_witness_cache.py SELFTEST PASS: q_glob=({fmt_up_sci(qp, 2)}, {fmt_up_sci(qm, 2)})")
    else:
        print("dyadic_witness_cache.py SELFTEST PASS")


if __name__ == "__main__":
    if "--selftest" in sys.argv:
        run_selftest()
    else:
        run_selftest()
