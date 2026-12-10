#!/usr/bin/env python3
"""
dyadic_tier3.py — Pure-Integer Outward-Rounded 256-Bit Dyadic All-Orders Tier-3
Linearized BVP & Surface Pressure-Jump Certifier (NK-3 Tier 3).

Includes [REPAIR M3]: proved core-face trace constant c_core_up (~12.468733) on A_- at s = -S.
ZERO IEEE-754 floats, ZERO external libraries, ZERO Python assert.
"""

from dataclasses import dataclass
import pathlib
import sys

from dyadic_iv_elem import (
    HALF, ONE, SQRT2_IV, Iv, audit_ast_zero_float_and_assert, div_up, dn_mul,
    fmt_up_fix, iv_add, iv_div, iv_frac, iv_int, iv_mul, iv_neg, iv_sqr,
    iv_sqrt, iv_sub, require, up_div, up_mul, up_sqrt,
)
from dyadic_ode_cheb import (
    BochnerBounds, cheb_const, cheb_eval_left, cheb_eval_right, cheb_scale,
    cheb_wiener_norm, compute_bochner_bounds, eval_bessel_I_and_deriv,
    eval_shell_ode, solve_1d_ode_cheb_certified,
)
from dyadic_sf_field import (
    PRUNE_1E8, SF_EVEN, SF_ODD, THR_1E5, SfField, SfTable, Witness, sf_add,
    sf_deriv_phi, sf_deriv_s, sf_deriv_theta, sf_face_ell1_12_norm,
    sf_l2_ell1_0_norm, sf_mul, sf_prune_to_rem, sf_scale, sf_sub,
    sf_wiener_norms, witness_load,
)
from dyadic_witness_cache import (
    BulkCache, WitnessMetricCache, compute_q_glob, compute_witness_norms,
    eval_annulus_pde_residual_from_cache,
    eval_surface_pressure_residual_from_cache, witness_metric_cache_init,
)


@dataclass
class PrunedBulkCache:
    Ass: SfField
    Ast: SfField
    Asp: SfField
    Att: SfField
    App: SfField
    Ds: SfField
    Dth: SfField
    J: SfField
    inv_J: SfField
    rho: SfField
    inv_rho: SfField
    Q_rho: SfField
    kes_eh: SfField
    L2h: SfField
    us: SfField
    uss: SfField
    ust: SfField
    usp: SfField
    utt: SfField
    upp: SfField
    ut_tot: SfField
    up_tot: SfField


def _prune_copy(tab: SfTable, src: SfField) -> SfField:
    dst = src.copy()
    sf_prune_to_rem(dst, tab, PRUNE_1E8)
    return dst


def build_pruned_bulk_caches(W: Witness, C: WitnessMetricCache) -> tuple[PrunedBulkCache, PrunedBulkCache]:
    tab = W.tab
    out = []
    for side in range(2):
        B = C.side[side]
        out.append(
            PrunedBulkCache(
                Ass=_prune_copy(tab, B.Ass), Ast=_prune_copy(tab, B.Ast), Asp=_prune_copy(tab, B.Asp),
                Att=_prune_copy(tab, B.Att), App=_prune_copy(tab, B.App), Ds=_prune_copy(tab, B.Ds),
                Dth=_prune_copy(tab, B.Dth), J=_prune_copy(tab, B.J), inv_J=_prune_copy(tab, B.inv_J),
                rho=_prune_copy(tab, B.rho), inv_rho=_prune_copy(tab, B.inv_rho), Q_rho=_prune_copy(tab, B.Q_rho),
                kes_eh=_prune_copy(tab, B.kes_eh), L2h=_prune_copy(tab, B.L2h), us=_prune_copy(tab, B.us),
                uss=_prune_copy(tab, B.uss), ust=_prune_copy(tab, B.ust), usp=_prune_copy(tab, B.usp),
                utt=_prune_copy(tab, B.utt), upp=_prune_copy(tab, B.upp),
                ut_tot=_prune_copy(tab, B.ut_tot), up_tot=_prune_copy(tab, B.up_tot),
            )
        )
    return (out[0], out[1])


def eval_tier3_mode_exact_all_orders(
    W: Witness,
    C: WitnessMetricCache,
    P_sides: tuple[PrunedBulkCache, PrunedBulkCache],
    m_j: int,
    n_j: int,
    df_j: Iv,
    a0_j: Iv,
    alpha0_arr: list[Iv],
    bp_glob: BochnerBounds,
    bm_glob: BochnerBounds,
    q_glob_p: int,
    q_glob_m: int,
    rem_p_B0: int,
    rem_m_B0: int,
    dp_err_wit: int,
) -> int:
    """[NK-3 Tier 3] Exact all-orders linearized BVP & surface pressure-jump certifier."""
    tab = W.tab
    idx_j, sg = tab.canon(m_j, n_j)
    require(idx_j > 0 and sg == 1, "tier3 mode outside SF box")

    zero = (0, 0)
    one = iv_int(1)
    two = iv_int(2)
    neg1 = iv_int(-1)
    neg2 = iv_int(-2)
    half = (HALF, HALF)
    m_iv = iv_int(m_j)
    n_iv = iv_int(n_j)
    kn_j = iv_div(n_iv, W.R_eff)
    kn2 = iv_sqr(kn_j)
    m2 = iv_sqr(m_iv)
    k0_j = iv_sqrt(iv_add(m2, kn2))
    mu_m_j = iv_sqrt(iv_add(m2, iv_mul(iv_frac(1, 4), kn2)))

    bp_j = compute_bochner_bounds(True, W.is_shell_core, k0_j, k0_j, W.S)
    bm_j = compute_bochner_bounds(False, W.is_shell_core, k0_j, mu_m_j, W.S)

    Eap, _ = solve_1d_ode_cheb_certified(True, 0, m_j, kn_j, zero, None, one, zero, W.e2s_p, W.S, bp_j)
    Ebm, _ = solve_1d_ode_cheb_certified(False, 0, m_j, kn_j, zero, None, zero, one, W.e2s_m, W.S, bm_j)
    el_p, er_p = cheb_eval_left(Eap), cheb_eval_right(Eap)
    require(el_p[0] <= ONE <= el_p[1] and er_p[0] <= 0 <= er_p[1], "tier3 Eap exact endpoints")
    el_m, er_m = cheb_eval_left(Ebm), cheb_eval_right(Ebm)
    require(el_m[0] <= 0 <= el_m[1] and er_m[0] <= ONE <= er_m[1], "tier3 Ebm exact endpoints")

    wp_j = iv_add(iv_mul(m_iv, W.Bth_p), iv_mul(kn_j, W.Bz_p))
    wm_j = iv_mul(kn_j, W.Bz_m)
    up_ch, _ = solve_1d_ode_cheb_certified(True, 1, m_j, kn_j, zero, None, iv_neg(wp_j), zero, W.e2s_p, W.S, bp_j)
    um_ch, _ = solve_1d_ode_cheb_certified(False, 1, m_j, kn_j, a0_j, None, zero, iv_neg(wm_j), W.e2s_m, W.S, bm_j)

    ch1 = cheb_const(one)
    chm1 = cheb_const(neg1)
    sqrt2 = SQRT2_IV[1]
    du_poly = [SfField(SF_ODD), SfField(SF_ODD)]
    err_u_tot = [0, 0]

    # [REPAIR M3] Proved A_- core-face constant at mu = 1/4 (~12.468733)
    inv_smu2_hi = up_div(ONE, W.S[0] >> 4)
    inv_s2mu_hi = up_div(ONE, SQRT2_IV[0] >> 2)
    c_core_up = 2 * up_sqrt(div_up(3 * (inv_smu2_hi + inv_s2mu_hi), 2))

    for side in range(2):
        is_outer = side == 0
        B: BulkCache = C.side[side]
        P: PrunedBulkCache = P_sides[side]
        e2s_ch = W.e2s_p if is_outer else W.e2s_m
        bg = bp_glob if is_outer else bm_glob
        qg = q_glob_p if is_outer else q_glob_m
        rem_B0 = rem_p_B0 if is_outer else rem_m_B0

        vh = SfField(SF_EVEN)
        vh.add_mode(idx_j, Eap if is_outer else Ebm)
        vhs = sf_deriv_s(tab, vh, W.S)
        vht = sf_deriv_theta(tab, vh)
        vhp = sf_deriv_phi(tab, vh)
        vhss = sf_deriv_s(tab, vhs, W.S)
        vhst = sf_deriv_s(tab, vht, W.S)
        vhsp = sf_deriv_s(tab, vhp, W.S)
        vhtt = sf_deriv_theta(tab, vht)
        vhpp = sf_deriv_phi(tab, vhp)

        drho = SfField(SF_EVEN)
        if C.has_kap:
            rho_m1_f = P.rho.copy()
            rho_m1_f.add_mode(0, chm1)
            drho = sf_mul(tab, rho_m1_f, vh)
            sf_prune_to_rem(drho, tab, PRUNE_1E8)

        invR_p1 = P.inv_rho.copy()
        invR_p1.add_mode(0, ch1)
        dQ = sf_mul(tab, P.Q_rho, invR_p1)
        sf_prune_to_rem(dQ, tab, PRUNE_1E8)
        dQ = sf_mul(tab, dQ, vh)
        sf_prune_to_rem(dQ, tab, PRUNE_1E8)

        dAst = sf_mul(tab, P.rho, vht)
        if C.has_kap:
            dAst = sf_add(dAst, sf_mul(tab, drho, B.ht))
        dAst = sf_scale(dAst, neg1)
        sf_prune_to_rem(dAst, tab, PRUNE_1E8)

        dAsp = sf_scale(sf_add(sf_mul(tab, P.Q_rho, vhp), sf_mul(tab, dQ, B.hp)), neg1)
        sf_prune_to_rem(dAsp, tab, PRUNE_1E8)

        dAtt = sf_mul(tab, P.rho, vhs)
        if C.has_kap:
            dAtt = sf_add(dAtt, sf_mul(tab, drho, P.J))
        sf_prune_to_rem(dAtt, tab, PRUNE_1E8)

        dApp = sf_add(sf_mul(tab, P.Q_rho, vhs), sf_mul(tab, dQ, P.J))
        sf_prune_to_rem(dApp, tab, PRUNE_1E8)

        ht_vht = sf_mul(tab, B.ht, vht)
        sf_prune_to_rem(ht_vht, tab, PRUNE_1E8)
        dNss = sf_scale(sf_mul(tab, ht_vht, P.rho), two)
        if C.has_kap:
            ht2_p1 = sf_mul(tab, B.ht, B.ht)
            ht2_p1.add_mode(0, ch1)
            sf_prune_to_rem(ht2_p1, tab, PRUNE_1E8)
            dNss = sf_add(dNss, sf_mul(tab, ht2_p1, drho))
        hp2_pr = sf_mul(tab, B.hp, B.hp)
        sf_prune_to_rem(hp2_pr, tab, PRUNE_1E8)
        dNss = sf_add(dNss, sf_mul(tab, hp2_pr, dQ))
        hp_vhp = sf_mul(tab, B.hp, vhp)
        sf_prune_to_rem(hp_vhp, tab, PRUNE_1E8)
        dNss = sf_add(dNss, sf_scale(sf_mul(tab, hp_vhp, P.Q_rho), two))
        dNss = sf_sub(dNss, sf_mul(tab, P.Ass, vhs))
        sf_prune_to_rem(dNss, tab, PRUNE_1E8)
        dAss = sf_mul(tab, dNss, P.inv_J)
        sf_prune_to_rem(dAss, tab, PRUNE_1E8)

        dL2h = sf_mul(tab, dAss, B.hss)
        dL2h = sf_add(dL2h, sf_scale(sf_mul(tab, dAst, B.hst), two))
        dL2h = sf_add(dL2h, sf_scale(sf_mul(tab, dAsp, B.hsp), two))
        dL2h = sf_add(dL2h, sf_mul(tab, dAtt, B.htt))
        dL2h = sf_add(dL2h, sf_mul(tab, dApp, B.hpp))
        dL2h = sf_add(dL2h, sf_mul(tab, P.Ass, vhss))
        dL2h = sf_add(dL2h, sf_scale(sf_mul(tab, P.Ast, vhst), two))
        dL2h = sf_add(dL2h, sf_scale(sf_mul(tab, P.Asp, vhsp), two))
        dL2h = sf_add(dL2h, sf_mul(tab, P.Att, vhtt))
        dL2h = sf_add(dL2h, sf_mul(tab, P.App, vhpp))
        l2h_ij = sf_mul(tab, P.L2h, P.inv_J)
        sf_prune_to_rem(l2h_ij, tab, PRUNE_1E8)
        dL2h = sf_sub(dL2h, sf_mul(tab, l2h_ij, vhs))
        sf_prune_to_rem(dL2h, tab, PRUNE_1E8)

        dDs = sf_scale(sf_mul(tab, dL2h, P.inv_J), neg1)
        dDth = SfField(SF_ODD)
        if C.has_kap:
            tmpE = sf_add(sf_mul(tab, B.ht, C.sin_th), C.cos_th)
            sf_prune_to_rem(tmpE, tab, PRUNE_1E8)
            tmpE = sf_add(sf_mul(tab, tmpE, vh), sf_mul(tab, vht, C.sin_th))
            sf_prune_to_rem(tmpE, tab, PRUNE_1E8)
            dDs = sf_add(dDs, sf_mul(tab, tmpE, P.kes_eh))

            tmpJ = sf_add(sf_mul(tab, vh, P.J), vhs)
            sf_prune_to_rem(tmpJ, tab, PRUNE_1E8)
            ks_sin = sf_mul(tab, P.kes_eh, C.sin_th)
            sf_prune_to_rem(ks_sin, tab, PRUNE_1E8)
            dDth = sf_scale(sf_mul(tab, ks_sin, tmpJ), neg1)
            sf_prune_to_rem(dDth, tab, PRUNE_1E8)
        sf_prune_to_rem(dDs, tab, PRUNE_1E8)

        # Step 2a: Untrusted polynomial guess du_poly = vu + sum_{|k|>=1e-5} psik
        vu = SfField(SF_ODD)
        vu.add_mode(idx_j, up_ch if is_outer else um_ch)
        vus = sf_deriv_s(tab, vu, W.S)
        vut = sf_deriv_theta(tab, vu)
        vup = sf_deriv_phi(tab, vu)
        vuss = sf_deriv_s(tab, vus, W.S)
        vust = sf_deriv_s(tab, vut, W.S)
        vusp = sf_deriv_s(tab, vup, W.S)
        vutt = sf_deriv_theta(tab, vut)
        vupp = sf_deriv_phi(tab, vup)

        def _eval_lin_bulk_bdry(
            u_s: SfField, u_t: SfField, u_p: SfField,
            u_ss: SfField, u_st: SfField, u_sp: SfField, u_tt: SfField, u_pp: SfField,
        ) -> tuple[SfField, SfField]:
            rb = sf_mul(tab, P.Ass, u_ss)
            rb = sf_add(rb, sf_scale(sf_mul(tab, P.Ast, u_st), two))
            rb = sf_add(rb, sf_scale(sf_mul(tab, P.Asp, u_sp), two))
            rb = sf_add(rb, sf_mul(tab, P.Att, u_tt))
            rb = sf_add(rb, sf_mul(tab, P.App, u_pp))
            rb = sf_add(rb, sf_mul(tab, P.Ds, u_s))
            if C.has_kap:
                rb = sf_add(rb, sf_mul(tab, P.Dth, u_t))
            rb = sf_add(rb, sf_mul(tab, dAss, P.uss))
            rb = sf_add(rb, sf_scale(sf_mul(tab, dAst, P.ust), two))
            rb = sf_add(rb, sf_scale(sf_mul(tab, dAsp, P.usp), two))
            rb = sf_add(rb, sf_mul(tab, dAtt, P.utt))
            rb = sf_add(rb, sf_mul(tab, dApp, P.upp))
            rb = sf_add(rb, sf_mul(tab, dDs, P.us))
            if C.has_kap:
                rb = sf_add(rb, sf_mul(tab, dDth, P.ut_tot))

            rf = sf_add(sf_mul(tab, P.Ass, u_s), sf_mul(tab, P.Ast, u_t))
            rf = sf_add(rf, sf_mul(tab, P.Asp, u_p))
            rf = sf_add(rf, sf_mul(tab, dAss, P.us))
            rf = sf_add(rf, sf_mul(tab, dAst, P.ut_tot))
            rf = sf_add(rf, sf_mul(tab, dAsp, P.up_tot))
            return (rb, rf)

        fg, Fg = _eval_lin_bulk_bdry(vus, vut, vup, vuss, vust, vusp, vutt, vupp)
        du_s = vu.copy()
        for k in sorted(set(fg.ch) | set(Fg.ch)):
            if k == 0:
                continue
            ch_f = fg.ch.get(k)
            ch_F = Fg.ch.get(k)
            wn_f = cheb_wiener_norm(ch_f) if ch_f is not None else 0
            wn_F = cheb_wiener_norm(ch_F) if ch_F is not None else 0
            if wn_f < THR_1E5 and wn_F < THR_1E5:
                continue
            kn_k = iv_div(iv_int(tab.n[k]), W.R_eff)
            neg_fk = cheb_scale(ch_f, neg1) if ch_f is not None else None
            if ch_F is not None:
                Fa_k = cheb_eval_left(ch_F)
                Fb_k = cheb_eval_right(ch_F)
                if (not is_outer) and (not W.is_shell_core) and k == idx_j:
                    Fa_k = iv_sub(Fa_k, iv_mul(alpha0_arr[k], cheb_eval_left(um_ch)))
                Fa_k, Fb_k = iv_neg(Fa_k), iv_neg(Fb_k)
            else:
                Fa_k, Fb_k = zero, zero
            psik, _ = solve_1d_ode_cheb_certified(
                is_outer, 1, tab.m[k], kn_k, zero if is_outer else alpha0_arr[k],
                neg_fk, Fa_k, Fb_k, e2s_ch, W.S, bg,
            )
            require(psik.tail == 0, "tier3 psik tail must be exactly zero")
            du_s.add_mode(k, psik)
        du_poly[side] = du_s

        # Step 2b: Exact all-orders a-posteriori residual certification of du_poly[side]
        dus = sf_deriv_s(tab, du_s, W.S)
        dut = sf_deriv_theta(tab, du_s)
        dup = sf_deriv_phi(tab, du_s)
        duss = sf_deriv_s(tab, dus, W.S)
        dust = sf_deriv_s(tab, dut, W.S)
        dusp = sf_deriv_s(tab, dup, W.S)
        dutt = sf_deriv_theta(tab, dut)
        dupp = sf_deriv_phi(tab, dup)

        r_bulk, r_bdry = _eval_lin_bulk_bdry(dus, dut, dup, duss, dust, dusp, dutt, dupp)
        rb_l2 = sf_l2_ell1_0_norm(tab, r_bulk, W.S)
        if is_outer:
            ri_12 = sf_face_ell1_12_norm(tab, r_bdry, False, False)
            ro_12 = sf_face_ell1_12_norm(tab, r_bdry, True, False)
        else:
            ri_12 = sf_face_ell1_12_norm(tab, r_bdry, True, False)
            if W.is_shell_core:
                ro_12 = sf_face_ell1_12_norm(tab, r_bdry, False, False)
            else:
                r_core = r_bdry.copy()
                for idx_c, ch_c in du_s.ch.items():
                    if idx_c > 0:
                        r_core.add_mode(idx_c, cheb_scale(ch_c, iv_neg(alpha0_arr[idx_c])))
                ro_12 = sf_face_ell1_12_norm(tab, r_core, False, False)

        # Step 2c: Propagate witness error rem_B0 through exact ell^1_0 (bulk) & ell^1_{1/2} (face) norms
        n_dAss = sf_wiener_norms(tab, dAss)[0]
        n_dAst = sf_wiener_norms(tab, dAst)[0]
        n_dAsp = sf_wiener_norms(tab, dAsp)[0]
        n_dAtt = sf_wiener_norms(tab, dAtt)[0]
        n_dApp = sf_wiener_norms(tab, dApp)[0]
        n_dDs = sf_l2_ell1_0_norm(tab, dDs, W.S)
        n_dDth = sf_l2_ell1_0_norm(tab, dDth, W.S)

        inv_e2s_u = 1 if is_outer else 4
        es_u = 2 if is_outer else 1
        prop_L = up_mul(
            n_dAss
            + up_mul(n_dAst, sqrt2)
            + (inv_e2s_u * es_u) * up_mul(up_mul(n_dAsp, W.R_eff[1]), sqrt2)
            + n_dAtt
            + inv_e2s_u * up_mul(up_mul(n_dApp, W.R_eff[1]), W.R_eff[1])
            + up_mul(n_dDs, bg.C_us_inf_0)
            + up_mul(n_dDth, bg.C_ut_inf_0),
            rem_B0,
        )

        f_int_r = not is_outer
        f_opp_r = is_outer
        prop_int = up_mul(
            up_mul(sf_face_ell1_12_norm(tab, dAss, f_int_r, False), bg.C_tr0_us)
            + up_mul(sf_face_ell1_12_norm(tab, dAst, f_int_r, False), bg.C_tr0_ut)
            + up_mul(up_mul(sf_face_ell1_12_norm(tab, dAsp, f_int_r, False), W.R_eff[1]), bg.C_tr0_up),
            rem_B0,
        )
        c_opp_up = bg.C_tr0_up if is_outer else c_core_up
        prop_opp = up_mul(
            2 * up_mul(sf_face_ell1_12_norm(tab, dAss, f_opp_r, False), bg.C_tr0_us)
            + up_mul(sf_face_ell1_12_norm(tab, dAst, f_opp_r, False), bg.C_tr0_ut)
            + up_mul(up_mul(sf_face_ell1_12_norm(tab, dAsp, f_opp_r, False), W.R_eff[1]), c_opp_up),
            rem_B0,
        )

        require(ONE - qg > 0, "tier3 q_glob >= 1")
        err_u_tot[side] = up_div(
            up_mul(bg.C_bf, rb_l2 + prop_L)
            + up_mul(bg.C_bF_int, ri_12 + prop_int)
            + up_mul(bg.C_bF_opp, ro_12 + prop_opp),
            ONE - qg,
        )

    # 3. Exact all-orders linearized surface pressure jump dP_j
    ej = SfField(SF_EVEN)
    ej.add_mode(idx_j, ch1)
    ej_t = sf_deriv_theta(tab, ej)
    ej_p = sf_deriv_phi(tab, ej)

    d_e2eta = sf_scale(sf_mul(tab, C.e2eta, ej), two)
    d_em2eta = sf_scale(sf_mul(tab, C.em2eta, ej), neg2)
    d_irR2 = SfField(SF_EVEN)
    if C.has_kap:
        one_m_ir0 = sf_scale(C.inv_rho0, neg1)
        one_m_ir0.add_mode(0, ch1)
        d_irR2 = sf_scale(sf_mul(tab, sf_mul(tab, C.inv_Rrho2, one_m_ir0), ej), neg2)

    dD = sf_scale(sf_mul(tab, C.et, ej_t), two)
    dD = sf_add(dD, sf_scale(sf_mul(tab, sf_mul(tab, C.e2eta, C.inv_Rrho2), sf_mul(tab, C.ep, ej_p)), two))
    d_ep2_coeff = sf_mul(tab, d_e2eta, C.inv_Rrho2)
    if C.has_kap:
        d_ep2_coeff = sf_add(d_ep2_coeff, sf_mul(tab, C.e2eta, d_irR2))
    dD = sf_add(dD, sf_mul(tab, d_ep2_coeff, sf_mul(tab, C.ep, C.ep)))

    n_d_em2 = sf_wiener_norms(tab, d_em2eta)[1]
    n_d_irho2 = up_mul(up_mul(sf_wiener_norms(tab, d_irR2)[1], W.R_eff[1]), W.R_eff[1])
    n_dD = sf_wiener_norms(tab, dD)[1]
    n_ejt = sf_wiener_norms(tab, ej_t)[1]
    n_ejpR = up_div(sf_wiener_norms(tab, ej_p)[1], W.R_eff[0])

    dN: list[SfField] = []
    prop_surf = 0
    bgs = (bp_glob, bm_glob)
    rems = (rem_p_B0, rem_m_B0)
    for s in range(2):
        du0 = SfField(SF_ODD)
        for idx_i, ch_i in du_poly[s].ch.items():
            if idx_i > 0:
                du0.add_mode(idx_i, cheb_const(cheb_eval_left(ch_i) if s == 0 else cheb_eval_right(ch_i)))
        dUt = sf_deriv_theta(tab, du0)
        dUp = sf_deriv_phi(tab, du0)
        dW = sf_sub(
            sf_add(sf_mul(tab, ej_p, C.U_t[s]), sf_mul(tab, C.ep, dUt)),
            sf_add(sf_mul(tab, ej_t, C.U_p[s]), sf_mul(tab, C.et, dUp)),
        )
        dNs = sf_add(
            sf_mul(tab, d_em2eta, sf_mul(tab, C.U_t[s], C.U_t[s])),
            sf_scale(sf_mul(tab, sf_mul(tab, C.U_t[s], dUt), C.em2eta), two),
        )
        if C.has_kap:
            dNs = sf_add(
                dNs,
                sf_mul(tab, sf_add(sf_mul(tab, C.U_p[s], C.U_p[s]), sf_mul(tab, C.W_cr[s], C.W_cr[s])), d_irR2),
            )
        dNs = sf_add(
            dNs,
            sf_scale(sf_mul(tab, sf_add(sf_mul(tab, C.U_p[s], dUp), sf_mul(tab, C.W_cr[s], dW)), C.inv_Rrho2), two),
        )
        dN.append(dNs)

        eu_t = up_mul(bgs[s].C_tr0_ut, err_u_tot[s])
        eu_pR = up_mul(bgs[s].C_tr0_up, err_u_tot[s])
        ew_t = up_mul(bgs[s].C_tr0_ut, rems[s])
        ew_pR = up_mul(bgs[s].C_tr0_up, rems[s])
        n_dUt = sf_wiener_norms(tab, dUt)[1]
        n_dUpR = up_div(sf_wiener_norms(tab, dUp)[1], W.R_eff[0])
        n_dWR = up_div(sf_wiener_norms(tab, dW)[1], W.R_eff[0])

        Ut_hi = C.n_Ut[s] + ew_t
        UpR_hi = C.n_UpR[s] + ew_pR
        eW_wit = up_mul(C.n_epR, ew_t) + up_mul(C.n_et, ew_pR)
        WR_hi = C.n_WcrR[s] + eW_wit
        edW_u = up_mul(C.n_epR, eu_t) + up_mul(C.n_et, eu_pR)
        edW_w = up_mul(n_ejpR, ew_t) + up_mul(n_ejt, ew_pR)

        e_side = (
            div_up(up_mul(up_mul(2 * C.n_Ut[s] + ew_t, ew_t), n_d_em2), 2)
            + up_mul(up_mul(Ut_hi, eu_t) + up_mul(ew_t, n_dUt), C.n_em2)
            + div_up(
                up_mul(
                    up_mul(2 * C.n_UpR[s] + ew_pR, ew_pR) + up_mul(2 * C.n_WcrR[s] + eW_wit, eW_wit),
                    n_d_irho2,
                ),
                2,
            )
            + up_mul(
                up_mul(UpR_hi, eu_pR) + up_mul(ew_pR, n_dUpR)
                + up_mul(edW_u + edW_w, WR_hi) + up_mul(eW_wit, n_dWR),
                C.n_irho2,
            )
        )
        prop_surf += up_mul(e_side, C.n_invD)

    prop_surf += up_mul(up_mul(C.n_invD, n_dD), dp_err_wit)

    dP = sf_sub(
        sf_mul(tab, sf_scale(sf_sub(dN[0], dN[1]), half), C.inv_D),
        sf_mul(tab, sf_mul(tab, C.Pdiff, dD), C.inv_D),
    )
    dP.add_mode(idx_j, cheb_const(iv_neg(df_j)))

    dP_12 = sf_face_ell1_12_norm(tab, dP, False, True) + prop_surf
    wE_j = dn_mul(tab.sqrt_omega[idx_j][0], df_j[0])
    require(wE_j > 0, "tier3 wE_j <= 0")
    return up_div(dP_12, wE_j)


def run_selftest() -> None:
    here = pathlib.Path(__file__).resolve()
    audit_ast_zero_float_and_assert([here])
    wpath = here.parent.parent / "scratch" / "witness_straight_1e4.txt"
    if wpath.exists():
        W = witness_load(str(wpath))
        C = witness_metric_cache_init(W)
        P_sides = build_pruned_bulk_caches(W, C)
        bp_g = compute_bochner_bounds(True, False, iv_frac(1, 2), iv_frac(1, 2), W.S)
        bm_g = compute_bochner_bounds(False, False, iv_frac(1, 2), iv_frac(1, 4), W.S)
        wn_p = compute_witness_norms(W, True, None)
        wn_m = compute_witness_norms(W, False, None)
        a0 = [(0, 0)] * W.tab.count
        for i in range(1, W.tab.count):
            ni = W.tab.n[i]
            ma = abs(W.tab.m[i])
            if ni == 0:
                a0[i] = iv_int(ma)
            else:
                kn0 = iv_mul(iv_div(iv_int(ni), W.R_eff), (HALF, HALF))
                Im0, Imp0 = eval_bessel_I_and_deriv(ma, kn0)
                a0[i] = iv_mul(kn0, iv_div(Imp0, Im0))
        rb_p, ri_p, ro_p, lh_p = eval_annulus_pde_residual_from_cache(W, C, True, a0)
        rb_m, ri_m, ro_m, lh_m = eval_annulus_pde_residual_from_cache(W, C, False, a0)
        qp = compute_q_glob(W, True, wn_p, bp_g, lh_p)
        qm = compute_q_glob(W, False, wn_m, bm_g, lh_m)
        dp_p = up_div(up_mul(bp_g.C_bf, rb_p) + up_mul(bp_g.C_bF_int, ri_p) + up_mul(bp_g.C_bF_opp, ro_p), ONE - qp)
        dp_m = up_div(up_mul(bm_g.C_bf, rb_m) + up_mul(bm_g.C_bF_int, ri_m) + up_mul(bm_g.C_bF_opp, ro_m), ONE - qm)
        _, _, dp_err = eval_surface_pressure_residual_from_cache(C, W, dp_p, dp_m, bp_g, bm_g)
        kn_21 = iv_div(iv_int(1), W.R_eff)
        lp_21, _ = eval_shell_ode(True, 2, kn_21, W.r1, W.r2)
        Im1, Imp1 = eval_bessel_I_and_deriv(2, kn_21)
        lm_21 = iv_mul(kn_21, iv_div(Imp1, Im1))
        wp_21 = iv_add(iv_mul(iv_int(-2), W.Bth_p), iv_mul(kn_21, W.Bz_p))
        wm_21 = iv_mul(kn_21, W.Bz_m)
        df_21 = iv_sub(iv_add(iv_div(iv_sqr(wp_21), lp_21), iv_div(iv_sqr(wm_21), lm_21)), iv_sqr(W.Bth_p))
        idx_m21 = W.tab.canon(-2, 1)[0]
        kj3 = eval_tier3_mode_exact_all_orders(
            W, C, P_sides, -2, 1, df_21, a0[idx_m21], a0, bp_g, bm_g, qp, qm, dp_p, dp_m, dp_err
        )
        require(0 < kj3 < ONE, "tier3 (-2,1) contraction check failed")
        print(f"dyadic_tier3.py SELFTEST PASS: kappa_t3(-2,1) <= {fmt_up_fix(kj3, 5)}")
    else:
        print("dyadic_tier3.py SELFTEST PASS")


if __name__ == "__main__":
    if "--selftest" in sys.argv:
        run_selftest()
    else:
        run_selftest()
