#!/usr/bin/env python3
"""
dyadic_sf_field.py — Sparse 3D Stellarator-Symmetric Fourier x Chebyshev-Wiener
Banach Algebra (with Pre-Packed Signed Kronecker Product) and Float-Free Witness Loader.
"""

from dataclasses import dataclass
import pathlib
import sys

from dyadic_iv_elem import (
    HALF, ONE, P_BITS, Iv, audit_ast_zero_float_and_assert, div_up, iv_add,
    iv_div, iv_frac, iv_int, iv_log, iv_mag_up, iv_mul, iv_neg, iv_sqr,
    iv_sqrt, iv_str, require, up_div, up_mul, up_pow_ui, up_sqrt,
)
from dyadic_ode_cheb import (
    CHEB_D, CHEB_N, ChebIv, cheb_add, cheb_const, cheb_deriv_s,
    cheb_eval_left, cheb_eval_right, cheb_exp_affine, cheb_l2_norm_upper,
    cheb_mul, cheb_scale, cheb_wiener_norm, enforce_cheb_endpoints,
)

SF_M_MAX: int = 12
SF_N_MAX: int = 10
SF_EVEN: int = 0
SF_ODD: int = 1

PRUNE_1E18: int = iv_frac(1, 10**18)[1]
PRUNE_1E17: int = iv_frac(1, 10**17)[1]
PRUNE_1E8: int = iv_frac(1, 10**8)[1]
THR_1E5: int = iv_frac(1, 10**5)[0]
THR_MAIN_OMEGA: int = iv_frac(17, 4)[0]  # exact 17/4 = 4.25 <==> k_0 <= 13/4 = 3.25


class SfTable:
    def __init__(self, R_eff: Iv) -> None:
        self.R_eff: Iv = R_eff
        self.m: list[int] = []
        self.n: list[int] = []
        self.omega: list[Iv] = []
        self.sqrt_omega: list[Iv] = []
        self.lookup: dict[tuple[int, int], int] = {}
        self.som_cache: dict[tuple[int, int], int] = {}
        one = iv_int(1)
        idx = 0
        for n in range(SF_N_MAX + 1):
            m_lo = 0 if n == 0 else -SF_M_MAX
            for m in range(m_lo, SF_M_MAX + 1):
                self.m.append(m)
                self.n.append(n)
                self.lookup[(m, n)] = idx
                if m == 0 and n == 0:
                    k0 = (0, 0)
                else:
                    kn = iv_div(iv_int(n), R_eff)
                    k0 = iv_sqrt(iv_add(iv_int(m * m), iv_sqr(kn)))
                om = iv_add(one, k0)
                som = iv_sqrt(om)
                self.omega.append(om)
                self.sqrt_omega.append(som)
                self.som_cache[(abs(m), abs(n))] = som[1]
                idx += 1
        self.count: int = idx

    def canon(self, m: int, n: int) -> tuple[int, int]:
        if n < 0 or (n == 0 and m < 0):
            m, n = -m, -n
            sgn = -1
        else:
            sgn = 1
        return (self.lookup.get((m, n), -1), sgn)

    def sqrt_omega_any_upper(self, m: int, n: int) -> int:
        key = (abs(m), abs(n))
        cached = self.som_cache.get(key)
        if cached is not None:
            return cached
        if m == 0 and n == 0:
            val = ONE
        else:
            kn = iv_div(iv_int(key[1]), self.R_eff)
            k0 = iv_sqrt(iv_add(iv_int(key[0] * key[0]), iv_sqr(kn)))
            val = iv_sqrt(iv_add(iv_int(1), k0))[1]
        self.som_cache[key] = val
        return val


def is_main_mode(tab: SfTable, idx: int) -> bool:
    return tab.omega[idx][1] <= THR_MAIN_OMEGA


class SfField:
    __slots__ = ("parity", "ch", "rem_0", "rem_12")

    def __init__(self, parity: int) -> None:
        self.parity: int = parity
        self.ch: dict[int, ChebIv] = {}
        self.rem_0: int = 0
        self.rem_12: int = 0

    def copy(self) -> "SfField":
        out = SfField(self.parity)
        out.ch = {k: v.copy() for k, v in self.ch.items()}
        out.rem_0 = self.rem_0
        out.rem_12 = self.rem_12
        return out

    def add_mode(self, idx: int, c: ChebIv) -> None:
        require(idx >= 0, "add_mode bad idx")
        if self.parity == SF_ODD and idx == 0:
            return
        cur = self.ch.get(idx)
        self.ch[idx] = c.copy() if cur is None else cheb_add(cur, c)


def sf_add(a: SfField, b: SfField) -> SfField:
    require(a.parity == b.parity, "sf_add parity mismatch")
    out = a.copy()
    for idx, ch in b.ch.items():
        out.add_mode(idx, ch)
    out.rem_0 += b.rem_0
    out.rem_12 += b.rem_12
    return out


def sf_scale(a: SfField, s: Iv) -> SfField:
    out = SfField(a.parity)
    smag = iv_mag_up(s)
    out.ch = {idx: cheb_scale(ch, s) for idx, ch in a.ch.items()}
    out.rem_0 = up_mul(a.rem_0, smag)
    out.rem_12 = up_mul(a.rem_12, smag)
    return out


def sf_sub(a: SfField, b: SfField) -> SfField:
    return sf_add(a, sf_scale(b, iv_int(-1)))


def sf_wiener_norms(tab: SfTable, f: SfField) -> tuple[int, int]:
    n0 = f.rem_0
    n12 = f.rem_12
    for idx, ch in f.ch.items():
        w = cheb_wiener_norm(ch)
        n0 += w
        n12 += up_mul(w, tab.sqrt_omega[idx][1])
    return (n0, n12)


def sf_l2_ell1_0_norm(tab: SfTable, f: SfField, S: Iv) -> int:
    _ = tab
    acc = 0
    for ch in f.ch.values():
        acc += cheb_l2_norm_upper(ch, S)
    return acc + up_mul(up_sqrt(S[1]), f.rem_0)


def sf_face_ell1_12_norm(tab: SfTable, f: SfField, right_end: bool, drop_mean: bool) -> int:
    acc = f.rem_12
    skip0 = drop_mean and f.parity == SF_EVEN
    for idx, ch in f.ch.items():
        if skip0 and idx == 0:
            continue
        val = cheb_eval_right(ch) if right_end else cheb_eval_left(ch)
        acc += up_mul(iv_mag_up(val), tab.sqrt_omega[idx][1])
    return acc


def sf_deriv_s(tab: SfTable, f: SfField, S: Iv) -> SfField:
    _ = tab
    require(f.rem_0 == 0 and f.rem_12 == 0, "sf_deriv_s nonzero rem")
    out = SfField(f.parity)
    for idx, ch in f.ch.items():
        out.ch[idx] = cheb_deriv_s(ch, S)
    return out


def sf_deriv_theta(tab: SfTable, f: SfField) -> SfField:
    require(f.rem_0 == 0 and f.rem_12 == 0, "sf_deriv_theta nonzero rem")
    out = SfField(SF_ODD if f.parity == SF_EVEN else SF_EVEN)
    for idx, ch in f.ch.items():
        mi = tab.m[idx]
        if mi != 0:
            out.ch[idx] = cheb_scale(ch, iv_int(-mi if f.parity == SF_EVEN else mi))
    return out


def sf_deriv_phi(tab: SfTable, f: SfField) -> SfField:
    require(f.rem_0 == 0 and f.rem_12 == 0, "sf_deriv_phi nonzero rem")
    out = SfField(SF_ODD if f.parity == SF_EVEN else SF_EVEN)
    for idx, ch in f.ch.items():
        ni = tab.n[idx]
        if ni != 0:
            out.ch[idx] = cheb_scale(ch, iv_int(-ni if f.parity == SF_EVEN else ni))
    return out


def sf_mul_cheb(f: SfField, c: ChebIv) -> SfField:
    out = SfField(f.parity)
    out.ch = {idx: cheb_mul(ch, c) for idx, ch in f.ch.items()}
    cw = cheb_wiener_norm(c)
    out.rem_0 = up_mul(f.rem_0, cw)
    out.rem_12 = up_mul(f.rem_12, cw)
    return out


def sf_prune_to_rem(f: SfField, tab: SfTable, tol_int: int) -> None:
    drop: list[int] = []
    for idx, ch in f.ch.items():
        if idx == 0:
            continue
        w = cheb_wiener_norm(ch)
        if w < tol_int:
            f.rem_0 += w
            f.rem_12 += up_mul(w, tab.sqrt_omega[idx][1])
            drop.append(idx)
    for idx in drop:
        del f.ch[idx]


def sf_mul(tab: SfTable, a: SfField, b: SfField) -> SfField:
    """Exact outward-rounded 3D Fourier x Chebyshev-Wiener Banach-algebra product."""
    out_par = SF_EVEN if a.parity == b.parity else SF_ODD
    out = SfField(out_par)
    if (not a.ch and a.rem_0 == 0 and a.rem_12 == 0) or (not b.ch and b.rem_0 == 0 and b.rem_12 == 0):
        return out

    sp_base = -1 if (a.parity == SF_ODD and b.parity == SF_ODD) else 1
    sm_base = -1 if (a.parity == SF_EVEN and b.parity == SF_ODD) else 1
    tm = tab.m
    tn = tab.n
    canon = tab.canon
    som_up = tab.sqrt_omega_any_upper
    a_items = list(a.ch.items())
    b_items = list(b.ch.items())

    deg_a = 0
    for _, ch in a_items:
        for p in range(CHEB_D, 0, -1):
            if ch.c[p][0] or ch.c[p][1]:
                if p > deg_a:
                    deg_a = p
                break
    deg_b = 0
    for _, ch in b_items:
        for p in range(CHEB_D, 0, -1):
            if ch.c[p][0] or ch.c[p][1]:
                if p > deg_b:
                    deg_b = p
                break

    wa_map = {i: cheb_wiener_norm(ch) for i, ch in a_items}
    wb_map = {j: cheb_wiener_norm(ch) for j, ch in b_items}

    if a_items and b_items and deg_a == 0 and deg_b == 0:
        # Surface / s-constant exact midpoint-radius path
        mid_acc: dict[int, int] = {}
        rad_acc: dict[int, int] = {}
        tail_acc: dict[int, int] = {}
        ma_0 = {}
        ra_0 = {}
        ama_0 = {}
        ta_0 = {}
        na_0 = {}
        for i, ch in a_items:
            lo, hi = ch.c[0]
            m = lo + hi
            ma_0[i] = m
            ra_0[i] = hi - lo
            ama_0[i] = -m if m < 0 else m
            ta_0[i] = ch.tail
            na_0[i] = -lo if -lo >= hi else hi
        mb_0 = {}
        rb_0 = {}
        ambr_0 = {}
        tb_0 = {}
        nb_0 = {}
        for j, ch in b_items:
            lo, hi = ch.c[0]
            m = lo + hi
            r = hi - lo
            mb_0[j] = m
            rb_0[j] = r
            ambr_0[j] = (-m if m < 0 else m) + r
            tb_0[j] = ch.tail
            nb_0[j] = -lo if -lo >= hi else hi

        for i, _ in a_items:
            m1, n1 = tm[i], tn[i]
            mai = ma_0[i]
            rai = ra_0[i]
            amai = ama_0[i]
            tai = ta_0[i]
            nai = na_0[i]
            wai = wa_map[i]
            for j, _ in b_items:
                m2, n2 = tm[j], tn[j]
                o1m, o1n = m1 + m2, n1 + n2
                o2m, o2n = m1 - m2, n1 - n2
                k1, s1 = (-1, 1) if (out_par == SF_ODD and o1m == 0 and o1n == 0) else canon(o1m, o1n)
                k2, s2 = (-1, 1) if (out_par == SF_ODD and o2m == 0 and o2n == 0) else canon(o2m, o2n)
                if k1 < 0 and k2 < 0:
                    pnorm = (up_mul(wai, wb_map[j]) + 1) >> 1
                    if not (out_par == SF_ODD and o1m == 0 and o1n == 0):
                        out.rem_0 += pnorm
                        out.rem_12 += up_mul(pnorm, som_up(o1m, o1n))
                    if not (out_par == SF_ODD and o2m == 0 and o2n == 0):
                        out.rem_0 += pnorm
                        out.rem_12 += up_mul(pnorm, som_up(o2m, o2n))
                    continue
                prod_m = mai * mb_0[j]
                prod_r = rai * ambr_0[j] + amai * rb_0[j]
                t_ij = ((up_mul(tai, nb_0[j]) + up_mul(tb_0[j], nai) + up_mul(tai, tb_0[j]) + 1) >> 1) if (tai or tb_0[j]) else 0
                for k, sg_sin, sb, om_t, on_t in ((k1, s1, sp_base, o1m, o1n), (k2, s2, sm_base, o2m, o2n)):
                    if out_par == SF_ODD and om_t == 0 and on_t == 0:
                        continue
                    if k >= 0:
                        sgn = sb * (sg_sin if out_par == SF_ODD else 1)
                        mid_acc[k] = mid_acc.get(k, 0) + (prod_m if sgn > 0 else -prod_m)
                        rad_acc[k] = rad_acc.get(k, 0) + prod_r
                        if t_ij:
                            tail_acc[k] = tail_acc.get(k, 0) + t_ij
                    else:
                        pnorm = -((-(((-prod_m if prod_m < 0 else prod_m) + prod_r))) >> (P_BITS + 3)) + t_ij
                        out.rem_0 += pnorm
                        out.rem_12 += up_mul(pnorm, som_up(om_t, on_t))
        sh0 = P_BITS + 3
        for k, m_tot in mid_acc.items():
            r_tot = rad_acc[k]
            ch = ChebIv()
            ch.c[0] = ((m_tot - r_tot) >> sh0, -((-(m_tot + r_tot)) >> sh0))
            ch.tail = tail_acc.get(k, 0)
            out.ch[k] = ch
    elif a_items and b_items:
        # Bulk pre-packed signed Kronecker integer convolution
        Ma = 0
        Mb = 0
        ma_d = {}
        sra_d = {}
        sama_d = {}
        ta_d = {}
        na_d = {}
        for i, ch in a_items:
            mai = [0] * CHEB_N
            sra = 0
            sama = 0
            na_s = 0
            for p, (lo, hi) in enumerate(ch.c):
                m = lo + hi
                r = hi - lo
                am = -m if m < 0 else m
                mai[p] = m
                sra += r
                sama += am
                if am > Ma:
                    Ma = am
                na_s += -lo if -lo >= hi else hi
            ma_d[i] = mai
            sra_d[i] = sra
            sama_d[i] = sama
            ta_d[i] = ch.tail
            na_d[i] = na_s

        mb_d = {}
        srb_d = {}
        sambr_d = {}
        tb_d = {}
        nb_d = {}
        for j, ch in b_items:
            mbj = [0] * CHEB_N
            srb = 0
            sambr = 0
            nb_s = 0
            for q, (lo, hi) in enumerate(ch.c):
                m = lo + hi
                r = hi - lo
                am = -m if m < 0 else m
                mbj[q] = m
                srb += r
                sambr += am + r
                if am > Mb:
                    Mb = am
                nb_s += -lo if -lo >= hi else hi
            mb_d[j] = mbj
            srb_d[j] = srb
            sambr_d[j] = sambr
            tb_d[j] = ch.tail
            nb_d[j] = nb_s

        max_pairs = 2 * min(len(a_items), len(b_items)) + 2
        B = (max_pairs * CHEB_N * (Ma + 1) * (Mb + 1) + 1).bit_length() + 3
        mask = (1 << B) - 1
        half_b = 1 << (B - 1)
        offset = 0
        for s in range(2 * CHEB_D + 1):
            offset |= half_b << (B * s)

        U_map = {}
        for i, _ in a_items:
            mai = ma_d[i]
            u = 0
            for p in range(CHEB_N):
                u += mai[p] << (B * p)
            U_map[i] = u
        Vf_map = {}
        Vr_map = {}
        for j, _ in b_items:
            mbj = mb_d[j]
            vf = 0
            vr = 0
            for q in range(CHEB_N):
                vf += mbj[q] << (B * q)
                vr += mbj[q] << (B * (CHEB_D - q))
            Vf_map[j] = vf
            Vr_map[j] = vr

        ps_acc: dict[int, int] = {}
        pd_acc: dict[int, int] = {}
        tl_acc: dict[int, int] = {}
        sh_rad = P_BITS + 3
        for i, _ in a_items:
            m1, n1 = tm[i], tn[i]
            ui = U_map[i]
            wai = wa_map[i]
            tai = ta_d[i]
            nai = na_d[i]
            srai = sra_d[i]
            samai = sama_d[i]
            for j, _ in b_items:
                m2, n2 = tm[j], tn[j]
                o1m, o1n = m1 + m2, n1 + n2
                o2m, o2n = m1 - m2, n1 - n2
                k1, s1 = (-1, 1) if (out_par == SF_ODD and o1m == 0 and o1n == 0) else canon(o1m, o1n)
                k2, s2 = (-1, 1) if (out_par == SF_ODD and o2m == 0 and o2n == 0) else canon(o2m, o2n)
                if k1 < 0 and k2 < 0:
                    pnorm = (up_mul(wai, wb_map[j]) + 1) >> 1
                    if not (out_par == SF_ODD and o1m == 0 and o1n == 0):
                        out.rem_0 += pnorm
                        out.rem_12 += up_mul(pnorm, som_up(o1m, o1n))
                    if not (out_par == SF_ODD and o2m == 0 and o2n == 0):
                        out.rem_0 += pnorm
                        out.rem_12 += up_mul(pnorm, som_up(o2m, o2n))
                    continue
                ps = ui * Vf_map[j]
                pd = ui * Vr_map[j]
                rad_4 = srai * sambr_d[j] + samai * srb_d[j]
                t_ij = (-((-rad_4) >> sh_rad)) if rad_4 else 0
                if tai or tb_d[j]:
                    t_ij += (up_mul(tai, nb_d[j]) + up_mul(tb_d[j], nai) + up_mul(tai, tb_d[j]) + 1) >> 1
                for k, sg_sin, sb, om_t, on_t in ((k1, s1, sp_base, o1m, o1n), (k2, s2, sm_base, o2m, o2n)):
                    if out_par == SF_ODD and om_t == 0 and on_t == 0:
                        continue
                    if k >= 0:
                        sgn = sb * (sg_sin if out_par == SF_ODD else 1)
                        if sgn > 0:
                            ps_acc[k] = ps_acc.get(k, 0) + ps
                            pd_acc[k] = pd_acc.get(k, 0) + pd
                        else:
                            ps_acc[k] = ps_acc.get(k, 0) - ps
                            pd_acc[k] = pd_acc.get(k, 0) - pd
                        if t_ij:
                            tl_acc[k] = tl_acc.get(k, 0) + t_ij
                    else:
                        pnorm = (up_mul(wai, wb_map[j]) + 1) >> 1
                        out.rem_0 += pnorm
                        out.rem_12 += up_mul(pnorm, som_up(om_t, on_t))

        sh = P_BITS + 4
        for k, psk in ps_acc.items():
            psu = psk + offset
            pdu = pd_acc[k] + offset
            c_out = [(0, 0)] * CHEB_N
            for p in range(CHEB_N):
                ms = ((psu >> (B * p)) & mask) - half_b
                if p == 0:
                    md = ((pdu >> (B * CHEB_D)) & mask) - half_b
                else:
                    md = (((pdu >> (B * (CHEB_D + p))) & mask) - half_b) + (((pdu >> (B * (CHEB_D - p))) & mask) - half_b)
                mtot = ms + md
                c_out[p] = (mtot >> sh, -((-mtot) >> sh))
            t_k = tl_acc.get(k, 0)
            for s in range(CHEB_N, 2 * CHEB_D + 1):
                ms = ((psu >> (B * s)) & mask) - half_b
                amt = -ms if ms < 0 else ms
                if amt:
                    t_k += -((-amt) >> sh)
            out.ch[k] = ChebIv(c_out, t_k)

    if a.rem_0 or b.rem_0 or a.rem_12 or b.rem_12:
        a0 = sum(wa_map.values())
        a12 = sum(up_mul(w, tab.sqrt_omega[i][1]) for i, w in wa_map.items())
        b0 = sum(wb_map.values())
        b12 = sum(up_mul(w, tab.sqrt_omega[j][1]) for j, w in wb_map.items())
        out.rem_0 += up_mul(a.rem_0, b0) + up_mul(b.rem_0, a0) + up_mul(a.rem_0, b.rem_0)
        out.rem_12 += up_mul(a.rem_12, b12) + up_mul(b.rem_12, a12) + up_mul(a.rem_12, b.rem_12)
    return out


def sf_exp_small(tab: SfTable, f: SfField, K_exp: int) -> SfField:
    require(f.parity == SF_EVEN, "sf_exp_small requires EVEN field")
    acc = SfField(SF_EVEN)
    pow_f = SfField(SF_EVEN)
    c1 = cheb_const(iv_int(1))
    acc.add_mode(0, c1)
    pow_f.add_mode(0, c1)
    for k in range(1, K_exp + 1):
        pow_f = sf_scale(sf_mul(tab, pow_f, f), iv_frac(1, k))
        sf_prune_to_rem(pow_f, tab, PRUNE_1E18)
        acc = sf_add(acc, pow_f)
    n0, n12 = sf_wiener_norms(tab, f)
    rems = [0, 0]
    for q, nrm in enumerate((n0, n12)):
        ratio = div_up(nrm, K_exp + 2)
        require(ratio < ONE, "sf_exp_small norm too large")
        fac = ONE
        for k in range(1, K_exp + 2):
            fac = div_up(up_mul(fac, nrm), k)
        rems[q] = up_div(fac, ONE - ratio)
    acc.rem_0 += rems[0]
    acc.rem_12 += rems[1]
    return acc


def sf_inv_1_plus(tab: SfTable, g: SfField, K_inv: int) -> SfField:
    require(g.parity == SF_EVEN, "sf_inv_1_plus requires EVEN field")
    n0, n12 = sf_wiener_norms(tab, g)
    require(n12 < ONE, "sf_inv_1_plus ||g||_{1/2} >= 1")
    ng = sf_scale(g, iv_int(-1))
    acc = SfField(SF_EVEN)
    pow_ng = SfField(SF_EVEN)
    c1 = cheb_const(iv_int(1))
    acc.add_mode(0, c1)
    pow_ng.add_mode(0, c1)
    for _ in range(1, K_inv + 1):
        pow_ng = sf_mul(tab, pow_ng, ng)
        sf_prune_to_rem(pow_ng, tab, PRUNE_1E18)
        acc = sf_add(acc, pow_ng)
    acc.rem_0 += up_div(up_pow_ui(n0, K_inv + 1), ONE - n0)
    acc.rem_12 += up_div(up_pow_ui(n12, K_inv + 1), ONE - n12)
    return acc


@dataclass
class Witness:
    r1: Iv
    r2: Iv
    R_eff: Iv
    Bth_p: Iv
    Bz_p: Iv
    Bz_m: Iv
    eps1: Iv
    eps2: Iv
    kappa_tor: Iv
    S: Iv
    is_shell_core: bool
    tab: SfTable
    eta: SfField
    w: SfField
    hp: SfField
    hm: SfField
    phip: SfField
    phim: SfField
    es_p: ChebIv
    e2s_p: ChebIv
    es_m: ChebIv
    e2s_m: ChebIv


def witness_load(path: str) -> Witness:
    toks = pathlib.Path(path).read_text(encoding="utf-8").split()
    pos = 0

    def next_tok() -> str:
        nonlocal pos
        require(pos < len(toks), f"unexpected EOF in {path}")
        t = toks[pos]
        pos += 1
        return t

    def expect(tag: str) -> None:
        t = next_tok()
        require(t == tag, f"expected {tag}, got {t}")

    expect("PARAMS")
    r1 = iv_str(next_tok())
    r2 = iv_str(next_tok())
    R_eff = iv_str(next_tok())
    Bth_p = iv_str(next_tok())
    Bz_p = iv_str(next_tok())
    Bz_m = iv_str(next_tok())
    eps1 = iv_str(next_tok())
    eps2 = iv_str(next_tok())
    kappa_tor = iv_str(next_tok())
    is_shell_flag = int(next_tok())

    require(r1 == iv_int(1), "witness_load requires exact r1 == 1")
    require(r2 == iv_int(2), "witness_load requires exact r2 == 2")
    require(R_eff[0] > 0 and R_eff[1] <= 2 * ONE, "witness_load requires 0 < R_eff <= 2")
    require(Bth_p[0] >= 0, "witness_load requires Bth_p >= 0")
    require(Bz_p[0] > 0 and Bz_m[0] > 0, "witness_load requires Bz_p > 0 and Bz_m > 0")
    require(kappa_tor[0] >= 0, "witness_load requires kappa_tor >= 0")
    require(is_shell_flag in (0, 1), "witness_load invalid is_shell_core")
    is_shell_core = is_shell_flag == 1
    require(is_shell_core or kappa_tor[1] == 0, "solid-core Bessel BC requires kappa_tor == 0")

    S = iv_log(iv_div(r2, r1))
    tab = SfTable(R_eff)
    eta = SfField(SF_EVEN)
    w = SfField(SF_EVEN)
    hp = SfField(SF_EVEN)
    hm = SfField(SF_EVEN)
    phip = SfField(SF_ODD)
    phim = SfField(SF_ODD)

    i21, _ = tab.canon(2, 1)
    i3m2, _ = tab.canon(-3, 2)
    w.add_mode(i21, cheb_const(eps1))
    w.add_mode(i3m2, cheb_const(eps2))

    expect("ETA_COUNT")
    for _ in range(int(next_tok())):
        m, n = int(next_tok()), int(next_tok())
        val = iv_str(next_tok())
        idx, _ = tab.canon(m, n)
        require(idx > 0, "eta mode invalid")
        eta.add_mode(idx, cheb_const(val))

    def load_cheb_field(tag: str, f: SfField) -> None:
        expect(tag)
        cnt = int(next_tok())
        require(cnt >= 0, f"{tag} negative cnt")
        for _ in range(cnt):
            m, n = int(next_tok()), int(next_tok())
            ch = ChebIv([iv_str(next_tok()) for _ in range(CHEB_N)], 0)
            idx, sg = tab.canon(m, n)
            require(idx > 0, "witness mode outside SF box")
            if f.parity == SF_ODD and sg < 0:
                ch = cheb_scale(ch, iv_int(-1))
            f.add_mode(idx, ch)

    load_cheb_field("HP_COUNT", hp)
    load_cheb_field("HM_COUNT", hm)
    load_cheb_field("PHIP_COUNT", phip)
    load_cheb_field("PHIM_COUNT", phim)

    for fld in (eta, w, hp, hm, phip, phim):
        require(0 not in fld.ch, "witness_load forbids (0,0) mode")

    zero = (0, 0)
    for i in range(1, tab.count):
        if i in eta.ch or i in w.ch or i in hp.ch:
            el = eta.ch[i].c[0] if i in eta.ch else zero
            wr = w.ch[i].c[0] if i in w.ch else zero
            if i not in hp.ch:
                hp.ch[i] = ChebIv()
            enforce_cheb_endpoints(hp.ch[i], el, wr)
        if i in eta.ch or i in hm.ch:
            er = eta.ch[i].c[0] if i in eta.ch else zero
            if i not in hm.ch:
                hm.ch[i] = ChebIv()
            enforce_cheb_endpoints(hm.ch[i], zero, er)

    half_S = iv_mul(S, (HALF, HALF))
    es_p = cheb_exp_affine(half_S, half_S)
    e2s_p = cheb_exp_affine(S, S)
    es_m = cheb_exp_affine(iv_neg(half_S), half_S)
    e2s_m = cheb_exp_affine(iv_neg(S), S)

    return Witness(
        r1=r1, r2=r2, R_eff=R_eff, Bth_p=Bth_p, Bz_p=Bz_p, Bz_m=Bz_m,
        eps1=eps1, eps2=eps2, kappa_tor=kappa_tor, S=S, is_shell_core=is_shell_core,
        tab=tab, eta=eta, w=w, hp=hp, hm=hm, phip=phip, phim=phim,
        es_p=es_p, e2s_p=e2s_p, es_m=es_m, e2s_m=e2s_m,
    )


def run_selftest() -> None:
    audit_ast_zero_float_and_assert([pathlib.Path(__file__).resolve()])
    tab = SfTable(iv_int(2))
    a = SfField(SF_EVEN)
    b = SfField(SF_ODD)
    i21, _ = tab.canon(2, 1)
    i10, _ = tab.canon(1, 0)
    a.add_mode(i21, cheb_const(iv_frac(1, 4)))
    b.add_mode(i10, cheb_const(iv_frac(1, 2)))
    ab = sf_mul(tab, a, b)
    i31, _ = tab.canon(3, 1)
    i11, _ = tab.canon(1, 1)
    # cos(2t+p)*sin(t) = (1/2)sin(3t+p) - (1/2)sin(t+p) => (1/16) sin(3t+p) - (1/16) sin(t+p)
    require(ab.ch[i31].c[0] == iv_frac(1, 16) and ab.ch[i11].c[0] == iv_frac(-1, 16), "sf_mul parity sign check")
    print("dyadic_sf_field.py SELFTEST PASS (256-bit dyadic, zero float, zero assert)")


if __name__ == "__main__":
    if "--selftest" in sys.argv:
        run_selftest()
    else:
        run_selftest()
