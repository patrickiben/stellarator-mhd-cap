/*
 * cert_3d_stellarator_nk_mpfr.c — Outward-Rounded 192-bit MPFR Newton-Kantorovich
 * Existence & Local Uniqueness Certifier for Genuinely 3D Non-Symmetric Sharp-Boundary
 * (MRxMHD) Stellarator Equilibria — BOTH Straight Solid-Core (kappa_tor = 0) AND
 * Curved 3D Toroidal Shell Embedded in Euclidean R^3 (kappa_tor = 1/R_0 > 0)!
 *
 * Modular Architecture (ZERO magic numbers, ZERO point sampling, ZERO IEEE-754 in certified bounds):
 *   - witness_iv.h     : 192-bit witness loader, exact r1==1 && r2==2 guard, endpoint enforcement
 *   - ode_bessel_iv.h  : exact Bessel I_m, Picard-Taylor Wronskian ODE, Bochner H^2_s + C_ut_inf_0
 *   - tiers12_iv.h     : exact single-beat/multi-beat Tiers 1-2 contraction + opposite-face Fréchet
 *   - tier3_exact_iv.h : exact all-orders linearized BVP & surface pressure-jump certifier (Tier 3)
 *   - ball_l2_iv.h     : first-principles ball L_2 and pressure-Lipschitz L_dp (incl. L_0 tilde_h)
 *
 * Compile:
 *   clang -O3 -Wall -Wextra -Werror -std=c11 -D_POSIX_C_SOURCE=200809L \
 *     -I/opt/homebrew/include mpfr/cert_3d_stellarator_nk_mpfr.c \
 *     -L/opt/homebrew/lib -lmpfr -lgmp -lm -o mpfr/cert_3d_stellarator_nk_mpfr
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define IV_PREC 192
#include "witness_iv.h"
#include "ode_bessel_iv.h"
#include "tiers12_iv.h"
#include "tier3_exact_iv.h"
#include "ball_l2_iv.h"

/* Compute exact unperturbed DF(0)(m,n), lam_+, lam_-, alpha_0 for a single mode (m, n) in 192-bit MPFR */
static void eval_mode_DF0(
    iv_t *df_out, iv_t *lam_p_out, iv_t *lam_m_out, iv_t *a0_out,
    const witness_t *W, int m, int n)
{
    int ma = m < 0 ? -m : m;
    iv_t kn, n_iv, r0, half, one, Bth2, wp, wm, t1, t2, atten;
    iv_init(&kn); iv_init(&n_iv); iv_init(&r0); iv_init(&half); iv_init(&one);
    iv_init(&Bth2); iv_init(&wp); iv_init(&wm); iv_init(&t1); iv_init(&t2); iv_init(&atten);
    iv_set_si(&one, 1); iv_set_frac_si(&half, 1, 2); iv_mul(&r0, &W->r1, &half);
    iv_set_si(&n_iv, n); iv_div(&kn, &n_iv, &W->R_eff);
    iv_sqr(&Bth2, &W->Bth_p);

    if (n == 0) {
        iv_t xrat, xp, num, den, m_iv;
        iv_init(&xrat); iv_init(&xp); iv_init(&num); iv_init(&den); iv_init(&m_iv);
        iv_set_si(&m_iv, ma);
        iv_div(&xrat, &W->r2, &W->r1);
        iv_pow_ui(&xp, &xrat, (unsigned long)(2 * ma));
        iv_sub(&num, &xp, &one); iv_add(&den, &xp, &one);
        iv_div(lam_p_out, &num, &den); iv_mul(lam_p_out, &m_iv, lam_p_out); iv_div(lam_p_out, lam_p_out, &W->r1);
        if (W->is_shell_core) {
            iv_set(lam_m_out, lam_p_out);
            iv_set_si(a0_out, 0);
        } else {
            iv_div(lam_m_out, &m_iv, &W->r1);
            iv_set(a0_out, &m_iv);
        }
        iv_clear(&xrat); iv_clear(&xp); iv_clear(&num); iv_clear(&den); iv_clear(&m_iv);
    } else {
        eval_shell_ode(lam_p_out, &atten, 1, ma, &kn, &W->r1, &W->r2);
        if (W->is_shell_core) {
            eval_shell_ode(lam_m_out, &atten, 0, ma, &kn, &r0, &W->r1);
            iv_set_si(a0_out, 0);
        } else {
            iv_t Im, Imp, kn_r1, kn_r0;
            iv_init(&Im); iv_init(&Imp); iv_init(&kn_r1); iv_init(&kn_r0);
            iv_mul(&kn_r1, &kn, &W->r1);
            eval_bessel_I_and_deriv(&Im, &Imp, ma, &kn_r1);
            iv_div(lam_m_out, &Imp, &Im); iv_mul(lam_m_out, &kn, lam_m_out);
            iv_mul(&kn_r0, &kn, &r0);
            eval_bessel_I_and_deriv(&Im, &Imp, ma, &kn_r0);
            iv_div(a0_out, &Imp, &Im); iv_mul(a0_out, &kn_r0, a0_out);
            iv_clear(&Im); iv_clear(&Imp); iv_clear(&kn_r1); iv_clear(&kn_r0);
        }
    }

    iv_t m_iv; iv_init(&m_iv); iv_set_si(&m_iv, m);
    iv_mul(&t1, &m_iv, &W->Bth_p); iv_div(&t1, &t1, &W->r1);
    iv_mul(&t2, &kn, &W->Bz_p); iv_add(&wp, &t1, &t2);
    iv_mul(&wm, &kn, &W->Bz_m);
    iv_sqr(&t1, &wp); iv_div(&t1, &t1, lam_p_out);
    iv_sqr(&t2, &wm); iv_div(&t2, &t2, lam_m_out);
    iv_add(df_out, &t1, &t2);
    iv_div(&t1, &Bth2, &W->r1);
    iv_sub(df_out, df_out, &t1);
    iv_require(mpfr_sgn(df_out->lo) > 0, "eval_mode_DF0 non-coercive!");

    iv_clear(&m_iv); iv_clear(&kn); iv_clear(&n_iv); iv_clear(&r0); iv_clear(&half); iv_clear(&one);
    iv_clear(&Bth2); iv_clear(&wp); iv_clear(&wm); iv_clear(&t1); iv_clear(&t2); iv_clear(&atten);
}

/* [NK-2] Evaluate exact 3D continuum bulk & boundary PDE residuals from cached witness metrics! */
static void eval_annulus_pde_residual_from_cache(
    mpfr_t r_bulk_l2_out, mpfr_t r_int_12_out, mpfr_t r_opp_12_out, mpfr_t l0h_l2_out,
    const witness_t *W, const witness_metric_cache_t *C, int is_outer, const iv_t *alpha0_arr)
{
    const sf_table_t *tab = &W->tab;
    const bulk_cache_t *B = &C->side[is_outer ? 0 : 1];
    const sf_field_t *u = is_outer ? W->phip : W->phim;
    const cheb_iv_t *e2s_ch = is_outer ? &W->e2s_p : &W->e2s_m;

    iv_t one, two, inv_R2; iv_init(&one); iv_init(&two); iv_init(&inv_R2);
    iv_set_si(&one, 1); iv_set_si(&two, 2); iv_sqr(&inv_R2, &W->R_eff); iv_div(&inv_R2, &one, &inv_R2);

    /* ||L_0 tilde_h||_{L^2(ell^1_0)} */
    sf_field_t *L0h = sf_alloc(SF_EVEN), *tmpE = sf_alloc(SF_EVEN), *tmpO = sf_alloc(SF_ODD);
    sf_add(L0h, B->hss, B->htt);
    sf_mul_cheb(tmpE, tab, B->hpp, e2s_ch); sf_scale(tmpE, tmpE, &inv_R2);
    sf_add(L0h, L0h, tmpE);
    sf_l2_ell1_0_norm(l0h_l2_out, tab, L0h, &W->S);
    sf_free(L0h); sf_free(tmpE);

    /* Exact bulk PDE residual r_bulk = L_{h,kappa}(Psi^(0) + u) */
    sf_field_t *r_bulk = sf_alloc(SF_ODD);
    sf_mul(r_bulk, tab, B->Ass, B->uss);
    sf_mul(tmpO, tab, B->Ast, B->ust); sf_scale(tmpO, tmpO, &two); sf_add(r_bulk, r_bulk, tmpO);
    sf_mul(tmpO, tab, B->Asp, B->usp); sf_scale(tmpO, tmpO, &two); sf_add(r_bulk, r_bulk, tmpO);
    sf_mul(tmpO, tab, B->Att, B->utt); sf_add(r_bulk, r_bulk, tmpO);
    sf_mul(tmpO, tab, B->App, B->upp); sf_add(r_bulk, r_bulk, tmpO);
    sf_mul(tmpO, tab, B->Ds, B->us);   sf_add(r_bulk, r_bulk, tmpO);
    if (C->has_kap) {
        sf_mul(tmpO, tab, B->Dth, B->ut_tot); sf_add(r_bulk, r_bulk, tmpO);
    }
    sf_l2_ell1_0_norm(r_bulk_l2_out, tab, r_bulk, &W->S);

    /* Exact boundary flux residual r_bdry = A_ss u_s + A_st (I + u_t) + A_sp (c R_eff + u_p) */
    sf_field_t *r_bdry = sf_alloc(SF_ODD);
    sf_mul(r_bdry, tab, B->Ass, B->us);
    sf_mul(tmpO, tab, B->Ast, B->ut_tot); sf_add(r_bdry, r_bdry, tmpO);
    sf_mul(tmpO, tab, B->Asp, B->up_tot); sf_add(r_bdry, r_bdry, tmpO);

    if (is_outer) {
        sf_face_ell1_12_norm(r_int_12_out, tab, r_bdry, 0, 0);
        sf_face_ell1_12_norm(r_opp_12_out, tab, r_bdry, 1, 0);
    } else {
        sf_face_ell1_12_norm(r_int_12_out, tab, r_bdry, 1, 0);
        if (W->is_shell_core) {
            sf_face_ell1_12_norm(r_opp_12_out, tab, r_bdry, 0, 0);
        } else {
            sf_field_t *r_core = sf_alloc(SF_ODD); sf_copy(r_core, r_bdry);
            for (int i = 1; i < tab->count; i++) {
                if (!u->active[i]) continue;
                cheb_iv_t au; cheb_init(&au); iv_t na0; iv_init(&na0); iv_neg(&na0, &alpha0_arr[i]);
                cheb_scale(&au, &u->ch[i], &na0); sf_add_mode(r_core, i, &au);
                cheb_clear(&au); iv_clear(&na0);
            }
            sf_face_ell1_12_norm(r_opp_12_out, tab, r_core, 0, 0);
            sf_free(r_core);
        }
    }

    iv_clear(&one); iv_clear(&two); iv_clear(&inv_R2);
    sf_free(tmpO); sf_free(r_bulk); sf_free(r_bdry);
}

/* [NK-2] Surface pressure residual delta_0 and mean pressure jump enclosure from cached surface fields! */
static void eval_surface_pressure_residual_from_cache(
    mpfr_t res_12_out, iv_t *dp_tilde_out, mpfr_t dp_err_out,
    const witness_t *W, const witness_metric_cache_t *C,
    mpfr_srcptr dphi_p_B0, mpfr_srcptr dphi_m_B0,
    const bochner_iv_t *bp_glob, const bochner_iv_t *bm_glob)
{
    const sf_table_t *tab = &W->tab;
    iv_set(dp_tilde_out, &C->Pdiff->ch[0].c[0]);
    mpfr_sub(dp_tilde_out->lo, dp_tilde_out->lo, C->Pdiff->rem_0, MPFR_RNDD);
    mpfr_add(dp_tilde_out->hi, dp_tilde_out->hi, C->Pdiff->rem_0, MPFR_RNDU);

    mpfr_t res_tilde, prop_err;
    mpfr_init2(res_tilde, IV_PREC); mpfr_init2(prop_err, IV_PREC);
    sf_face_ell1_12_norm(res_tilde, tab, C->Pdiff, 0, 1);

    mpfr_set_si(prop_err, 0, MPFR_RNDU);
    mpfr_srcptr dp_B0[2] = { dphi_p_B0, dphi_m_B0 };
    const bochner_iv_t *bg[2] = { bp_glob, bm_glob };
    for (int s = 0; s < 2; s++) {
        mpfr_t dut, dup_R, dWcr, e1, e2, e3, sum_e, tmp;
        mpfr_init2(dut, IV_PREC); mpfr_init2(dup_R, IV_PREC); mpfr_init2(dWcr, IV_PREC);
        mpfr_init2(e1, IV_PREC); mpfr_init2(e2, IV_PREC); mpfr_init2(e3, IV_PREC);
        mpfr_init2(sum_e, IV_PREC); mpfr_init2(tmp, IV_PREC);

        mpfr_mul(dut, bg[s]->C_tr0_ut, dp_B0[s], MPFR_RNDU);
        mpfr_mul(dup_R, bg[s]->C_tr0_up, dp_B0[s], MPFR_RNDU);

        mpfr_mul_ui(e1, C->n_Ut[s], 2, MPFR_RNDU); mpfr_add(e1, e1, dut, MPFR_RNDU);
        mpfr_mul(e1, e1, dut, MPFR_RNDU); mpfr_mul(e1, e1, C->n_em2, MPFR_RNDU); mpfr_div_ui(e1, e1, 2, MPFR_RNDU);

        mpfr_mul_ui(e2, C->n_UpR[s], 2, MPFR_RNDU); mpfr_add(e2, e2, dup_R, MPFR_RNDU);
        mpfr_mul(e2, e2, dup_R, MPFR_RNDU); mpfr_mul(e2, e2, C->n_irho2, MPFR_RNDU); mpfr_div_ui(e2, e2, 2, MPFR_RNDU);

        mpfr_mul(dWcr, C->n_epR, dut, MPFR_RNDU); mpfr_mul(tmp, C->n_et, dup_R, MPFR_RNDU); mpfr_add(dWcr, dWcr, tmp, MPFR_RNDU);
        mpfr_mul_ui(e3, C->n_WcrR[s], 2, MPFR_RNDU); mpfr_add(e3, e3, dWcr, MPFR_RNDU);
        mpfr_mul(e3, e3, dWcr, MPFR_RNDU); mpfr_mul(e3, e3, C->n_irho2, MPFR_RNDU); mpfr_div_ui(e3, e3, 2, MPFR_RNDU);

        mpfr_add(sum_e, e1, e2, MPFR_RNDU); mpfr_add(sum_e, sum_e, e3, MPFR_RNDU);
        mpfr_mul(sum_e, sum_e, C->n_invD, MPFR_RNDU);
        mpfr_add(prop_err, prop_err, sum_e, MPFR_RNDU);

        mpfr_clear(dut); mpfr_clear(dup_R); mpfr_clear(dWcr);
        mpfr_clear(e1); mpfr_clear(e2); mpfr_clear(e3); mpfr_clear(sum_e); mpfr_clear(tmp);
    }

    mpfr_add(res_12_out, res_tilde, prop_err, MPFR_RNDU);
    mpfr_set(dp_err_out, prop_err, MPFR_RNDU);
    mpfr_clear(res_tilde); mpfr_clear(prop_err);
}

/* Exact 192-bit mode wavenumber (k0, mu_m) for integer (m, n) — ZERO double hypot! */
static void compute_mode_k_mu_iv(iv_t *k0_out, iv_t *mu_out, int m, int n, const iv_t *R_eff) {
    iv_t m_iv, n_iv, kn, m2, kn2, q4, ksq, musq;
    iv_init(&m_iv); iv_init(&n_iv); iv_init(&kn); iv_init(&m2); iv_init(&kn2);
    iv_init(&q4); iv_init(&ksq); iv_init(&musq);
    iv_set_si(&m_iv, m); iv_set_si(&n_iv, n); iv_div(&kn, &n_iv, R_eff);
    iv_sqr(&m2, &m_iv); iv_sqr(&kn2, &kn);
    iv_add(&ksq, &m2, &kn2); iv_sqrt(k0_out, &ksq);
    iv_set_frac_si(&q4, 1, 4); iv_mul(&musq, &q4, &kn2); iv_add(&musq, &m2, &musq);
    iv_sqrt(mu_out, &musq);
    iv_clear(&m_iv); iv_clear(&n_iv); iv_clear(&kn); iv_clear(&m2); iv_clear(&kn2);
    iv_clear(&q4); iv_clear(&ksq); iv_clear(&musq);
}

typedef struct {
    const char *delta0_q;
    const char *kappa0_q;
    const char *L2_q;
    const char *r_ball_q;
    const char *dp_lo_q;
    const char *eta21_q, *wE21_q;
    const char *eta32_q, *wE32_q;
    const char *eta10_q, *wE10_q;
    const char *eta11_q, *wE11_q;
} lean_gate_t;

static int nk6_gate_count = 0;   /* [REPAIR m7, audit 2026-12-07] counts the comparisons actually run */

static void require_mpfr_le_qstr(const mpfr_t x, const char *qstr, const char *label) {
    iv_require(!mpfr_nan_p(x), "[REPAIR m6] NaN reached a Lean mpq gate (mpfr_cmp_q would return 0)");
    nk6_gate_count++;
    mpq_t q; mpq_init(q);
    iv_require(mpq_set_str(q, qstr, 10) == 0, "invalid mpq_set_str in lean gate");
    mpq_canonicalize(q);
    int cmp = mpfr_cmp_q(x, q);
    mpq_clear(q);
    if (cmp > 0) {
        mpfr_fprintf(stderr, "FATAL LEAN-4 MPQ GATE FAILURE (%s): val=%.12RUe > %s\n",
                     label, x, qstr);
        exit(2);
    }
}

static void require_mpfr_ge_qstr(const mpfr_t x, const char *qstr, const char *label) {
    iv_require(!mpfr_nan_p(x), "[REPAIR m6] NaN reached a Lean mpq gate (mpfr_cmp_q would return 0)");
    nk6_gate_count++;
    mpq_t q; mpq_init(q);
    iv_require(mpq_set_str(q, qstr, 10) == 0, "invalid mpq_set_str in lean gate");
    mpq_canonicalize(q);
    int cmp = mpfr_cmp_q(x, q);
    mpq_clear(q);
    if (cmp < 0) {
        mpfr_fprintf(stderr, "FATAL LEAN-4 MPQ GATE FAILURE (%s): val=%.12RDe < %s\n",
                     label, x, qstr);
        exit(2);
    }
}

static void certify_witness(const char *label, const char *path, const lean_gate_t *gate) {
    struct timespec ts0, ts1;
    clock_gettime(CLOCK_MONOTONIC, &ts0);
    printf("================================================================================\n");
    printf("  CERTIFYING: %s\n", label);
    printf("  Witness: %s\n", path);
    printf("================================================================================\n");

    witness_t W;
    witness_load(&W, path);
    const sf_table_t *tab = &W.tab;

    /* [NK-1] Global Coercivity & Exact Unperturbed Spectrum on ALL modes k_0 <= K_N = 10 + analytic tail */
    iv_t alpha0_arr[SF_MAX_MODES], df0_arr[SF_MAX_MODES], lp_arr[SF_MAX_MODES], lm_arr[SF_MAX_MODES];
    for (int i = 0; i < tab->count; i++) {
        iv_init(&alpha0_arr[i]); iv_init(&df0_arr[i]); iv_init(&lp_arr[i]); iv_init(&lm_arr[i]);
    }

    iv_t c_min_glob, one, half, k_half, mu_half;
    iv_init(&c_min_glob); iv_init(&one); iv_init(&half); iv_init(&k_half); iv_init(&mu_half);
    iv_set_si(&one, 1); iv_set_frac_si(&half, 1, 2); iv_set_frac_si(&k_half, 1, 2); iv_set_frac_si(&mu_half, 1, 4);

    iv_t Bth2, Bzp2, Bzm2, tr, det, disc, sdisc, mu_min, sqrt_mu, K_N, K_out, gamma_t, tmp, tmp2;
    iv_init(&Bth2); iv_init(&Bzp2); iv_init(&Bzm2); iv_init(&tr); iv_init(&det);
    iv_init(&disc); iv_init(&sdisc); iv_init(&mu_min); iv_init(&sqrt_mu);
    iv_init(&K_N); iv_init(&K_out); iv_init(&gamma_t); iv_init(&tmp); iv_init(&tmp2);
    iv_sqr(&Bth2, &W.Bth_p); iv_sqr(&Bzp2, &W.Bz_p); iv_sqr(&Bzm2, &W.Bz_m);
    iv_add(&tr, &Bth2, &Bzp2); iv_add(&tr, &tr, &Bzm2);
    iv_mul(&det, &Bth2, &Bzm2);
    iv_sqr(&disc, &tr); iv_t four; iv_init(&four); iv_set_si(&four, 4);
    iv_mul(&tmp, &four, &det); iv_sub(&disc, &disc, &tmp); iv_sqrt(&sdisc, &disc);
    iv_add(&tmp, &tr, &sdisc); iv_t two; iv_init(&two); iv_set_si(&two, 2);
    iv_mul(&mu_min, &two, &det); iv_div(&mu_min, &mu_min, &tmp);
    iv_sqrt(&sqrt_mu, &mu_min);
    iv_clear(&four); iv_clear(&two);

    /* Exact rational K_N = 10, main threshold k_b <= 13/4 = 3.25 => exact K_out = 10 - 13/4 = 27/4 = 6.75! */
    const int KN_INT = 10;
    iv_set_si(&K_N, KN_INT);
    iv_set_frac_si(&K_out, 27, 4);

    iv_add(&tmp, &K_N, &half); iv_div(&gamma_t, &K_N, &tmp);
    iv_mul(&tmp, &K_N, &mu_min); iv_div(&tmp, &Bth2, &tmp); iv_sub(&gamma_t, &gamma_t, &tmp);
    iv_require(mpfr_sgn(gamma_t.lo) > 0, "tail gamma <= 0");

    iv_t c_tail, C_inv_tail, C_wp_tail, C_wm_tail, C_wp_glob, C_wm_glob;
    iv_init(&c_tail); iv_init(&C_inv_tail); iv_init(&C_wp_tail); iv_init(&C_wm_tail);
    iv_init(&C_wp_glob); iv_init(&C_wm_glob);
    iv_add(&tmp, &one, &K_N); iv_div(&tmp, &K_N, &tmp);
    iv_mul(&c_tail, &gamma_t, &mu_min); iv_mul(&c_tail, &c_tail, &tmp);
    iv_div(&C_inv_tail, &one, &c_tail);
    iv_mul(&tmp, &gamma_t, &sqrt_mu); iv_div(&C_wp_tail, &one, &tmp);
    iv_set(&C_wm_tail, &C_wp_tail);
    iv_set(&C_wp_glob, &C_wp_tail); iv_set(&C_wm_glob, &C_wm_tail);
    iv_set(&c_min_glob, &c_tail);

    /* Exact integer-box sweep covering EVERY mode with k_0 <= K_N (ZERO double hypot!) */
    int n_max_sweep = (int)mpfr_get_si(W.R_eff.hi, MPFR_RNDU) * KN_INT + 2;
    int n_checked = 0;
    for (int n = 0; n <= n_max_sweep; n++) {
        int m_lo = (n == 0) ? 1 : -KN_INT;
        for (int m = m_lo; m <= KN_INT; m++) {
            iv_t k0, mu_m; iv_init(&k0); iv_init(&mu_m);
            compute_mode_k_mu_iv(&k0, &mu_m, m, n, &W.R_eff);
            /* Include every mode whose lower bound k0.lo <= K_N (strict overlap at boundary k0 == K_N!) */
            if (mpfr_greater_p(k0.lo, K_N.hi)) { iv_clear(&k0); iv_clear(&mu_m); continue; }

            iv_t df, lp, lm, a0; iv_init(&df); iv_init(&lp); iv_init(&lm); iv_init(&a0);
            eval_mode_DF0(&df, &lp, &lm, &a0, &W, m, n);
            n_checked++;
            int sg = 1, idx = sf_canon(tab, m, n, &sg);
            if (idx > 0 && sg == 1) {
                iv_set(&df0_arr[idx], &df); iv_set(&lp_arr[idx], &lp);
                iv_set(&lm_arr[idx], &lm); iv_set(&alpha0_arr[idx], &a0);
            }
            iv_t kn, n_iv, m_iv, om, c_v, wp_v, wm_v, ab_v;
            iv_init(&kn); iv_init(&n_iv); iv_init(&m_iv); iv_init(&om);
            iv_init(&c_v); iv_init(&wp_v); iv_init(&wm_v); iv_init(&ab_v);
            iv_set_si(&m_iv, m); iv_set_si(&n_iv, n); iv_div(&kn, &n_iv, &W.R_eff);
            iv_add(&om, &one, &k0); iv_div(&c_v, &df, &om);
            if (mpfr_less_p(c_v.lo, c_min_glob.lo)) iv_set(&c_min_glob, &c_v);
            iv_mul(&tmp, &m_iv, &W.Bth_p); iv_mul(&tmp2, &kn, &W.Bz_p); iv_add(&wp_v, &tmp, &tmp2);
            iv_abs(&ab_v, &wp_v); iv_div(&ab_v, &ab_v, &df);
            if (mpfr_greater_p(ab_v.hi, C_wp_glob.hi)) iv_set(&C_wp_glob, &ab_v);
            iv_mul(&wm_v, &kn, &W.Bz_m);
            iv_abs(&ab_v, &wm_v); iv_div(&ab_v, &ab_v, &df);
            if (mpfr_greater_p(ab_v.hi, C_wm_glob.hi)) iv_set(&C_wm_glob, &ab_v);

            iv_clear(&kn); iv_clear(&n_iv); iv_clear(&m_iv); iv_clear(&om);
            iv_clear(&c_v); iv_clear(&wp_v); iv_clear(&wm_v); iv_clear(&ab_v);
            iv_clear(&df); iv_clear(&lp); iv_clear(&lm); iv_clear(&a0);
            iv_clear(&k0); iv_clear(&mu_m);
        }
    }
    for (int i = 1; i < tab->count; i++) {
        if (mpfr_zero_p(df0_arr[i].hi)) {
            eval_mode_DF0(&df0_arr[i], &lp_arr[i], &lm_arr[i], &alpha0_arr[i], &W, tab->m[i], tab->n[i]);
        }
    }
    iv_require(mpfr_sgn(c_min_glob.lo) > 0, "[NK-1] Global coercivity failed!");
    mpfr_printf("  [NK-1] Global coercivity (%d modes <= %d + tail, Wronskian PASS): c_min >= %.6RDf  (C_inv_tail <= %.2RUf)\n",
                n_checked, KN_INT, c_min_glob.lo, C_inv_tail.hi);

    /* [NK-2] Build witness metric cache ONCE, compute Bochner bounds, exact continuum residuals & q_glob! */
    witness_metric_cache_t cache;
    witness_metric_cache_init(&cache, &W);

    bochner_iv_t bp_glob, bm_glob, bp_tail, bm_tail, bp_out, bm_out;
    bochner_init(&bp_glob); bochner_init(&bm_glob); bochner_init(&bp_tail);
    bochner_init(&bm_tail); bochner_init(&bp_out); bochner_init(&bm_out);
    compute_bochner_bounds(&bp_glob, 1, W.is_shell_core, &k_half, &k_half, &W.S);
    compute_bochner_bounds(&bm_glob, 0, W.is_shell_core, &k_half, &mu_half, &W.S);
    iv_t mu_tail, mu_out; iv_init(&mu_tail); iv_init(&mu_out);
    iv_mul(&mu_tail, &K_N, &half); iv_mul(&mu_out, &K_out, &half);
    compute_bochner_bounds(&bp_tail, 1, W.is_shell_core, &K_N, &K_N, &W.S);
    compute_bochner_bounds(&bm_tail, 0, W.is_shell_core, &K_N, &mu_tail, &W.S);
    compute_bochner_bounds(&bp_out, 1, W.is_shell_core, &K_out, &K_out, &W.S);
    compute_bochner_bounds(&bm_out, 0, W.is_shell_core, &K_out, &mu_out, &W.S);

    witness_norms_t wn_p, wn_m, wn_p_tail, wn_m_tail;
    wnorms_init(&wn_p); wnorms_init(&wn_m); wnorms_init(&wn_p_tail); wnorms_init(&wn_m_tail);
    compute_witness_norms(&wn_p, &W, 1, NULL);
    compute_witness_norms(&wn_m, &W, 0, NULL);
    compute_witness_norms(&wn_p_tail, &W, 1, K_N.lo);
    compute_witness_norms(&wn_m_tail, &W, 0, K_N.lo);

    mpfr_t rb_p, ri_p, ro_p, lh_p, rb_m, ri_m, ro_m, lh_m, q_glob_p, q_glob_m;
    mpfr_t dphi_p, dphi_m, delta_0, dp_err, one_m, inv_1mq, d1, d2;
    mpfr_init2(rb_p, IV_PREC); mpfr_init2(ri_p, IV_PREC); mpfr_init2(ro_p, IV_PREC); mpfr_init2(lh_p, IV_PREC);
    mpfr_init2(rb_m, IV_PREC); mpfr_init2(ri_m, IV_PREC); mpfr_init2(ro_m, IV_PREC); mpfr_init2(lh_m, IV_PREC);
    mpfr_init2(q_glob_p, IV_PREC); mpfr_init2(q_glob_m, IV_PREC);
    mpfr_init2(dphi_p, IV_PREC); mpfr_init2(dphi_m, IV_PREC); mpfr_init2(delta_0, IV_PREC); mpfr_init2(dp_err, IV_PREC);
    mpfr_init2(one_m, IV_PREC); mpfr_init2(inv_1mq, IV_PREC); mpfr_init2(d1, IV_PREC); mpfr_init2(d2, IV_PREC);
    mpfr_set_si(one_m, 1, MPFR_RNDU);

    eval_annulus_pde_residual_from_cache(rb_p, ri_p, ro_p, lh_p, &W, &cache, 1, alpha0_arr);
    eval_annulus_pde_residual_from_cache(rb_m, ri_m, ro_m, lh_m, &W, &cache, 0, alpha0_arr);

    compute_q_glob(q_glob_p, &W, 1, &wn_p, &bp_glob, lh_p);
    compute_q_glob(q_glob_m, &W, 0, &wn_m, &bm_glob, lh_m);
    iv_require(mpfr_cmp_d(q_glob_p, 0.9) < 0 && mpfr_cmp_d(q_glob_m, 0.9) < 0, "[NK-2] q_glob >= 0.9!");

    mpfr_sub(d1, one_m, q_glob_p, MPFR_RNDD); mpfr_ui_div(inv_1mq, 1, d1, MPFR_RNDU);
    mpfr_mul(dphi_p, bp_glob.C_bf, rb_p, MPFR_RNDU);
    mpfr_mul(d1, bp_glob.C_bF_int, ri_p, MPFR_RNDU); mpfr_add(dphi_p, dphi_p, d1, MPFR_RNDU);
    mpfr_mul(d1, bp_glob.C_bF_opp, ro_p, MPFR_RNDU); mpfr_add(dphi_p, dphi_p, d1, MPFR_RNDU);
    mpfr_mul(dphi_p, dphi_p, inv_1mq, MPFR_RNDU);

    mpfr_sub(d1, one_m, q_glob_m, MPFR_RNDD); mpfr_ui_div(inv_1mq, 1, d1, MPFR_RNDU);
    mpfr_mul(dphi_m, bm_glob.C_bf, rb_m, MPFR_RNDU);
    mpfr_mul(d1, bm_glob.C_bF_int, ri_m, MPFR_RNDU); mpfr_add(dphi_m, dphi_m, d1, MPFR_RNDU);
    mpfr_mul(d1, bm_glob.C_bF_opp, ro_m, MPFR_RNDU); mpfr_add(dphi_m, dphi_m, d1, MPFR_RNDU);
    mpfr_mul(dphi_m, dphi_m, inv_1mq, MPFR_RNDU);

    iv_t dp_tilde; iv_init(&dp_tilde);
    eval_surface_pressure_residual_from_cache(delta_0, &dp_tilde, dp_err, &W, &cache, dphi_p, dphi_m, &bp_glob, &bm_glob);
    printf("  [NK-2] 3D Continuum PDE Residual (ZERO point sampling!):\n");
    mpfr_printf("         q_glob=(%.4RUf, %.4RUf), ||L0 h||=(%.2RUe, %.2RUe)\n",
                q_glob_p, q_glob_m, lh_p, lh_m);
    mpfr_printf("         A_+ res=(bulk %.2RUe, int %.2RUe, wall %.2RUe) => ||dphi_+||_B0 <= %.2RUe\n",
                rb_p, ri_p, ro_p, dphi_p);
    mpfr_printf("         A_- res=(bulk %.2RUe, int %.2RUe, core %.2RUe) => ||dphi_-||_B0 <= %.2RUe\n",
                rb_m, ri_m, ro_m, dphi_m);
    mpfr_printf("         ==> Surface residual delta_0 = ||F(tilde_eta)||_{1/2} <= %.3RUe\n", delta_0);

    /* [NK-3] Exhaustive 3-Tier Contraction Proof kappa_0 < 1 over 100% of Z^2 \ {(0,0)}! */
    mpfr_t kappa_tail, kappa_t2, kappa_t3, kappa_0;
    mpfr_init2(kappa_tail, IV_PREC); mpfr_init2(kappa_t2, IV_PREC);
    mpfr_init2(kappa_t3, IV_PREC); mpfr_init2(kappa_0, IV_PREC);

    /* List ALL active _main modes (is_main_mode(tab, i) == 1, plus (1,0) if curved) for exact Tier 2 k_out_min! */
    int main_m[64], main_n[64], n_main = 0;
    for (int i = 1; i < tab->count; i++) {
        if (is_main_mode(tab, i) &&
            (W.hp->active[i] || W.phip->active[i] || W.hm->active[i] || W.phim->active[i] ||
             (cache.has_kap && tab->m[i] == 1 && tab->n[i] == 0))) {
            iv_require(n_main < 64, "n_main overflow");
            main_m[n_main] = tab->m[i]; main_n[n_main] = tab->n[i]; n_main++;
        }
    }

    /* Tier 1: infinite tail k_0 >= K_N = 10 (strictly mu_in_m >= K_N / 2 = mu_tail, K_out = 27/4 = 6.75!) */
    eval_analytic_contraction_bound(
        kappa_tail, &W, &K_N, &mu_tail, &C_inv_tail, &C_wp_tail, &C_wm_tail,
        &bp_tail, &bm_tail, &bp_out, &bm_out, &bp_glob, &bm_glob,
        &wn_p, &wn_m /* [REPAIR C1] untamed A_- norms */, &wn_p_tail, &wn_m_tail,
        q_glob_p, q_glob_m, dphi_p, dphi_m, lh_p, lh_m, 1);

    mpfr_set_si(kappa_t2, 0, MPFR_RNDU);
    mpfr_set_si(kappa_t3, 0, MPFR_RNDU);
    int cnt_t2 = 0, cnt_t3 = 0;
    int worst_t3_m = 0, worst_t3_n = 0;

    /* Exact sweep over ALL modes whose k_0.lo < K_N (guaranteed overlap with Tier 1 k_0 >= K_N!) */
    for (int n = 0; n <= n_max_sweep; n++) {
        int m_lo = (n == 0) ? 1 : -KN_INT;
        for (int m = m_lo; m <= KN_INT; m++) {
            iv_t k0, mu_m; iv_init(&k0); iv_init(&mu_m);
            compute_mode_k_mu_iv(&k0, &mu_m, m, n, &W.R_eff);
            if (mpfr_greaterequal_p(k0.lo, K_N.hi)) { iv_clear(&k0); iv_clear(&mu_m); continue; }

            iv_t m_iv, n_iv, kn, om, df, lp, lm, a0, wp, wm, cinv_j, cwp_j, cwm_j;
            iv_init(&m_iv); iv_init(&n_iv); iv_init(&kn); iv_init(&om);
            iv_init(&df); iv_init(&lp); iv_init(&lm); iv_init(&a0);
            iv_init(&wp); iv_init(&wm); iv_init(&cinv_j); iv_init(&cwp_j); iv_init(&cwm_j);
            iv_set_si(&m_iv, m); iv_set_si(&n_iv, n); iv_div(&kn, &n_iv, &W.R_eff);
            iv_add(&om, &one, &k0);

            int sg = 1, idx = sf_canon(tab, m, n, &sg);
            if (idx > 0 && sg == 1) {
                iv_set(&df, &df0_arr[idx]); iv_set(&a0, &alpha0_arr[idx]);
            } else {
                eval_mode_DF0(&df, &lp, &lm, &a0, &W, m, n);
            }
            iv_mul(&tmp, &m_iv, &W.Bth_p); iv_mul(&tmp2, &kn, &W.Bz_p); iv_add(&wp, &tmp, &tmp2);
            iv_mul(&wm, &kn, &W.Bz_m);
            iv_div(&cinv_j, &om, &df);
            iv_abs(&tmp, &wp); iv_div(&cwp_j, &tmp, &df);
            iv_abs(&tmp, &wm); iv_div(&cwm_j, &tmp, &df);

            /* Exact 192-bit min output wavenumber over ALL active _main modes (m +- m_b, n +- n_b) — ZERO double! */
            iv_t ko_iv, muo_iv; iv_init(&ko_iv); iv_init(&muo_iv);
            int have_out = 0;
            for (int b = 0; b < n_main; b++) {
                for (int sgn = -1; sgn <= 1; sgn += 2) {
                    int bm = m + sgn * main_m[b], bn = n + sgn * main_n[b];
                    if (bm == 0 && bn == 0) continue;
                    iv_t bk, bmu; iv_init(&bk); iv_init(&bmu);
                    compute_mode_k_mu_iv(&bk, &bmu, bm, bn, &W.R_eff);
                    if (!have_out || mpfr_less_p(bk.lo, ko_iv.lo)) iv_set(&ko_iv, &bk);
                    if (!have_out || mpfr_less_p(bmu.lo, muo_iv.lo)) iv_set(&muo_iv, &bmu);
                    have_out = 1;
                    iv_clear(&bk); iv_clear(&bmu);
                }
            }
            iv_require(have_out, "tier2 no active _main modes");

            bochner_iv_t bp_j, bm_j, bp_jo, bm_jo;
            bochner_init(&bp_j); bochner_init(&bm_j); bochner_init(&bp_jo); bochner_init(&bm_jo);
            compute_bochner_bounds(&bp_j, 1, W.is_shell_core, &k0, &k0, &W.S);
            compute_bochner_bounds(&bm_j, 0, W.is_shell_core, &k0, &mu_m, &W.S);
            compute_bochner_bounds(&bp_jo, 1, W.is_shell_core, &ko_iv, &ko_iv, &W.S);
            compute_bochner_bounds(&bm_jo, 0, W.is_shell_core, &ko_iv, &muo_iv, &W.S);

            mpfr_t kj; mpfr_init2(kj, IV_PREC);
            eval_analytic_contraction_bound(
                kj, &W, &k0, &mu_m, &cinv_j, &cwp_j, &cwm_j,
                &bp_j, &bm_j, &bp_jo, &bm_jo, &bp_glob, &bm_glob,
                &wn_p, &wn_m /* [REPAIR C1] */, &wn_p, &wn_m,
                q_glob_p, q_glob_m, dphi_p, dphi_m, lh_p, lh_m, 0);

            if (mpfr_cmp_d(kj, 0.70) <= 0) {
                cnt_t2++;
                if (mpfr_greater_p(kj, kappa_t2)) mpfr_set(kappa_t2, kj, MPFR_RNDU);
            } else {
                mpfr_t kj3; mpfr_init2(kj3, IV_PREC);
                eval_tier3_mode_exact_all_orders(
                    kj3, &W, &cache, m, n, &df, &a0, alpha0_arr,
                    &bp_glob, &bm_glob, q_glob_p, q_glob_m, dphi_p, dphi_m, dp_err);
                cnt_t3++;
                if (mpfr_greater_p(kj3, kappa_t3)) {
                    mpfr_set(kappa_t3, kj3, MPFR_RNDU);
                    worst_t3_m = m; worst_t3_n = n;
                }
                mpfr_clear(kj3);
            }

            mpfr_clear(kj);
            bochner_clear(&bp_j); bochner_clear(&bm_j); bochner_clear(&bp_jo); bochner_clear(&bm_jo);
            iv_clear(&ko_iv); iv_clear(&muo_iv);
            iv_clear(&m_iv); iv_clear(&n_iv); iv_clear(&kn); iv_clear(&om);
            iv_clear(&df); iv_clear(&lp); iv_clear(&lm); iv_clear(&a0);
            iv_clear(&wp); iv_clear(&wm); iv_clear(&cinv_j); iv_clear(&cwp_j); iv_clear(&cwm_j);
            iv_clear(&k0); iv_clear(&mu_m);
        }
    }

    mpfr_max(kappa_0, kappa_tail, kappa_t2, MPFR_RNDU);
    mpfr_max(kappa_0, kappa_0, kappa_t3, MPFR_RNDU);
    printf("  [NK-3] 3-Tier Exhaustive Contraction on Z^2\\{(0,0)} (ZERO magic numbers!):\n");
    mpfr_printf("         Tier 1 (infinite tail k0 >= %d):           kappa_tail <= %.5RUf\n", KN_INT, kappa_tail);
    mpfr_printf("         Tier 2 (%d modes, per-mode Bochner):       kappa_t2   <= %.5RUf\n", cnt_t2, kappa_t2);
    mpfr_printf("         Tier 3 (%d modes, exact all-orders BVP):   kappa_t3   <= %.5RUf  (worst (%d,%d))\n",
                cnt_t3, kappa_t3, worst_t3_m, worst_t3_n);
    mpfr_printf("         ==> GLOBAL LINEARIZED CONTRACTION kappa_0 <= %.5RUf < 1\n", kappa_0);
    iv_require(mpfr_cmp_si(kappa_0, 1) < 0, "[NK-3] kappa_0 >= 1!");

    /* [NK-4] Exact First-Principles Ball Contraction & Self-Map on B_r(tilde_eta) in E-norm! */
    mpfr_t C_inv_glob, L2, Ldp, r_guard, r_ball, K_lip, T_self, dp_lo, r_32;
    mpfr_init2(C_inv_glob, IV_PREC); mpfr_init2(L2, IV_PREC); mpfr_init2(Ldp, IV_PREC);
    mpfr_init2(r_guard, IV_PREC); mpfr_init2(r_ball, IV_PREC);
    mpfr_init2(K_lip, IV_PREC); mpfr_init2(T_self, IV_PREC); mpfr_init2(dp_lo, IV_PREC); mpfr_init2(r_32, IV_PREC);

    mpfr_ui_div(C_inv_glob, 1, c_min_glob.lo, MPFR_RNDU);
    mpfr_set_ui(r_guard, 1, MPFR_RNDU); mpfr_div_ui(r_guard, r_guard, 100000, MPFR_RNDU);

    iv_t zero_iv; iv_init(&zero_iv); iv_set_si(&zero_iv, 0);
    ball_side_in_t bsp = {
        1, W.is_shell_core, &W.S, &W.kappa_tor, &W.Bth_p, &W.Bz_p, &bp_glob, C_wp_glob.hi,
        wn_p.h0, wn_p.hs0, wn_p.ht0, wn_p.hp0, wn_p.h0_f0, wn_p.hs0_f0, wn_p.ht0_f0, wn_p.hp0_f0,
        wn_p.hw_f, wn_p.hsw_f, wn_p.htw_f, wn_p.hpw_f,
        wn_p.h_ss_l2, wn_p.h_st_l2, wn_p.h_sp_l2, wn_p.h_tt_l2, wn_p.h_pp_l2, lh_p
    };
    ball_side_in_t bsm = {
        0, W.is_shell_core, &W.S, &W.kappa_tor, &zero_iv, &W.Bz_m, &bm_glob, C_wm_glob.hi,
        wn_m.h0, wn_m.hs0, wn_m.ht0, wn_m.hp0, wn_m.h0_f0, wn_m.hs0_f0, wn_m.ht0_f0, wn_m.hp0_f0,
        wn_m.hw_f, wn_m.hsw_f, wn_m.htw_f, wn_m.hpw_f,
        wn_m.h_ss_l2, wn_m.h_st_l2, wn_m.h_sp_l2, wn_m.h_tt_l2, wn_m.h_pp_l2, lh_m
    };
    compute_exact_ball_L2_and_dp_lip(L2, Ldp, &bsp, &bsm, C_inv_glob, r_guard);
    iv_clear(&zero_iv);

    mpfr_sub(d1, one_m, kappa_0, MPFR_RNDD);
    mpfr_mul_ui(r_ball, delta_0, 2, MPFR_RNDU);
    mpfr_div(r_ball, r_ball, d1, MPFR_RNDU);
    mpfr_mul(r_32, C_inv_glob, r_ball, MPFR_RNDU);
    iv_require(mpfr_lessequal_p(r_32, r_guard), "[NK-4] r_32 > r_guard!");

    mpfr_mul(d1, L2, r_ball, MPFR_RNDU);
    mpfr_add(K_lip, kappa_0, d1, MPFR_RNDU);
    mpfr_div_ui(d2, d1, 2, MPFR_RNDU); mpfr_add(d2, kappa_0, d2, MPFR_RNDU);
    mpfr_mul(d2, d2, r_ball, MPFR_RNDU); mpfr_add(T_self, delta_0, d2, MPFR_RNDU);
    iv_require(mpfr_cmp_si(K_lip, 1) < 0, "[NK-4] K_lip >= 1!");
    iv_require(mpfr_less_p(T_self, r_ball), "[NK-4] T_self >= r_ball!");

    /* [NK-5] Certified Positive Pressure Jump & Genuinely 3D Non-Symmetric Plasma Shaping! */
    mpfr_mul(d1, Ldp, r_ball, MPFR_RNDU); mpfr_add(d1, d1, dp_err, MPFR_RNDU);
    mpfr_sub(dp_lo, dp_tilde.lo, d1, MPFR_RNDD);
    iv_require(mpfr_sgn(dp_lo) > 0, "[NK-5] dp_lo <= 0!");

    int sg = 1;
    int i21 = sf_canon(tab, 2, 1, &sg);
    int i3m2 = sf_canon(tab, -3, 2, &sg);
    int i10 = sf_canon(tab, 1, 0, &sg);
    int i11 = sf_canon(tab, 1, 1, &sg);
    int check_modes[4] = { i21, i3m2, i10, i11 };
    const char *mnames[4] = { "(2,1) helicity-1", "(-3,2) helicity-2", "(1,0) Shafranov", "(1,1) tor-helical" };
    int n_mcheck = cache.has_kap ? 4 : 2;

    mpfr_t tr_ratio; mpfr_init2(tr_ratio, IV_PREC);
    mpfr_div(tr_ratio, T_self, r_ball, MPFR_RNDU);
    printf("  [NK-4] Exact First-Principles Banach Closure on B_r(tilde_eta) (ZERO magic numbers!):\n");
    mpfr_printf("         L_2 <= %.4RUe,  L_dp <= %.2RUf,  ball r_E = %.4RUe  (r_32 <= %.3RUe <= 1e-5)\n",
                L2, Ldp, r_ball, r_32);
    mpfr_printf("         T_self = %.4RUe < r_E = %.4RUe  (ratio <= %.5RUf < 1, PASS!)\n",
                T_self, r_ball, tr_ratio);
    mpfr_printf("         K_lip  <= %.6RUf < 1  (PASS!)\n", K_lip);
    mpfr_clear(tr_ratio);
    printf("  [NK-5] Certified Physics & Genuine 3D Non-Symmetry:\n");
    mpfr_printf("         Pressure jump Delta_p^* >= %.8RDf > 0  (PASS!)\n", dp_lo);
    for (int c = 0; c < n_mcheck; c++) {
        int idx = check_modes[c];
        iv_require(W.eta->active[idx], "missing required 3D mode in witness");
        mpfr_t wE_c, err_c, mag_lo;
        mpfr_init2(wE_c, IV_PREC); mpfr_init2(err_c, IV_PREC); mpfr_init2(mag_lo, IV_PREC);
        mpfr_mul(wE_c, tab->sqrt_omega[idx].lo, df0_arr[idx].lo, MPFR_RNDD);
        mpfr_div(err_c, r_ball, wE_c, MPFR_RNDU);
        iv_t ab; iv_init(&ab); iv_abs(&ab, &W.eta->ch[idx].c[0]);
        mpfr_sub(mag_lo, ab.lo, err_c, MPFR_RNDD);
        iv_require(mpfr_sgn(mag_lo) > 0, "certified 3D mode could vanish!");
        mpfr_printf("         |eta^* %s| >= %.6RDe > 0  (tilde>=%.6RDe, wE>=%.6RDf, err<=%.2RUe, PASS!)\n",
                    mnames[c], mag_lo, ab.lo, wE_c, err_c);
        iv_clear(&ab); mpfr_clear(wE_c); mpfr_clear(err_c); mpfr_clear(mag_lo);
    }

    /* [NK-6] Exact GMP mpfr_cmp_q Cross-Track Gates matching lean4/StellaratorProof/ExactWitness.lean! */
    if (gate != NULL) {
        nk6_gate_count = 0;
        require_mpfr_le_qstr(delta_0, gate->delta0_q, "delta0");
        require_mpfr_le_qstr(kappa_0, gate->kappa0_q, "kappa0");
        require_mpfr_le_qstr(L2, gate->L2_q, "L2");

        mpq_t rq; mpq_init(rq);
        iv_require(mpq_set_str(rq, gate->r_ball_q, 10) == 0, "invalid r_ball_q");
        mpq_canonicalize(rq);
        mpfr_t r_lean, r32_lean, dp_lean;
        mpfr_init2(r_lean, IV_PREC); mpfr_init2(r32_lean, IV_PREC); mpfr_init2(dp_lean, IV_PREC);
        mpfr_set_q(r_lean, rq, MPFR_RNDU);
        mpfr_mul(r32_lean, C_inv_glob, r_lean, MPFR_RNDU);
        iv_require(mpfr_lessequal_p(r32_lean, r_guard), "[NK-6] Lean r_ball exceeds L_2 guard!");
        nk6_gate_count++;
        mpfr_mul(d1, Ldp, r_lean, MPFR_RNDU); mpfr_add(d1, d1, dp_err, MPFR_RNDU);
        mpfr_sub(dp_lean, dp_tilde.lo, d1, MPFR_RNDD);
        require_mpfr_ge_qstr(dp_lean, gate->dp_lo_q, "dp_lo(r_lean)");
        mpfr_clear(r_lean); mpfr_clear(r32_lean); mpfr_clear(dp_lean); mpq_clear(rq);

        const char *m_mag_q[4] = { gate->eta21_q, gate->eta32_q, gate->eta10_q, gate->eta11_q };
        const char *m_wE_q[4]  = { gate->wE21_q,  gate->wE32_q,  gate->wE10_q,  gate->wE11_q };
        for (int c = 0; c < n_mcheck; c++) {
            if (m_mag_q[c] == NULL) continue;
            int idx = check_modes[c];
            mpfr_t wE_c; mpfr_init2(wE_c, IV_PREC);
            mpfr_mul(wE_c, tab->sqrt_omega[idx].lo, df0_arr[idx].lo, MPFR_RNDD);
            iv_t ab; iv_init(&ab); iv_abs(&ab, &W.eta->ch[idx].c[0]);
            require_mpfr_ge_qstr(ab.lo, m_mag_q[c], mnames[c]);
            require_mpfr_ge_qstr(wE_c,  m_wE_q[c],  mnames[c]);
            iv_clear(&ab); mpfr_clear(wE_c);
        }
        printf("  [NK-6] Lean 4 Cross-Track Exact mpfr_cmp_q Gates: ALL %d GATES PASSED!\n",
               nk6_gate_count);
    }

    clock_gettime(CLOCK_MONOTONIC, &ts1);
    double elapsed = (double)(ts1.tv_sec - ts0.tv_sec) + 1e-9 * (double)(ts1.tv_nsec - ts0.tv_nsec);
    printf("  ==> THEOREM CERTIFIED IN 192-BIT OUTWARD-ROUNDED MPFR! (elapsed %.2fs)\n\n", elapsed);

    /* Cleanup */
    mpfr_clear(C_inv_glob); mpfr_clear(L2); mpfr_clear(Ldp); mpfr_clear(r_guard);
    mpfr_clear(r_ball); mpfr_clear(K_lip); mpfr_clear(T_self); mpfr_clear(dp_lo); mpfr_clear(r_32);
    mpfr_clear(kappa_tail); mpfr_clear(kappa_t2); mpfr_clear(kappa_t3); mpfr_clear(kappa_0);
    iv_clear(&dp_tilde); mpfr_clear(one_m); mpfr_clear(inv_1mq); mpfr_clear(d1); mpfr_clear(d2);
    mpfr_clear(rb_p); mpfr_clear(ri_p); mpfr_clear(ro_p); mpfr_clear(lh_p);
    mpfr_clear(rb_m); mpfr_clear(ri_m); mpfr_clear(ro_m); mpfr_clear(lh_m);
    mpfr_clear(dphi_p); mpfr_clear(dphi_m); mpfr_clear(delta_0); mpfr_clear(dp_err);
    mpfr_clear(q_glob_p); mpfr_clear(q_glob_m);
    wnorms_clear(&wn_p); wnorms_clear(&wn_m); wnorms_clear(&wn_p_tail); wnorms_clear(&wn_m_tail);
    bochner_clear(&bp_glob); bochner_clear(&bm_glob); bochner_clear(&bp_tail);
    bochner_clear(&bm_tail); bochner_clear(&bp_out); bochner_clear(&bm_out);
    iv_clear(&mu_tail); iv_clear(&mu_out);
    witness_metric_cache_clear(&cache);
    iv_clear(&c_tail); iv_clear(&C_inv_tail); iv_clear(&C_wp_tail); iv_clear(&C_wm_tail);
    iv_clear(&C_wp_glob); iv_clear(&C_wm_glob);
    iv_clear(&Bth2); iv_clear(&Bzp2); iv_clear(&Bzm2); iv_clear(&tr); iv_clear(&det);
    iv_clear(&disc); iv_clear(&sdisc); iv_clear(&mu_min); iv_clear(&sqrt_mu);
    iv_clear(&K_N); iv_clear(&K_out); iv_clear(&gamma_t); iv_clear(&tmp); iv_clear(&tmp2);
    iv_clear(&c_min_glob); iv_clear(&one); iv_clear(&half); iv_clear(&k_half); iv_clear(&mu_half);
    for (int i = 0; i < tab->count; i++) {
        iv_clear(&alpha0_arr[i]); iv_clear(&df0_arr[i]); iv_clear(&lp_arr[i]); iv_clear(&lm_arr[i]);
    }
    witness_clear(&W);
}

int main(int argc, char **argv) {
    if (argc >= 2) {
        certify_witness(argc >= 3 ? argv[2] : argv[1], argv[1], NULL);
        return 0;
    }
    /* [REPAIR P2, audit 2026-12-07] kappa0 records re-gated after repair C1: 6413 -> 6415, 8485 -> 8488,
     * 9104 -> 9109 per 10000; must match lean4/StellaratorProof/ExactWitness.lean character for character.
     * [M1 REPAIR, variant C, 2026-12-07] re-gated again after the unproved outer-half decay constants of
     * tiers12_iv.h were replaced: 6415 -> 6804, 8488 -> 9123, 9109 -> 9380 per 10000. */
    const lean_gate_t g1a = {
        "34/10000000000000", "6804/10000", "5200000/1", "2/100000000000", "124999/1000000",
        "9594/100000000", "4119/1000", "1744/100000000", "2263/1000",
        NULL, NULL, NULL, NULL
    };
    const lean_gate_t g1b = {
        "57/1000000000000", "9123/10000", "10100000/1", "75/100000000000", "124998/1000000",
        "19189/100000000", "4119/1000", "3488/100000000", "2263/1000",
        NULL, NULL, NULL, NULL
    };
    const lean_gate_t g2 = {
        "31/1000000000000", "9380/10000", "9800000/1", "70/100000000000", "124998/1000000",
        "9349/100000000", "4227/1000", "1689/100000000", "2336/1000",
        "21362/100000000", "235/1000", "131/10000000000", "5669/1000"
    };
    certify_witness("THEOREM 1a: Solid-Core Straight 3D Two-Helicity Stellarator (eps=1/10000, phys 2e-4 = 20,000,000x Stage 1)",
                    "scratch/witness_straight_1e4.txt", &g1a);
    certify_witness("THEOREM 1b: Solid-Core Straight 3D Two-Helicity Stellarator (eps=1/5000, phys 4e-4 = 40,000,000x Stage 1!)",
                    "scratch/witness_straight_2e4.txt", &g1b);
    certify_witness("THEOREM 2: Curved 3D Toroidal Shell Stellarator in Euclidean R^3 (kappa=1/10000, eps=1/10000)",
                    "scratch/witness_curved_1e4.txt", &g2);
    return 0;
}
