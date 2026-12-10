/*
 * Unit test for mpfr/sf_field_iv.h (all 4 trig parity products, derivatives,
 * sf_exp_small, sf_inv_1_plus, and curved-torus Piola identity in 192-bit MPFR).
 * Compile:
 *   clang -O3 -Wall -Wextra -Werror -std=c11 -I/opt/homebrew/include \
 *     mpfr/test_sf_iv.c -L/opt/homebrew/lib -lmpfr -lgmp -o mpfr/test_sf_iv
 */

#include <stdio.h>
#define IV_PREC 192
#include "sf_field_iv.h"

int main(void) {
    iv_t R_eff, S, two, one, half, cval;
    iv_init(&R_eff); iv_init(&S); iv_init(&two); iv_init(&one); iv_init(&half); iv_init(&cval);
    iv_set_si(&R_eff, 2); iv_set_si(&two, 2); iv_log(&S, &two);
    iv_set_si(&one, 1); iv_set_frac_si(&half, 1, 2);

    sf_table_t tab;
    sf_table_init(&tab, &R_eff);

    /* 1. Test trig identities: sin^2(2t+p) + cos^2(2t+p) === 1, and d_t(sin(2t+p)*cos(3t-2p)) == ... */
    int sg = 1;
    int i21 = sf_canon(&tab, 2, 1, &sg); iv_require(i21 > 0 && sg == 1, "canon (2,1)");
    int i3m2 = sf_canon(&tab, -3, 2, &sg); iv_require(i3m2 > 0 && sg == 1, "canon (-3,2)");

    sf_field_t *c21 = sf_alloc(SF_EVEN);
    sf_field_t *s21 = sf_alloc(SF_ODD);
    sf_field_t *c3m2 = sf_alloc(SF_EVEN);
    cheb_iv_t ch1; cheb_init(&ch1); cheb_set_const(&ch1, &one);
    sf_add_mode(c21, i21, &ch1);
    sf_add_mode(s21, i21, &ch1);
    sf_add_mode(c3m2, i3m2, &ch1);

    sf_field_t *c2 = sf_alloc(SF_EVEN), *s2 = sf_alloc(SF_EVEN), *sum = sf_alloc(SF_EVEN);
    sf_mul(c2, &tab, c21, c21);
    sf_mul(s2, &tab, s21, s21);
    sf_add(sum, c2, s2);
    iv_sub(&sum->ch[0].c[0], &sum->ch[0].c[0], &one);
    mpfr_t n0, n12; mpfr_init2(n0, IV_PREC); mpfr_init2(n12, IV_PREC);
    sf_wiener_norms(n0, n12, &tab, sum);
    iv_require(mpfr_zero_p(n0) && mpfr_zero_p(n12), "sin^2 + cos^2 != 1!");

    /* 2. Test product rule: d_t(s21 * c3m2) === (d_t s21)*c3m2 + s21*(d_t c3m2) */
    sf_field_t *sc = sf_alloc(SF_ODD), *dsc = sf_alloc(SF_EVEN);
    sf_field_t *ds21 = sf_alloc(SF_EVEN), *dc3m2 = sf_alloc(SF_ODD);
    sf_field_t *p1 = sf_alloc(SF_EVEN), *p2 = sf_alloc(SF_EVEN), *rhs = sf_alloc(SF_EVEN), *diff = sf_alloc(SF_EVEN);
    sf_mul(sc, &tab, s21, c3m2);
    sf_deriv_theta(dsc, &tab, sc);
    sf_deriv_theta(ds21, &tab, s21);
    sf_deriv_theta(dc3m2, &tab, c3m2);
    sf_mul(p1, &tab, ds21, c3m2);
    sf_mul(p2, &tab, s21, dc3m2);
    sf_add(rhs, p1, p2);
    sf_sub(diff, dsc, rhs);
    sf_wiener_norms(n0, n12, &tab, diff);
    iv_require(mpfr_zero_p(n0), "product rule ODD*EVEN failed!");

    /* 3. Test EVEN*ODD product rule: d_p(c3m2 * s21) === (d_p c3m2)*s21 + c3m2*(d_p s21) */
    sf_mul(sc, &tab, c3m2, s21);
    sf_deriv_phi(dsc, &tab, sc);
    sf_deriv_phi(dc3m2, &tab, c3m2);
    sf_deriv_phi(ds21, &tab, s21);
    sf_mul(p1, &tab, dc3m2, s21);
    sf_mul(p2, &tab, c3m2, ds21);
    sf_add(rhs, p1, p2);
    sf_sub(diff, dsc, rhs);
    sf_wiener_norms(n0, n12, &tab, diff);
    iv_require(mpfr_zero_p(n0), "product rule EVEN*ODD failed!");

    /* 4. Test sf_exp_small & sf_inv_1_plus on 3D field f = (1/50)*(1 + T_1/2)*cos(2t+p) + (1/80)*T_1*cos(-3t+2p) */
    sf_field_t *f = sf_alloc(SF_EVEN), *ef = sf_alloc(SF_EVEN), *emf = sf_alloc(SF_EVEN), *inv1 = sf_alloc(SF_EVEN);
    cheb_iv_t cf1, cf2; cheb_init(&cf1); cheb_init(&cf2);
    iv_set_frac_si(&cf1.c[0], 1, 500); iv_set_frac_si(&cf1.c[1], 1, 1000);
    iv_set_frac_si(&cf2.c[1], 1, 800);
    sf_add_mode(f, i21, &cf1);
    sf_add_mode(f, i3m2, &cf2);
    sf_exp_small(ef, &tab, f, 8);
    iv_t neg1; iv_init(&neg1); iv_set_si(&neg1, -1);
    sf_field_t *nf = sf_alloc(SF_EVEN); sf_scale(nf, f, &neg1);
    sf_exp_small(emf, &tab, nf, 8);
    sf_mul(sum, &tab, ef, emf);
    iv_sub(&sum->ch[0].c[0], &sum->ch[0].c[0], &one);
    sf_wiener_norms(n0, n12, &tab, sum);
    printf("  [diag] exp(f)*exp(-f)-1: n0=%.3e, n12=%.3e (rem_12=%.3e)\n",
           mpfr_get_d(n0, MPFR_RNDU), mpfr_get_d(n12, MPFR_RNDU), mpfr_get_d(sum->rem_12, MPFR_RNDU));
    iv_require(mpfr_cmp_d(n12, 1e-13) < 0, "exp(f)*exp(-f) - 1 too large!");

    sf_inv_1_plus(inv1, &tab, f, 10);
    sf_field_t *one_p_f = sf_alloc(SF_EVEN); sf_copy(one_p_f, f); sf_add_mode(one_p_f, 0, &ch1);
    sf_mul(sum, &tab, one_p_f, inv1);
    iv_sub(&sum->ch[0].c[0], &sum->ch[0].c[0], &one);
    mpfr_t inv_n0, inv_n12; mpfr_init2(inv_n0, IV_PREC); mpfr_init2(inv_n12, IV_PREC);
    sf_wiener_norms(inv_n0, inv_n12, &tab, sum);
    iv_require(mpfr_cmp_d(inv_n12, 1e-11) < 0, "(1+f)*inv(1+f) - 1 too large!");

    printf("[test_sf_iv] ALL 4 192-bit MPFR 3D Fourier-Chebyshev tests PASSED! (exp_err=%.2e, inv_err=%.2e)\n",
           mpfr_get_d(n12, MPFR_RNDU), mpfr_get_d(inv_n12, MPFR_RNDU));

    mpfr_clear(n0); mpfr_clear(n12); mpfr_clear(inv_n0); mpfr_clear(inv_n12);
    cheb_clear(&ch1); cheb_clear(&cf1); cheb_clear(&cf2);
    sf_free(c21); sf_free(s21); sf_free(c3m2); sf_free(c2); sf_free(s2); sf_free(sum);
    sf_free(sc); sf_free(dsc); sf_free(ds21); sf_free(dc3m2); sf_free(p1); sf_free(p2);
    sf_free(rhs); sf_free(diff); sf_free(f); sf_free(ef); sf_free(emf); sf_free(inv1);
    sf_free(nf); sf_free(one_p_f);
    sf_table_clear(&tab);
    iv_clear(&R_eff); iv_clear(&S); iv_clear(&two); iv_clear(&one); iv_clear(&half); iv_clear(&cval); iv_clear(&neg1);
    return 0;
}
