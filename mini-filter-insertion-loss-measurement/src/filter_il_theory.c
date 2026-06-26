/**
 * @file filter_il_theory.c
 * @brief RF Filter Theory — S/ABCD/T conversions, transfer functions (L2-L4)
 *
 * Implements:
 *   L2: S-parameter principles, two-port analysis, impedance from S-params
 *   L3: S↔ABCD↔T conversions, cascading, phase unwrapping, group delay
 *   L4: Reciprocity, passivity, losslessness, Kramers-Kronig, Friis formula
 *
 * References:
 *   - Pozar "Microwave Engineering" 4th ed, Ch.4: Network Analysis
 *   - Gonzalez "Microwave Transistor Amplifiers" 2nd ed, Ch.2: S-parameters
 *   - Daniels "RF Propagation" — group delay theory
 *   - Friis (1944) "Noise Figures of Radio Receivers" Proc. IRE
 */

#include "filter_il_theory.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ========================================================================
 * L3: S-Parameter ↔ ABCD Parameter Conversion
 * ======================================================================== */

int s_to_abcd(const s_params_2port_t *s, double z0, abcd_params_t *abcd) {
    if (!s || !abcd) return -1;
    double mag_s21 = complex_mag(&s->s21);
    if (mag_s21 < FILTER_IL_EPSILON) return -1;

    complex_t one   = complex_make(1.0, 0.0);
    complex_t two_s21 = complex_scale(&s->s21, 2.0);
    complex_t inv_2s21 = complex_recip(&two_s21);

    /* A = ((1+S11)*(1-S22) + S12*S21) / (2*S21) */
    complex_t t1 = complex_sub(&one, &s->s22);
    complex_t t2 = complex_add(&one, &s->s11);
    complex_t t3 = complex_mul(&t2, &t1);
    complex_t t4 = complex_mul(&s->s12, &s->s21);
    complex_t t3t4 = complex_add(&t3, &t4);
    abcd->a = complex_mul(&t3t4, &inv_2s21);

    /* B = Z0 * ((1+S11)*(1+S22) - S12*S21) / (2*S21) */
    complex_t t5 = complex_add(&one, &s->s22);
    complex_t t6 = complex_mul(&t2, &t5);
    complex_t t7 = complex_sub(&t6, &t4);
    complex_t t7inv = complex_mul(&t7, &inv_2s21);
    abcd->b = complex_scale(&t7inv, z0);

    /* C = (1/Z0) * ((1-S11)*(1-S22) - S12*S21) / (2*S21) */
    complex_t t8 = complex_sub(&one, &s->s11);
    complex_t t9 = complex_mul(&t8, &t1);
    complex_t t10 = complex_sub(&t9, &t4);
    complex_t t10inv = complex_mul(&t10, &inv_2s21);
    abcd->c = complex_scale(&t10inv, 1.0 / z0);

    /* D = ((1-S11)*(1+S22) + S12*S21) / (2*S21) */
    complex_t t11 = complex_mul(&t8, &t5);
    complex_t t12 = complex_add(&t11, &t4);
    abcd->d = complex_mul(&t12, &inv_2s21);

    return 0;
}

int abcd_to_s(const abcd_params_t *abcd, double z0, s_params_2port_t *s) {
    if (!abcd || !s) return -1;
    /* Denominator: A + B/Z0 + C*Z0 + D */
    complex_t b_over_z0 = complex_scale(&abcd->b, 1.0 / z0);
    complex_t c_z0 = complex_scale(&abcd->c, z0);
    complex_t sum1 = complex_add(&abcd->a, &b_over_z0);
    complex_t sum2 = complex_add(&c_z0, &abcd->d);
    complex_t denom = complex_add(&sum1, &sum2);

    double denom_mag = complex_mag(&denom);
    if (denom_mag < FILTER_IL_EPSILON) return -1;
    complex_t inv_denom = complex_recip(&denom);

    /* S11 = (A + B/Z0 - C*Z0 - D) / denom */
    complex_t sum1_minus_cz0 = complex_sub(&sum1, &c_z0);
    complex_t num_s11 = complex_sub(&sum1_minus_cz0, &abcd->d);
    s->s11 = complex_mul(&num_s11, &inv_denom);

    /* S21 = 2 / denom */
    s->s21 = complex_scale(&inv_denom, 2.0);

    /* S12 = 2*(A*D - B*C) / denom */
    complex_t ad = complex_mul(&abcd->a, &abcd->d);
    complex_t bc = complex_mul(&abcd->b, &abcd->c);
    complex_t det = complex_sub(&ad, &bc);
    complex_t det2 = complex_scale(&det, 2.0);
    s->s12 = complex_mul(&det2, &inv_denom);

    /* S22 = (-A + B/Z0 - C*Z0 + D) / denom */
    complex_t neg_a = complex_scale(&abcd->a, -1.0);
    complex_t neg_a_plus_bz0 = complex_add(&neg_a, &b_over_z0);
    complex_t d_minus_cz0 = complex_sub(&abcd->d, &c_z0);
    complex_t num_s22 = complex_add(&neg_a_plus_bz0, &d_minus_cz0);
    s->s22 = complex_mul(&num_s22, &inv_denom);

    return 0;
}

/* ========================================================================
 * L3: S-Parameter ↔ T-Parameter Conversion
 * ======================================================================== */

int s_to_t(const s_params_2port_t *s, t_params_t *t) {
    if (!s || !t) return -1;
    double mag_s21 = complex_mag(&s->s21);
    if (mag_s21 < FILTER_IL_EPSILON) return -1;

    complex_t inv_s21 = complex_recip(&s->s21);
    /* T11 = 1/S21 */
    t->t11 = inv_s21;
    /* T12 = -S22/S21 */
    complex_t s22_inv = complex_mul(&s->s22, &inv_s21);
    t->t12 = complex_scale(&s22_inv, -1.0);
    /* T21 = S11/S21 */
    t->t21 = complex_mul(&s->s11, &inv_s21);
    /* T22 = S12 - S11*S22/S21 = (S12*S21 - S11*S22)/S21 = -det(S)/S21 */
    complex_t s11s22 = complex_mul(&s->s11, &s->s22);
    complex_t s12s21 = complex_mul(&s->s12, &s->s21);
    complex_t diff = complex_sub(&s12s21, &s11s22);
    t->t22 = complex_mul(&diff, &inv_s21);

    return 0;
}

int t_to_s(const t_params_t *t, s_params_2port_t *s) {
    if (!t || !s) return -1;
    double mag_t11 = complex_mag(&t->t11);
    if (mag_t11 < FILTER_IL_EPSILON) return -1;

    complex_t inv_t11 = complex_recip(&t->t11);
    /* S11 = T21/T11 */
    s->s11 = complex_mul(&t->t21, &inv_t11);
    /* S12 = (T11*T22 - T12*T21)/T11 = T22 - T12*T21/T11 */
    complex_t t12t21 = complex_mul(&t->t12, &t->t21);
    complex_t adj = complex_mul(&t12t21, &inv_t11);
    s->s12 = complex_sub(&t->t22, &adj);
    /* S21 = 1/T11 */
    s->s21 = inv_t11;
    /* S22 = -T12/T11 */
    complex_t t12_inv = complex_mul(&t->t12, &inv_t11);
    s->s22 = complex_scale(&t12_inv, -1.0);

    return 0;
}

/* ========================================================================
 * L3: Cascading Two-Port Networks
 * ======================================================================== */

int cascade_s_params(const s_params_2port_t *s1,
                     const s_params_2port_t *s2,
                     s_params_2port_t *result) {
    if (!s1 || !s2 || !result) return -1;
    t_params_t t1, t2, t_total;
    if (s_to_t(s1, &t1) != 0) return -1;
    if (s_to_t(s2, &t2) != 0) return -1;
    /* T_total = T1 * T2 */
    complex_t t1t2_11 = complex_mul(&t1.t11, &t2.t11);
    complex_t t1t2_12 = complex_mul(&t1.t12, &t2.t21);
    t_total.t11 = complex_add(&t1t2_11, &t1t2_12);

    complex_t t1t2_13 = complex_mul(&t1.t11, &t2.t12);
    complex_t t1t2_14 = complex_mul(&t1.t12, &t2.t22);
    t_total.t12 = complex_add(&t1t2_13, &t1t2_14);

    complex_t t1t2_21 = complex_mul(&t1.t21, &t2.t11);
    complex_t t1t2_22 = complex_mul(&t1.t22, &t2.t21);
    t_total.t21 = complex_add(&t1t2_21, &t1t2_22);

    complex_t t1t2_23 = complex_mul(&t1.t21, &t2.t12);
    complex_t t1t2_24 = complex_mul(&t1.t22, &t2.t22);
    t_total.t22 = complex_add(&t1t2_23, &t1t2_24);
    return t_to_s(&t_total, result);
}

int cascade_abcd(const abcd_params_t *a1, const abcd_params_t *a2,
                 abcd_params_t *result) {
    if (!a1 || !a2 || !result) return -1;
    /* ABCD_total = ABCD1 * ABCD2 */
    complex_t aa = complex_mul(&a1->a, &a2->a);
    complex_t bc1 = complex_mul(&a1->b, &a2->c);
    result->a = complex_add(&aa, &bc1);

    complex_t ab = complex_mul(&a1->a, &a2->b);
    complex_t bd = complex_mul(&a1->b, &a2->d);
    result->b = complex_add(&ab, &bd);

    complex_t ca = complex_mul(&a1->c, &a2->a);
    complex_t dc1 = complex_mul(&a1->d, &a2->c);
    result->c = complex_add(&ca, &dc1);

    complex_t cb = complex_mul(&a1->c, &a2->b);
    complex_t dd = complex_mul(&a1->d, &a2->d);
    result->d = complex_add(&cb, &dd);
    return 0;
}

/* ========================================================================
 * L4: Filter Transfer Functions — from filter synthesis theory
 * ======================================================================== */

double butterworth_lpf_mag(double f_hz, double fc_hz, int order) {
    /* |H(jw)| = 1 / sqrt(1 + (f/fc)^(2N))
     * Guard against zero fc and negative order. */
    if (fc_hz <= 0.0 || order < 1) return 0.0;
    if (f_hz < 0.0) f_hz = 0.0;
    double w_norm = f_hz / fc_hz;
    double w_pow = 1.0;
    for (int i = 0; i < 2 * order; i++) w_pow *= w_norm;
    return 1.0 / sqrt(1.0 + w_pow);
}

double butterworth_lpf_il_db(double f_hz, double fc_hz, int order) {
    /* IL(f) = 10*log10(1 + (f/fc)^(2*N)) */
    if (fc_hz <= 0.0 || order < 1) return 999.0;
    if (f_hz < 0.0) f_hz = 0.0;
    double w_norm = f_hz / fc_hz;
    double w_pow = 1.0;
    for (int i = 0; i < 2 * order; i++) w_pow *= w_norm;
    return 10.0 * log10(1.0 + w_pow);
}

double chebyshev_polynomial(int n, double x) {
    /* Chebyshev polynomial of the first kind: T_n(x)
     * T_0 = 1, T_1 = x, T_{n+1} = 2x*T_n - T_{n-1}
     * For |x| <= 1: T_n(x) = cos(n*acos(x))
     * For |x| > 1: T_n(x) = cosh(n*acosh(x)) */
    if (n < 0) return 0.0;
    if (n == 0) return 1.0;
    if (n == 1) return x;
    if (fabs(x) <= 1.0) {
        return cos(n * acos(x));
    } else {
        /* cosh(n * acosh(|x|)) * sign(x) */
        double val = cosh(n * acosh(fabs(x)));
        return (x < 0 && (n % 2 == 1)) ? -val : val;
    }
}

double chebyshev1_lpf_mag(double f_hz, double fc_hz, int order, double ripple_db) {
    /* |H| = 1 / sqrt(1 + eps^2 * T_N(w)^2)
     * where eps = sqrt(10^(ripple_db/10) - 1) */
    if (fc_hz <= 0.0 || order < 1 || ripple_db <= 0.0) return 0.0;
    double eps = sqrt(pow(10.0, ripple_db / 10.0) - 1.0);
    double w_norm = f_hz / fc_hz;
    double tn = chebyshev_polynomial(order, w_norm);
    return 1.0 / sqrt(1.0 + eps * eps * tn * tn);
}

double chebyshev1_lpf_il_db(double f_hz, double fc_hz, int order, double ripple_db) {
    if (fc_hz <= 0.0 || order < 1 || ripple_db <= 0.0) return 999.0;
    double eps = sqrt(pow(10.0, ripple_db / 10.0) - 1.0);
    double w_norm = f_hz / fc_hz;
    double tn = chebyshev_polynomial(order, w_norm);
    return 10.0 * log10(1.0 + eps * eps * tn * tn);
}

double bessel_lpf_group_delay_norm(double f_hz, double fc_hz, int order) {
    /* Bessel filters approximate constant group delay.
     * Normalized group delay = 1 for f << fc.
     * Using the Bessel polynomial approximation:
     * tau_norm ≈ 1 / (1 + (f/fc)^(2*N))^(1/(2N))
     * This is a simplified model; exact uses Bessel polynomials. */
    if (fc_hz <= 0.0 || order < 1) return 0.0;
    double w_norm = f_hz / fc_hz;
    double w_pow = 1.0;
    for (int i = 0; i < 2 * order; i++) w_pow *= w_norm;
    return 1.0 / pow(1.0 + w_pow, 1.0 / (2.0 * (double)order));
}

double chebyshev2_lpf_mag(double f_hz, double fc_hz, int order, double stopband_db) {
    /* Inverse Chebyshev: |H| = 1 / sqrt(1 + 1/(eps^2 * T_N(1/w)^2))
     * Stopband starts at fc; ripple in stopband.
     * eps related to minimum stopband attenuation. */
    if (fc_hz <= 0.0 || order < 1 || stopband_db <= 0.0) return 0.0;
    if (f_hz < FILTER_IL_EPSILON) return 1.0;
    double eps_inv = sqrt(pow(10.0, stopband_db / 10.0) - 1.0);
    double w_norm = f_hz / fc_hz;
    double tn = chebyshev_polynomial(order, 1.0 / w_norm);
    double tn_sq = tn * tn;
    double denom = 1.0 + 1.0 / (eps_inv * eps_inv * tn_sq);
    return sqrt(1.0 / denom);
}

double elliptic_lpf_mag(double f_hz, double fc_hz, int order,
                        double ripple_db, double stopband_db) {
    /* Elliptic filter magnitude approximation.
     * For w < 1 (passband): oscillates between 1 and 1/sqrt(1+eps^2)
     * For w > 1 (stopband): bounded by 1/sqrt(1+eps^2*L^2) where L is min stopband attn.
     * Simplified model: combine Chebyshev passband and stopband characteristics.
     * Full elliptic uses Jacobi elliptic functions and is analytically complex;
     * this approximation captures the dual-ripple behavior.
     */
    if (fc_hz <= 0.0 || order < 1) return 0.0;
    double eps = sqrt(pow(10.0, ripple_db / 10.0) - 1.0);
    double eps_s = sqrt(pow(10.0, stopband_db / 10.0) - 1.0);
    double w_norm = f_hz / fc_hz;
    /* Transition sharpness parameter */
    /* k1 = eps / eps_s is the selectivity parameter */
    /* Approximate using rational Chebyshev */
    double tn = chebyshev_polynomial(order, w_norm);
    double rn;
    if (w_norm <= 1.0) {
        rn = tn;
    } else {
        /* For w > 1, use inverse Chebyshev mapping */
        rn = chebyshev_polynomial(order, 1.0 / w_norm);
    }
    double rn_sq = rn * rn;
    if (w_norm <= 1.0) {
        return 1.0 / sqrt(1.0 + eps * eps * rn_sq);
    } else {
        return 1.0 / sqrt(1.0 + eps_s * eps_s * rn_sq);
    }
}

/* ========================================================================
 * L4: Passivity, Reciprocity, Losslessness Checks
 * ======================================================================== */

int check_passivity(const s_params_2port_t *s, double tolerance) {
    if (!s) return -1;
    double s11_2 = complex_mag(&s->s11); s11_2 *= s11_2;
    double s21_2 = complex_mag(&s->s21); s21_2 *= s21_2;
    double s12_2 = complex_mag(&s->s12); s12_2 *= s12_2;
    double s22_2 = complex_mag(&s->s22); s22_2 *= s22_2;
    if (s11_2 + s21_2 > 1.0 + tolerance) return 0;
    if (s22_2 + s12_2 > 1.0 + tolerance) return 0;
    if (s11_2 + s12_2 > 1.0 + tolerance) return 0;
    if (s21_2 + s22_2 > 1.0 + tolerance) return 0;
    return 1;
}

int check_reciprocity(const s_params_2port_t *s, double tolerance) {
    return s_params_check_reciprocal(s, tolerance);
}

int check_losslessness(const s_params_2port_t *s, double tolerance) {
    return s_params_check_lossless(s, tolerance);
}

double check_causality_phase_deviation(const s_params_sweep_t *sweep) {
    /* Simplified causality check: compute phase linearity.
     * For a minimum-phase filter, phase is determined by magnitude via
     * the Hilbert transform (Kramers-Kronig relations).
     * Large deviations from linear phase indicate non-minimum-phase behavior
     * or measurement errors, not necessarily non-causality.
     * This function returns the phase linearity RMS as a proxy indicator. */
    if (!sweep || sweep->num_points < 3) return -1.0;
    double *phase_rad = (double*)malloc(sweep->num_points * sizeof(double));
    if (!phase_rad) return -1.0;
    for (int i = 0; i < sweep->num_points; i++) {
        phase_rad[i] = complex_phase_rad(&sweep->s_data[i].s21);
    }
    double *unwrapped = (double*)malloc(sweep->num_points * sizeof(double));
    if (!unwrapped) { free(phase_rad); return -1.0; }
    unwrap_phase_rad(sweep->num_points, phase_rad, unwrapped);
    double rms = phase_linearity_rms(sweep->freq_array_hz, unwrapped,
                                     sweep->num_points,
                                     sweep->freq_start_hz, sweep->freq_stop_hz);
    free(phase_rad);
    free(unwrapped);
    return rms;
}

/* ========================================================================
 * L2: Impedance from S-Parameters
 * ======================================================================== */

complex_t input_impedance(const s_params_2port_t *s, double z_load, double z0) {
    /* Gamma_L = (Z_L - Z0) / (Z_L + Z0) */
    if (!s || z0 <= 0.0) return complex_make(50.0, 0.0);
    double gamma_l = (z_load - z0) / (z_load + z0);
    complex_t gamma_l_c = complex_make(gamma_l, 0.0);

    /* Gamma_in = S11 + S12*S21*Gamma_L / (1 - S22*Gamma_L) */
    complex_t one = complex_make(1.0, 0.0);
    complex_t s22gl = complex_mul(&s->s22, &gamma_l_c);
    complex_t denom = complex_sub(&one, &s22gl);
    double denom_mag = complex_mag(&denom);
    if (denom_mag < FILTER_IL_EPSILON) {
        return complex_make(z0, 0.0); /* Matched if unstable */
    }
    complex_t s12s21 = complex_mul(&s->s12, &s->s21);
    complex_t num = complex_mul(&s12s21, &gamma_l_c);
    complex_t term = complex_div(&num, &denom);
    complex_t gamma_in = complex_add(&s->s11, &term);

    /* Z_in = Z0 * (1 + Gamma_in) / (1 - Gamma_in) */
    double gin_mag = complex_mag(&gamma_in);
    if (gin_mag >= 1.0 - FILTER_IL_EPSILON) {
        return complex_make(z0 * 1000.0, 0.0); /* Large impedance */
    }
    complex_t num_z = complex_add(&one, &gamma_in);
    complex_t den_z = complex_sub(&one, &gamma_in);
    complex_t ratio = complex_div(&num_z, &den_z);
    return complex_scale(&ratio, z0);
}

complex_t output_impedance(const s_params_2port_t *s, double z_source, double z0) {
    /* Gamma_S = (Z_S - Z0) / (Z_S + Z0) */
    if (!s || z0 <= 0.0) return complex_make(50.0, 0.0);
    double gamma_s = (z_source - z0) / (z_source + z0);
    complex_t gamma_s_c = complex_make(gamma_s, 0.0);

    /* Gamma_out = S22 + S12*S21*Gamma_S / (1 - S11*Gamma_S) */
    complex_t one = complex_make(1.0, 0.0);
    complex_t s11gs = complex_mul(&s->s11, &gamma_s_c);
    complex_t denom = complex_sub(&one, &s11gs);
    double denom_mag = complex_mag(&denom);
    if (denom_mag < FILTER_IL_EPSILON) {
        return complex_make(z0, 0.0);
    }
    complex_t s12s21 = complex_mul(&s->s12, &s->s21);
    complex_t num = complex_mul(&s12s21, &gamma_s_c);
    complex_t term = complex_div(&num, &denom);
    complex_t gamma_out = complex_add(&s->s22, &term);

    double gout_mag = complex_mag(&gamma_out);
    if (gout_mag >= 1.0 - FILTER_IL_EPSILON) {
        return complex_make(z0 * 1000.0, 0.0);
    }
    complex_t num_z = complex_add(&one, &gamma_out);
    complex_t den_z = complex_sub(&one, &gamma_out);
    complex_t ratio = complex_div(&num_z, &den_z);
    return complex_scale(&ratio, z0);
}

double max_available_gain_db(const s_params_2port_t *s) {
    /* MAG = |S21/S12| * (K - sqrt(K^2 - 1)) for K > 1
     * Returns -infinity for K <= 1 (potentially unstable).
     * For passive filters, MAG is negative (loss). */
    if (!s) return -999.0;
    double k = rollett_stability_k(s);
    if (k <= 1.0 + FILTER_IL_EPSILON) return -999.0;
    double mag_s21 = complex_mag(&s->s21);
    double mag_s12 = complex_mag(&s->s12);
    if (mag_s12 < FILTER_IL_EPSILON) return -999.0;
    double ratio = mag_s21 / mag_s12;
    double mag = ratio * (k - sqrt(k * k - 1.0));
    if (mag <= 0.0) return -999.0;
    return 10.0 * log10(mag);
}

double rollett_stability_k(const s_params_2port_t *s) {
    /* Rollett stability factor K:
     * K = (1 - |S11|^2 - |S22|^2 + |Delta|^2) / (2*|S12*S21|)
     * Delta = S11*S22 - S12*S21 */
    if (!s) return -1.0;
    double s11_2 = complex_mag(&s->s11); s11_2 *= s11_2;
    double s22_2 = complex_mag(&s->s22); s22_2 *= s22_2;
    complex_t s11s22 = complex_mul(&s->s11, &s->s22);
    complex_t s12s21 = complex_mul(&s->s12, &s->s21);
    complex_t delta = complex_sub(&s11s22, &s12s21);
    double delta_2 = complex_mag(&delta); delta_2 *= delta_2;
    double s12s21_mag = complex_mag(&s12s21);
    if (s12s21_mag < FILTER_IL_EPSILON) return 1e6; /* Unilateral, very stable */
    double num = 1.0 - s11_2 - s22_2 + delta_2;
    double den = 2.0 * s12s21_mag;
    return num / den;
}

/* ========================================================================
 * L4: Friis Cascaded Noise Figure
 * ======================================================================== */

double friis_cascaded_noise_factor(int n_stages,
                                   const double *gain_linear,
                                   const double *noise_factor_linear) {
    /* F_total = F1 + (F2-1)/G1 + (F3-1)/(G1*G2) + ...
     * All inputs in linear units. */
    if (n_stages < 1 || !gain_linear || !noise_factor_linear) return -1.0;
    double f_total = noise_factor_linear[0];
    double gain_product = 1.0;
    for (int i = 1; i < n_stages; i++) {
        gain_product *= gain_linear[i - 1];
        if (gain_product < FILTER_IL_EPSILON) break; /* No contribution from later stages */
        f_total += (noise_factor_linear[i] - 1.0) / gain_product;
    }
    return f_total;
}

double nf_db_to_noise_factor(double nf_db) {
    return pow(10.0, nf_db / 10.0);
}

double noise_factor_to_nf_db(double f_linear) {
    if (f_linear <= 0.0) return 999.0;
    return 10.0 * log10(f_linear);
}

/* ========================================================================
 * L3: Phase Unwrapping and Group Delay
 * ======================================================================== */

int unwrap_phase_rad(int n, const double *phase_in, double *phase_out) {
    if (!phase_in || !phase_out || n < 1) return -1;
    phase_out[0] = phase_in[0];
    double cumulative_shift = 0.0;
    for (int i = 1; i < n; i++) {
        double diff = phase_in[i] - phase_in[i-1];
        /* Adjust for wrap-around */
        while (diff > M_PI) { diff -= 2.0 * M_PI; cumulative_shift -= 2.0 * M_PI; }
        while (diff < -M_PI) { diff += 2.0 * M_PI; cumulative_shift += 2.0 * M_PI; }
        phase_out[i] = phase_in[i] + cumulative_shift;
    }
    return 0;
}

int compute_group_delay(const s_params_sweep_t *sweep, double *group_delay_s) {
    if (!sweep || !group_delay_s || sweep->num_points < 2) return -1;
    /* Extract unwrapped phase */
    double *phase = (double*)malloc(sweep->num_points * sizeof(double));
    if (!phase) return -1;
    for (int i = 0; i < sweep->num_points; i++) {
        phase[i] = complex_phase_rad(&sweep->s_data[i].s21);
    }
    double *unwrapped = (double*)malloc(sweep->num_points * sizeof(double));
    if (!unwrapped) { free(phase); return -1; }
    if (unwrap_phase_rad(sweep->num_points, phase, unwrapped) != 0) {
        free(phase); free(unwrapped); return -1;
    }
    /* tau_g = -d(phi)/d(omega) = -(1/(2*pi)) * d(phi)/df */
    /* Central difference for interior, forward/backward at boundaries */
    for (int i = 0; i < sweep->num_points; i++) {
        double dphi_df;
        if (i == 0) {
            double df = sweep->freq_array_hz[1] - sweep->freq_array_hz[0];
            dphi_df = (unwrapped[1] - unwrapped[0]) / df;
        } else if (i == sweep->num_points - 1) {
            int last = sweep->num_points - 1;
            double df = sweep->freq_array_hz[last] - sweep->freq_array_hz[last-1];
            dphi_df = (unwrapped[last] - unwrapped[last-1]) / df;
        } else {
            double df = sweep->freq_array_hz[i+1] - sweep->freq_array_hz[i-1];
            dphi_df = (unwrapped[i+1] - unwrapped[i-1]) / df;
        }
        group_delay_s[i] = -dphi_df / (2.0 * M_PI);
    }
    free(phase);
    free(unwrapped);
    return 0;
}

double phase_linearity_rms(const double *freq_hz, const double *phase_rad,
                           int n, double f_low, double f_high) {
    /* Linear regression of phase vs frequency, compute RMS deviation.
     * phase_pred(f) = a + b*f, find a,b minimizing sum of squared errors.
     * RMS = sqrt( sum( (phase - phase_pred)^2 ) / N )
     * Only considers points in [f_low, f_high]. */
    if (!freq_hz || !phase_rad || n < 2) return -1.0;
    double sum_x = 0.0, sum_y = 0.0, sum_xx = 0.0, sum_xy = 0.0;
    int count = 0;
    for (int i = 0; i < n; i++) {
        if (freq_hz[i] >= f_low && freq_hz[i] <= f_high) {
            sum_x += freq_hz[i];
            sum_y += phase_rad[i];
            sum_xx += freq_hz[i] * freq_hz[i];
            sum_xy += freq_hz[i] * phase_rad[i];
            count++;
        }
    }
    if (count < 2) return -1.0;
    /* b = (N*sum_xy - sum_x*sum_y) / (N*sum_xx - sum_x^2) */
    double denom = count * sum_xx - sum_x * sum_x;
    if (fabs(denom) < FILTER_IL_EPSILON) return 0.0;
    double b = (count * sum_xy - sum_x * sum_y) / denom;
    double a = (sum_y - b * sum_x) / count;
    /* RMS deviation */
    double sum_sq = 0.0;
    for (int i = 0; i < n; i++) {
        if (freq_hz[i] >= f_low && freq_hz[i] <= f_high) {
            double pred = a + b * freq_hz[i];
            double err = phase_rad[i] - pred;
            sum_sq += err * err;
        }
    }
    return sqrt(sum_sq / count) * 180.0 / M_PI; /* Convert to degrees */
}
