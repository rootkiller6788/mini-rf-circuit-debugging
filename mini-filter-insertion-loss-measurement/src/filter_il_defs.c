/**
 * @file filter_il_defs.c
 * @brief Implementation of core definitions — math utilities and validation (L1, L3)
 *
 * Implements:
 *   - Complex number arithmetic (L3: complex algebra)
 *   - dB/linear conversions (L1: fundamental units)
 *   - VSWR/gamma conversions (L1: RF engineering units)
 *   - S-parameter and setup validation (L1: data integrity)
 *
 * Reference: IEEE Std 1785-2013, NIST TN 1520, Keysight AN 1287-1
 */

#include "filter_il_defs.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ========================================================================
 * Complex Number Operations — L3: Complex Algebra
 * ======================================================================== */

complex_t complex_make(double re, double im) {
    complex_t z;
    z.re = re;
    z.im = im;
    return z;
}

double complex_mag(const complex_t *z) {
    if (!z) return 0.0;
    double re = z->re;
    double im = z->im;
    if (fabs(re) > fabs(im)) {
        double r = im / re;
        return fabs(re) * sqrt(1.0 + r * r);
    } else if (im != 0.0) {
        double r = re / im;
        return fabs(im) * sqrt(1.0 + r * r);
    }
    return 0.0;
}

double complex_phase_rad(const complex_t *z) {
    if (!z) return 0.0;
    return atan2(z->im, z->re);
}

double complex_phase_deg(const complex_t *z) {
    return complex_phase_rad(z) * 180.0 / M_PI;
}

complex_t complex_add(const complex_t *a, const complex_t *b) {
    if (!a || !b) return complex_make(0.0, 0.0);
    return complex_make(a->re + b->re, a->im + b->im);
}

complex_t complex_sub(const complex_t *a, const complex_t *b) {
    if (!a || !b) return complex_make(0.0, 0.0);
    return complex_make(a->re - b->re, a->im - b->im);
}

complex_t complex_mul(const complex_t *a, const complex_t *b) {
    if (!a || !b) return complex_make(0.0, 0.0);
    return complex_make(a->re * b->re - a->im * b->im,
                        a->re * b->im + a->im * b->re);
}

complex_t complex_div(const complex_t *a, const complex_t *b) {
    if (!a || !b) return complex_make(0.0, 0.0);
    double denom = b->re * b->re + b->im * b->im;
    if (denom < FILTER_IL_EPSILON) {
        return complex_make(1.0 / FILTER_IL_EPSILON, 0.0);
    }
    return complex_make((a->re * b->re + a->im * b->im) / denom,
                        (a->im * b->re - a->re * b->im) / denom);
}

complex_t complex_conj(const complex_t *z) {
    if (!z) return complex_make(0.0, 0.0);
    return complex_make(z->re, -z->im);
}

complex_t complex_recip(const complex_t *z) {
    if (!z) return complex_make(0.0, 0.0);
    double denom = z->re * z->re + z->im * z->im;
    if (denom < FILTER_IL_EPSILON) {
        return complex_make(1.0 / FILTER_IL_EPSILON, 0.0);
    }
    return complex_make(z->re / denom, -z->im / denom);
}

complex_t complex_exp(const complex_t *z) {
    if (!z) return complex_make(1.0, 0.0);
    double mag = exp(z->re);
    return complex_make(mag * cos(z->im), mag * sin(z->im));
}

complex_t complex_scale(const complex_t *z, double s) {
    if (!z) return complex_make(0.0, 0.0);
    return complex_make(z->re * s, z->im * s);
}

complex_t complex_sqrt(const complex_t *z) {
    if (!z) return complex_make(0.0, 0.0);
    double mag = complex_mag(z);
    if (mag < FILTER_IL_EPSILON) return complex_make(0.0, 0.0);
    double r = sqrt((mag + z->re) / 2.0);
    double i = sqrt((mag - z->re) / 2.0);
    if (z->im < 0) i = -i;
    return complex_make(r, i);
}

/* ========================================================================
 * dB/Linear Conversions — L1: Fundamental Units
 * ======================================================================== */

double db20_to_linear(double db) {
    /* 10^(db/20) for amplitude quantities.
     * Valid for any finite dB value. Returns 0 for extremely negative dB. */
    if (db < -400.0) return 0.0;
    if (db > 400.0) return 1.0 / FILTER_IL_EPSILON;
    return pow(10.0, db / FILTER_IL_DB20_FACTOR);
}

double linear_to_db20(double x) {
    /* 20*log10(|x|). Guard against non-positive inputs. */
    if (x <= FILTER_IL_EPSILON) return -400.0;
    return FILTER_IL_DB20_FACTOR * log10(x);
}

double db10_to_linear(double db) {
    /* 10^(db/10) for power quantities. */
    if (db < -400.0) return 0.0;
    if (db > 400.0) return 1.0 / FILTER_IL_EPSILON;
    return pow(10.0, db / FILTER_IL_DB10_FACTOR);
}

double linear_to_db10(double x) {
    /* 10*log10(x). Guard against non-positive inputs. */
    if (x <= FILTER_IL_EPSILON) return -400.0;
    return FILTER_IL_DB10_FACTOR * log10(x);
}

/* ========================================================================
 * VSWR / Reflection Coefficient Conversions — L1: RF Units
 * ======================================================================== */

double gamma_to_vswr(double gamma_mag) {
    /* VSWR = (1 + |Gamma|) / (1 - |Gamma|)
     * |Gamma| must be in [0, 1) for passive devices.
     * Guard against |Gamma| >= 1 (active or numerical error). */
    if (gamma_mag < 0.0) gamma_mag = 0.0;
    if (gamma_mag >= 1.0 - FILTER_IL_EPSILON) {
        return 1.0 / FILTER_IL_EPSILON; /* Approach infinity */
    }
    return (1.0 + gamma_mag) / (1.0 - gamma_mag);
}

double vswr_to_gamma(double vswr) {
    /* |Gamma| = (VSWR - 1) / (VSWR + 1)
     * VSWR must be >= 1.0. Guard against invalid inputs. */
    if (vswr < 1.0) return 0.0;
    return (vswr - 1.0) / (vswr + 1.0);
}

/* ========================================================================
 * S-Parameter Derived Metrics — L1: Core Measurement Definitions
 * ======================================================================== */

double s21_to_il_db(const complex_t *s21) {
    /* Insertion Loss = -20*log10(|S21|) for passive devices.
     * Positive IL means loss. S21 magnitude <= 1 for passive. */
    if (!s21) return 999.0;
    double mag = complex_mag(s21);
    if (mag < FILTER_IL_S_MIN_VALID) return 999.0;
    return -linear_to_db20(mag);
}

double s11_to_rl_db(const complex_t *s11) {
    /* Return Loss = -20*log10(|S11|).
     * Higher RL (more negative dB) = better match. */
    if (!s11) return 0.0;
    double mag = complex_mag(s11);
    if (mag < FILTER_IL_S_MIN_VALID) return 100.0; /* Excellent return loss */
    return -linear_to_db20(mag);
}

double group_delay_from_phase(double delta_phase_rad, double delta_freq_hz) {
    /* tau_g = -d(phi)/d(omega) = -delta_phi/(2*pi*delta_f)
     * Returns group delay in seconds.
     * Guard against zero frequency step. */
    if (fabs(delta_freq_hz) < FILTER_IL_EPSILON) return 0.0;
    return -delta_phase_rad / (2.0 * M_PI * delta_freq_hz);
}

/* ========================================================================
 * Validation Functions — L1: Data Integrity Checks
 * ======================================================================== */

int s_params_sweep_validate(const s_params_sweep_t *s) {
    if (!s) return 0;
    if (s->num_points <= 0 || s->num_points > FILTER_IL_MAX_SWEEP_POINTS)
        return 0;
    if (s->freq_start_hz <= 0.0 || s->freq_stop_hz <= 0.0)
        return 0;
    if (s->freq_stop_hz <= s->freq_start_hz)
        return 0;
    if (!s->freq_array_hz || !s->s_data)
        return 0;
    if (s->z0 <= 0.0)
        return 0;
    for (int32_t i = 0; i < s->num_points; i++) {
        if (s->freq_array_hz[i] <= 0.0) return 0;
        if (i > 0 && s->freq_array_hz[i] <= s->freq_array_hz[i-1])
            return 0;
    }
    return 1; /* Valid */
}

int s_params_check_passive(const s_params_2port_t *s) {
    if (!s) return -1;
    double s11m = complex_mag(&s->s11);
    double s21m = complex_mag(&s->s21);
    double s12m = complex_mag(&s->s12);
    double s22m = complex_mag(&s->s22);
    /* Passivity conditions for 2-port: sum of squares <= 1 */
    if (s11m * s11m + s21m * s21m > 1.0 + 1e-9) return 0;
    if (s22m * s22m + s12m * s12m > 1.0 + 1e-9) return 0;
    if (s11m * s11m + s12m * s12m > 1.0 + 1e-9) return 0;
    if (s21m * s21m + s22m * s22m > 1.0 + 1e-9) return 0;
    return 1; /* Passive */
}

int s_params_check_reciprocal(const s_params_2port_t *s, double tolerance) {
    if (!s) return -1;
    /* Reciprocal if S21 = S12 within tolerance (by magnitude and phase) */
    complex_t diff = complex_sub(&s->s21, &s->s12);
    double diff_mag = complex_mag(&diff);
    double max_mag = fmax(complex_mag(&s->s21), complex_mag(&s->s12));
    if (max_mag < FILTER_IL_EPSILON) return 1; /* Both zero */
    double rel_diff = diff_mag / max_mag;
    return (rel_diff <= tolerance) ? 1 : 0;
}

int s_params_check_lossless(const s_params_2port_t *s, double tolerance) {
    if (!s) return -1;
    double s11_2 = complex_mag(&s->s11); s11_2 *= s11_2;
    double s21_2 = complex_mag(&s->s21); s21_2 *= s21_2;
    double s12_2 = complex_mag(&s->s12); s12_2 *= s12_2;
    double s22_2 = complex_mag(&s->s22); s22_2 *= s22_2;
    /* Unitary conditions */
    if (fabs(s11_2 + s21_2 - 1.0) > tolerance) return 0;
    if (fabs(s22_2 + s12_2 - 1.0) > tolerance) return 0;
    if (fabs(s11_2 + s12_2 - 1.0) > tolerance) return 0;
    /* Cross-term: S11*conj(S12) + S21*conj(S22) ≈ 0 */
    complex_t s12c = complex_conj(&s->s12);
    complex_t s22c = complex_conj(&s->s22);
    complex_t s11cs12 = complex_mul(&s->s11, &s12c);
    complex_t s21cs22 = complex_mul(&s->s21, &s22c);
    complex_t cross = complex_add(&s11cs12, &s21cs22);
    if (complex_mag(&cross) > tolerance) return 0;
    return 1; /* Lossless */
}

int filter_spec_validate(const filter_spec_t *spec) {
    if (!spec) return 0;
    if (spec->order < 1 || spec->order > FILTER_IL_MAX_FILTER_ORDER) return 0;
    if (spec->f_center_hz < 0.0) return 0;
    if (spec->f_cutoff_low_hz < 0.0) return 0;
    if (spec->f_cutoff_high_hz < 0.0 && spec->f_cutoff_high_hz != 0.0) return 0;
    if (spec->passband_ripple_db < 0.0) return 0;
    if (spec->stopband_attn_db < 0.0) return 0;
    if (spec->z_in_ohm <= 0.0 || spec->z_out_ohm <= 0.0) return 0;
    if (spec->group_delay_ns < 0.0) return 0;
    return 1;
}

int cal_standard_validate(const cal_standard_t *std) {
    if (!std) return 0;
    if (std->type < CAL_STD_OPEN || std->type > CAL_STD_UNKNOWN) return 0;
    if (std->delay_ps < 0.0) return 0;
    if (std->z0_ohm <= 0.0) return 0;
    if (std->loss_db_per_sqrt_ghz < 0.0) return 0;
    return 1;
}

int measurement_setup_validate(const measurement_setup_t *setup) {
    if (!setup) return 0;
    if (setup->freq_start_hz <= 0.0 || setup->freq_stop_hz <= 0.0) return 0;
    if (setup->freq_stop_hz <= setup->freq_start_hz) return 0;
    if (setup->num_points < 2 || setup->num_points > FILTER_IL_MAX_SWEEP_POINTS)
        return 0;
    if (setup->if_bandwidth_hz <= 0.0) return 0;
    if (setup->num_averages < 1) return 0;
    if (setup->port1_extension_ps < 0.0 || setup->port2_extension_ps < 0.0)
        return 0;
    return 1;
}
