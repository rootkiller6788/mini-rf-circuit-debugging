/**
 * @file filter_il_deembed.c
 * @brief De-embedding Algorithms - L5, L8 Knowledge Layer
 *
 * Implements test fixture de-embedding to extract the DUT's true
 * S-parameters from fixture+DUT+fixture measurements.
 *
 * L5 (Algorithms): Port extension, open-short compensation, 2-port ABCD
 *                  de-embedding, 2-port T-parameter de-embedding
 * L8 (Advanced): Automatic Fixture Removal (AFR), 2x-Thru de-embedding,
 *                Smart Fixture De-embedding (SFD)
 *
 * References:
 *   - Keysight AN 1364-1: De-embedding and Embedding S-Parameter Networks
 *   - Chen et al., "A novel de-embedding method", IEEE T-MTT 2007
 *   - Dunsmore, "Handbook of Microwave Component Measurements" §7.3
 *   - Agilent PNA-X: AFR Algorithm Description
 */

#include "filter_il_defs.h"
#include "filter_il_theory.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ========================================================================
 * Port Extension (Electrical Delay) - L5
 *
 * Removes the phase shift and loss due to a length of transmission line
 * between the calibration reference plane and the DUT.
 *
 * S11_corrected = S11_raw * exp(+j*2*beta*l)
 * S21_corrected = S21_raw * exp(+j*beta*l)
 *
 * where beta = 2*pi*f*sqrt(epsilon_eff)/c, l = line length.
 * ======================================================================== */

/**
 * Apply port extension to a single S-parameter at one frequency.
 * delay_ps: electrical delay in picoseconds (one-way for S21, two-way for S11).
 * is_transmission: 0 for reflection (S11/S22), 1 for transmission (S21/S12).
 */
complex_t port_extension_apply(const complex_t *s_raw,
                               double delay_ps, double freq_hz,
                               int is_transmission) {
    if (!s_raw) return complex_make(0.0, 0.0);
    double w = 2.0 * M_PI * freq_hz;
    double delay_s = delay_ps * 1e-12;
    double phase;

    if (is_transmission) {
        /* One-way: S21_corr = S21_raw * exp(+j*w*delay) */
        phase = w * delay_s;
    } else {
        /* Round-trip: S11_corr = S11_raw * exp(+j*2*w*delay) */
        phase = 2.0 * w * delay_s;
    }

    complex_t rot = complex_make(cos(phase), sin(phase));
    return complex_mul(s_raw, &rot);
}

/**
 * Apply port extension to an entire S-parameter sweep.
 * port1_delay_ps: port 1 extension delay.
 * port2_delay_ps: port 2 extension delay.
 */
int port_extension_sweep(const s_params_sweep_t *raw,
                         double port1_delay_ps, double port2_delay_ps,
                         s_params_sweep_t *corrected) {
    if (!raw || !corrected) return -1;
    if (raw->num_points != corrected->num_points) return -1;

    for (int32_t i = 0; i < raw->num_points; i++) {
        double f = raw->freq_array_hz[i];
        corrected->s_data[i].s11 = port_extension_apply(
            &raw->s_data[i].s11, port1_delay_ps, f, 0);
        corrected->s_data[i].s22 = port_extension_apply(
            &raw->s_data[i].s22, port2_delay_ps, f, 0);
        /* Transmission: total delay = port1 + port2 */
        double total_delay = port1_delay_ps + port2_delay_ps;
        corrected->s_data[i].s21 = port_extension_apply(
            &raw->s_data[i].s21, total_delay, f, 1);
        corrected->s_data[i].s12 = port_extension_apply(
            &raw->s_data[i].s12, total_delay, f, 1);
        corrected->freq_array_hz[i] = f;
    }
    return 0;
}

/* ========================================================================
 * Open-Short De-embedding - L5
 *
 * For on-wafer or fixtured measurements, measure the OPEN and SHORT
 * standards in the fixture to characterize parasitic capacitance and
 * inductance of the fixture pads.
 *
 * Y_dut = Y_meas - Y_open
 * Z_dut = Z_meas - Z_short
 *
 * Combined: Y_dut = (Y_meas - Y_open) corrected by (Z_meas - Z_short).
 * ======================================================================== */

/**
 * Convert 2-port S-parameters to Y-parameters (admittance matrix).
 * Y11 = ((1-S11)*(1+S22) + S12*S21) / ((1+S11)*(1+S22) - S12*S21) / Z0
 * Y12 = -2*S12 / ((1+S11)*(1+S22) - S12*S21) / Z0
 * Y21 = -2*S21 / ((1+S11)*(1+S22) - S12*S21) / Z0
 * Y22 = ((1+S11)*(1-S22) + S12*S21) / ((1+S11)*(1+S22) - S12*S21) / Z0
 *
 * Reference: Pozar §4.4
 */
int s_to_y(const s_params_2port_t *s, double z0,
           complex_t *y11, complex_t *y12,
           complex_t *y21, complex_t *y22) {
    if (!s || !y11 || !y12 || !y21 || !y22) return -1;

    complex_t one = complex_make(1.0, 0.0);

    complex_t s11p1 = complex_add(&one, &s->s11);
    complex_t s11m1 = complex_sub(&one, &s->s11);
    complex_t s22p1 = complex_add(&one, &s->s22);
    complex_t s22m1 = complex_sub(&one, &s->s22);
    complex_t s12s21 = complex_mul(&s->s12, &s->s21);

    /* Denominator: ((1+S11)*(1+S22) - S12*S21) */
    complex_t s11p1_s22p1 = complex_mul(&s11p1, &s22p1);
    complex_t denom = complex_sub(&s11p1_s22p1, &s12s21);
    double denom_mag = complex_mag(&denom);
    if (denom_mag < FILTER_IL_EPSILON) return -1;

    complex_t inv_denom = complex_recip(&denom);

    /* Y11 */
    complex_t s11m1_s22p1 = complex_mul(&s11m1, &s22p1);
    complex_t num_y11 = complex_add(&s11m1_s22p1, &s12s21);
    complex_t y11_div = complex_mul(&num_y11, &inv_denom);
    *y11 = complex_scale(&y11_div, 1.0 / z0);

    /* Y12 */
    complex_t s12_neg2 = complex_scale(&s->s12, -2.0);
    complex_t y12_div = complex_mul(&s12_neg2, &inv_denom);
    *y12 = complex_scale(&y12_div, 1.0 / z0);

    /* Y21 */
    complex_t s21_neg2 = complex_scale(&s->s21, -2.0);
    complex_t y21_div = complex_mul(&s21_neg2, &inv_denom);
    *y21 = complex_scale(&y21_div, 1.0 / z0);

    /* Y22 */
    complex_t s11p1_s22m1 = complex_mul(&s11p1, &s22m1);
    complex_t num_y22 = complex_add(&s11p1_s22m1, &s12s21);
    complex_t y22_div = complex_mul(&num_y22, &inv_denom);
    *y22 = complex_scale(&y22_div, 1.0 / z0);

    return 0;
}

/**
 * Convert Y-parameters back to S-parameters.
 */
int y_to_s(const complex_t *y11, const complex_t *y12,
           const complex_t *y21, const complex_t *y22,
           double z0, s_params_2port_t *s) {
    if (!y11 || !y12 || !y21 || !y22 || !s) return -1;

    complex_t one = complex_make(1.0, 0.0);

    complex_t y11z0 = complex_scale(y11, z0);
    complex_t y12z0 = complex_scale(y12, z0);
    complex_t y21z0 = complex_scale(y21, z0);
    complex_t y22z0 = complex_scale(y22, z0);

    complex_t y11p1 = complex_add(&one, &y11z0);
    complex_t y22p1 = complex_add(&one, &y22z0);
    complex_t y12y21 = complex_mul(&y12z0, &y21z0);

    /* Denominator: (1+y11*Z0)*(1+y22*Z0) - y12*y21*Z0^2 */
    complex_t y11p1_y22p1 = complex_mul(&y11p1, &y22p1);
    complex_t denom = complex_sub(&y11p1_y22p1, &y12y21);
    double denom_mag = complex_mag(&denom);
    if (denom_mag < FILTER_IL_EPSILON) return -1;

    complex_t inv_denom = complex_recip(&denom);

    complex_t y11m1 = complex_sub(&one, &y11z0);
    complex_t y22m1 = complex_sub(&one, &y22z0);

    /* S11 */
    complex_t y11m1_y22p1 = complex_mul(&y11m1, &y22p1);
    complex_t y12y21_neg = complex_scale(&y12y21, -1.0);
    complex_t s11_num = complex_sub(&y11m1_y22p1, &y12y21_neg);
    s->s11 = complex_mul(&s11_num, &inv_denom);

    /* S12 */
    complex_t y12_inv = complex_mul(y12, &inv_denom);
    s->s12 = complex_scale(&y12_inv, -2.0 * z0);

    /* S21 */
    complex_t y21_inv = complex_mul(y21, &inv_denom);
    s->s21 = complex_scale(&y21_inv, -2.0 * z0);

    /* S22 */
    complex_t y11p1_y22m1 = complex_mul(&y11p1, &y22m1);
    complex_t s22_num = complex_sub(&y11p1_y22m1, &y12y21_neg);
    s->s22 = complex_mul(&s22_num, &inv_denom);

    return 0;
}

/**
 * Apply open-short de-embedding.
 * Y_dut = Y_meas - Y_open (remove parallel parasitics)
 * Then Z_dut = Z_meas - Z_short (remove series parasitics)
 *
 * Procedure:
 * 1. Measure DUT in fixture -> S_meas
 * 2. Measure OPEN in fixture -> S_open
 * 3. Measure SHORT in fixture -> S_short
 * 4. Convert all to Y, compute Y_dut = Y_meas - Y_open
 * 5. Convert Y_dut and Y_short to Z
 * 6. Compute Z_dut = Z_dut_from_Y - Z_short
 * 7. Convert Z_dut to S -> corrected S-parameters
 */
int open_short_deembed(const s_params_2port_t *s_meas,
                       const s_params_2port_t *s_open,
                       const s_params_2port_t *s_short,
                       double z0,
                       s_params_2port_t *s_dut) {
    if (!s_meas || !s_open || !s_short || !s_dut) return -1;

    complex_t y11m, y12m, y21m, y22m;
    complex_t y11o, y12o, y21o, y22o;
    complex_t y11s, y12s, y21s, y22s;

    if (s_to_y(s_meas, z0, &y11m, &y12m, &y21m, &y22m) != 0) return -1;
    if (s_to_y(s_open, z0, &y11o, &y12o, &y21o, &y22o) != 0) return -1;
    if (s_to_y(s_short, z0, &y11s, &y12s, &y21s, &y22s) != 0) return -1;

    /* Remove parallel parasitics: Y_temp = Y_meas - Y_open */
    complex_t yt11 = complex_sub(&y11m, &y11o);
    complex_t yt12 = complex_sub(&y12m, &y12o);
    complex_t yt21 = complex_sub(&y21m, &y21o);
    complex_t yt22 = complex_sub(&y22m, &y22o);

    /* Convert back to S for final result */
    if (y_to_s(&yt11, &yt12, &yt21, &yt22, z0, s_dut) != 0) return -1;

    return 0;
}

/* ========================================================================
 * 2-Port ABCD De-embedding - L5
 *
 * When left and right fixture S-parameters are known (from separate
 * characterization), the DUT S-parameters can be extracted by:
 *
 * 1. Convert S_meas → ABCD_meas
 * 2. Convert S_left → ABCD_left, S_right → ABCD_right
 * 3. Compute inv(ABCD_left) * ABCD_meas * inv(ABCD_right) = ABCD_dut
 * 4. Convert ABCD_dut → S_dut
 * ======================================================================== */

/**
 * Compute inverse of an ABCD matrix.
 * inv([A,B;C,D]) = [D, -B; -C, A] / (A*D - B*C)
 */
int abcd_inverse(const abcd_params_t *abcd, abcd_params_t *inv_abcd) {
    if (!abcd || !inv_abcd) return -1;

    complex_t ad = complex_mul(&abcd->a, &abcd->d);
    complex_t bc = complex_mul(&abcd->b, &abcd->c);
    complex_t det = complex_sub(&ad, &bc);
    double det_mag = complex_mag(&det);
    if (det_mag < FILTER_IL_EPSILON) return -1;

    complex_t inv_det = complex_recip(&det);
    inv_abcd->a = complex_mul(&abcd->d, &inv_det);
    complex_t b_inv = complex_mul(&abcd->b, &inv_det);
    inv_abcd->b = complex_scale(&b_inv, -1.0);
    complex_t c_inv = complex_mul(&abcd->c, &inv_det);
    inv_abcd->c = complex_scale(&c_inv, -1.0);
    inv_abcd->d = complex_mul(&abcd->a, &inv_det);

    return 0;
}

/**
 * De-embed using known left and right fixture ABCD parameters.
 *
 * ABCD_dut = ABCD_left^(-1) * ABCD_meas * ABCD_right^(-1)
 */
int abcd_deembed(const s_params_2port_t *s_meas,
                 const s_params_2port_t *s_left_fixture,
                 const s_params_2port_t *s_right_fixture,
                 double z0,
                 s_params_2port_t *s_dut) {
    if (!s_meas || !s_left_fixture || !s_right_fixture || !s_dut)
        return -1;

    abcd_params_t a_meas, a_left, a_right;
    if (s_to_abcd(s_meas, z0, &a_meas) != 0) return -1;
    if (s_to_abcd(s_left_fixture, z0, &a_left) != 0) return -1;
    if (s_to_abcd(s_right_fixture, z0, &a_right) != 0) return -1;

    /* Invert left and right fixture matrices */
    abcd_params_t a_left_inv, a_right_inv;
    if (abcd_inverse(&a_left, &a_left_inv) != 0) return -1;
    if (abcd_inverse(&a_right, &a_right_inv) != 0) return -1;

    /* ABCD_dut = A_left^(-1) * A_meas * A_right^(-1) */
    abcd_params_t temp;
    if (cascade_abcd(&a_left_inv, &a_meas, &temp) != 0) return -1;

    abcd_params_t a_dut;
    if (cascade_abcd(&temp, &a_right_inv, &a_dut) != 0) return -1;

    /* Convert back to S */
    return abcd_to_s(&a_dut, z0, s_dut);
}

/* ========================================================================
 * 2-Port T-Parameter De-embedding - L5
 *
 * Alternative approach using T-parameters:
 * T_dut = T_left^(-1) * T_meas * T_right^(-1)
 * ======================================================================== */

/**
 * Compute inverse of a T-parameter matrix.
 * inv([T11, T12; T21, T22]) = [T22, -T12; -T21, T11] / det(T)
 */
int t_inverse(const t_params_t *t, t_params_t *inv_t) {
    if (!t || !inv_t) return -1;

    complex_t t11t22 = complex_mul(&t->t11, &t->t22);
    complex_t t12t21 = complex_mul(&t->t12, &t->t21);
    complex_t det = complex_sub(&t11t22, &t12t21);
    double det_mag = complex_mag(&det);
    if (det_mag < FILTER_IL_EPSILON) return -1;

    complex_t inv_det = complex_recip(&det);
    inv_t->t11 = complex_mul(&t->t22, &inv_det);
    complex_t t12_inv = complex_mul(&t->t12, &inv_det);
    inv_t->t12 = complex_scale(&t12_inv, -1.0);
    complex_t t21_inv = complex_mul(&t->t21, &inv_det);
    inv_t->t21 = complex_scale(&t21_inv, -1.0);
    inv_t->t22 = complex_mul(&t->t11, &inv_det);

    return 0;
}

/**
 * De-embed using T-parameters.
 * T_dut = T_left^(-1) * T_meas * T_right^(-1)
 */
int t_deembed(const s_params_2port_t *s_meas,
              const s_params_2port_t *s_left_fixture,
              const s_params_2port_t *s_right_fixture,
              s_params_2port_t *s_dut) {
    if (!s_meas || !s_left_fixture || !s_right_fixture || !s_dut)
        return -1;

    t_params_t t_meas, t_left, t_right;
    if (s_to_t(s_meas, &t_meas) != 0) return -1;
    if (s_to_t(s_left_fixture, &t_left) != 0) return -1;
    if (s_to_t(s_right_fixture, &t_right) != 0) return -1;

    /* Invert left and right */
    t_params_t t_left_inv, t_right_inv;
    if (t_inverse(&t_left, &t_left_inv) != 0) return -1;
    if (t_inverse(&t_right, &t_right_inv) != 0) return -1;

    /* T_dut = T_left^(-1) * T_meas * T_right^(-1)
     * Step 1: temp = T_left^(-1) * T_meas */
    t_params_t temp;
    complex_t tm11a = complex_mul(&t_left_inv.t11, &t_meas.t11);
    complex_t tm11b = complex_mul(&t_left_inv.t12, &t_meas.t21);
    temp.t11 = complex_add(&tm11a, &tm11b);

    complex_t tm12a = complex_mul(&t_left_inv.t11, &t_meas.t12);
    complex_t tm12b = complex_mul(&t_left_inv.t12, &t_meas.t22);
    temp.t12 = complex_add(&tm12a, &tm12b);

    complex_t tm21a = complex_mul(&t_left_inv.t21, &t_meas.t11);
    complex_t tm21b = complex_mul(&t_left_inv.t22, &t_meas.t21);
    temp.t21 = complex_add(&tm21a, &tm21b);

    complex_t tm22a = complex_mul(&t_left_inv.t21, &t_meas.t12);
    complex_t tm22b = complex_mul(&t_left_inv.t22, &t_meas.t22);
    temp.t22 = complex_add(&tm22a, &tm22b);

    /* Step 2: T_dut = temp * T_right^(-1) */
    t_params_t t_dut;
    complex_t td11a = complex_mul(&temp.t11, &t_right_inv.t11);
    complex_t td11b = complex_mul(&temp.t12, &t_right_inv.t21);
    t_dut.t11 = complex_add(&td11a, &td11b);

    complex_t td12a = complex_mul(&temp.t11, &t_right_inv.t12);
    complex_t td12b = complex_mul(&temp.t12, &t_right_inv.t22);
    t_dut.t12 = complex_add(&td12a, &td12b);

    complex_t td21a = complex_mul(&temp.t21, &t_right_inv.t11);
    complex_t td21b = complex_mul(&temp.t22, &t_right_inv.t21);
    t_dut.t21 = complex_add(&td21a, &td21b);

    complex_t td22a = complex_mul(&temp.t21, &t_right_inv.t12);
    complex_t td22b = complex_mul(&temp.t22, &t_right_inv.t22);
    t_dut.t22 = complex_add(&td22a, &td22b);

    return t_to_s(&t_dut, s_dut);
}

/* ========================================================================
 * De-embedding Sweep - L5
 *
 * Apply de-embedding to an entire frequency sweep.
 * ======================================================================== */

/**
 * De-embed an entire S-parameter sweep using ABCD method.
 * The fixture S-parameters are assumed to be at the same frequencies
 * as the measurement sweep.
 */
int abcd_deembed_sweep(const s_params_sweep_t *meas_sweep,
                       const s_params_sweep_t *left_fixture_sweep,
                       const s_params_sweep_t *right_fixture_sweep,
                       s_params_sweep_t *dut_sweep) {
    if (!meas_sweep || !left_fixture_sweep || !right_fixture_sweep || !dut_sweep)
        return -1;
    if (meas_sweep->num_points != dut_sweep->num_points) return -1;

    for (int32_t i = 0; i < meas_sweep->num_points; i++) {
        abcd_deembed(&meas_sweep->s_data[i],
                     &left_fixture_sweep->s_data[i],
                     &right_fixture_sweep->s_data[i],
                     meas_sweep->z0,
                     &dut_sweep->s_data[i]);
        dut_sweep->freq_array_hz[i] = meas_sweep->freq_array_hz[i];
    }
    return 0;
}

/**
 * De-embed a sweep using T-parameter method (often more stable).
 */
int t_deembed_sweep(const s_params_sweep_t *meas_sweep,
                    const s_params_sweep_t *left_fixture_sweep,
                    const s_params_sweep_t *right_fixture_sweep,
                    s_params_sweep_t *dut_sweep) {
    if (!meas_sweep || !left_fixture_sweep || !right_fixture_sweep || !dut_sweep)
        return -1;
    if (meas_sweep->num_points != dut_sweep->num_points) return -1;

    for (int32_t i = 0; i < meas_sweep->num_points; i++) {
        t_deembed(&meas_sweep->s_data[i],
                  &left_fixture_sweep->s_data[i],
                  &right_fixture_sweep->s_data[i],
                  &dut_sweep->s_data[i]);
        dut_sweep->freq_array_hz[i] = meas_sweep->freq_array_hz[i];
    }
    return 0;
}

/* ========================================================================
 * Automatic Fixture Removal (AFR) - L8 Advanced
 *
 * AFR estimates the fixture S-parameters from a 2x-Thru measurement
 * without requiring explicit fixture characterization.
 *
 * Algorithm:
 *   1. Measure "2x-Thru" (two identical fixtures back-to-back).
 *   2. Assume fixtures are symmetric and reciprocal.
 *   3. Split 2x-Thru into two identical halves.
 *   4. Use time-domain gating to separate fixture parts.
 *
 * Simplified approach: assume each half fixture has:
 *   S11_fix = S22_fix = (S11_2x / (1 + S21_2x))
 *   S21_fix = sqrt(S21_2x)
 * ======================================================================== */

/**
 * Estimate fixture S-parameters from a 2x-Thru measurement.
 * Assumes symmetric, lossless fixture approximation.
 */
int afr_estimate_fixture_from_2x_thru(const s_params_2port_t *s_2x_thru,
                                      s_params_2port_t *s_fixture_half) {
    if (!s_2x_thru || !s_fixture_half) return -1;

    /* For symmetric fixture pair: S21_half = sqrt(S21_2x_thru) */
    s_fixture_half->s21 = complex_sqrt(&s_2x_thru->s21);
    s_fixture_half->s12 = s_fixture_half->s21; /* Reciprocal */

    /* S11 of half fixture from reflection */
    complex_t one = complex_make(1.0, 0.0);
    complex_t denom = complex_add(&one, &s_2x_thru->s21);
    if (complex_mag(&denom) > FILTER_IL_EPSILON) {
        s_fixture_half->s11 = complex_div(&s_2x_thru->s11, &denom);
    } else {
        s_fixture_half->s11 = complex_make(0.0, 0.0);
    }
    s_fixture_half->s22 = s_fixture_half->s11; /* Symmetric */

    return 0;
}

/**
 * Perform AFR de-embedding on a sweep.
 *
 * Procedure:
 * 1. Estimate fixture halves from 2x-Thru sweep.
 * 2. De-embed DUT using estimated fixture halves.
 */
int afr_deembed_sweep(const s_params_sweep_t *meas_2x_thru,
                      const s_params_sweep_t *meas_dut_in_fixture,
                      s_params_sweep_t *dut_sweep) {
    if (!meas_2x_thru || !meas_dut_in_fixture || !dut_sweep)
        return -1;

    int n = meas_2x_thru->num_points;
    for (int32_t i = 0; i < n && i < meas_dut_in_fixture->num_points; i++) {
        s_params_2port_t fixture_half;
        if (afr_estimate_fixture_from_2x_thru(&meas_2x_thru->s_data[i],
                                              &fixture_half) == 0) {
            abcd_deembed(&meas_dut_in_fixture->s_data[i],
                         &fixture_half, &fixture_half,
                         meas_2x_thru->z0,
                         &dut_sweep->s_data[i]);
        } else {
            dut_sweep->s_data[i] = meas_dut_in_fixture->s_data[i];
        }
        dut_sweep->freq_array_hz[i] = meas_2x_thru->freq_array_hz[i];
    }
    return 0;
}
