#include "bias_types.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>


static inline double csq(double r, double i) { return r*r + i*i; }
static inline double cmag(double r, double i) { return sqrt(r*r + i*i); }
static void cmul(double ar, double ai, double br, double bi, double *rr, double *ri) {
    *rr = ar*br - ai*bi; *ri = ar*bi + ai*br;
}
static void cdiv(double ar, double ai, double br, double bi, double *rr, double *ri) {
    double d = br*br + bi*bi; *rr = (ar*br+ai*bi)/d; *ri = (ai*br-ar*bi)/d;
}

SParameters smatrix_to_spar(const SMatrix *sm) {
    SParameters sp; sp.freq_hz = sm->freq_hz;
    sp.s11_mag = cmag(sm->s11_re, sm->s11_im); sp.s11_phase = atan2(sm->s11_im, sm->s11_re);
    sp.s21_mag = cmag(sm->s21_re, sm->s21_im); sp.s21_phase = atan2(sm->s21_im, sm->s21_re);
    sp.s12_mag = cmag(sm->s12_re, sm->s12_im); sp.s12_phase = atan2(sm->s12_im, sm->s12_re);
    sp.s22_mag = cmag(sm->s22_re, sm->s22_im); sp.s22_phase = atan2(sm->s22_im, sm->s22_re);
    return sp;
}

SMatrix spar_to_smatrix(const SParameters *sp) {
    SMatrix sm; sm.freq_hz = sp->freq_hz;
    sm.s11_re = sp->s11_mag * cos(sp->s11_phase); sm.s11_im = sp->s11_mag * sin(sp->s11_phase);
    sm.s12_re = sp->s12_mag * cos(sp->s12_phase); sm.s12_im = sp->s12_mag * sin(sp->s12_phase);
    sm.s21_re = sp->s21_mag * cos(sp->s21_phase); sm.s21_im = sp->s21_mag * sin(sp->s21_phase);
    sm.s22_re = sp->s22_mag * cos(sp->s22_phase); sm.s22_im = sp->s22_mag * sin(sp->s22_phase);
    return sm;
}

double s_mag_to_db(double mag) {
    if (mag <= 0.0) return -200.0;
    return 20.0 * log10(mag);
}
double s_db_to_mag(double db) { return pow(10.0, db / 20.0); }
double gain_linear_to_db(double g) {
    if (g <= 0.0) return -200.0;
    return 10.0 * log10(g);
}
double gain_db_to_linear(double db) { return pow(10.0, db / 10.0); }
double dbm_to_watts(double dbm) { return 0.001 * pow(10.0, dbm / 10.0); }
double watts_to_dbm(double w) {
    if (w <= 0.0) return -200.0;
    return 10.0 * log10(w / 0.001);
}

void s_matrix_determinant(const SMatrix *sm, double *re, double *im) {
    double t1_re, t1_im, t2_re, t2_im;
    cmul(sm->s11_re, sm->s11_im, sm->s22_re, sm->s22_im, &t1_re, &t1_im);
    cmul(sm->s12_re, sm->s12_im, sm->s21_re, sm->s21_im, &t2_re, &t2_im);
    *re = t1_re - t2_re; *im = t1_im - t2_im;
}

void input_reflection_coeff(const SMatrix *sm, double gl_re, double gl_im,
                             double *gin_re, double *gin_im) {
    double s12s21_re, s12s21_im, num_re, num_im;
    cmul(sm->s12_re, sm->s12_im, sm->s21_re, sm->s21_im, &s12s21_re, &s12s21_im);
    cmul(s12s21_re, s12s21_im, gl_re, gl_im, &num_re, &num_im);
    double s22gl_re, s22gl_im;
    cmul(sm->s22_re, sm->s22_im, gl_re, gl_im, &s22gl_re, &s22gl_im);
    double den_re = 1.0 - s22gl_re, den_im = -s22gl_im;
    double quot_re, quot_im;
    cdiv(num_re, num_im, den_re, den_im, &quot_re, &quot_im);
    *gin_re = sm->s11_re + quot_re; *gin_im = sm->s11_im + quot_im;
}

void output_reflection_coeff(const SMatrix *sm, double gs_re, double gs_im,
                              double *gout_re, double *gout_im) {
    double s12s21_re, s12s21_im, num_re, num_im;
    cmul(sm->s12_re, sm->s12_im, sm->s21_re, sm->s21_im, &s12s21_re, &s12s21_im);
    cmul(s12s21_re, s12s21_im, gs_re, gs_im, &num_re, &num_im);
    double s11gs_re, s11gs_im;
    cmul(sm->s11_re, sm->s11_im, gs_re, gs_im, &s11gs_re, &s11gs_im);
    double den_re = 1.0 - s11gs_re, den_im = -s11gs_im;
    double quot_re, quot_im;
    cdiv(num_re, num_im, den_re, den_im, &quot_re, &quot_im);
    *gout_re = sm->s22_re + quot_re; *gout_im = sm->s22_im + quot_im;
}

double transducer_gain(const SMatrix *sm, double gs_re, double gs_im,
                       double gl_re, double gl_im) {
    double s21_msq = csq(sm->s21_re, sm->s21_im);
    double gs_msq = csq(gs_re, gs_im), gl_msq = csq(gl_re, gl_im);
    double one_mgs = 1.0 - gs_msq, one_mgl = 1.0 - gl_msq;
    double s11gs_re, s11gs_im, s22gl_re, s22gl_im;
    cmul(sm->s11_re, sm->s11_im, gs_re, gs_im, &s11gs_re, &s11gs_im);
    cmul(sm->s22_re, sm->s22_im, gl_re, gl_im, &s22gl_re, &s22gl_im);
    double a_re = 1.0 - s11gs_re, a_im = -s11gs_im;
    double b_re = 1.0 - s22gl_re, b_im = -s22gl_im;
    double ab_re, ab_im; cmul(a_re, a_im, b_re, b_im, &ab_re, &ab_im);
    double s12s21_re, s12s21_im, gsgl_re, gsgl_im;
    cmul(sm->s12_re, sm->s12_im, sm->s21_re, sm->s21_im, &s12s21_re, &s12s21_im);
    cmul(gs_re, gs_im, gl_re, gl_im, &gsgl_re, &gsgl_im);
    double cross_re, cross_im;
    cmul(s12s21_re, s12s21_im, gsgl_re, gsgl_im, &cross_re, &cross_im);
    double den_re = ab_re - cross_re, den_im = ab_im - cross_im;
    double den_msq = csq(den_re, den_im);
    if (den_msq < 1e-30) return 0.0;
    return s21_msq * one_mgs * one_mgl / den_msq;
}

double available_gain(const SMatrix *sm, double gs_re, double gs_im) {
    double gout_re, gout_im;
    output_reflection_coeff(sm, gs_re, gs_im, &gout_re, &gout_im);
    return transducer_gain(sm, gs_re, gs_im, gout_re, -gout_im);
}

double operating_power_gain(const SMatrix *sm, double gl_re, double gl_im) {
    double gin_re, gin_im;
    input_reflection_coeff(sm, gl_re, gl_im, &gin_re, &gin_im);
    return transducer_gain(sm, gin_re, -gin_im, gl_re, gl_im);
}

double unilateral_figure_of_merit(const SMatrix *sm) {
    double s11_sq = csq(sm->s11_re, sm->s11_im);
    double s22_sq = csq(sm->s22_re, sm->s22_im);
    double s12_sq = csq(sm->s12_re, sm->s12_im);
    double s21_sq = csq(sm->s21_re, sm->s21_im);
    double denom = (1.0 - s11_sq) * (1.0 - s22_sq);
    if (denom < 1e-30) return 1e30;
    return s11_sq * s22_sq * s12_sq * s21_sq / denom;
}

double unilateral_gain_error_bound(const SMatrix *sm) {
    double U = unilateral_figure_of_merit(sm);
    double low = 1.0 / ((1.0+U)*(1.0+U));
    double high = 1.0 / ((1.0-U)*(1.0-U));
    return (10.0*log10(high) - 10.0*log10(low)) / 2.0;
}

/* ============================================================================
 * L3: Additional S-parameter transformations and utilities
 * ============================================================================ */

/**
 * @brief Compute S11 with a specific output termination
 *
 * L2: Gamma_in = S11 + (S12*S21*Gamma_L) / (1 - S22*Gamma_L)
 */
void s11_with_load(const SMatrix *sm, double gl_re, double gl_im,
                   double *s11_out_re, double *s11_out_im) {
    double s12s21_re = sm->s12_re*sm->s21_re - sm->s12_im*sm->s21_im;
    double s12s21_im = sm->s12_re*sm->s21_im + sm->s12_im*sm->s21_re;
    double num_re = s12s21_re*gl_re - s12s21_im*gl_im;
    double num_im = s12s21_re*gl_im + s12s21_im*gl_re;
    double s22gl_re = sm->s22_re*gl_re - sm->s22_im*gl_im;
    double s22gl_im = sm->s22_re*gl_im + sm->s22_im*gl_re;
    double den_re = 1.0 - s22gl_re;
    double den_im = -s22gl_im;
    double den_mag_sq = den_re*den_re + den_im*den_im;
    if (den_mag_sq < 1e-30) { *s11_out_re = *s11_out_im = 0.0; return; }
    *s11_out_re = sm->s11_re + (num_re*den_re + num_im*den_im)/den_mag_sq;
    *s11_out_im = sm->s11_im + (num_im*den_re - num_re*den_im)/den_mag_sq;
}

/**
 * @brief Convert S-matrix to Z-parameters given reference impedance Z0
 *
 * L3: Z = Z0 * (I + S) * inv(I - S)
 * where I is the 2x2 identity matrix.
 *
 * Used for impedance matching network design.
 */
void smatrix_to_zparams(const SMatrix *sm, double z0,
                        double *z11_re, double *z11_im,
                        double *z12_re, double *z12_im,
                        double *z21_re, double *z21_im,
                        double *z22_re, double *z22_im) {
    /* I + S */
    double ips11_re = 1.0 + sm->s11_re; double ips11_im = sm->s11_im;
    double ips12_re = sm->s12_re; double ips12_im = sm->s12_im;
    double ips21_re = sm->s21_re; double ips21_im = sm->s21_im;
    double ips22_re = 1.0 + sm->s22_re; double ips22_im = sm->s22_im;

    /* I - S */
    double ims11_re = 1.0 - sm->s11_re; double ims11_im = -sm->s11_im;
    double ims12_re = -sm->s12_re; double ims12_im = -sm->s12_im;
    double ims21_re = -sm->s21_re; double ims21_im = -sm->s21_im;
    double ims22_re = 1.0 - sm->s22_re; double ims22_im = -sm->s22_im;

    /* det(I - S) */
    double det_re = ims11_re*ims22_re - ims11_im*ims22_im
                  - ims12_re*ims21_re + ims12_im*ims21_im;
    double det_im = ims11_re*ims22_im + ims11_im*ims22_re
                  - ims12_re*ims21_im - ims12_im*ims21_re;
    double det_sq = det_re*det_re + det_im*det_im;

    /* inv(I - S) scaled by det */
    double inv11_re =  ims22_re*det_re + ims22_im*det_im;
    double inv11_im =  ims22_im*det_re - ims22_re*det_im;
    double inv12_re = -ims12_re*det_re - ims12_im*det_im;
    double inv12_im = -ims12_im*det_re + ims12_re*det_im;
    double inv21_re = -ims21_re*det_re - ims21_im*det_im;
    double inv21_im = -ims21_im*det_re + ims21_re*det_im;
    double inv22_re =  ims11_re*det_re + ims11_im*det_im;
    double inv22_im =  ims11_im*det_re - ims11_re*det_im;

    double scale = z0 / det_sq;

    /* Z = (I+S) * inv(I-S) * Z0 */
    *z11_re = (ips11_re*inv11_re - ips11_im*inv11_im + ips12_re*inv21_re - ips12_im*inv21_im) * scale;
    *z11_im = (ips11_re*inv11_im + ips11_im*inv11_re + ips12_re*inv21_im + ips12_im*inv21_re) * scale;
    *z12_re = (ips11_re*inv12_re - ips11_im*inv12_im + ips12_re*inv22_re - ips12_im*inv22_im) * scale;
    *z12_im = (ips11_re*inv12_im + ips11_im*inv12_re + ips12_re*inv22_im + ips12_im*inv22_re) * scale;
    *z21_re = (ips21_re*inv11_re - ips21_im*inv11_im + ips22_re*inv21_re - ips22_im*inv21_im) * scale;
    *z21_im = (ips21_re*inv11_im + ips21_im*inv11_re + ips22_re*inv21_im + ips22_im*inv21_re) * scale;
    *z22_re = (ips21_re*inv12_re - ips21_im*inv12_im + ips22_re*inv22_re - ips22_im*inv22_im) * scale;
    *z22_im = (ips21_re*inv12_im + ips21_im*inv12_re + ips22_re*inv22_im + ips22_im*inv22_re) * scale;
}

/* ============================================================================
 * L3: Additional S-parameter transformations
 * ============================================================================ */

/**
 * @brief Convert S-matrix to H-parameters (hybrid parameters)
 *
 * L3: H-parameters useful for BJT characterization.
 * h11 = input impedance (output shorted)
 * h12 = reverse voltage gain (input open)
 * h21 = forward current gain (output shorted)
 * h22 = output admittance (input open)
 *
 * Conversion from S-parameters via:
 * h11 = Z0 * ((1+S11)*(1+S22) - S12*S21) / ((1-S11)*(1+S22) + S12*S21)
 */
void smatrix_to_hparams(const SMatrix *sm, double z0,
                        double *h11_re, double *h11_im,
                        double *h12_re, double *h12_im,
                        double *h21_re, double *h21_im,
                        double *h22_re, double *h22_im) {
    double s11 = sm->s11_re, s11i = sm->s11_im;
    double s12 = sm->s12_re, s12i = sm->s12_im;
    double s21 = sm->s21_re, s21i = sm->s21_im;
    double s22 = sm->s22_re, s22i = sm->s22_im;

    /* Denominator: (1-S11)*(1+S22) + S12*S21 */
    double d1_re = (1.0-s11)*(1.0+s22) - (-s11i)*s22i;
    double d1_im = (1.0-s11)*s22i + (-s11i)*(1.0+s22);
    double d2_re = s12*s21 - s12i*s21i;
    double d2_im = s12*s21i + s12i*s21;
    double den_re = d1_re + d2_re;
    double den_im = d1_im + d2_im;
    double den_sq = den_re*den_re + den_im*den_im;

    if (den_sq < 1e-30) {
        *h11_re = *h11_im = *h12_re = *h12_im = 0.0;
        *h21_re = *h21_im = *h22_re = *h22_im = 0.0;
        return;
    }

    /* h11 numerator: Z0 * ((1+S11)*(1+S22) - S12*S21) */
    double n11_re = (1.0+s11)*(1.0+s22) - s11i*s22i - d2_re;
    double n11_im = (1.0+s11)*s22i + s11i*(1.0+s22) - d2_im;
    *h11_re = z0 * (n11_re*den_re + n11_im*den_im) / den_sq;
    *h11_im = z0 * (n11_im*den_re - n11_re*den_im) / den_sq;

    /* h12 numerator: 2*S12 */
    double n12_re = 2.0 * s12;
    double n12_im = 2.0 * s12i;
    *h12_re = (n12_re*den_re + n12_im*den_im) / den_sq;
    *h12_im = (n12_im*den_re - n12_re*den_im) / den_sq;

    /* h21 numerator: -2*S21 */
    double n21_re = -2.0 * s21;
    double n21_im = -2.0 * s21i;
    *h21_re = (n21_re*den_re + n21_im*den_im) / den_sq;
    *h21_im = (n21_im*den_re - n21_re*den_im) / den_sq;

    /* h22 numerator: ((1-S11)*(1-S22) - S12*S21) / Z0 */
    double n22_re = ((1.0-s11)*(1.0-s22) - (-s11i)*(-s22i) - d2_re) / z0;
    double n22_im = ((1.0-s11)*(-s22i) + (-s11i)*(1.0-s22) - d2_im) / z0;
    *h22_re = (n22_re*den_re + n22_im*den_im) / den_sq;
    *h22_im = (n22_im*den_re - n22_re*den_im) / den_sq;
}

/**
 * @brief Compute group delay from S21 phase slope
 *
 * L3: Group delay tau_g = -d(phase(S21))/d(omega)
 * Measures the signal delay through the amplifier.
 * Important for modulation fidelity in digital comms.
 *
 * For two frequency points:
 * tau_g = -(phi2 - phi1) / (omega2 - omega1)
 */
double compute_group_delay(double freq1_hz, double phase1_rad,
                            double freq2_hz, double phase2_rad) {
    double dw = 2.0 * M_PI * (freq2_hz - freq1_hz);
    if (fabs(dw) < 1e-30) return 0.0;
    return -(phase2_rad - phase1_rad) / dw;
}

/**
 * @brief Compute Rollett stability factor directly from polar S-params
 *
 * L4: K = (1 - |S11|^2 - |S22|^2 + |Delta|^2) / (2 * |S12*S21|)
 */
double rollett_k_from_polar(double s11_mag, double s22_mag,
                              double s12_mag, double s21_mag,
                              double delta_mag) {
    double denom = 2.0 * s12_mag * s21_mag;
    if (denom < 1e-30) return 1e30;
    return (1.0 - s11_mag*s11_mag - s22_mag*s22_mag + delta_mag*delta_mag) / denom;
}

/**
 * @brief Compute delta magnitude from polar S-parameters
 *
 * L3: |Delta| = |S11*S22 - S12*S21|
 * Requires phase information for accurate computation.
 * Simplified upper bound: |Delta| <= |S11*S22| + |S12*S21|
 */
double delta_mag_upper_bound(double s11_mag, double s22_mag,
                               double s12_mag, double s21_mag) {
    return s11_mag * s22_mag + s12_mag * s21_mag;
}

/**
 * @brief Compute minimum noise figure for given source reflection
 *
 * L3: F = F_min + (4*Rn/Z0) * |Gamma_s - Gamma_opt|^2 /
 *          ((1 - |Gamma_s|^2) * |1 + Gamma_opt|^2)
 *
 * This is the fundamental noise parameter equation
 * used in LNA design.
 */
double compute_noise_factor_for_gamma_s(double f_min, double rn, double z0,
                                         double gs_re, double gs_im,
                                         double gopt_re, double gopt_im) {
    double diff_re = gs_re - gopt_re;
    double diff_im = gs_im - gopt_im;
    double diff_sq = diff_re*diff_re + diff_im*diff_im;
    double gs_sq = gs_re*gs_re + gs_im*gs_im;
    double gopt_p1_sq = (1.0+gopt_re)*(1.0+gopt_re) + gopt_im*gopt_im;
    double denom = (1.0 - gs_sq) * gopt_p1_sq;
    if (denom <= 0.0) return f_min * 10.0;
    return f_min + (4.0 * rn / z0) * diff_sq / denom;
}

/**
 * @brief Compute the K-factor sensitivity to S12 magnitude
 *
 * L5: dK/d|S12| = -K / |S12| (for |S12| > 0)
 * Shows that reducing reverse isolation (S12) improves stability.
 * This motivates cascode and neutralization techniques.
 */
double k_factor_sensitivity_to_s12(double K, double s12_mag) {
    if (s12_mag < 1e-30) return 0.0;
    return -K / s12_mag;
}
