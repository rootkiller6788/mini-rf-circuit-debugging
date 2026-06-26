/**
 * match_math.c -- Advanced Impedance and Transmission Line Mathematics
 *
 * L3: Wilkinson divider analysis, coupled line equations,
 *     lossy transmission line model, impedance matrix operations.
 * L5: Numerical root-finding for matching solutions,
 *     Newton-Raphson for stub length optimization.
 *
 * Reference: Collin (2001) Ch. 3-5, Pozar (2012) Ch. 4, 7
 */

#include "match_defs.h"
#include "match_math.h"
#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <float.h>

#define C0 299792458.0
#define M_PI 3.14159265358979323846

/* ==================================================================
 * L3: Lossy Transmission Line Model
 * ================================================================== */

/**
 * propagation_constant — Compute complex propagation constant gamma = alpha + j*beta.
 *
 * L3: For a transmission line with per-unit-length parameters:
 *   R [ohm/m]: series resistance per unit length
 *   L [H/m]:   series inductance per unit length
 *   G [S/m]:   shunt conductance per unit length
 *   C [F/m]:   shunt capacitance per unit length
 *
 * gamma = sqrt((R + j*omega*L)*(G + j*omega*C))
 * alpha = Re(gamma) [Np/m]: attenuation constant
 * beta  = Im(gamma) [rad/m]: phase constant
 *
 * Special cases:
 *   Lossless (R=0, G=0): alpha=0, beta=omega*sqrt(L*C)
 *   Low-loss (R<<omega*L, G<<omega*C):
 *     alpha ≈ R/(2*Z0) + G*Z0/2, beta ≈ omega*sqrt(L*C)
 *   Distortionless (R/L == G/C): alpha = sqrt(R*G), beta = omega*sqrt(L*C)
 *
 * Complexity: O(1)
 */
void propagation_constant(double r_per_m, double l_per_m,
                           double g_per_m, double c_per_m,
                           double freq_hz,
                           double *alpha_np_per_m, double *beta_rad_per_m)
{
    double omega = 2.0 * M_PI * freq_hz;

    /* (R + j*omega*L) * (G + j*omega*C)
     * = (R*G - omega^2*L*C) + j*omega*(R*C + G*L)
     */
    double re = r_per_m * g_per_m - omega * omega * l_per_m * c_per_m;
    double im = omega * (r_per_m * c_per_m + g_per_m * l_per_m);

    /* gamma = sqrt(re + j*im) */
    double mag = sqrt(re * re + im * im);
    double gamma_re = sqrt((mag + re) * 0.5);
    double gamma_im = sqrt((mag - re) * 0.5);
    if (im < 0.0) gamma_im = -gamma_im;

    if (alpha_np_per_m) *alpha_np_per_m = gamma_re;
    if (beta_rad_per_m)  *beta_rad_per_m  = gamma_im;
}

/**
 * lossy_tline_input_impedance — Z_in of a lossy transmission line.
 *
 * L3: Z_in = Z0 * (Z_L + Z0*tanh(gamma*l)) / (Z0 + Z_L*tanh(gamma*l))
 * where gamma = alpha + j*beta is the complex propagation constant.
 *
 * Lossless limit (alpha→0): reduces to standard Z0*(Z_L+j*Z0*tan(beta*l))/(Z0+j*Z_L*tan(beta*l))
 *
 * Complexity: O(1)
 */
void lossy_tline_input_impedance(const impedance_t *z_load, double z0,
                                  double alpha, double beta, double length_m,
                                  impedance_t *z_in)
{
    if (!z_load || !z_in || z0 <= 0.0) return;

    /* tanh(gamma*l) = tanh((alpha+j*beta)*l)
     * = (sinh(2*alpha*l) + j*sin(2*beta*l)) / (cosh(2*alpha*l) + cos(2*beta*l))
     */
    double al = alpha * length_m;
    double bl = beta  * length_m;
    double sh2al = sinh(2.0 * al);
    double ch2al = cosh(2.0 * al);
    double cos2bl = cos(2.0 * bl);
    double sin2bl = sin(2.0 * bl);

    double denom = ch2al + cos2bl;
    if (denom < 1e-15) denom = 1e-15;

    double th_re = sh2al / denom;
    double th_im = sin2bl / denom;

    /* Z_in = Z0 * (Z_L + Z0*tanh(gamma*l)) / (Z0 + Z_L*tanh(gamma*l)) */
    double num_r = z_load->r + z0 * th_re;
    double num_i = z_load->x + z0 * th_im;
    double den_r = z0 + z_load->r * th_re - z_load->x * th_im;
    double den_i = z_load->r * th_im + z_load->x * th_re;
    double den_mag2 = den_r * den_r + den_i * den_i;

    if (den_mag2 < 1e-30) {
        z_in->r = 1e12; z_in->x = 0.0; return;
    }

    z_in->r = z0 * (num_r * den_r + num_i * den_i) / den_mag2;
    z_in->x = z0 * (num_i * den_r - num_r * den_i) / den_mag2;
}

/**
 * transmission_line_attenuation_db — Attenuation over line length.
 *
 * L3: Loss [dB] = 20*log10(|V_in/V_out|) = alpha [Np/m] * length [m] * 8.68589
 * 1 Np = 8.685889638 dB
 *
 * Includes both conductor loss (alpha_c) and dielectric loss (alpha_d).
 *
 * Complexity: O(1)
 */
double transmission_line_attenuation_db(double alpha_np_per_m, double length_m)
{
    return alpha_np_per_m * length_m * 8.685889638;
}

/**
 * conductor_attenuation_microstrip — alpha_c for microstrip [Np/m].
 *
 * L3: Conductor loss in microstrip using Wheeler's incremental inductance rule.
 *
 * alpha_c = R_s / (Z0 * W)  [Np/m]  (approximate for W/h > 1)
 * where R_s = sqrt(omega*mu0/(2*sigma)) is the surface resistance.
 *
 * @param freq_hz        Frequency [Hz]
 * @param z0             Characteristic impedance [ohm]
 * @param width_m        Microstrip width [m]
 * @param conductivity   Conductor conductivity [S/m]
 * @return               Attenuation constant [Np/m]
 * Complexity: O(1)
 */
double conductor_attenuation_microstrip(double freq_hz, double z0,
                                         double width_m, double conductivity)
{
    double omega = 2.0 * M_PI * freq_hz;
    double mu0 = 4.0 * M_PI * 1e-7;
    double rs = sqrt(omega * mu0 / (2.0 * conductivity));

    if (z0 <= 0.0 || width_m <= 0.0) return 1e9;
    return rs / (z0 * width_m);
}

/**
 * dielectric_attenuation_microstrip — alpha_d for microstrip [Np/m].
 *
 * L3: Dielectric loss:
 * alpha_d = (pi/2) * (er_eff-1)/(er-1) * er/sqrt(er_eff) * tand / lambda_0  [Np/m]
 *
 * @param freq_hz      Frequency [Hz]
 * @param er           Bulk relative permittivity
 * @param er_eff       Effective relative permittivity
 * @param loss_tangent Dielectric loss tangent
 * @return             Attenuation constant [Np/m]
 * Complexity: O(1)
 */
double dielectric_attenuation_microstrip(double freq_hz, double er,
                                          double er_eff, double loss_tangent)
{
    if (freq_hz <= 0.0 || er_eff <= 1.0) return 0.0;
    double lambda0 = C0 / freq_hz;
    return (M_PI / lambda0) * ((er_eff - 1.0) / (er - 1.0))
           * (er / sqrt(er_eff)) * loss_tangent;
}

/* ==================================================================
 * L5: Numerical Matching Optimization
 * ================================================================== */

/**
 * newton_stub_length — Newton-Raphson optimization of stub length.
 *
 * L5: Given an initial guess for stub electrical length, iteratively
 * refine to achieve target reactance X_target.
 *
 * For short stub: f(theta) = Z0*tan(theta) - X_target = 0
 *   f'(theta) = Z0*sec^2(theta) = Z0*(1 + tan^2(theta))
 *
 * For open stub: f(theta) = -Z0*cot(theta) - X_target = 0
 *   f'(theta) = Z0*csc^2(theta) = Z0*(1 + cot^2(theta))
 *
 * @param x_target      Target reactance [ohm]
 * @param z0_stub       Stub characteristic impedance [ohm]
 * @param is_open       Non-zero for open stub, 0 for short
 * @param theta_init    Initial guess [rad]
 * @param theta_opt     Output: optimized electrical length [rad]
 * @param max_iter      Maximum iterations
 * @param tolerance     Convergence tolerance
 * @return              MATCH_OK or error code
 * Complexity: O(max_iter)
 */
int newton_stub_length(double x_target, double z0_stub, int is_open,
                        double theta_init, double *theta_opt,
                        int max_iter, double tolerance)
{
    if (!theta_opt || z0_stub <= 0.0 || max_iter <= 0) return MATCH_ERR_INVALID_SPEC;

    double theta = theta_init;
    if (theta <= 0.0) theta = 0.01;
    if (theta >= M_PI * 0.5) theta = M_PI * 0.49;

    for (int iter = 0; iter < max_iter; iter++) {
        double ft, fprime;
        if (is_open) {
            /* f(theta) = -Z0*cot(theta) - X_target */
            double cot_t = 1.0 / tan(theta);
            ft = -z0_stub * cot_t - x_target;
            fprime = z0_stub * (1.0 + cot_t * cot_t);
        } else {
            /* f(theta) = Z0*tan(theta) - X_target */
            double tan_t = tan(theta);
            ft = z0_stub * tan_t - x_target;
            fprime = z0_stub * (1.0 + tan_t * tan_t);
        }

        double delta = ft / fprime;
        theta -= delta;

        /* Clamp to valid range */
        if (theta < 0.001) theta = 0.001;
        if (theta > M_PI * 0.5 - 0.001) theta = M_PI * 0.5 - 0.001;

        if (fabs(delta) < tolerance) {
            *theta_opt = theta;
            return MATCH_OK;
        }
    }

    *theta_opt = theta;
    return MATCH_ERR_CONVERGENCE;
}

/**
 * bisection_stub_distance — Find distance d from load for stub placement.
 *
 * L5: For single-stub matching, find the distance from load
 * where Re{Y(d)} = Y0 (conductance match condition).
 *
 * Uses bisection method to solve:
 *   f(d) = Re{Y(d)} - Y0 = 0
 *
 * where Y(d) = Y0 * (Y_L + j*Y0*tan(beta*d)) / (Y0 + j*Y_L*tan(beta*d))
 *
 * @param y_load_norm  Normalized load admittance
 * @param d_min        Output: first solution distance/wavelength
 * @param d_max        Output: second solution distance/wavelength
 * @return             MATCH_OK or error code
 * Complexity: O(log(1/eps))
 */
int bisection_stub_distance(const admittance_t *y_load_norm,
                             double *d1_over_lambda, double *d2_over_lambda)
{
    if (!y_load_norm || !d1_over_lambda || !d2_over_lambda) return MATCH_ERR_NULL_POINTER;

    /* Normalized admittance: Y = G + jB (with Y0=1) */
    double gl = y_load_norm->g;
    double bl = y_load_norm->b;

    if (gl <= 0.0) return MATCH_ERR_NO_SOLUTION;

    /* Solve for tan(beta*d) from Re{y(d)} = 1:
     * Need to find t = tan(beta*d) such that:
     *   (gl*(1+bl*t)^2 + gl*t^2*(gl-1)^2 + ...) / denom = 1
     *
     * Simplified analytic solution (Pozar, Eq. 5.12-5.13):
     *   For gl != 1:
     *   t = (bl +/- sqrt(gl*((1-gl)^2 + bl^2))) / (gl - 1)
     */
    if (fabs(gl - 1.0) < 1e-12) {
        /* gl == 1: Re{Y} is already matched at d=0 */
        *d1_over_lambda = 0.0;
        *d2_over_lambda = 0.0;
        return MATCH_OK;
    }

    double discriminant = gl * ((1.0 - gl) * (1.0 - gl) + bl * bl);
    if (discriminant < 0.0) return MATCH_ERR_NO_SOLUTION;

    double sqrt_disc = sqrt(discriminant);
    double t1 = (bl + sqrt_disc) / (gl - 1.0);
    double t2 = (bl - sqrt_disc) / (gl - 1.0);

    /* d/lambda = arctan(t) / (2*pi), adjust for positive d */
    double d1 = atan(t1) / (2.0 * M_PI);
    if (d1 < 0.0) d1 += 0.5;
    double d2 = atan(t2) / (2.0 * M_PI);
    if (d2 < 0.0) d2 += 0.5;

    /* Ensure d1 <= d2 (closest solution first) */
    if (d1 <= d2) {
        *d1_over_lambda = d1;
        *d2_over_lambda = d2;
    } else {
        *d1_over_lambda = d2;
        *d2_over_lambda = d1;
    }

    return MATCH_OK;
}

/* ==================================================================
 * L3: Coupled Transmission Line Analysis
 * ================================================================== */

/**
 * coupled_line_impedances — Compute even/odd mode impedances.
 *
 * L3: For two coupled microstrip lines:
 *   Z0e = even-mode characteristic impedance
 *   Z0o = odd-mode characteristic impedance
 *
 * These are used in coupled-line couplers, filters, and
 * Lange coupler design.
 *
 * Approximate formulas for microstrip:
 *   Z0e = Z0 * sqrt((1 + k) / (1 - k))
 *   Z0o = Z0 * sqrt((1 - k) / (1 + k))
 * where k is the coupling coefficient.
 *
 * @param z0         Single-line characteristic impedance [ohm]
 * @param coupling_k Coupling coefficient (0 to 1)
 * @param z0e        Output: even-mode impedance [ohm]
 * @param z0o        Output: odd-mode impedance [ohm]
 * Complexity: O(1)
 */
void coupled_line_impedances(double z0, double coupling_k,
                              double *z0e, double *z0o)
{
    if (coupling_k < 0.0) coupling_k = 0.0;
    if (coupling_k >= 1.0) coupling_k = 0.999;

    double ratio = (1.0 + coupling_k) / (1.0 - coupling_k);
    double sqrt_ratio = sqrt(ratio);

    if (z0e) *z0e = z0 * sqrt_ratio;
    if (z0o) *z0o = z0 / sqrt_ratio;
}

/**
 * quarter_wave_coupler_dimensions — Design a quarter-wave coupled-line coupler.
 *
 * L3: For a given coupling factor C [dB], compute required even/odd
 * impedances and physical dimensions.
 *
 * C_dB = 20*log10(|S31/S21|) for backward-wave coupler
 *
 * Z0e = Z0 * sqrt((1 + 10^(C_dB/20)) / (1 - 10^(C_dB/20)))
 * Z0o = Z0 * sqrt((1 - 10^(C_dB/20)) / (1 + 10^(C_dB/20)))
 *
 * @param z0         System impedance [ohm]
 * @param coupling_db Desired coupling [dB] (positive, e.g., 10 for 10 dB coupler)
 * @param z0e        Output: even-mode Z0 [ohm]
 * @param z0o        Output: odd-mode Z0 [ohm]
 * Complexity: O(1)
 */
void quarter_wave_coupler_design(double z0, double coupling_db,
                                  double *z0e, double *z0o)
{
    double c_lin = pow(10.0, coupling_db / 20.0);
    if (c_lin >= 1.0) c_lin = 0.999;

    double ratio = (1.0 + c_lin) / (1.0 - c_lin);
    double sqrt_r = sqrt(ratio);

    if (z0e) *z0e = z0 * sqrt_r;
    if (z0o) *z0o = z0 / sqrt_r;
}

/* ==================================================================
 * L3: Two-Port Impedance Matrix Operations
 * ================================================================== */

/**
 * z_to_s_parameters — Convert 2-port Z-matrix to S-parameters.
 *
 * L3: For a two-port network with port impedances Z0:
 *   S = (Z - Z0*I) * (Z + Z0*I)^{-1}
 *
 * S11 = ((Z11-Z0)*(Z22+Z0) - Z12*Z21) / Delta
 * S12 = 2*Z12*Z0 / Delta
 * S21 = 2*Z21*Z0 / Delta
 * S22 = ((Z11+Z0)*(Z22-Z0) - Z12*Z21) / Delta
 * where Delta = (Z11+Z0)*(Z22+Z0) - Z12*Z21
 *
 * Complexity: O(1)
 */
void z_to_s_parameters(const impedance_t *z11, const impedance_t *z12,
                        const impedance_t *z21, const impedance_t *z22,
                        double z0,
                        sparameter_t *s11, sparameter_t *s12,
                        sparameter_t *s21, sparameter_t *s22)
{
    if (!z11 || !z12 || !z21 || !z22 || z0 <= 0.0) return;

    double z11r = z11->r, z11i = z11->x;
    double z12r = z12->r, z12i = z12->x;
    double z21r = z21->r, z21i = z21->x;
    double z22r = z22->r, z22i = z22->x;

    /* Delta = (Z11+Z0)*(Z22+Z0) - Z12*Z21 */
    double a_r = z11r + z0, a_i = z11i;
    double b_r = z22r + z0, b_i = z22i;
    double d_r = a_r * b_r - a_i * b_i - (z12r * z21r - z12i * z21i);
    double d_i = a_r * b_i + a_i * b_r - (z12r * z21i + z12i * z21r);

    double d_mag2 = d_r * d_r + d_i * d_i;
    if (d_mag2 < 1e-30) return;

    /* S11 */
    double n11_r = (z11r - z0) * b_r - z11i * b_i - (z12r * z21r - z12i * z21i);
    double n11_i = (z11r - z0) * b_i + z11i * b_r - (z12r * z21i + z12i * z21r);
    if (s11) {
        double gr = (n11_r * d_r + n11_i * d_i) / d_mag2;
        double gi = (n11_i * d_r - n11_r * d_i) / d_mag2;
        s11->mag_lin = sqrt(gr*gr + gi*gi);
        s11->mag_db   = 20.0 * log10(s11->mag_lin > 1e-15 ? s11->mag_lin : 1e-15);
        s11->phase_deg = atan2(gi, gr) * 180.0 / M_PI;
    }

    /* S12 */
    if (s12) {
        double nr = 2.0 * z12r * z0, ni = 2.0 * z12i * z0;
        double gr = (nr * d_r + ni * d_i) / d_mag2;
        double gi = (ni * d_r - nr * d_i) / d_mag2;
        s12->mag_lin = sqrt(gr*gr + gi*gi);
        s12->mag_db   = 20.0 * log10(s12->mag_lin > 1e-15 ? s12->mag_lin : 1e-15);
        s12->phase_deg = atan2(gi, gr) * 180.0 / M_PI;
    }

    /* S21 */
    if (s21) {
        double nr = 2.0 * z21r * z0, ni = 2.0 * z21i * z0;
        double gr = (nr * d_r + ni * d_i) / d_mag2;
        double gi = (ni * d_r - nr * d_i) / d_mag2;
        s21->mag_lin = sqrt(gr*gr + gi*gi);
        s21->mag_db   = 20.0 * log10(s21->mag_lin > 1e-15 ? s21->mag_lin : 1e-15);
        s21->phase_deg = atan2(gi, gr) * 180.0 / M_PI;
    }

    /* S22 */
    if (s22) {
        double a_r2 = z11r + z0, a_i2 = z11i;
        double n_r = a_r2 * (z22r - z0) - a_i2 * z22i - (z12r * z21r - z12i * z21i);
        double n_i = a_r2 * z22i + a_i2 * (z22r - z0) - (z12r * z21i + z12i * z21r);
        double gr = (n_r * d_r + n_i * d_i) / d_mag2;
        double gi = (n_i * d_r - n_r * d_i) / d_mag2;
        s22->mag_lin = sqrt(gr*gr + gi*gi);
        s22->mag_db   = 20.0 * log10(s22->mag_lin > 1e-15 ? s22->mag_lin : 1e-15);
        s22->phase_deg = atan2(gi, gr) * 180.0 / M_PI;
    }
}