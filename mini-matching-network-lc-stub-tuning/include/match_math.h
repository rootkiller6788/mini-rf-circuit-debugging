/**
 * match_math.h -- Complex Impedance Mathematics and Smith Chart Transforms
 *
 * L2 Core Concepts: conjugate match, impedance/admittance transforms,
 *                   reflection coefficient, VSWR, return loss
 * L3 Mathematical Structures: bilinear transform, complex algebra,
 *                   transmission line impedance transformation,
 *                   series-parallel conversion, Q factor
 *
 * Courses: MIT 6.630, Stanford EE359, Berkeley EE117, Michigan EECS 411
 * Reference: Pozar (2012) Ch. 2, 4; Gonzalez (1997) Ch. 1-2
 *            Collin, Foundations for Microwave Engineering (2001) Ch. 3
 */

#ifndef MATCH_MATH_H
#define MATCH_MATH_H

#include "match_defs.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ==================================================================
 * L2: Reflection Coefficient and VSWR Calculations
 * ================================================================== */

/** Compute Gamma = (Z_L - Z0) / (Z_L + Z0).
 *  L2: Fundamental relationship between impedance and reflection.
 *  Complexity: O(1) */
void reflection_coefficient_calc(const impedance_t *z_load, double z0,
                                  reflection_coeff_t *gamma);

/** Compute VSWR metrics from |Gamma|.
 *  L2: VSWR = (1+|Gamma|)/(1-|Gamma|), RL=-20*log10(|Gamma|)
 *  Complexity: O(1) */
void vswr_from_gamma_mag(double gamma_mag, vswr_metrics_t *metrics);

/** Compute |Gamma| from VSWR: |Gamma| = (VSWR-1)/(VSWR+1).
 *  Complexity: O(1) */
double gamma_mag_from_vswr(double vswr);

/** Compute mismatch loss: ML = -10*log10(1-|Gamma|^2) [dB].
 *  Complexity: O(1) */
double mismatch_loss_db(double gamma_mag);

/** Compute mismatch efficiency: eta = 1 - |Gamma|^2.
 *  Complexity: O(1) */
double mismatch_efficiency(double gamma_mag);

/* ==================================================================
 * L3: Complex Impedance Algebra
 * ================================================================== */

/** Convert impedance to admittance: Y = 1/Z.
 *  L3: G = R/(R^2+X^2), B = -X/(R^2+X^2). Complexity: O(1) */
void impedance_to_admittance(const impedance_t *z, admittance_t *y);

/** Convert admittance to impedance: Z = 1/Y.
 *  L3: R = G/(G^2+B^2), X = -B/(G^2+B^2). Complexity: O(1) */
void admittance_to_impedance(const admittance_t *y, impedance_t *z);

/** Normalize impedance: z_norm = Z/Z0. Complexity: O(1) */
void normalize_impedance(const impedance_t *z, double z0, impedance_t *zn);

/** Denormalize impedance: Z = z_norm * Z0. Complexity: O(1) */
void denormalize_impedance(const impedance_t *zn, double z0, impedance_t *z);

/** Add two impedances in series: Z = Z1+Z2. Complexity: O(1) */
void series_impedance_add(const impedance_t *z1, const impedance_t *z2,
                           impedance_t *z_result);

/** Combine two impedances in parallel: Z = Z1*Z2/(Z1+Z2). Complexity: O(1) */
void parallel_impedance_combine(const impedance_t *z1, const impedance_t *z2,
                                 impedance_t *z_result);

/** Complex conjugate: Z* = R - jX. Complexity: O(1) */
void impedance_conjugate(const impedance_t *z, impedance_t *z_conj);

/** |Z| = sqrt(R^2+X^2). Complexity: O(1) */
double impedance_magnitude(const impedance_t *z);

/** Phase of Z: phi = atan2(X,R) [rad]. Complexity: O(1) */
double impedance_phase(const impedance_t *z);

/* ==================================================================
 * L3: Series-Parallel Conversion
 * ================================================================== */

/** Convert series Z_s = R_s + jX_s to equivalent parallel network.
 *  L3: Q_s = |X_s|/R_s, R_p = R_s*(1+Q_s^2), X_p = X_s*(1+1/Q_s^2).
 *  Complexity: O(1) */
void series_to_parallel(const impedance_t *z_series, impedance_t *z_parallel);

/** Convert parallel Z_p = R_p || jX_p to equivalent series network.
 *  L3: Q_p = R_p/|X_p|, R_s = R_p/(1+Q_p^2), X_s = X_p/(1+1/Q_p^2).
 *  Complexity: O(1) */
void parallel_to_series(const impedance_t *z_parallel, impedance_t *z_series);

/** Series Q factor: Q = |X|/R. Complexity: O(1) */
double q_factor_series(const impedance_t *z);

/** Parallel Q factor: Q = R/|X|. Complexity: O(1) */
double q_factor_parallel(const impedance_t *z);

/* ==================================================================
 * L3: Transmission Line Impedance Transformation
 * ================================================================== */

/** Input impedance of lossless TL: Z_in = Z0*(Z_L+j*Z0*tan(beta*l))/(Z0+j*Z_L*tan(beta*l)).
 *  L3/L4: Fundamental transmission line equation.
 *  Complexity: O(1) */
void tline_input_impedance(const impedance_t *z_load, double z0,
                            double beta_l, impedance_t *z_in);

/** Input admittance of lossless TL.
 *  L3: Y_in = Y0*(Y_L+j*Y0*tan(beta*l))/(Y0+j*Y_L*tan(beta*l)).
 *  Complexity: O(1) */
void tline_input_admittance(const admittance_t *y_load, double y0,
                             double beta_l, admittance_t *y_in);

/** Electrical length: beta*l = 2*pi*f*l/(c*vf) [rad].
 *  Complexity: O(1) */
double electrical_length(double freq_hz, double physical_length_m,
                          double velocity_factor);

/** Wavelength in medium: lambda = c*vf/f [m].
 *  Complexity: O(1) */
double wavelength_in_medium(double freq_hz, double velocity_factor);

/** Rotate Gamma toward generator: Gamma(d) = Gamma(0)*exp(-j*2*beta*d).
 *  L3: Clockwise rotation on Smith chart.
 *  Complexity: O(1) */
void gamma_rotate_toward_generator(const reflection_coeff_t *gamma_in,
                                    double beta_d,
                                    reflection_coeff_t *gamma_out);

/** Rotate Gamma toward load: Gamma(d) = Gamma(0)*exp(+j*2*beta*d).
 *  L3: Counter-clockwise rotation on Smith chart.
 *  Complexity: O(1) */
void gamma_rotate_toward_load(const reflection_coeff_t *gamma_in,
                               double beta_d,
                               reflection_coeff_t *gamma_out);

/* ==================================================================
 * L3: Smith Chart Coordinate Conversions
 * ================================================================== */

/** Impedance to reflection coefficient (Smith chart mapping).
 *  L3: Gamma = (z-1)/(z+1) where z = r+jx (normalized).
 *  Bilinear transform mapping right-half Z-plane to unit circle.
 *  Complexity: O(1) */
void impedance_to_gamma(const impedance_t *z_norm, reflection_coeff_t *gamma);

/** Reflection coefficient to impedance (inverse Smith chart mapping).
 *  L3: z = (1+Gamma)/(1-Gamma).
 *  Complexity: O(1) */
void gamma_to_impedance(const reflection_coeff_t *gamma, impedance_t *z_norm);

/** Admittance to reflection coefficient.
 *  L3: Gamma = (1-y)/(1+y) where y = g+jb (normalized).
 *  Complexity: O(1) */
void admittance_to_gamma(const admittance_t *y_norm, reflection_coeff_t *gamma);

/** Reflection coefficient to admittance.
 *  L3: y = (1-Gamma)/(1+Gamma).
 *  Complexity: O(1) */
void gamma_to_admittance(const reflection_coeff_t *gamma, admittance_t *y_norm);

/* ==================================================================
 * L4: Conjugate Match Verification
 * ================================================================== */

/** Check conjugate match: Z_source == Z_load*.
 *  L4: Maximum power transfer theorem.
 *  Returns 1 if R_source==R_load and X_source==-X_load within tolerance.
 *  Complexity: O(1) */
int is_conjugate_matched(const impedance_t *z_source, const impedance_t *z_load,
                          double tolerance);

/** Optimal load for max power: Z_L_opt = Z_S*.
 *  L4: Conjugate of source impedance.
 *  Complexity: O(1) */
void optimal_load_for_max_power(const impedance_t *z_source,
                                 impedance_t *z_optimal);

/* ==================================================================
 * L5: Numerical Methods for Stub Matching
 * ================================================================== */

/** Bisection method to find stub distance for single-stub matching.
 *  L5: Solves for distance d where Re{Y(d)} = Y0 (conductance match).
 *  @param y_load_norm  Normalized load admittance (Y_L * Z0)
 *  @param d1_lambda    Output: first solution (distance / wavelength)
 *  @param d2_lambda    Output: second solution (distance / wavelength)
 *  @return             MATCH_OK or error code
 *  Complexity: O(log(1/eps)) */
int bisection_stub_distance(const admittance_t *y_load_norm,
                             double *d1_lambda, double *d2_lambda);

/** Newton-Raphson optimization of stub electrical length.
 *  L5: Iteratively refines stub length for target reactance.
 *  @param x_target      Target reactance [ohm]
 *  @param z0_stub       Stub characteristic impedance [ohm]
 *  @param is_open       Non-zero for open stub, 0 for short
 *  @param theta_init    Initial guess [rad]
 *  @param theta_opt     Output: optimized electrical length [rad]
 *  @param max_iter      Maximum iterations
 *  @param tolerance     Convergence tolerance
 *  @return              MATCH_OK or error code
 *  Complexity: O(max_iter) */
int newton_stub_length(double x_target, double z0_stub, int is_open,
                        double theta_init, double *theta_opt,
                        int max_iter, double tolerance);

#ifdef __cplusplus
}
#endif

#endif /* MATCH_MATH_H */