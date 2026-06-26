/**
 * @file filter_il_theory.h
 * @brief RF Filter Theory and Mathematical Operations — L2-L4 Knowledge Layer
 *
 * Covers:
 *   L2 (Core Concepts): S-parameter concept, two-port networks, impedance matching
 *   L3 (Math Structures): S/ABCD/T parameter conversions, complex algebra
 *   L4 (Fundamental Laws): Reciprocity, passivity, causality, maximum power transfer
 *
 * Course Mapping:
 *   - MIT 6.630: EM Waves — Two-port parameters, S-matrix theory
 *   - Stanford EE359: Wireless — Network parameter conversions
 *   - Berkeley EE117: EM — ABCD to S-parameter mapping
 *   - ETH 227-0455: EM Waves — Reciprocity theorem application
 */

#ifndef FILTER_IL_THEORY_H
#define FILTER_IL_THEORY_H

#include "filter_il_defs.h"

/* ========================================================================
 * L3: S-Parameter to ABCD Parameter Conversion
 * ======================================================================== */

/**
 * Convert 2-port S-parameters to ABCD (cascade) parameters.
 * Ref: Pozar "Microwave Engineering" §4.3
 * Formulas:
 *   A = ((1+S11)*(1-S22) + S12*S21) / (2*S21)
 *   B = Z0 * ((1+S11)*(1+S22) - S12*S21) / (2*S21)
 *   C = (1/Z0) * ((1-S11)*(1-S22) - S12*S21) / (2*S21)
 *   D = ((1-S11)*(1+S22) + S12*S21) / (2*S21)
 * Returns 0 on success, -1 if |S21| too small (singular).
 */
int s_to_abcd(const s_params_2port_t *s, double z0, abcd_params_t *abcd);

/**
 * Convert ABCD parameters back to S-parameters.
 * Ref: Pozar "Microwave Engineering" §4.3
 *   S11 = (A + B/Z0 - C*Z0 - D) / (A + B/Z0 + C*Z0 + D)
 *   S12 = 2*(A*D - B*C) / (A + B/Z0 + C*Z0 + D)
 *   S21 = 2 / (A + B/Z0 + C*Z0 + D)
 *   S22 = (-A + B/Z0 - C*Z0 + D) / (A + B/Z0 + C*Z0 + D)
 */
int abcd_to_s(const abcd_params_t *abcd, double z0, s_params_2port_t *s);

/**
 * Convert 2-port S-parameters to T (transfer scattering) parameters.
 *   T11 = 1/S21
 *   T12 = -S22/S21
 *   T21 = S11/S21
 *   T22 = S12 - S11*S22/S21  = -(det(S))/S21
 */
int s_to_t(const s_params_2port_t *s, t_params_t *t);

/**
 * Convert T-parameters back to S-parameters.
 *   S11 = T21/T11
 *   S12 = T22 - T12*T21/T11 = det(T)/T11
 *   S21 = 1/T11
 *   S22 = -T12/T11
 */
int t_to_s(const t_params_t *t, s_params_2port_t *s);

/* ========================================================================
 * L3: Cascading Two-Port Networks
 * ======================================================================== */

/**
 * Cascade two 2-port networks using T-parameters.
 * T_total = T1 * T2 (matrix multiplication)
 * Used for: cascaded filter stages, fixture+DUT+fixture chains.
 */
int cascade_s_params(const s_params_2port_t *s1,
                     const s_params_2port_t *s2,
                     s_params_2port_t *result);

/**
 * Cascade two 2-port ABCD matrices.
 * ABCD_total = ABCD1 * ABCD2
 */
int cascade_abcd(const abcd_params_t *a1, const abcd_params_t *a2,
                 abcd_params_t *result);

/* ========================================================================
 * L4: Filter Transfer Functions
 * ======================================================================== */

/**
 * Evaluate Butterworth lowpass prototype transfer function magnitude.
 * |H(jw)|^2 = 1 / (1 + w^(2N))
 * where w = f/fc (normalized frequency), N = filter order.
 */
double butterworth_lpf_mag(double f_hz, double fc_hz, int order);

/**
 * Evaluate Butterworth lowpass prototype insertion loss.
 * IL(f) = -10*log10(|H(jw)|^2) = 10*log10(1 + (f/fc)^(2N))
 */
double butterworth_lpf_il_db(double f_hz, double fc_hz, int order);

/**
 * Evaluate Chebyshev Type I lowpass magnitude.
 * |H(jw)|^2 = 1 / (1 + eps^2 * T_N(w)^2)
 * where T_N is the Chebyshev polynomial of order N,
 * eps = sqrt(10^(ripple_db/10) - 1), w = f/fc.
 */
double chebyshev1_lpf_mag(double f_hz, double fc_hz, int order, double ripple_db);

/**
 * Evaluate Chebyshev Type I insertion loss in dB.
 */
double chebyshev1_lpf_il_db(double f_hz, double fc_hz, int order, double ripple_db);

/**
 * Evaluate Chebyshev polynomial of the first kind T_n(x).
 * T_0(x) = 1, T_1(x) = x, T_{n+1}(x) = 2x*T_n(x) - T_{n-1}(x).
 */
double chebyshev_polynomial(int n, double x);

/**
 * Evaluate Bessel-Thomson lowpass group delay variation.
 * Returns normalized group delay relative to DC value.
 * The Bessel filter approximates constant group delay in the passband.
 */
double bessel_lpf_group_delay_norm(double f_hz, double fc_hz, int order);

/**
 * Inverse Chebyshev (Type II) lowpass magnitude.
 * |H(jw)|^2 = 1 / (1 + 1/(eps^2 * T_N(1/w)^2))
 * Has ripple in the stopband and flat passband.
 */
double chebyshev2_lpf_mag(double f_hz, double fc_hz, int order, double stopband_db);

/**
 * Elliptic (Cauer) lowpass magnitude using the rational approximation.
 * Uses Jacobi elliptic functions; simplified with Chebyshev rational form.
 * R_n is the Chebyshev rational function.
 */
double elliptic_lpf_mag(double f_hz, double fc_hz, int order,
                        double ripple_db, double stopband_db);

/* ========================================================================
 * L4: Passivity, Reciprocity, and Losslessness Checks
 * ======================================================================== */

/**
 * Check passivity: the 2-port does not generate energy.
 * Condition: S^H * S has all eigenvalues <= 1.
 * For 2-port: |S11|^2 + |S21|^2 <= 1 and |S22|^2 + |S12|^2 <= 1
 *            and |S11|^2 + |S12|^2 <= 1 and |S21|^2 + |S22|^2 <= 1
 * Returns 1 if passive, 0 if not, -1 on invalid input.
 */
int check_passivity(const s_params_2port_t *s, double tolerance);

/**
 * Check reciprocity: S21 = S12 for passive reciprocal networks.
 * A network is reciprocal if it contains only isotropic materials
 * (no ferrites, plasmas, or active devices).
 * Returns 1 if reciprocal within tolerance.
 */
int check_reciprocity(const s_params_2port_t *s, double tolerance);

/**
 * Check losslessness: no energy dissipated in the network.
 * Condition: S^H * S = I (unitary S-matrix).
 * |S11|^2 + |S21|^2 = 1 and |S22|^2 + |S12|^2 = 1
 * and S11*S12* + S21*S22* = 0
 * Returns 1 if lossless within tolerance.
 */
int check_losslessness(const s_params_2port_t *s, double tolerance);

/**
 * Check causality: phase and magnitude satisfy Kramers-Kronig relations.
 * Simplified Hilbert transform check for minimum-phase filter:
 * phase(f) should be the Hilbert transform of -ln|S21(f)|.
 * This function computes the theoretical minimum phase and compares.
 * Returns RMS phase deviation in degrees.
 */
double check_causality_phase_deviation(const s_params_sweep_t *sweep);

/* ========================================================================
 * L2: Impedance Analysis from S-Parameters
 * ======================================================================== */

/**
 * Compute input impedance of a 2-port terminated with z_load.
 * Z_in = Z0 * (1 + Gamma_in) / (1 - Gamma_in)
 * where Gamma_in = S11 + S12*S21*Gamma_L / (1 - S22*Gamma_L)
 *        Gamma_L = (z_load - Z0) / (z_load + Z0)
 */
complex_t input_impedance(const s_params_2port_t *s, double z_load, double z0);

/**
 * Compute output impedance of a 2-port with source impedance z_source.
 */
complex_t output_impedance(const s_params_2port_t *s, double z_source, double z0);

/**
 * Maximum available gain (MAG) of a 2-port.
 * MAG = |S21|/|S12| * (K - sqrt(K^2 - 1))  for K > 1 (unconditionally stable)
 * where K is the Rollett stability factor.
 * Returns gain in dB.
 */
double max_available_gain_db(const s_params_2port_t *s);

/**
 * Rollett stability factor K.
 * K = (1 - |S11|^2 - |S22|^2 + |Delta|^2) / (2*|S12*S21|)
 * where Delta = S11*S22 - S12*S21.
 * K > 1 means unconditionally stable.
 */
double rollett_stability_k(const s_params_2port_t *s);

/* ========================================================================
 * L4: Friis Noise Figure for Cascaded Systems
 * ======================================================================== */

/**
 * Compute cascaded noise figure using Friis formula.
 * F_total = F1 + (F2-1)/G1 + (F3-1)/(G1*G2) + ...
 * All inputs in linear (not dB).
 * gain_i and noise_factor_i arrays must each have n_stages elements.
 */
double friis_cascaded_noise_factor(int n_stages,
                                   const double *gain_linear,
                                   const double *noise_factor_linear);

/**
 * Convert noise figure in dB to noise factor (linear).
 * F = 10^(NF_dB/10)
 */
double nf_db_to_noise_factor(double nf_db);

/**
 * Convert noise factor to noise figure in dB.
 * NF_dB = 10*log10(F)
 */
double noise_factor_to_nf_db(double f_linear);

/* ========================================================================
 * L3: Phase and Group Delay
 * ======================================================================== */

/**
 * Unwrap phase in radians over a frequency sweep.
 * Adds/subtracts 2*pi multiples to remove discontinuities.
 * Input phase_array assumed to be in [-pi, pi].
 * Output has continuous phase.
 */
int unwrap_phase_rad(int n, const double *phase_in, double *phase_out);

/**
 * Compute group delay from S21 phase over frequency sweep.
 * tau_g(f) = -d(phi(f))/d(omega) = -1/(2*pi) * d(phi)/df
 * Uses central difference for interior points,
 * forward/backward difference at ends.
 */
int compute_group_delay(const s_params_sweep_t *sweep, double *group_delay_s);

/**
 * Phase linearity: RMS deviation from best-fit linear phase.
 * Computes linear regression of phase vs frequency in passband,
 * then returns RMS deviation. Good filters have low phase linearity error.
 */
double phase_linearity_rms(const double *freq_hz, const double *phase_rad,
                           int n, double f_low, double f_high);

#endif /* FILTER_IL_THEORY_H */
