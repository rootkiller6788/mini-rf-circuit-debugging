/**
 * @file filter_il_calibrate.h
 * @brief VNA Calibration and Error Correction — L5 Knowledge Layer
 *
 * Covers L5 (Algorithms/Methods): SOLT calibration (12-term error model),
 * TRL calibration (8-term error model), one-port calibration,
 * response calibration, error correction application, and
 * calibration standard modeling.
 *
 * Mathematical foundation from:
 *   - Engen & Hoer (1979): "Thru-Reflect-Line: An Improved Technique for
 *     Calibrating the Dual Six-Port Automatic Network Analyzer"
 *     IEEE Trans. MTT, vol. 27, no. 12.
 *   - Rytting (2001): "Network Analyzer Error Models and Calibration Methods"
 *   - Marks (1991): "A Multiline Method of Network Analyzer Calibration"
 *     IEEE Trans. MTT, vol. 39, no. 7.
 *
 * Course Mapping:
 *   - Stanford EE359: Wireless — VNA calibration theory
 *   - Michigan EECS 411: Microwave Circuits — TRL/SOLT
 *   - ETH 227-0455: EM Waves — Calibration techniques
 *   - TU Munich: HF Engineering — Network analyzer calibration
 */

#ifndef FILTER_IL_CALIBRATE_H
#define FILTER_IL_CALIBRATE_H

#include "filter_il_defs.h"
#include "filter_il_theory.h"

/* ========================================================================
 * L5: Calibration Standard Modeling
 * ======================================================================== */

/**
 * Compute the actual reflection coefficient of a calibration standard
 * at a given frequency, based on its polynomial model.
 *
 * For OPEN:
 *   C(f) = C0 + C1*f + C2*f^2 + C3*f^3  (fF)
 *   Z_c = 1/(j*w*C(f))
 *   Gamma_open = (Z_c - Z0) / (Z_c + Z0) * exp(-j*2*w*delay)
 *   with offset loss included as Z_c correction.
 *
 * For SHORT:
 *   L(f) = L0 + L1*f + L2*f^2 + L3*f^3  (pH)
 *   Z_l = j*w*L(f)
 *   Gamma_short = (Z_l - Z0) / (Z_l + Z0) * exp(-j*2*w*delay)
 *
 * For LOAD:
 *   Gamma_load ≈ (R - Z0)/(R + Z0) with frequency-dependent R.
 *
 * Returns: 0 on success, -1 on invalid standard type or frequency.
 */
int compute_cal_standard_gamma(const cal_standard_t *standard,
                               double freq_hz, complex_t *gamma);

/**
 * Model the Thru standard as an ideal transmission line section.
 * S21_thru = S12_thru = exp(-gamma*l) where gamma is the propagation constant.
 * S11_thru = S22_thru = 0 for matched line.
 * Includes loss and electrical length.
 */
int compute_cal_thru_s_params(const cal_standard_t *thru_std,
                              double freq_hz, s_params_2port_t *s_thru);

/* ========================================================================
 * L5: One-Port Calibration (3-Term Error Model)
 * ======================================================================== */

/**
 * Compute 3-term error coefficients for one-port calibration.
 * Error model: Gamma_measured = E_D + E_R * Gamma_actual / (1 - E_S * Gamma_actual)
 *
 * Three unknowns (E_D=directivity, E_S=source match, E_R=tracking)
 * solved from three known standards (OPEN, SHORT, LOAD).
 *
 * For each standard i: Gamma_m_i = E_D + E_R*Gamma_a_i/(1 - E_S*Gamma_a_i)
 * Rearranged: E_D + E_S*Gamma_m_i*Gamma_a_i + E_R*Gamma_a_i = Gamma_m_i
 * This is a linear system in (E_D, E_S, E_R - E_D*E_S) after manipulation.
 *
 * Returns 0 on success, -1 on singular system (bad standards).
 */
int calibrate_one_port(const complex_t *gamma_meas_open,
                       const complex_t *gamma_meas_short,
                       const complex_t *gamma_meas_load,
                       const complex_t *gamma_actual_open,
                       const complex_t *gamma_actual_short,
                       const complex_t *gamma_actual_load,
                       complex_t *ed_directivity,
                       complex_t *es_source_match,
                       complex_t *er_tracking);

/**
 * Apply one-port error correction to a measured reflection coefficient.
 * Gamma_actual = (Gamma_measured - E_D) / (E_S*(Gamma_measured - E_D) + E_R)
 */
complex_t correct_one_port(const complex_t *gamma_measured,
                           const complex_t *ed,
                           const complex_t *es,
                           const complex_t *er);

/* ========================================================================
 * L5: Full 2-Port SOLT Calibration (12-Term Error Model)
 * ======================================================================== */

/**
 * Compute full 12-term error coefficients from SOLT standard measurements.
 *
 * Forward model measurements (port 1 source, port 2 receiver):
 *   S11M = EDF + ERF*(S11A - ELF*det) / (1 - ESF*S11A - ELF*S22A + ESF*ELF*det)
 *   S21M = EXF + ETF*S21A / (1 - ESF*S11A - ELF*S22A + ESF*ELF*det)
 * where det = S11A*S22A - S21A*S12A
 *
 * The 12 terms are:
 *   Forward:  EDF (directivity), ESF (source match), ERF (reflection tracking),
 *             ELF (load match), ETF (transmission tracking), EXF (crosstalk)
 *   Reverse:  EDR, ESR, ERR, ELR, ETR, EXR
 *
 * Returns 0 on success.
 */
int calibrate_solt_full(const s_params_2port_t *meas_open,
                        const s_params_2port_t *meas_short,
                        const s_params_2port_t *meas_load,
                        const s_params_2port_t *meas_thru,
                        const cal_kit_t *cal_kit,
                        double freq_hz,
                        error_box_12term_t *errors);

/**
 * Apply 12-term error correction to raw measured S-parameters.
 * Computes the true DUT S-parameters from raw VNA measurements.
 *
 * Returns 0 on success, -1 on degenerate error terms.
 */
int apply_12term_correction(const s_params_2port_t *raw_meas,
                            const error_box_12term_t *errors,
                            s_params_2port_t *corrected);

/**
 * Apply 12-term correction to an entire frequency sweep.
 * Iterates over all frequency points, applying correction at each.
 * The error terms are assumed to be interpolated over frequency.
 */
int apply_12term_correction_sweep(const s_params_sweep_t *raw_sweep,
                                  const error_box_12term_t *errors_array,
                                  s_params_sweep_t *corrected_sweep);

/* ========================================================================
 * L5: TRL Calibration (8-Term Error Model)
 * ======================================================================== */

/**
 * Perform TRL (Thru-Reflect-Line) calibration.
 *
 * The 8-term error model expresses the raw measured T-parameters as:
 *   T_meas = X * T_actual * Y^-1
 * where X and Y are 2x2 error matrices for port 1 and port 2.
 *
 * Algorithm:
 *   1. From Thru measurement: T_thru = X * Y^-1  =>  X = T_thru * Y
 *   2. From Line measurement: T_line = X * diag(e^-gamma*l, e^+gamma*l) * Y^-1
 *   3. Solve eigenvalue problem: T_line * T_thru^-1 * X = X * diag(lambda1, lambda2)
 *   4. X is the eigenvector matrix; eigenvalues give propagation constant.
 *   5. From Reflect: solves the remaining sign ambiguity.
 *   6. Y = T_thru^-1 * X
 *
 * Returns 0 on success, -1 on degenerate measurements.
 *
 * Ref: Engen & Hoer, IEEE T-MTT 1979.
 */
int calibrate_trl(const trl_measurement_data_t *trl_data,
                  double freq_hz, int freq_idx,
                  error_box_8term_t *errors);

/**
 * Apply 8-term TRL error correction to raw S-parameters.
 * T_actual = X^-1 * T_meas * Y
 *
 * Returns 0 on success.
 */
int apply_8term_correction(const s_params_2port_t *raw_meas,
                           const error_box_8term_t *errors,
                           s_params_2port_t *corrected);

/**
 * Apply 8-term TRL correction to an entire sweep.
 */
int apply_8term_correction_sweep(const s_params_sweep_t *raw_sweep,
                                 const error_box_8term_t *errors_array,
                                 s_params_sweep_t *corrected_sweep);

/* ========================================================================
 * L5: Response Calibration (Normalization)
 * ======================================================================== */

/**
 * Response (normalization) calibration.
 * Simplest calibration: measures Thru, stores S21_thru, then
 * divides all subsequent S21 measurements by S21_thru.
 *
 * S21_corrected(f) = S21_meas(f) / S21_thru(f)
 *
 * Only corrects for frequency response, NOT for mismatch.
 * Accuracy limited to ~0.1-1 dB depending on match quality.
 */
int calibrate_response(const s_params_sweep_t *thru_sweep,
                       s_params_sweep_t *response_cal_data);

/**
 * Apply response calibration to a measured sweep.
 */
int apply_response_calibration(const s_params_sweep_t *raw_sweep,
                               const s_params_sweep_t *response_cal,
                               s_params_sweep_t *corrected_sweep);

/* ========================================================================
 * L5: Calibration Quality Metrics
 * ======================================================================== */

/**
 * Compute calibration residual error from re-measuring a known standard.
 * After calibration, if you measure the LOAD standard, S11 should be near 0.
 * Residual = |S11_measured_of_load| in dB after correction.
 * A good calibration has residual < -40 dB.
 */
double calibration_residual_load(const s_params_2port_t *load_after_cal);

/**
 * Compute calibration residual from the OPEN standard.
 * A good calibration has |S11_open| ≈ 1 (0 dB).
 */
double calibration_residual_open(const s_params_2port_t *open_after_cal);

/**
 * Verify calibration quality by checking that Thru after correction
 * has S21 ≈ 1 (0 dB) and S11 ≈ 0 (-infinity dB).
 * Returns a quality score (0-100, higher is better).
 */
double calibration_quality_score(const s_params_2port_t *thru_after_cal);

/* ========================================================================
 * L5: Interpolation of Error Terms Over Frequency
 * ======================================================================== */

/**
 * Interpolate 12-term error coefficients from calibration frequencies
 * to a target frequency. Uses linear interpolation of real/imag parts.
 * Error terms are typically smooth functions of frequency.
 */
int interpolate_12term_errors(const error_box_12term_t *errors_at_freqs,
                              const double *cal_freqs_hz, int n_cal_freqs,
                              double target_freq_hz,
                              error_box_12term_t *interp_errors);

/**
 * Interpolate 8-term error coefficients to a target frequency.
 */
int interpolate_8term_errors(const error_box_8term_t *errors_at_freqs,
                             const double *cal_freqs_hz, int n_cal_freqs,
                             double target_freq_hz,
                             error_box_8term_t *interp_errors);

#endif /* FILTER_IL_CALIBRATE_H */
