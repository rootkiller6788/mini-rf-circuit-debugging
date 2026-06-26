/**
 * match_analysis.h -- Matching Network Analysis, Optimization, and Validation
 *
 * L6 Canonical Problems: frequency response analysis, sensitivity analysis,
 *     Monte Carlo yield, bandwidth optimization, insertion loss verification.
 * L7 Applications: antenna matching, RF PA load-pull, filter termination.
 * L8 Advanced: Bode-Fano limits, stability circles, noise figure circles.
 *
 * Courses: MIT 6.630, Stanford EE359, Berkeley EE117,
 *           Michigan EECS 411, Georgia Tech ECE 6350
 * Reference: Pozar (2012) Ch. 5, 12; Gonzalez (1997) Ch. 2-3;
 *            Bode, Network Analysis and Feedback Amplifier Design (1945);
 *            Fano, "Theoretical Limitations on Broadband Matching" (1950)
 */

#ifndef MATCH_ANALYSIS_H
#define MATCH_ANALYSIS_H

#include "match_defs.h"
#include "match_math.h"
#include "match_lumped.h"
#include "match_stub.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ==================================================================
 * L6: Frequency Response Analysis
 * ================================================================== */

/** Compute complete frequency response of a matching network.
 *  L6: Evaluates Gamma(f), VSWR(f), S11(f) over a frequency sweep.
 *  Automatically allocates freq_array, vswr_array, s11_db_array.
 *  @param spec        Design specification
 *  @param result      Matching result to analyze (input + output)
 *  @param f_start     Start frequency [Hz]
 *  @param f_stop      Stop frequency [Hz]
 *  @param n_points    Number of frequency points
 *  @return            MATCH_OK or error code
 *  Complexity: O(N_points) */
int match_frequency_sweep(const match_spec_t *spec, match_result_t *result,
                           double f_start, double f_stop, int n_points);

/** Find the bandwidth where VSWR stays below a threshold.
 *  L6: Sweeps frequency around f0 and finds the range where
 *  VSWR(f) < vswr_threshold.
 *  @param spec        Design specification
 *  @param result      Matching result with frequency sweep data
 *  @param vswr_thresh VSWR threshold (e.g., 2.0 for VSWR 2:1 BW)
 *  @param f_low       Output: lower band edge [Hz]
 *  @param f_high      Output: upper band edge [Hz]
 *  @param bandwidth   Output: bandwidth = f_high - f_low [Hz]
 *  @return            MATCH_OK or error code
 *  Complexity: O(N_points) */
int match_find_bandwidth(const match_spec_t *spec, match_result_t *result,
                          double vswr_thresh, double *f_low, double *f_high,
                          double *bandwidth);

/** Compute the frequency where VSWR is minimum (best match point).
 *  L6: Useful for verifying the design frequency alignment.
 *  @param result    Matching result with sweep data
 *  @param f_best    Output: frequency of minimum VSWR [Hz]
 *  @param vswr_best Output: minimum VSWR value
 *  @return          MATCH_OK or error code */
int match_find_best_frequency(const match_result_t *result,
                               double *f_best, double *vswr_best);

/* ==================================================================
 * L6: Sensitivity Analysis
 * ================================================================== */

/** Compute sensitivity of VSWR to component variations.
 *  L6: d(VSWR)/dC and d(VSWR)/dL via finite difference.
 *  Sensitivity is critical for understanding manufacturing yield.
 *  @param spec           Design specification
 *  @param result         Nominal design result
 *  @param sens_l_series  Output: d(VSWR)/dL for series L
 *  @param sens_c_shunt   Output: d(VSWR)/dC for shunt C
 *  @return               MATCH_OK or error code
 *  Complexity: O(1) */
int match_sensitivity_analysis(const match_spec_t *spec,
                                const match_result_t *result,
                                double *sens_l_series,
                                double *sens_c_shunt);

/** Compute sensitivity of VSWR to all component parameters.
 *  L6: Full Jacobian: d(VSWR)/dL1, d(VSWR)/dC1, d(VSWR)/dZ0, etc.
 *  @param spec        Design specification
 *  @param result      Nominal design result
 *  @param jacobian    Output: sensitivity vector (caller-allocated, >=6 elements)
 *  @param param_names Output: parameter name strings (>=6 pointers)
 *  @param n_params    Output: number of parameters analyzed
 *  @return            MATCH_OK or error code */
int match_full_sensitivity(const match_spec_t *spec,
                            const match_result_t *result,
                            double *jacobian, const char **param_names,
                            int *n_params);

/** Estimate yield for given component tolerances using worst-case analysis.
 *  L6: Worst-case VSWR = nominal VSWR + sum(|d(VSWR)/dP_i| * tol_i)
 *  @param spec        Design specification
 *  @param result      Nominal design result
 *  @param worst_vswr  Output: worst-case VSWR
 *  @return            MATCH_OK or error code */
int match_worst_case_analysis(const match_spec_t *spec,
                               const match_result_t *result,
                               double *worst_vswr);

/* ==================================================================
 * L8: Monte Carlo Yield Analysis
 * ================================================================== */

/** Monte Carlo yield analysis for matching network.
 *  L8: Randomly varies component values within tolerance ranges
 *  and computes the fraction that meet VSWR specification.
 *  Uses Gaussian distribution for component values.
 *  @param spec          Design specification
 *  @param result        Nominal design result
 *  @param n_trials      Number of Monte Carlo trials
 *  @param yield         Output: yield fraction (0 to 1)
 *  @param mean_vswr     Output: mean VSWR across trials
 *  @param std_vswr      Output: standard deviation of VSWR
 *  @return              MATCH_OK or error code
 *  Complexity: O(N_trials) */
int match_monte_carlo_yield(const match_spec_t *spec,
                             const match_result_t *result,
                             int n_trials, double *yield,
                             double *mean_vswr, double *std_vswr);

/* ==================================================================
 * L8: Bode-Fano Broadband Limit
 * ================================================================== */

/** Compute Bode-Fano theoretical bandwidth limit.
 *  L8: For parallel RC load (C in parallel with R):
 *    integral_0^inf ln(1/|Gamma(omega)|) domega <= pi / (R*C)
 *  For series RL load:
 *    integral_0^inf ln(1/|Gamma(omega)|) domega <= pi*R / L
 *
 *  For the constant-|Gamma| case:
 *    Delta_omega * ln(1/|Gamma|) <= pi*R/L  (series RL)
 *    or Delta_omega * ln(1/|Gamma|) <= pi/(R*C)  (parallel RC)
 *
 *  @param spec        Design specification
 *  @param result      Matching result
 *  @param bf_limit    Output: Bode-Fano limit parameters
 *  @return            MATCH_OK or error code
 *  Complexity: O(1) */
int bode_fano_limit(const match_spec_t *spec, const match_result_t *result,
                     bode_fano_limit_t *bf_limit);

/** Estimate achievable bandwidth given a VSWR target.
 *  L8: Delta_f = f0 / Q * ln(1/|Gamma_target|) for simple RL/RC case.
 *  Uses the Bode-Fano integral bound to estimate maximum achievable
 *  bandwidth for a given load and VSWR target.
 *  @param spec          Design specification
 *  @param vswr_target   Target VSWR
 *  @param achievable_bw Output: achievable bandwidth [Hz]
 *  @return              MATCH_OK or error code */
int achievable_bandwidth_estimate(const match_spec_t *spec,
                                   double vswr_target,
                                   double *achievable_bw);

/* ==================================================================
 * L7: Application-Level Analysis Functions
 * ================================================================== */

/** Analyze antenna matching performance.
 *  L7: Computes efficiency including mismatch loss and antenna
 *  radiation efficiency. Total efficiency = eta_antenna * eta_mismatch.
 *  @param ctx      Antenna matching context
 *  @param result   Matching result applied to antenna
 *  @param total_eff Output: total system efficiency (0 to 1)
 *  @return         MATCH_OK or error code */
int antenna_match_analysis(const antenna_match_context_t *ctx,
                            const match_result_t *result,
                            double *total_eff);

/** Analyze amplifier matching stability.
 *  L7: Compute Rollett stability factor K and mu factor.
 *  K = (1 - |S11|^2 - |S22|^2 + |Delta|^2) / (2*|S12*S21|)
 *  where Delta = S11*S22 - S12*S21.
 *  Unconditionally stable if K > 1 and |Delta| < 1.
 *  @param s11, s12, s21, s22  Two-port S-parameters
 *  @param stab                Output: stability parameters
 *  @return                    MATCH_OK or error code
 *  Complexity: O(1) */
int compute_stability_factors(const sparameter_t *s11,
                               const sparameter_t *s12,
                               const sparameter_t *s21,
                               const sparameter_t *s22,
                               stability_parameters_t *stab);

/** Compute stability circles for conditional stability.
 *  L8: Source stability circle: |Gamma_S - C_S| = R_S
 *  Load stability circle: |Gamma_L - C_L| = R_L
 *  @param s11, s12, s21, s22  Two-port S-parameters
 *  @param source_circle       Output: source stability circle
 *  @param load_circle         Output: load stability circle
 *  @return                    MATCH_OK or error code */
int compute_stability_circles(const sparameter_t *s11,
                               const sparameter_t *s12,
                               const sparameter_t *s21,
                               const sparameter_t *s22,
                               smith_point_t *source_center,
                               double *source_radius,
                               smith_point_t *load_center,
                               double *load_radius);

/** Compute constant noise figure circles on Smith chart.
 *  L8: For an amplifier with noise parameters (F_min, R_n, Gamma_opt),
 *  F(Gamma_S) = F_min + 4*R_n/Z0 * |Gamma_S - Gamma_opt|^2 / ((1-|Gamma_S|^2)*|1+Gamma_opt|^2)
 *  @param f_min_db            Minimum noise figure [dB]
 *  @param rn_normalized       Normalized noise resistance R_n/Z0
 *  @param gamma_opt           Optimal reflection coefficient for min noise
 *  @param noise_circle_db     Desired noise figure circle level [dB]
 *  @param center              Output: circle center on Gamma plane
 *  @param radius              Output: circle radius
 *  @return                    MATCH_OK or error code */
int noise_figure_circle(double f_min_db, double rn_normalized,
                         const reflection_coeff_t *gamma_opt,
                         double noise_circle_db,
                         smith_point_t *center, double *radius);

/** Compute constant gain circles on Smith chart.
 *  L8: For a given transducer gain G_T, the source/load reflection
 *  coefficients lie on circles in the Gamma plane.
 *  @param s_params         S-parameters of the device
 *  @param gain_db          Desired gain [dB]
 *  @param is_source_circle Non-zero for source, 0 for load
 *  @param center           Output: circle center
 *  @param radius           Output: circle radius
 *  @return                 MATCH_OK or error code */
int constant_gain_circle(const sparameter_t *s_params,
                          double gain_db, int is_source_circle,
                          smith_point_t *center, double *radius);

/** Free dynamically allocated memory in match_result_t.
 *  Call when done with a result that has frequency sweep data.
 *  @param result  Result to free */
void match_result_free(match_result_t *result);

#ifdef __cplusplus
}
#endif

#endif /* MATCH_ANALYSIS_H */