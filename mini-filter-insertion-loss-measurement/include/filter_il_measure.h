/**
 * @file filter_il_measure.h
 * @brief RF Filter Insertion Loss Measurement Algorithms — L5 Knowledge Layer
 *
 * Covers L5 (Algorithms/Methods): Bandwidth extraction, ripple detection,
 * stopband attenuation, Q factor, shape factor, trace averaging,
 * noise floor estimation, peak/valley detection, S21 slope analysis.
 *
 * Course Mapping:
 *   - Stanford EE359: Wireless — Filter measurement methodology
 *   - Michigan EECS 411: Microwave Circuits — VNA measurements
 *   - Georgia Tech ECE 6350: EM — S-parameter post-processing
 *   - TU Munich: HF Engineering — Filter characterization
 */

#ifndef FILTER_IL_MEASURE_H
#define FILTER_IL_MEASURE_H

#include "filter_il_defs.h"
#include "filter_il_theory.h"

/* ========================================================================
 * L5: Frequency Sweep Data Extraction
 * ======================================================================== */

/**
 * Extract S21 magnitude in dB at a specific frequency index from a sweep.
 * Returns the |S21| value at the given index.
 * Asserts: index >= 0 and index < sweep->num_points.
 */
double s21_mag_db_at_index(const s_params_sweep_t *sweep, int32_t index);

/**
 * Extract S21 magnitude in dB at the closest frequency in a sweep.
 * Uses linear interpolation between the two nearest points.
 * Returns 0 on success, -1 if frequency is outside sweep range.
 */
int s21_mag_db_at_freq(const s_params_sweep_t *sweep, double freq_hz,
                       double *mag_db_out);

/**
 * Extract S11 magnitude in dB (return loss) at a given frequency.
 */
int s11_mag_db_at_freq(const s_params_sweep_t *sweep, double freq_hz,
                       double *rl_db_out);

/**
 * Find the nearest sweep index for a given frequency.
 * Uses binary search on the frequency array.
 */
int32_t find_freq_index(const s_params_sweep_t *sweep, double freq_hz);

/* ========================================================================
 * L5: Bandwidth Extraction Algorithms
 * ======================================================================== */

/**
 * Find the two frequencies where |S21| crosses a given dB threshold
 * relative to the passband minimum insertion loss.
 * Used to determine 3-dB, 6-dB, 30-dB, 60-dB bandwidths.
 *
 * Algorithm:
 *   1. Find minimum IL in passband (IL_min at f_center region)
 *   2. Search left from center for crossing (IL = IL_min + threshold_dB)
 *   3. Search right from center for crossing
 *   4. Interpolate if between two points
 *
 * Returns 0 on success, -1 if crossing not found, -2 on invalid input.
 */
int find_bandwidth_crossing(const s_params_sweep_t *sweep,
                            double f_center_hz,
                            double threshold_db,
                            double *f_low_hz,
                            double *f_high_hz);

/**
 * Compute all standard bandwidths (3dB, 6dB, 30dB, 60dB) from a sweep.
 * Fills the measurement_result_t bandwidth fields.
 */
int compute_all_bandwidths(const s_params_sweep_t *sweep,
                           double f_center_est_hz,
                           measurement_result_t *result);

/* ========================================================================
 * L5: Passband Ripple Detection
 * ======================================================================== */

/**
 * Measure passband ripple: max |S21| variation within the passband.
 * Passband defined as [f_low_3db, f_high_3db].
 * Ripple = max(|S21|_dB) - min(|S21|_dB) in passband.
 *
 * This is critical for Chebyshev and Elliptic filter verification.
 * Returns ripple in dB, or -1 on error.
 */
double measure_passband_ripple(const s_params_sweep_t *sweep,
                               double f_low_hz, double f_high_hz);

/**
 * Detect the number of ripple cycles in the passband.
 * For an order-N Chebyshev filter, there should be N/2 ripples.
 * This helps verify filter order from measurements.
 */
int count_passband_ripples(const s_params_sweep_t *sweep,
                           double f_low_hz, double f_high_hz);

/* ========================================================================
 * L5: Stopband Attenuation
 * ======================================================================== */

/**
 * Measure minimum stopband attenuation in a specified frequency range.
 * Returns the worst-case (minimum) attenuation in dB.
 * For a properly functioning filter, this should meet or exceed spec.
 */
double measure_stopband_attn(const s_params_sweep_t *sweep,
                             double f_stop_start_hz,
                             double f_stop_end_hz);

/**
 * Find the frequency at which |S21| first reaches a given attenuation
 * above the passband minimum. This is the "attenuation edge."
 * Used to verify the steepness of the filter roll-off.
 */
int find_attenuation_edge(const s_params_sweep_t *sweep,
                          double f_center_hz, double attn_db,
                          double *edge_freq_hz);

/* ========================================================================
 * L5: Center Frequency and Q Factor
 * ======================================================================== */

/**
 * Determine the measured center frequency from S21 data.
 * For bandpass: center = geometric mean of 3-dB points.
 * For lowpass: none (returns -1).
 * For highpass: none (returns -1).
 *
 * Uses the geometric mean: f_center = sqrt(f_low_3db * f_high_3db)
 * which is correct for symmetric bandpass filters.
 * Also computes the arithmetic mean (f_low + f_high)/2 for comparison.
 */
int measure_center_frequency(const s_params_sweep_t *sweep,
                             measurement_result_t *result);

/**
 * Compute loaded quality factor Q_L.
 * Q_L = f_center / BW_3dB.
 * The loaded Q accounts for both filter losses and source/load termination.
 * Unloaded Q is always higher.
 */
double compute_loaded_q(double f_center_hz, double bw_3db_hz);

/**
 * Estimate unloaded Q from loaded Q and insertion loss.
 * Q_u ≈ Q_L / (1 - 10^(IL_dB/20))
 * where IL_dB is the insertion loss at center (negative for passive).
 * Derived from the power lost in the resonator vs delivered to load.
 */
double estimate_unloaded_q(double q_loaded, double il_db);

/* ========================================================================
 * L5: Shape Factor and Selectivity
 * ======================================================================== */

/**
 * Shape factor: ratio of bandwidth at higher attenuation to 3-dB bandwidth.
 * SF_60/3 = BW_60dB / BW_3dB
 * SF_30/3 = BW_30dB / BW_3dB
 * For an ideal filter, approach 1.0. Typical: 2-5 for practical filters.
 * Steeper roll-off gives lower shape factor.
 */
double compute_shape_factor(double bw_atten_db, double bw_3db_hz);

/**
 * Estimate filter order from the slope of |S21| in the transition band.
 * For a Butterworth filter: |S21| drops at 20*N dB/decade.
 * For a Chebyshev filter: drops at 20*N dB/decade asymptotically.
 *
 * Measures the slope between f_3dB and f_stopband to estimate N.
 * Returns estimated filter order (rounded to nearest integer).
 */
int estimate_filter_order_from_slope(const s_params_sweep_t *sweep,
                                     double f_3db_hz, double f_stop_hz);

/* ========================================================================
 * L5: Trace Averaging and Noise Estimation
 * ======================================================================== */

/**
 * Apply moving average smoothing to S21 magnitude data.
 * Window width must be odd and >= 3.
 * Preserves sharp features better than simple averaging.
 */
int moving_average_s21(const s_params_sweep_t *input,
                       int window_width,
                       s_params_sweep_t *output);

/**
 * Estimate measurement noise floor from trace-to-trace variation.
 * Computes RMS difference between raw and averaged traces.
 * This gives the Type A uncertainty for repeatability.
 */
double estimate_noise_floor_db(const s_params_sweep_t *raw,
                               const s_params_sweep_t *averaged);

/**
 * Compute signal-to-noise ratio (SNR) of the S21 measurement.
 * SNR = |S21_peak| / noise_rms (linear ratio).
 * Returns SNR in dB.
 */
double compute_s21_snr_db(const s_params_sweep_t *sweep,
                          double noise_rms_linear);

/* ========================================================================
 * L5: Full Measurement Pipeline
 * ======================================================================== */

/**
 * Run the complete filter insertion loss measurement pipeline.
 * Extracts ALL metrics from a calibrated S-parameter sweep:
 *   - Insertion loss at center
 *   - Return loss
 *   - All bandwidths (3/6/30/60 dB)
 *   - Shape factors
 *   - Passband ripple
 *   - Stopband attenuation
 *   - Quality factor
 *   - Group delay and variation
 *   - VSWR
 *   - Phase linearity
 *
 * This is the top-level measurement function.
 * Returns 0 on success, negative on error.
 */
int measure_filter_full(const s_params_sweep_t *calibrated_sweep,
                        const filter_spec_t *spec,
                        measurement_result_t *result);

/**
 * Compare measured result against specification.
 * Returns a bitmask of failed parameters:
 *   Bit 0: IL too high
 *   Bit 1: Return loss too low (high reflection)
 *   Bit 2: Bandwidth out of spec
 *   Bit 3: Ripple too high
 *   Bit 4: Stopband attenuation too low
 *   Bit 5: Group delay variation too high
 *   Bit 6: VSWR too high
 * 0 means all parameters within spec.
 */
int compare_to_spec(const measurement_result_t *measured,
                    const filter_spec_t *spec);

#endif /* FILTER_IL_MEASURE_H */
