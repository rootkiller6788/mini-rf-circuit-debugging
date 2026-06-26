/**
 * @file phase_noise_measure.h
 * @brief Phase Noise Measurement Techniques
 *
 * Covers L5 (Algorithms/Methods):
 *   - Direct Spectrum Analyzer method
 *   - PLL/Frequency discriminator method
 *   - Delay line discriminator (frequency-to-voltage)
 *   - Cross-correlation (two-channel) method
 *   - Residual phase noise measurement
 *   - Additive vs multiplicative noise separation
 *
 * Covers L6 (Canonical Problems):
 *   - Free-running oscillator measurement
 *   - Locked/synchronized oscillator measurement
 *   - AM noise rejection in phase noise measurements
 *   - Pulsed carrier phase noise measurement
 *
 * References:
 *   - HP/Agilent/Keysight AN 270-1: Phase Noise Measurement
 *   - Rohde & Schwarz: Phase Noise Measurement with Spectrum Analyzers
 *   - Rubiola & Giordano, "Correlation-Based Phase Noise Measurements", RSI 2000
 *
 * Course Alignment:
 *   - Stanford EE359: Wireless (LO phase noise characterization)
 *   - Michigan EECS 411: Microwave Circuits (oscillator measurement)
 *   - Georgia Tech ECE 6350: EM (measurement techniques)
 */

#ifndef PHASE_NOISE_MEASURE_H
#define PHASE_NOISE_MEASURE_H

#include "phase_noise_defs.h"
#include "oscillator_model.h"
#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

/* Measurement method identifiers */
typedef enum {
    MEASURE_DIRECT_SPECTRUM,
    MEASURE_PLL_METHOD,
    MEASURE_DELAY_LINE_DISCRIM,
    MEASURE_CROSS_CORRELATION,
    MEASURE_RESIDUAL_PHASE,
    MEASURE_TWO_OSCILLATOR
} measure_method_t;

/* Measurement system parameters */
typedef struct {
    measure_method_t method;
    double system_noise_floor_dbc_hz;
    double measurement_bw_hz;
    double lo_freq_hz;
    double lo_power_dbm;
    double if_gain_db;
} measure_system_t;

/* PLL method specific parameters */
typedef struct {
    double pll_loop_bw_hz;
    double phase_margin_deg;
    double ref_freq_hz;
    double tuning_sensitivity_hz_per_v;
    double vco_gain_kvco;
} measure_pll_params_t;

/* Delay line discriminator parameters */
typedef struct {
    double delay_seconds;
    double delay_loss_db;
    double phase_shifter_range_deg;
    double mixer_conversion_loss_db;
} measure_delay_line_params_t;

/* Cross-correlation measurement result */
typedef struct {
    phase_noise_spectrum_t *spectra[2];
    phase_noise_spectrum_t *cross_spectrum;
    double noise_floor_improvement_db;
    unsigned int correlations_completed;
    double elapsed_time_s;
} measure_crosscorr_result_t;

/* ---- Direct Spectrum Analyzer Method ---- */

int measure_init_system(measure_system_t *sys, measure_method_t method,
                        double noise_floor, double bw_hz);

double measure_direct_spectrum_correct(const phase_noise_spectrum_t *raw,
                                        const measure_system_t *sys);

int measure_detect_am_noise(const phase_noise_spectrum_t *spectrum,
                            double *am_pm_ratio_db);

/* ---- PLL Method ---- */

int measure_pll_configure(measure_pll_params_t *pll,
                          double loop_bw_hz, double phase_margin_deg,
                          double ref_hz, double kvco);

double measure_pll_peaking_correction(double offset_hz,
                                       const measure_pll_params_t *pll);

double measure_pll_noise_floor_in_loop(double offset_hz,
                                        const measure_pll_params_t *pll,
                                        const measure_system_t *sys);

/* ---- Delay Line Discriminator Method ---- */

int measure_delay_line_configure(measure_delay_line_params_t *dl,
                                  double delay_s, double loss_db,
                                  double mixer_loss_db);

double measure_delay_line_sensitivity(double offset_hz,
                                       const measure_delay_line_params_t *dl);

double measure_delay_line_correct(const phase_noise_spectrum_t *raw,
                                   const measure_delay_line_params_t *dl);

/* ---- Cross-Correlation Method ---- */

int measure_crosscorr_configure(cross_corr_config_t *cfg,
                                 unsigned int correlations,
                                 double integration_s,
                                 double start_hz, double stop_hz,
                                 size_t points);

double measure_crosscorr_noise_reduction(unsigned int correlations);

int measure_crosscorr_validate_symmetry(const phase_noise_spectrum_t *chan_a,
                                         const phase_noise_spectrum_t *chan_b,
                                         double tolerance_db);

int measure_crosscorr_combine(measure_crosscorr_result_t *result);

/* ---- Residual Phase Noise ---- */

double measure_residual_phase_noise(const phase_noise_spectrum_t *dut,
                                     const phase_noise_spectrum_t *reference);

int measure_separate_am_pm(const phase_noise_spectrum_t *total,
                            phase_noise_spectrum_t *am_only,
                            phase_noise_spectrum_t *pm_only);

/* ---- Additive vs Multiplicative Noise ---- */

double measure_additive_noise_floor(const measure_system_t *sys,
                                     double input_power_dbm);

int measure_multiplicative_noise_partition(const phase_noise_spectrum_t *total,
                                            const measure_system_t *sys,
                                            double *mult_noise_frac);

/* ---- Pulsed Carrier Measurement ---- */

double measure_pulsed_duty_cycle_correction(double duty_cycle,
                                             double offset_hz,
                                             double pulse_width_s);

double measure_pulsed_prf_aliasing_check(double prf_hz,
                                          double offset_hz);

#ifdef __cplusplus
}
#endif

#endif /* PHASE_NOISE_MEASURE_H */
