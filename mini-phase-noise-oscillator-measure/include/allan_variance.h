/**
 * @file allan_variance.h
 * @brief Allan Variance and Frequency Stability Analysis
 *
 * Covers L5 (Algorithms/Methods):
 *   - Allan variance (overlapping and non-overlapping)
 *   - Modified Allan variance
 *   - Hadamard variance
 *   - Total variance estimation
 *   - Noise type identification from Allan deviation slope
 *   - Confidence interval computation
 *
 * Covers L1/L2:
 *   - Fractional frequency deviation
 *   - Averaging time tau
 *   - Five noise types: White PM, Flicker PM, White FM, Flicker FM, Random Walk FM
 *
 * References:
 *   - IEEE Std 1139-2008: Frequency Stability Definitions
 *   - Allan, D.W., "Statistics of Atomic Frequency Standards", Proc. IEEE, 1966
 *   - Riley, W.J., "Handbook of Frequency Stability Analysis", NIST SP 1065
 *
 * Course Alignment:
 *   - MIT 6.003: Signal Processing (time-series analysis)
 *   - Stanford EE359: Wireless (LO stability requirements)
 *   - TUM High-Frequency Engineering (oscillator characterization)
 */

#ifndef ALLAN_VARIANCE_H
#define ALLAN_VARIANCE_H

#include "phase_noise_defs.h"
#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

/* Noise type identification from Allan deviation slope */
typedef enum {
    ALLAN_NOISE_WHITE_PM      = 0,
    ALLAN_NOISE_FLICKER_PM    = 1,
    ALLAN_NOISE_WHITE_FM      = 2,
    ALLAN_NOISE_FLICKER_FM    = 3,
    ALLAN_NOISE_RANDOM_WALK_FM = 4,
    ALLAN_NOISE_UNKNOWN        = -1
} allan_noise_type_t;

/* ---- Initialization and Memory ---- */

int allan_variance_init(allan_variance_t *av,
                         const double *freq_data, size_t data_count,
                         double sample_interval,
                         const double *tau_vals, size_t tau_count);

void allan_variance_free(allan_variance_t *av);

/* ---- Allan Variance Computation ---- */

int allan_compute_overlapping(allan_variance_t *av);

int allan_compute_nonoverlapping(allan_variance_t *av);

double allan_variance_single_tau(const double *freq_data, size_t n,
                                  double tau0, double tau);

/* ---- Modified Allan Variance ---- */

int allan_compute_modified(allan_variance_t *av);

double mod_allan_variance_single_tau(const double *freq_data, size_t n,
                                      double tau0, double tau);

/* ---- Hadamard Variance (rejects linear frequency drift) ---- */

int allan_compute_hadamard(allan_variance_t *av);

/* ---- Total Variance (better confidence at large tau) ---- */

int allan_compute_total_variance(allan_variance_t *av);

/* ---- Analysis and Interpretation ---- */

allan_noise_type_t allan_identify_noise_type(const allan_variance_t *av,
                                              double tau);

int allan_noise_type_report(const allan_variance_t *av,
                             allan_noise_type_t *types,
                             size_t tau_count);

double allan_confidence_interval(const allan_variance_t *av,
                                  size_t tau_index,
                                  double confidence_level);

double allan_deviation_to_phase_noise(double allan_dev,
                                       double tau,
                                       double carrier_hz,
                                       allan_noise_type_t noise_type);

double phase_noise_to_allan_deviation(double ssb_dbc_hz,
                                       double offset_hz,
                                       double carrier_hz);

/* ---- Fractional Frequency Helpers ---- */

int allan_compute_fractional_freq(const double *phase_data,
                                   size_t n,
                                   double tau0,
                                   double nominal_freq,
                                   double *y_out);

double allan_mean_fractional_freq(const double *y, size_t n);

double allan_drift_rate_linear(const double *y, size_t n, double tau0);

/* ---- Conversion to Phase Noise Power Law ---- */

int allan_to_powerlaw(const allan_variance_t *av,
                       double carrier_hz,
                       phase_noise_powerlaw_t *coeffs);

int powerlaw_to_allan(const phase_noise_powerlaw_t *coeffs,
                       double carrier_hz,
                       double *tau_values,
                       size_t tau_count,
                       double *allan_dev_out);

#ifdef __cplusplus
}
#endif

#endif /* ALLAN_VARIANCE_H */
