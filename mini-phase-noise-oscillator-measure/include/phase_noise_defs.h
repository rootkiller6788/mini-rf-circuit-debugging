/**
 * @file phase_noise_defs.h
 * @brief Core Definitions for Phase Noise and Oscillator Stability
 *
 * Covers L1 (Definitions) and L3 (Mathematical Structures):
 *   - Phase noise spectral density L(f)
 *   - Single-sideband (SSB) phase noise
 *   - AM/PM noise decomposition
 *   - Frequency stability metrics (Allan variance, Allan deviation)
 *   - Jitter types (period, cycle-to-cycle, TIE, phase jitter)
 *   - Oscillator noise figure
 *   - Power-law noise model coefficients
 *   - Phase noise integration parameters
 *
 * References:
 *   - IEEE Std 1139-2008: Standard Definitions for Frequency Stability
 *   - Leeson, D.B., "A Simple Model of Feedback Oscillator Noise Spectrum"
 *   - Hajimiri & Lee, "A General Theory of Phase Noise in Electrical Oscillators"
 *   - Rubiola, "Phase Noise and Frequency Stability in Oscillators" (2009)
 *
 * Course Alignment:
 *   - Stanford EE359: Wireless Communications (LO phase noise)
 *   - MIT 6.630: Electromagnetic Waves (resonator noise)
 *   - Berkeley EE117: EM & Antennas (oscillator fundamentals)
 *   - ETH 227-0455: High-Frequency Engineering
 */

#ifndef PHASE_NOISE_DEFS_H
#define PHASE_NOISE_DEFS_H

#include <stddef.h>
#include <stdint.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#ifdef __cplusplus
extern "C" {
#endif

/* ---------------------------------------------------------------------------
 * L1: Core Type Definitions
 * -------------------------------------------------------------------------*/

/** Represents a single phase noise measurement point (offset freq, dBc/Hz) */
typedef struct {
    double offset_hz;
    double ssb_dbc_hz;
    double am_noise_dbc_hz;
} phase_noise_point_t;

/** Phase noise spectrum: array of L(f) measurements */
typedef struct {
    phase_noise_point_t *points;
    size_t               count;
    size_t               capacity;
    double               carrier_hz;
    double               carrier_dbm;
} phase_noise_spectrum_t;

/** Power-law noise model coefficients (f^-alpha components) */
typedef struct {
    double h_m2;  /* f^-2: Random walk FM -> 1/f^4 S_phi */
    double h_m1;  /* f^-1: Flicker FM -> 1/f^3 S_phi */
    double h_0;   /* f^0:  White FM -> 1/f^2 S_phi */
    double h_p1;  /* f^1:  Flicker PM -> 1/f S_phi */
    double h_p2;  /* f^2:  White PM -> flat S_phi floor */
} phase_noise_powerlaw_t;

/** Oscillator core parameters for Leeson model */
typedef struct {
    double carrier_hz;
    double loaded_q;
    double corner_freq_hz;
    double output_power_w;
    double noise_figure_db;
    double flicker_const;
} oscillator_params_t;

/** Oscillator short-term stability statistics */
typedef struct {
    double allan_dev_1s;
    double allan_dev_10s;
    double allan_dev_100s;
    double phase_noise_1hz;
    double phase_noise_10hz;
    double phase_noise_1khz;
    double phase_noise_10khz;
    double phase_noise_100khz;
    double phase_noise_1mhz;
    double phase_noise_floor;
    double integrated_rms_rad;
    double integrated_rms_deg;
    double integrated_rms_fs;
} oscillator_stability_t;

/** Jitter characterization types (per JEDEC JESD65B) */
typedef enum {
    JITTER_PERIOD,
    JITTER_CYCLE_TO_CYCLE,
    JITTER_TIE,
    JITTER_PHASE,
    JITTER_N_PERIOD,
    JITTER_LONG_TERM
} jitter_type_t;

/** Jitter measurement result */
typedef struct {
    jitter_type_t type;
    double rms_seconds;
    double peak_to_peak_s;
    double rms_ui;
    double sample_count;
    double confidence_95;
} jitter_result_t;

/** Allan variance computation parameters */
typedef struct {
    double *frequency_data;
    size_t  data_count;
    double  sample_interval;
    double *tau_values;
    size_t  tau_count;
    double *allan_var;
    double *allan_dev;
    double *allan_var_err;
} allan_variance_t;

/** PLL phase noise contribution sources */
typedef enum {
    PLL_NOISE_REFERENCE,
    PLL_NOISE_PFD_CP,
    PLL_NOISE_VCO,
    PLL_NOISE_DIVIDER,
    PLL_NOISE_LOOP_FILTER,
    PLL_NOISE_TOTAL
} pll_noise_source_t;

/** Cross-correlation measurement configuration */
typedef struct {
    unsigned int correlations;
    double       integration_s;
    double       noise_floor_improvement_db;
    double       freq_start_hz;
    double       freq_stop_hz;
    size_t       freq_points;
} cross_corr_config_t;

/* ---------------------------------------------------------------------------
 * L1: Core Constants
 * -------------------------------------------------------------------------*/

#define PHASE_NOISE_k_B                   1.380649e-23
#define PHASE_NOISE_T0                    290.0
#define PHASE_NOISE_THERMAL_NOISE_DBM_PER_HZ (-174.0)
#define PHASE_NOISE_DEFAULT_INTG_BW_START_HZ  1.0
#define PHASE_NOISE_DEFAULT_INTG_BW_STOP_HZ   100e6

#define PHASE_NOISE_FLOOR_LC_OSC_DBC_HZ    (-160.0)
#define PHASE_NOISE_FLOOR_SAW_OSC_DBC_HZ   (-165.0)
#define PHASE_NOISE_FLOOR_CRYSTAL_DBC_HZ   (-175.0)
#define PHASE_NOISE_FLOOR_OCXO_DBC_HZ      (-180.0)
#define PHASE_NOISE_FLOOR_ATOMIC_DBC_HZ    (-190.0)

#define PHASE_NOISE_SLOPE_RW_FM        (-30.0)
#define PHASE_NOISE_SLOPE_FLICKER_FM   (-20.0)
#define PHASE_NOISE_SLOPE_WHITE_FM     (-10.0)
#define PHASE_NOISE_SLOPE_FLICKER_PM     (0.0)
#define PHASE_NOISE_SLOPE_WHITE_PM       (0.0)

#define PHASE_NOISE_RAD_TO_DEG          (180.0 / 3.14159265358979323846)
#define PHASE_NOISE_DEG_TO_RAD          (3.14159265358979323846 / 180.0)

/* ---------------------------------------------------------------------------
 * L2/L4: API Declarations
 * -------------------------------------------------------------------------*/

int phase_noise_spectrum_init(phase_noise_spectrum_t *spectrum,
                              double carrier_hz, double carrier_dbm,
                              size_t max_points);

void phase_noise_spectrum_free(phase_noise_spectrum_t *spectrum);

int phase_noise_spectrum_add_point(phase_noise_spectrum_t *spectrum,
                                   double offset_hz, double ssb_dbc_hz);

double phase_noise_dbc_to_sphi(double ssb_dbc_hz);

double phase_noise_sphi_to_dbc(double sphi);

double phase_noise_am_pm_conversion(double am_noise_dbm,
                                    double am_pm_coeff_deg_per_db);

double phase_noise_integration_bandwidth(const phase_noise_spectrum_t *spectrum,
                                          double integration_start_hz,
                                          double integration_stop_hz);

double phase_noise_integrate_rms_phase(const phase_noise_spectrum_t *spectrum,
                                        double freq_start_hz,
                                        double freq_stop_hz);

double phase_noise_phase_to_time_jitter(double rms_phase_rad,
                                         double carrier_hz);

double phase_noise_amplifier_noise_floor(double gain_db,
                                          double noise_figure_db,
                                          double bandwidth_hz);

double phase_noise_friis_cascade(const double *noise_figures_db,
                                  const double *gains_db,
                                  size_t stages);

int phase_noise_validate_measurement(const phase_noise_point_t *point,
                                      const char *osc_type,
                                      double carrier_hz);

double phase_noise_freq_scaling(double ref_noise_dbc_hz,
                                 double ref_carrier_hz,
                                 double new_carrier_hz);

double phase_noise_multiplier_effect(double input_noise_dbc_hz,
                                      double multiplication_factor);

#ifdef __cplusplus
}
#endif

#endif /* PHASE_NOISE_DEFS_H */
