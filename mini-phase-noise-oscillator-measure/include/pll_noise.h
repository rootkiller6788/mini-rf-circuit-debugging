/**
 * @file pll_noise.h
 * @brief PLL Phase Noise Analysis and Budgeting
 *
 * Covers L5 (Algorithms/Methods):
 *   - PLL noise transfer function analysis
 *   - Individual source contribution computation
 *   - Total output phase noise synthesis
 *   - Loop bandwidth optimization for noise
 *   - Phase margin vs noise peaking trade-off
 *
 * Covers L6 (Canonical Problems):
 *   - Integer-N PLL phase noise budgeting
 *   - Fractional-N PLL quantization noise
 *   - Reference spur analysis
 *   - In-band vs out-of-band noise optimization
 *
 * References:
 *   - Gardner, F.M., "Phaselock Techniques", 3rd Ed., 2005
 *   - Manassewitsch, "Frequency Synthesizers: Theory and Design", 3rd Ed.
 *   - De Muer & Steyaert, "CMOS Fractional-N Synthesizers", 2003
 *   - Banerjee, D., "PLL Performance, Simulation, and Design", 4th Ed.
 *
 * Course Alignment:
 *   - MIT 6.450: Digital Communications (frequency synthesis)
 *   - Stanford EE359: Wireless (LO synthesis for transceivers)
 *   - Berkeley EE105: Analog Circuits (PLL design)
 *   - TU Munich High-Frequency Engineering (microwave PLLs)
 */

#ifndef PLL_NOISE_H
#define PLL_NOISE_H

#include "phase_noise_defs.h"
#include "oscillator_model.h"
#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

/* PLL topology configuration */
typedef struct {
    double ref_freq_hz;
    double comparison_freq_hz;
    int    feedback_divider_n;
    int    reference_divider_r;
    double charge_pump_current_a;
    double kvco_hz_per_v;
    double loop_bw_hz;
    double phase_margin_deg;
    double loop_filter_order;
} pll_config_t;

/* PLL noise source characterization */
typedef struct {
    phase_noise_spectrum_t *ref_noise;
    double pfd_noise_floor_dbc_hz;
    double cp_current_noise_pa_per_sqrt_hz;
    oscillator_params_t     vco_params;
    phase_noise_spectrum_t *vco_free_running_pn;
    double divider_noise_floor_dbc_hz;
    double loop_filter_r_noise_v_per_sqrt_hz;
} pll_noise_sources_t;

/* PLL noise transfer functions */
typedef struct {
    double *freq_hz;
    double *h_ref_mag;       /* Reference to output transfer */
    double *h_pfd_cp_mag;    /* PFD/CP to output transfer */
    double *h_vco_mag;       /* VCO to output transfer */
    double *h_div_mag;       /* Divider to output transfer */
    double *h_total;         /* Combined noise magnitude */
    size_t  points;
} pll_transfer_functions_t;

/* ---- PLL Configuration ---- */

int pll_config_init(pll_config_t *cfg,
                     double ref_freq_hz,
                     double comp_freq_hz,
                     int n_divider,
                     double kvco,
                     double loop_bw_hz,
                     double phase_margin_deg);

double pll_natural_frequency(const pll_config_t *cfg);

double pll_damping_factor(const pll_config_t *cfg);

double pll_loop_filter_bandwidth(double natural_freq_hz,
                                  double damping_factor);

/* ---- Noise Transfer Functions ---- */

double pll_h_ref_transfer(double offset_hz, const pll_config_t *cfg);

double pll_h_vco_transfer(double offset_hz, const pll_config_t *cfg);

double pll_h_pfd_cp_transfer(double offset_hz, const pll_config_t *cfg);

double pll_h_divider_transfer(double offset_hz, const pll_config_t *cfg);

int pll_compute_all_transfers(const pll_config_t *cfg,
                               const double *freq_points,
                               size_t n_points,
                               pll_transfer_functions_t *tf);

/* ---- PLL Phase Noise Synthesis ---- */

double pll_output_noise_at_offset(double offset_hz,
                                   const pll_config_t *cfg,
                                   const pll_noise_sources_t *src,
                                   pll_noise_source_t source);

int pll_synthesize_output_noise(const pll_config_t *cfg,
                                 const pll_noise_sources_t *src,
                                 const double *offset_freqs,
                                 size_t n_points,
                                 phase_noise_spectrum_t *output_noise);

int pll_noise_budget_report(const pll_config_t *cfg,
                             const pll_noise_sources_t *src,
                             const double *offset_freqs,
                             size_t n_points,
                             double *ref_contrib,
                             double *pfd_cp_contrib,
                             double *vco_contrib,
                             double *div_contrib,
                             double *total_noise);

/* ---- Loop Bandwidth Optimization ---- */

double pll_opt_loop_bw_for_min_jitter(const pll_noise_sources_t *src,
                                       const pll_config_t *cfg_template,
                                       double bw_min_hz,
                                       double bw_max_hz,
                                       double intg_start_hz,
                                       double intg_stop_hz);

double pll_opt_phase_margin_for_min_peaking(double loop_bw_hz,
                                             double phase_margin_min_deg,
                                             double phase_margin_max_deg,
                                             const pll_config_t *cfg);

/* ---- Spur Analysis ---- */

double pll_reference_spur_level(const pll_config_t *cfg,
                                 double cp_leakage_a,
                                 double cp_mismatch_percent);

double pll_fractional_spur_level(const pll_config_t *cfg,
                                  double dsm_order,
                                  double dsm_freq_hz);

double pll_spur_to_phase_noise(double spur_level_dbc,
                                double spur_offset_hz,
                                double measurement_bw_hz);

/* ---- Fractional-N Quantization Noise ---- */

double pll_fracn_quantization_noise(double offset_hz,
                                     double ref_freq_hz,
                                     int dsm_order,
                                     double dsm_freq_hz);

double pll_fracn_noise_shaping(double offset_hz,
                                double loop_bw_hz,
                                int dsm_order);

/* ---- Settling and Transient Noise ---- */

double pll_settling_time_noise_penalty(double loop_bw_hz,
                                        double target_settling_s);

double pll_lock_detect_threshold(const phase_noise_spectrum_t *output,
                                  double loop_bw_hz);

#ifdef __cplusplus
}
#endif

#endif /* PLL_NOISE_H */
