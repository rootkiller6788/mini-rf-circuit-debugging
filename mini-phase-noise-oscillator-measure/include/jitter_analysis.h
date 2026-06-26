/**
 * @file jitter_analysis.h
 * @brief Jitter Analysis from Phase Noise Data
 *
 * Covers L5 (Algorithms/Methods):
 *   - RMS jitter integration from phase noise
 *   - Period jitter derivation
 *   - Cycle-to-cycle jitter computation
 *   - Time Interval Error (TIE) accumulation
 *   - N-period (long-term) jitter scaling
 *   - Peak-to-peak jitter estimation
 *   - Eye diagram closure from jitter
 *
 * Covers L1 (Definitions):
 *   - Period jitter
 *   - Cycle-to-cycle jitter
 *   - TIE / accumulated jitter
 *   - RMS vs peak-to-peak jitter
 *   - Unit interval (UI)
 *
 * References:
 *   - JEDEC JESD65B: Jitter and Noise Definitions
 *   - M. P. Li, "Jitter, Noise, and Signal Integrity at High-Speed"
 *   - ITU-T G.810: Definitions for Synchronization Networks
 *
 * Course Alignment:
 *   - Stanford EE359: Wireless (LO jitter in communication systems)
 *   - Berkeley EE123: Digital Signal Processing (clock jitter in ADCs)
 *   - Illinois ECE 310: DSP (timing jitter effects)
 */

#ifndef JITTER_ANALYSIS_H
#define JITTER_ANALYSIS_H

#include "phase_noise_defs.h"
#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ---- RMS Jitter from Phase Noise Integration ---- */

jitter_result_t jitter_from_phase_noise(const phase_noise_spectrum_t *pn,
                                         double carrier_hz,
                                         double intg_start_hz,
                                         double intg_stop_hz,
                                         jitter_type_t type);

double jitter_rms_phase(const phase_noise_spectrum_t *pn,
                         double start_hz, double stop_hz);

double jitter_rms_time(const phase_noise_spectrum_t *pn,
                        double carrier_hz,
                        double start_hz, double stop_hz);

/* ---- Period Jitter ---- */

double jitter_period_rms_from_pn(const phase_noise_spectrum_t *pn,
                                  double carrier_hz,
                                  double start_hz, double stop_hz);

double jitter_period_rms_from_tie(const double *tie_data, size_t n,
                                   double period);

/* ---- Cycle-to-Cycle Jitter ---- */

double jitter_cycle_to_cycle_rms(const double *period_data, size_t n);

double jitter_c2c_from_pn(const phase_noise_spectrum_t *pn,
                           double carrier_hz,
                           double start_hz, double stop_hz);

/* ---- TIE (Time Interval Error) ---- */

double jitter_tie_rms_from_pn(const phase_noise_spectrum_t *pn,
                               double carrier_hz,
                               double start_hz, double stop_hz);

int jitter_tie_accumulate(const double *period_data, size_t n,
                           double ideal_period,
                           double *tie_out);

/* ---- N-Period (Long-Term) Jitter ---- */

double jitter_n_period_rms(double period_jitter_rms, int n_periods);

double jitter_n_period_from_pn(const phase_noise_spectrum_t *pn,
                                double carrier_hz,
                                double start_hz, double stop_hz,
                                int n_periods);

double jitter_long_term_floor(const phase_noise_spectrum_t *pn,
                               double carrier_hz,
                               double observation_time_s);

/* ---- Peak-to-Peak Estimation ---- */

double jitter_rms_to_peak_peak(double rms_jitter,
                                double ber_level);

double jitter_peak_peak_from_pn(const phase_noise_spectrum_t *pn,
                                 double carrier_hz,
                                 double start_hz, double stop_hz,
                                 double ber_level);

/* ---- Jitter Transfer and Amplification ---- */

double jitter_transfer_pll_peaking(double input_jitter_rms,
                                    double peaking_db,
                                    double loop_bw_hz,
                                    double jitter_freq_hz);

double jitter_amplification_cascade(const double *stage_jitter,
                                     const double *stage_gain,
                                     size_t stages);

/* ---- Unit Interval Conversion ---- */

double jitter_to_ui(double jitter_seconds, double bit_rate_bps);

double ui_to_jitter(double ui, double bit_rate_bps);

/* ---- Eye Diagram Closure ---- */

double jitter_eye_closure_ui(double rms_jitter_ui, double ber_target);

double jitter_eye_height_reduction(double rms_jitter_ui);

double jitter_eye_width_reduction(double rms_jitter_ui,
                                   double unit_interval_s);

/* ---- Bathtub Curve Analysis ---- */

int jitter_bathtub_q_scale(const double *ber_levels, size_t n_bers,
                            const double *sampling_offsets_ui,
                            double *q_scale_out);

double jitter_extrapolate_ber(double rms_jitter_ui,
                               double sampling_offset_ui);

/* ---- Jitter Budget ---- */

typedef struct {
    double random_jitter_rms;
    double deterministic_jitter_pp;
    double duty_cycle_distortion;
    double data_dependent_jitter;
    double periodic_jitter;
    double crosstalk_jitter;
    double total_jitter_at_ber;
} jitter_budget_t;

int jitter_budget_totalize(const jitter_budget_t *budget,
                            double ber_target,
                            double *tj_out,
                            double *rj_out,
                            double *dj_out);

#ifdef __cplusplus
}
#endif

#endif /* JITTER_ANALYSIS_H */
