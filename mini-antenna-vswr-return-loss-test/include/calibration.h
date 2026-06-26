/**
 * @file calibration.h
 * @brief VNA calibration algorithms (SOLT, TRL, error models)
 *
 * Knowledge Coverage: L5 Algorithms, L6 Canonical Problems, L7 Applications
 *
 * Reference: Pozar (2012) Ch.4; Agilent App Note 1287-3 "Applying Error
 * Correction to Network Analyzer Measurements"; Rytting (2001) "ARFTG
 * 50 Year Network Analyzer History"
 *
 * VNA calibration removes systematic errors from S-parameter measurements.
 *
 * One-port error model (3-term):
 *   S11_measured = e00 + (e10*e01 * S11_actual) / (1 - e11 * S11_actual)
 *   e00 = directivity error
 *   e10*e01 = reflection tracking error
 *   e11 = source match error
 *
 * Two-port error model (12-term):
 *   Forward: EDF, ESF, ERF, EXF, ETF, ELF
 *   Reverse: EDR, ESR, ERR, EXR, ETR, ELR
 *
 * SOLT calibration solves for these error terms using measurements
 * of Short, Open, Load, and Thru standards with known characteristics.
 *
 * TRL (Thru-Reflect-Line) is an alternative that requires only a Thru,
 * a high-reflection standard (any), and a Line of known length.
 * TRL is preferred for on-wafer measurements above 10 GHz where
 * precision Short/Open/Load standards are difficult to realize.
 *
 * Course Mapping:
 *   MIT 6.630 EM Waves - network analyzer calibration theory
 *   Stanford EE359 Wireless - S-parameter measurement and de-embedding
 *   Berkeley EE117 EM - microwave measurement techniques
 *   Illinois ECE 451 EM - VNA calibration methods
 *   Michigan EECS 411 Microwave - error correction algorithms
 *   Georgia Tech ECE 6350 EM - TRL calibration
 *   TUM High-Frequency Engineering - practical VNA calibration
 *   ETH 227-0455 EM - precision microwave measurements
 *   Tsinghua EM Field - network analyzer principles
 */

#ifndef CALIBRATION_H
#define CALIBRATION_H
#include "antenna_vswr.h"
#include "s_parameters.h"
#ifdef __cplusplus
extern "C" {
#endif
typedef enum { CAL_STANDARD_SHORT, CAL_STANDARD_OPEN, CAL_STANDARD_LOAD, CAL_STANDARD_THRU, CAL_STANDARD_REFLECT, CAL_STANDARD_LINE, CAL_STANDARD_ATTENUATOR } cal_standard_type_t;
typedef struct { cal_standard_type_t type; double delay_ps, loss_db_per_ghz, z0; double c0_femtofarad, c1, c2, c3; double l0_nanohenry, l1, l2, l3; int is_ideal; } cal_standard_t;
typedef struct { complex_t directivity, source_match, reflection_tracking; } cal_1port_error_terms_t;
typedef struct { complex_t edf, esf, erf, exf, etf, elf; complex_t edr, esr, err, exr, etr, elr; } cal_12term_error_t;
typedef struct { char name[64]; cal_standard_t short_std, open_std, load_std, thru_std; double min_frequency_hz, max_frequency_hz, z0_reference; } cal_kit_t;
typedef struct { size_t num_freq_points; double *frequencies_hz; complex_t *s11_short_meas, *s11_open_meas, *s11_load_meas; s_params_2port_t *s_thru_meas; } solt_measurement_data_t;
cal_standard_t cal_standard_ideal(cal_standard_type_t type, double z0);
cal_standard_t cal_standard_practical(cal_standard_type_t type, double z0, double l0, double l1, double l2, double l3, double c0, double c1, double c2, double c3, double delay_ps, double loss);
complex_t cal_standard_true_s11(const cal_standard_t *std, double freq_hz);
int cal_solt_1port(const solt_measurement_data_t *meas, const cal_kit_t *kit, cal_1port_error_terms_t *errors_out);
int cal_solt_12term(const solt_measurement_data_t *meas, const cal_kit_t *kit, cal_12term_error_t *errors_out);
complex_t cal_apply_1port_correction(complex_t s11_raw, const cal_1port_error_terms_t *errors);
s_params_2port_t cal_apply_12term_correction(const s_params_2port_t *s_raw, const cal_12term_error_t *errors);
int cal_trl(const solt_measurement_data_t *meas, double line_length_delta_m, double z0, cal_12term_error_t *errors_out);
double cal_verify_residual(const solt_measurement_data_t *meas, const cal_kit_t *kit, const cal_1port_error_terms_t *errors);
double cal_drift_measure(const cal_1port_error_terms_t *cal1, const cal_1port_error_terms_t *cal2);
int cal_interpolate_errors(const cal_1port_error_terms_t *errors, size_t n, const double *freqs, double target_freq, cal_1port_error_terms_t *interp);
void solt_measurement_data_free(solt_measurement_data_t *data);
#ifdef __cplusplus
}
#endif
#endif