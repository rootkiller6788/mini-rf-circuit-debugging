/**
 * @file oscillator_model.h
 * @brief Oscillator Phase Noise Models (Leeson, Hajimiri-Lee, Modified Leeson)
 *
 * Covers L4 (Fundamental Laws):
 *   - Leeson's Equation (1966): semi-empirical model of feedback oscillator phase noise
 *   - Hajimiri-Lee model (1998): time-variant phase noise theory
 *   - Modified Leeson equation with loaded Q correction
 *   - Impulse Sensitivity Function (ISF) concepts
 *
 * Key Equations:
 *   Leeson: L(f_m) = F*k_B*T/(2*P_s) * [1 + (f_c/f_m)*(f_0/(2*Q_L*f_m))^2]
 *   Hajimiri-Lee: L(f_m) = (Gamma_rms^2 * i_n^2/df) / (8 * q_max^2 * f_m^2)
 *
 * References:
 *   - Leeson, Proc. IEEE, Vol. 54, No. 2, pp. 329-330, 1966
 *   - Hajimiri & Lee, IEEE JSSC, Vol. 33, No. 2, pp. 179-194, 1998
 *   - Craninckx & Steyaert, IEEE JSSC, 1995
 *
 * Course Alignment:
 *   - MIT 6.630: EM Waves (resonator fundamentals)
 *   - Stanford EE247: Optical/RF oscillator design
 *   - Berkeley EE105: Analog Circuits (oscillator noise)
 *   - ETH 227-0455: High-Frequency Engineering (microwave oscillators)
 */

#ifndef OSCILLATOR_MODEL_H
#define OSCILLATOR_MODEL_H

#include "phase_noise_defs.h"
#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

/* Impulse Sensitivity Function (ISF) waveform representation */
typedef struct {
    double *waveform;
    size_t  samples;
    double  gamma_rms;
    double  gamma_dc;
    double  period_seconds;
} isf_waveform_t;

/* Hajimiri-Lee oscillator model parameters */
typedef struct {
    double carrier_hz;
    double q_max_coulombs;
    double tail_current_a;
    double gamma_rms;
    double gamma_dc;
    double noise_factor_f;
    double flicker_noise_coeff;
    double noise_corner_hz;
} hajimiri_lee_params_t;

/* ---- Leeson Model API ---- */

double leeson_phase_noise(const oscillator_params_t *params, double offset_hz);

double leeson_flicker_corner(double flicker_const, double bias_current,
                             double flicker_exp, double gate_cap);

double leeson_resonator_bandwidth(double carrier_hz, double loaded_q);

double leeson_thermal_floor(double noise_figure_db, double output_power_w);

double modified_leeson_pn(const phase_noise_powerlaw_t *coeffs, double offset_hz);

double leeson_fit_powerlaw(const phase_noise_spectrum_t *spectrum,
                            phase_noise_powerlaw_t *coeffs);

double leeson_estimate_q_from_noise(const phase_noise_spectrum_t *spectrum,
                                     double carrier_hz);

/* ---- Hajimiri-Lee Model API ---- */

int isf_waveform_init(isf_waveform_t *isf, const char *topology,
                      size_t samples, double freq_hz);

void isf_waveform_free(isf_waveform_t *isf);

double hajimiri_lee_phase_noise(const hajimiri_lee_params_t *params,
                                 double offset_hz);

double isf_compute_gamma_rms(const isf_waveform_t *isf);

double isf_compute_gamma_dc(const isf_waveform_t *isf);

double isf_cyclostationary_correction(const isf_waveform_t *isf,
                                       double alpha_n);

double hajimiri_lee_f3_corner(double gamma_dc, double gamma_rms,
                               double flicker_corner);

int hajimiri_lee_to_leeson(const hajimiri_lee_params_t *hl_params,
                            oscillator_params_t *leeson_out);

#ifdef __cplusplus
}
#endif

#endif /* OSCILLATOR_MODEL_H */
