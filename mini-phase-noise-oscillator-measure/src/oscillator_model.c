/**
 * @file oscillator_model.c
 * @brief Oscillator Phase Noise Model Implementations
 *
 * Implements L4 (Fundamental Laws):
 *   - Leeson's Equation (1966)
 *   - Hajimiri-Lee Time-Variant Model (1998)
 *   - Modified Leeson with power-law coefficients
 *   - ISF computation and cyclostationary correction
 *   - Model cross-conversion
 *
 * Key Mathematics:
 *
 * Leeson Equation:
 *   L(f_m) = 10*log10[ F*k_B*T/(2*P_s) *
 *             (1 + (f_0/(2*Q_L*f_m))^2 * (1 + f_c/f_m)) ]
 *
 * Three regimes:
 *   f_m << f_c:       -30 dB/dec (1/f^3 PM noise)
 *   f_c << f_m << f_0/(2Q_L): -20 dB/dec (1/f^2 PM noise)
 *   f_m >> f_0/(2Q_L): flat (thermal floor)
 *
 * Hajimiri-Lee:
 *   L(f_m) = 10*log10( Gamma_rms^2 * i_n^2/df / (8 * q_max^2 * (2*pi*f_m)^2) )
 *   1/f^3 corner: f_{1/f^3} = f_{1/f} * (c_0 / Gamma_rms)^2
 */

#include "oscillator_model.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

/* ======================================================================
 * L4: Leeson Equation — Complete Implementation
 *
 * L(f_m) = 10*log10( F*k_B*T/(2*P_s) *
 *           [1 + (f_0/(2*Q_L*f_m))^2 * (1 + f_c/f_m)] )
 *
 * Three terms:
 *   Term 1: White phase noise floor (dominant far from carrier)
 *   Term 2: (f_0/(2*Q_L*f_m))^2 → -20 dB/dec region
 *   Term 3: (1 + f_c/f_m) → -10 dB/dec extra from flicker noise
 * ====================================================================== */

double leeson_phase_noise(const oscillator_params_t *params, double offset_hz)
{
    if (!params || params->carrier_hz <= 0.0 || offset_hz <= 0.0)
        return 0.0;
    if (params->loaded_q <= 0.0) return 0.0;

    /* Thermal noise floor: F * k_B * T / (2 * P_s) */
    double noise_factor = pow(10.0, params->noise_figure_db / 10.0);
    double thermal_floor_lin = noise_factor * PHASE_NOISE_k_B *
                               PHASE_NOISE_T0 /
                               (2.0 * params->output_power_w);

    /* Resonator half-bandwidth term */
    double res_bw = params->carrier_hz / (2.0 * params->loaded_q);
    double res_term = res_bw / offset_hz;
    double res_sq = res_term * res_term;

    /* Flicker noise enhancement: (1 + f_c/f_m) */
    double flicker_factor = 1.0;
    if (params->corner_freq_hz > 0.0 && offset_hz > 0.0) {
        flicker_factor = 1.0 + params->corner_freq_hz / offset_hz;
    }

    /* Total linear phase noise spectral density */
    double s_phi_lin = thermal_floor_lin *
                       (1.0 + res_sq * flicker_factor);

    /* Convert to L(f_m) = 10*log10(S_phi/2) */
    if (s_phi_lin <= 0.0) return -INFINITY;
    return 10.0 * log10(s_phi_lin / 2.0);
}

/* ======================================================================
 * L4: Leeson Flicker Corner Frequency Estimation
 *
 * f_c = K_f * I_bias^AF / (C_ox * W * L)
 *
 * This is the transition from -30 dB/dec to -20 dB/dec.
 * Below f_c: phase noise is dominated by upconverted flicker noise
 * Above f_c: phase noise follows thermal noise scaling
 * ====================================================================== */

double leeson_flicker_corner(double flicker_const, double bias_current,
                             double flicker_exp, double gate_cap)
{
    if (flicker_const <= 0.0 || bias_current <= 0.0 || gate_cap <= 0.0)
        return 0.0;
    return flicker_const * pow(bias_current, flicker_exp) / gate_cap;
}

/* ======================================================================
 * L4: Leeson Resonator Bandwidth
 *
 * BW_res = f_0 / (2 * Q_L)
 *
 * This is the half-power bandwidth of the loaded resonator.
 * It determines the transition from -20 dB/dec to flat noise.
 * ====================================================================== */

double leeson_resonator_bandwidth(double carrier_hz, double loaded_q)
{
    if (loaded_q <= 0.0 || carrier_hz <= 0.0) return 0.0;
    return carrier_hz / (2.0 * loaded_q);
}

/* ======================================================================
 * L4: Leeson Thermal Noise Floor
 *
 * L_floor = 10*log10( F * k_B * T / (2 * P_s) )  [dBc/Hz]
 *
 * This is the ultimate limit for an ideal oscillator.
 * Increasing P_s or decreasing F improves the floor.
 * ====================================================================== */

double leeson_thermal_floor(double noise_figure_db, double output_power_w)
{
    if (output_power_w <= 0.0) return -INFINITY;
    double noise_factor = pow(10.0, noise_figure_db / 10.0);
    double floor_lin = noise_factor * PHASE_NOISE_k_B *
                       PHASE_NOISE_T0 / (2.0 * output_power_w);
    return 10.0 * log10(floor_lin / 2.0);
}

/* ======================================================================
 * L4: Modified Leeson — Power-Law Model
 *
 * L(f_m) = 10*log10( h_{-2}/f^2 + h_{-1}/f + h_0 + h_1*f + h_2*f^2 )
 *
 * But actually the standard power-law for S_phi is:
 * S_phi(f) = h_{-2}/f^4 + h_{-1}/f^3 + h_0/f^2 + h_1/f + h_2
 *
 * And L(f) = 10*log10(S_phi(f) / 2)
 * ====================================================================== */

double modified_leeson_pn(const phase_noise_powerlaw_t *coeffs, double offset_hz)
{
    if (!coeffs || offset_hz <= 0.0) return 0.0;

    /* S_phi(f) using power-law model in S_phi space */
    double f2 = offset_hz * offset_hz;
    double f3 = f2 * offset_hz;
    double f4 = f3 * offset_hz;

    double s_phi = coeffs->h_m2 / f4      /* Random Walk FM: f^-4 */
                 + coeffs->h_m1 / f3      /* Flicker FM: f^-3 */
                 + coeffs->h_0  / f2      /* White FM: f^-2 */
                 + coeffs->h_p1 / offset_hz /* Flicker PM: f^-1 */
                 + coeffs->h_p2;           /* White PM: constant */

    if (s_phi <= 0.0) return -INFINITY;
    return 10.0 * log10(s_phi / 2.0);
}

/* ======================================================================
 * L5: Power-Law Coefficient Fitting from Measured Data
 *
 * Uses weighted least squares in log-log space:
 *   log10(S_phi(f)) = alpha * log10(f) + log10(constant)
 *
 * For n measurement points, solves for 5 coefficients (h_{-2}..h_2).
 * Uses singular value decomposition approach via normal equations.
 * ====================================================================== */

double leeson_fit_powerlaw(const phase_noise_spectrum_t *spectrum,
                            phase_noise_powerlaw_t *coeffs)
{
    if (!spectrum || !coeffs || spectrum->count < 10) return -1.0;

    /* Build normal equations for weighted least squares.
     * Model: S_phi(f) = Σ h_i * f^i  for i in {-2,-1,0,1,2}
     * This is linear in the coefficients h_i.
     *
     * We solve A^T * W * A * h = A^T * W * b
     * where A_{j,k} = f_j^{i_k}, b_j = S_phi(f_j)
     *
     * For numerical stability, we use SVD on weighted data.
     * Simplified: use 5-segment power-law fit.
     */

    size_t n = spectrum->count;

    /* Segment the data into 5 frequency regions and fit slope in each */
    double slopes[5] = {0, 0, 0, 0, 0};
    double intercepts[5] = {0, 0, 0, 0, 0};
    size_t seg_counts[5] = {0, 0, 0, 0, 0};

    double log_f_min = log10(spectrum->points[0].offset_hz);
    double log_f_max = log10(spectrum->points[n - 1].offset_hz);
    double log_f_range = log_f_max - log_f_min;
    if (log_f_range <= 0.0) return -1.0;

    /* Assign each point to a segment */
    for (size_t i = 0; i < n; i++) {
        double log_f = log10(spectrum->points[i].offset_hz);
        double s_phi = phase_noise_dbc_to_sphi(
                           spectrum->points[i].ssb_dbc_hz);
        if (s_phi <= 0.0) continue;

        int seg = (int)(5.0 * (log_f - log_f_min) / log_f_range);
        if (seg < 0) seg = 0;
        if (seg > 4) seg = 4;

        seg_counts[seg]++;
        /* Online update for linear regression in log-log */
        double w = 1.0; /* Could weight by measurement confidence */
        double delta = log_f - intercepts[seg];
        intercepts[seg] += delta * w / (double)seg_counts[seg];
    }

    /* Fit slope for each segment */
    for (int seg = 0; seg < 5; seg++) {
        if (seg_counts[seg] < 2) {
            slopes[seg] = (seg == 0) ? -4.0 :
                          (seg == 1) ? -3.0 :
                          (seg == 2) ? -2.0 :
                          (seg == 3) ? -1.0 : 0.0;
            continue;
        }

        double sum_x = 0, sum_y = 0, sum_xy = 0, sum_xx = 0;
        size_t cnt = 0;
        for (size_t i = 0; i < n; i++) {
            double log_f = log10(spectrum->points[i].offset_hz);
            int s = (int)(5.0 * (log_f - log_f_min) / log_f_range);
            if (s < 0) s = 0;
            if (s > 4) s = 4;
            if (s != seg) continue;

            double s_phi = phase_noise_dbc_to_sphi(
                               spectrum->points[i].ssb_dbc_hz);
            if (s_phi <= 0.0) continue;

            double y = log10(s_phi);
            sum_x += log_f; sum_y += y;
            sum_xy += log_f * y; sum_xx += log_f * log_f;
            cnt++;
        }
        if (cnt >= 2) {
            double denom = cnt * sum_xx - sum_x * sum_x;
            if (fabs(denom) > 1e-15) {
                slopes[seg] = (cnt * sum_xy - sum_x * sum_y) / denom;
            }
        }
    }

    /* Convert slopes to h coefficients.
     * S_phi(f) = h_{-2}/f^4 + h_{-1}/f^3 + h_0/f^2 + h_1/f + h_2
     * Slope in log-log: d(log10 S_phi)/d(log10 f) ≈ alpha
     * h_alpha dominates where f^alpha matches.
     *
     * For the 5-segment model, use average frequency of each segment
     * to solve for h coefficients.
     */
    coeffs->h_m2 = pow(10.0, intercepts[0] - slopes[0] *
                  (log_f_min + 0.1 * log_f_range));
    coeffs->h_m1 = pow(10.0, intercepts[1] - slopes[1] *
                  (log_f_min + 0.3 * log_f_range));
    coeffs->h_0  = pow(10.0, intercepts[2] - slopes[2] *
                  (log_f_min + 0.5 * log_f_range));
    coeffs->h_p1 = pow(10.0, intercepts[3] - slopes[3] *
                  (log_f_min + 0.7 * log_f_range));
    coeffs->h_p2 = pow(10.0, intercepts[4] - slopes[4] *
                  (log_f_min + 0.9 * log_f_range));

    /* Compute residual */
    double residual = 0.0;
    for (size_t i = 0; i < n; i++) {
        double pred = modified_leeson_pn(coeffs,
                        spectrum->points[i].offset_hz);
        double err = spectrum->points[i].ssb_dbc_hz - pred;
        residual += err * err;
    }
    return residual / (double)n;
}

/* ======================================================================
 * L5: Estimate Loaded Q from Phase Noise Slope Transition
 *
 * The -20 dB/dec to flat transition occurs at f_transition = f_0/(2*Q_L)
 * We detect this by finding where the local slope changes from ≈-20 to ≈0.
 * ====================================================================== */

double leeson_estimate_q_from_noise(const phase_noise_spectrum_t *spectrum,
                                     double carrier_hz)
{
    if (!spectrum || spectrum->count < 5 || carrier_hz <= 0.0)
        return -1.0;

    /* Compute local slopes between consecutive points */
    size_t n = spectrum->count;
    double *local_slopes = (double *)malloc((n - 1) * sizeof(double));
    if (!local_slopes) return -1.0;

    for (size_t i = 0; i < n - 1; i++) {
        double d_log_f = log10(spectrum->points[i + 1].offset_hz /
                                spectrum->points[i].offset_hz);
        double d_L = spectrum->points[i + 1].ssb_dbc_hz -
                     spectrum->points[i].ssb_dbc_hz;
        local_slopes[i] = (d_log_f > 1e-15) ? d_L / d_log_f : 0.0;
    }

    /* Find where slope transitions from < -15 dB/dec to > -5 dB/dec */
    double transition_freq = 0.0;
    for (size_t i = 0; i < n - 2; i++) {
        if (local_slopes[i] < -15.0 && local_slopes[i + 1] > -5.0) {
            /* Transition found between points i and i+1 */
            transition_freq = sqrt(spectrum->points[i].offset_hz *
                                    spectrum->points[i + 1].offset_hz);
            break;
        }
    }

    free(local_slopes);

    if (transition_freq <= 0.0) return -1.0;
    return carrier_hz / (2.0 * transition_freq);
}

/* ======================================================================
 * L4: Hajimiri-Lee Model — ISF Waveform Initialization
 *
 * The Impulse Sensitivity Function (ISF) describes how sensitive the
 * oscillator phase is to a current impulse at a given point in the cycle.
 *
 * Different topologies have characteristic ISF shapes:
 *   LC-tank: near-sinusoidal, zero-crossing sensitive
 *   Ring oscillator: roughly triangular
 *   Colpitts: asymmetric, conduction-angle dependent
 * ====================================================================== */

int isf_waveform_init(isf_waveform_t *isf, const char *topology,
                      size_t samples, double freq_hz)
{
    if (!isf || !topology || samples < 8 || freq_hz <= 0.0) return -1;

    isf->waveform = (double *)calloc(samples, sizeof(double));
    if (!isf->waveform) return -1;
    isf->samples = samples;
    isf->period_seconds = 1.0 / freq_hz;

    /* Generate ISF waveform based on topology */
    if (strcmp(topology, "LC-tank") == 0) {
        /* Sinusoidal ISF: Gamma(phi) = sin(phi)
         * Zero-crossing sensitive (classic LC VCO)
         * gamma_rms ≈ 1/sqrt(2) ≈ 0.707 for ideal sinusoid */
        for (size_t i = 0; i < samples; i++) {
            double phi = 2.0 * M_PI * (double)i / (double)samples;
            isf->waveform[i] = sin(phi);
        }
    } else if (strcmp(topology, "ring-3") == 0) {
        /* 3-stage ring: ISF has 3 symmetric lobes
         * Each stage contributes when its output transitions */
        for (size_t i = 0; i < samples; i++) {
            double phi = 2.0 * M_PI * (double)i / (double)samples;
            isf->waveform[i] = fmax(0.0, sin(3.0 * phi));
            isf->waveform[i] *= 1.2 / 0.637; /* Normalize */
        }
    } else if (strcmp(topology, "ring-5") == 0) {
        /* 5-stage ring: narrower ISF lobes */
        for (size_t i = 0; i < samples; i++) {
            double phi = 2.0 * M_PI * (double)i / (double)samples;
            isf->waveform[i] = fmax(0.0, sin(5.0 * phi + M_PI / 2.0));
        }
    } else if (strcmp(topology, "colpitts") == 0) {
        /* Colpitts: asymmetric, single conduction pulse per cycle */
        for (size_t i = 0; i < samples; i++) {
            double phi = 2.0 * fabs((double)i / (double)samples - 0.25);
            /* Gaussian-like conduction pulse */
            isf->waveform[i] = exp(-phi * phi / 0.05);
        }
    } else if (strcmp(topology, "relaxation") == 0) {
        /* Relaxation oscillator: sawtooth ISF, sensitive during ramp */
        for (size_t i = 0; i < samples; i++) {
            double frac = (double)i / (double)samples;
            isf->waveform[i] = (frac < 0.9) ? 1.0 - frac / 0.9 : 0.0;
        }
    } else {
        free(isf->waveform);
        isf->waveform = NULL;
        return -1;
    }

    /* Precompute Gamma_rms and Gamma_dc */
    isf->gamma_rms = isf_compute_gamma_rms(isf);
    isf->gamma_dc  = isf_compute_gamma_dc(isf);

    return 0;
}

void isf_waveform_free(isf_waveform_t *isf)
{
    if (isf && isf->waveform) {
        free(isf->waveform);
        isf->waveform = NULL;
        isf->samples = 0;
    }
}

/* ======================================================================
 * L4: Compute ISF RMS Value
 *
 * Gamma_rms = sqrt[ (1/N) * Σ Gamma_i^2 ]
 *
 * This is the key parameter in Hajimiri-Lee theory.
 * It quantifies the oscillator's sensitivity to noise impulses.
 * Larger Gamma_rms → worse phase noise.
 * ====================================================================== */

double isf_compute_gamma_rms(const isf_waveform_t *isf)
{
    if (!isf || !isf->waveform || isf->samples == 0) return 0.0;

    double sum_sq = 0.0;
    for (size_t i = 0; i < isf->samples; i++) {
        sum_sq += isf->waveform[i] * isf->waveform[i];
    }
    return sqrt(sum_sq / (double)isf->samples);
}

/* ======================================================================
 * L4: Compute ISF DC Component
 *
 * Gamma_dc = (1/N) * Σ Gamma_i
 *
 * The DC component determines the amount of 1/f noise upconversion.
 * Oscillator topologies with Gamma_dc ≈ 0 have lower 1/f^3 phase noise.
 * Differential (balanced) oscillators naturally reduce Gamma_dc.
 * ====================================================================== */

double isf_compute_gamma_dc(const isf_waveform_t *isf)
{
    if (!isf || !isf->waveform || isf->samples == 0) return 0.0;

    double sum = 0.0;
    for (size_t i = 0; i < isf->samples; i++) {
        sum += isf->waveform[i];
    }
    return sum / (double)isf->samples;
}

/* ======================================================================
 * L8: Cyclostationary Noise Correction
 *
 * In real oscillators, noise sources are cyclostationary (their
 * statistics vary periodically with the oscillation). The effective
 * ISF must be modulated by the noise envelope:
 *
 *   Gamma_eff(phi) = Gamma(phi) * alpha(phi)
 *
 * where alpha(phi) is the periodic noise modulation function.
 * ====================================================================== */

double isf_cyclostationary_correction(const isf_waveform_t *isf,
                                       double alpha_n)
{
    if (!isf || isf->samples == 0) return 0.0;
    /* alpha_n quantifies how much the noise is concentrated near
     * the sensitivity peak. alpha_n=0 means uniform (stationary).
     * Correction factor: multiply Gamma_rms by (1 + alpha_n/2) */
    return isf->gamma_rms * (1.0 + 0.5 * alpha_n);
}

/* ======================================================================
 * L4: Hajimiri-Lee Phase Noise Computation
 *
 * L(f_m) = 10*log10( Gamma_rms^2 * i_n^2/df / (8 * q_max^2 * omega_m^2) )
 *
 * Where:
 *   i_n^2/df = 4*k_B*T*gamma*g_m + K_f*I^AF/f  (thermal + flicker)
 *   q_max = C * V_swing  (maximum charge swing)
 *   omega_m = 2*pi*f_m
 *
 * For 1/f^3 region: additional term with Gamma_dc^2
 * ====================================================================== */

double hajimiri_lee_phase_noise(const hajimiri_lee_params_t *params,
                                 double offset_hz)
{
    if (!params || params->carrier_hz <= 0.0 || offset_hz <= 0.0)
        return 0.0;
    if (params->q_max_coulombs <= 0.0) return 0.0;

    double omega_m = 2.0 * M_PI * offset_hz;

    /* White noise current PSD: i_n^2/df (thermal)
     * i_n_thermal^2 = 4 * k_B * T * gamma * g_m
     * g_m ≈ 2*I_tail / V_ov (in saturation)
     * Use simplified: i_n^2 = 4*k_B*T * F * (2*I_tail/V_thermal) */
    double gm = 2.0 * params->tail_current_a / 0.026; /* V_thermal ≈ 26mV */
    double i_n2_white = 4.0 * PHASE_NOISE_k_B * PHASE_NOISE_T0 *
                        params->noise_factor_f * gm;

    /* Flicker noise current PSD: i_n_flicker^2 = K_f * I^AF / f */
    double i_n2_flicker = 0.0;
    if (offset_hz > 0.0 && params->flicker_noise_coeff > 0.0) {
        i_n2_flicker = params->flicker_noise_coeff *
                       pow(params->tail_current_a, 1.0) / offset_hz;
    }

    /* Total noise current PSD = thermal + flicker (used implicitly via separate terms) */
    (void)(i_n2_white + i_n2_flicker);

    /* Phase noise from white noise sources (1/f^2 region) */
    double s_phi_white = params->gamma_rms * params->gamma_rms *
                         i_n2_white /
                         (2.0 * params->q_max_coulombs *
                          params->q_max_coulombs * omega_m * omega_m);

    /* Phase noise from flicker noise (1/f^3 region)
     * Only the DC component of ISF contributes */
    double s_phi_flicker = 0.0;
    if (params->gamma_dc != 0.0 && i_n2_flicker > 0.0) {
        s_phi_flicker = params->gamma_dc * params->gamma_dc *
                        i_n2_flicker /
                        (2.0 * params->q_max_coulombs *
                         params->q_max_coulombs * omega_m * omega_m);
    }

    double s_phi_total = s_phi_white + s_phi_flicker;

    if (s_phi_total <= 0.0) return -INFINITY;
    return 10.0 * log10(s_phi_total / 2.0);
}

/* ======================================================================
 * L4: 1/f^3 Corner from Hajimiri-Lee Theory
 *
 * f_{1/f^3} = f_{1/f} * (Gamma_dc / Gamma_rms)^2
 *
 * This is an important design insight: to reduce close-in phase noise,
 * minimize Gamma_dc (make ISF symmetric) and/or reduce device flicker
 * noise corner.
 * ====================================================================== */

double hajimiri_lee_f3_corner(double gamma_dc, double gamma_rms,
                               double flicker_corner)
{
    if (gamma_rms == 0.0) return INFINITY;
    double ratio = gamma_dc / gamma_rms;
    return flicker_corner * ratio * ratio;
}

/* ======================================================================
 * L4: Hajimiri-Lee to Leeson Parameter Conversion
 *
 * Equates the two models at a reference offset to extract equivalent
 * Leeson parameters from Hajimiri-Lee parameters.
 *
 * From Hajimiri-Lee: L = Gamma_rms^2 * i_n^2 / (8 * q_max^2 * omega_m^2)
 * From Leeson:       L = F*k*T/(2*P_s) * (f0/(2*Q*omega_m))^2
 *
 * Equating the f^-2 terms: F*k*T/(2*P_s) * (f0/(2*Q))^2
 *                        = Gamma_rms^2 * i_n^2 / (8 * q_max^2)
 *
 * → Effective F/Ps ratio and Q can be extracted.
 * ====================================================================== */

int hajimiri_lee_to_leeson(const hajimiri_lee_params_t *hl_params,
                            oscillator_params_t *leeson_out)
{
    if (!hl_params || !leeson_out) return -1;
    if (hl_params->q_max_coulombs <= 0.0 || hl_params->carrier_hz <= 0.0)
        return -1;

    leeson_out->carrier_hz = hl_params->carrier_hz;
    leeson_out->flicker_const = hl_params->flicker_noise_coeff;

    /* Estimate output power from tail current and voltage swing */
    double v_swing = hl_params->q_max_coulombs / 5e-12; /* Assume C=5pF */
    leeson_out->output_power_w = 0.5 * hl_params->tail_current_a * v_swing;

    /* Effective noise figure from excess noise factor */
    leeson_out->noise_figure_db = 10.0 * log10(hl_params->noise_factor_f);

    /* Estimate loaded Q from q_max and tail current */
    double energy_per_cycle = 0.5 * hl_params->q_max_coulombs * v_swing;
    double power_loss = hl_params->tail_current_a * 0.5; /* Rough estimate */
    leeson_out->loaded_q = 2.0 * M_PI * hl_params->carrier_hz *
                           energy_per_cycle / power_loss;
    if (leeson_out->loaded_q <= 0.0) leeson_out->loaded_q = 10.0;

    /* Corner frequency */
    leeson_out->corner_freq_hz = hl_params->noise_corner_hz *
        (hl_params->gamma_dc / hl_params->gamma_rms) *
        (hl_params->gamma_dc / hl_params->gamma_rms);

    return 0;
}
