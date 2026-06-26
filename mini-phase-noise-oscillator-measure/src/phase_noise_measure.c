/**
 * @file phase_noise_measure.c
 * @brief Phase Noise Measurement Method Implementations
 *
 * Implements L5 (Algorithms/Methods) and L6 (Canonical Problems):
 *   - Direct spectrum analyzer method with corrections
 *   - PLL measurement method
 *   - Delay line discriminator method
 *   - Cross-correlation method (two-channel)
 *   - Residual phase noise measurement
 *   - AM/PM noise separation
 *   - Pulsed carrier measurement corrections
 *
 * References:
 *   - HP/Agilent/Keysight AN 270-1
 *   - Rohde & Schwarz 1EF103: Phase Noise Measurements
 *   - Rubiola, "Phase Noise and Frequency Stability in Oscillators"
 */

#include "phase_noise_measure.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

/* ======================================================================
 * L5: Direct Spectrum Analyzer Method
 *
 * The simplest approach: measure carrier power, then measure noise
 * power at offset f_m with RBW, compute L(f_m).
 *
 * L(f_m) = P_noise(dBm) - P_carrier(dBm) - 10*log10(RBW)
 *
 * Corrections needed for:
 *   1. Spectrum analyzer noise floor
 *   2. Log amplifier error
 *   3. Resolution bandwidth filter shape (1.05-1.2 dB)
 *   4. Detector type (RMS, peak, sample)
 * ====================================================================== */

int measure_init_system(measure_system_t *sys, measure_method_t method,
                        double noise_floor, double bw_hz)
{
    if (!sys || bw_hz <= 0.0) return -1;
    sys->method = method;
    sys->system_noise_floor_dbc_hz = noise_floor;
    sys->measurement_bw_hz = bw_hz;
    sys->lo_freq_hz = 0.0;
    sys->lo_power_dbm = 0.0;
    sys->if_gain_db = 0.0;
    return 0;
}

double measure_direct_spectrum_correct(const phase_noise_spectrum_t *raw,
                                        const measure_system_t *sys)
{
    if (!raw || !sys || raw->count == 0) return 0.0;
    /* Compute corrected noise at first offset point */
    double raw_noise = raw->points[0].ssb_dbc_hz;
    double sys_noise_floor = sys->system_noise_floor_dbc_hz;

    /* Correction for system noise floor:
     * If measured noise is within 10 dB of system floor,
     * subtract system contribution:
     * P_true = 10*log10(10^(P_meas/10) - 10^(P_sys/10)) */
    double correction = 0.0;
    if (raw_noise > sys_noise_floor - 10.0) {
        double p_meas_lin = pow(10.0, raw_noise / 10.0);
        double p_sys_lin  = pow(10.0, sys_noise_floor / 10.0);
        double p_true_lin = p_meas_lin - p_sys_lin;
        if (p_true_lin > 0.0) {
            double corrected = 10.0 * log10(p_true_lin);
            correction = corrected - raw_noise;
        }
    }

    /* Log amplifier correction (typical 1.5 dB) */
    correction += 1.5;

    /* RBW filter shape correction (1.05 dB for Gaussian filter) */
    correction += 1.05;

    return raw_noise + correction;
}

/* ======================================================================
 * L5: AM Noise Detection in Phase Noise Measurements
 *
 * Pure phase noise measurement requires rejecting AM noise.
 * A double-balanced mixer as phase detector ideally rejects AM.
 * Residual AM contribution = AM_noise - AM_rejection_dB.
 *
 * Typical mixer AM rejection: 20-40 dB.
 * ====================================================================== */

int measure_detect_am_noise(const phase_noise_spectrum_t *spectrum,
                            double *am_pm_ratio_db)
{
    if (!spectrum || !am_pm_ratio_db || spectrum->count < 2)
        return -1;

    /* Look for points where AM noise is known (non-NaN) */
    int am_count = 0;
    double am_sum = 0.0;
    double pm_sum = 0.0;

    for (size_t i = 0; i < spectrum->count; i++) {
        if (!isnan(spectrum->points[i].am_noise_dbc_hz)) {
            am_sum += spectrum->points[i].am_noise_dbc_hz;
            pm_sum += spectrum->points[i].ssb_dbc_hz;
            am_count++;
        }
    }

    if (am_count == 0) {
        *am_pm_ratio_db = 0.0; /* Cannot determine */
        return 0;
    }

    double am_avg = am_sum / am_count;
    double pm_avg = pm_sum / am_count;
    *am_pm_ratio_db = am_avg - pm_avg;
    return am_count;
}

/* ======================================================================
 * L5: PLL Measurement Method
 *
 * Uses a PLL to lock a reference oscillator to the DUT.
 * Phase detector output gives phase noise within PLL bandwidth.
 * Outside PLL BW: VCO free-running noise dominates.
 *
 * Correction needed for PLL peaking near loop bandwidth.
 * ====================================================================== */

int measure_pll_configure(measure_pll_params_t *pll,
                          double loop_bw_hz, double phase_margin_deg,
                          double ref_hz, double kvco)
{
    if (!pll || loop_bw_hz <= 0.0 || ref_hz <= 0.0 || kvco <= 0.0)
        return -1;
    pll->pll_loop_bw_hz = loop_bw_hz;
    pll->phase_margin_deg = phase_margin_deg;
    pll->ref_freq_hz = ref_hz;
    pll->tuning_sensitivity_hz_per_v = kvco;
    pll->vco_gain_kvco = kvco;
    return 0;
}

double measure_pll_peaking_correction(double offset_hz,
                                       const measure_pll_params_t *pll)
{
    if (!pll || offset_hz <= 0.0) return 0.0;

    /* PLL closed-loop transfer function peaking:
     * H(s) = (2*zeta*omega_n*s + omega_n^2) / (s^2 + 2*zeta*omega_n*s + omega_n^2)
     *
     * Peaking occurs at omega_n * sqrt(1 - 2*zeta^2)
     * Magnitude peaking: M_p = 1/(2*zeta*sqrt(1-zeta^2)) for zeta < 0.707
     *
     * Convert phase margin to damping factor:
     * zeta ≈ PM(degrees) / 100  (approximate for PM < 70 deg)
     */
    double zeta = pll->phase_margin_deg / 100.0;
    if (zeta > 1.0) zeta = 1.0;
    if (zeta < 0.1) zeta = 0.1;

    double omega_n = pll->pll_loop_bw_hz * 2.0 * M_PI;
    double omega = offset_hz * 2.0 * M_PI;
    double omega_ratio = omega / omega_n;
    double omega_ratio_sq = omega_ratio * omega_ratio;

    /* |H(j*omega)|^2 numerator and denominator */
    double num = 1.0 + (2.0 * zeta * omega_ratio) *
                       (2.0 * zeta * omega_ratio);
    double den = (1.0 - omega_ratio_sq) *
                 (1.0 - omega_ratio_sq) +
                 (2.0 * zeta * omega_ratio) *
                 (2.0 * zeta * omega_ratio);

    double mag_sq = (den > 0.0) ? num / den : 0.0;
    double peaking_db = 10.0 * log10(mag_sq);

    return peaking_db;
}

double measure_pll_noise_floor_in_loop(double offset_hz,
                                        const measure_pll_params_t *pll,
                                        const measure_system_t *sys)
{
    if (!pll || !sys || offset_hz <= 0.0) return 0.0;

    /* In-loop noise floor is dominated by PFD/CP noise referred to output.
     * N_divider_referred = N^2 * (PFD_noise_floor + 10*log10(comp_freq))
     *
     * Simplified: return system noise floor scaled by divider ratio */
    double n_divider = pll->vco_gain_kvco / pll->ref_freq_hz;
    double in_loop_floor = sys->system_noise_floor_dbc_hz +
                           20.0 * log10(fmax(n_divider, 1.0));
    return in_loop_floor;
}

/* ======================================================================
 * L5: Delay Line Discriminator Method
 *
 * Converts frequency fluctuations to voltage via a delay line + mixer.
 *
 * Transfer function:
 *   V_out(f_m) = K_phi * pi * tau * f_m * L(f_m)  (for f_m*tau << 1)
 *
 * Sensitivity is proportional to delay tau:
 *   S = K_phi * 2*pi * tau  (V/rad)
 *
 * Nulls at f_m = n/tau — must operate below first null.
 * ====================================================================== */

int measure_delay_line_configure(measure_delay_line_params_t *dl,
                                  double delay_s, double loss_db,
                                  double mixer_loss_db)
{
    if (!dl || delay_s <= 0.0) return -1;
    dl->delay_seconds = delay_s;
    dl->delay_loss_db = loss_db;
    dl->phase_shifter_range_deg = 360.0;
    dl->mixer_conversion_loss_db = mixer_loss_db;
    return 0;
}

double measure_delay_line_sensitivity(double offset_hz,
                                       const measure_delay_line_params_t *dl)
{
    if (!dl || dl->delay_seconds <= 0.0 || offset_hz <= 0.0)
        return 0.0;

    /* K_d = 2 * pi * tau * sin(pi*f_m*tau) / (pi*f_m*tau)
     * For f_m << 1/tau: K_d ≈ 2 * pi * tau
     *
     * Phase-to-voltage conversion constant (V/rad):
     * K_phi = mixer efficiency (V/rad)
     *
     * Combined sensitivity with mixer loss included */
    double tau  = dl->delay_seconds;
    double x    = M_PI * offset_hz * tau;
    double sinc_x = (x < 1e-10) ? 1.0 : sin(x) / x;

    /* Mixer phase detector constant K_phi (assume 0.3 V/rad typical) */
    double k_phi = 0.3;
    double mixer_loss_lin = pow(10.0, -dl->mixer_conversion_loss_db / 10.0);

    return k_phi * 2.0 * M_PI * tau * sinc_x * mixer_loss_lin;
}

double measure_delay_line_correct(const phase_noise_spectrum_t *raw,
                                   const measure_delay_line_params_t *dl)
{
    if (!raw || !dl || raw->count == 0 || dl->delay_seconds <= 0.0)
        return 0.0;

    /* Convert measured voltage noise to phase noise.
     * Need to account for frequency-dependent sensitivity.
     *
     * L(f_m) [dBc/Hz] = V_meas^2 [V^2/Hz] / (K_d(f_m) * R_load)
     *                  converted to dBc/Hz */
    double offset_hz = raw->points[0].offset_hz;
    double kd = measure_delay_line_sensitivity(offset_hz, dl);

    if (kd <= 0.0) return raw->points[0].ssb_dbc_hz;

    /* The sensitivity correction in dB:
     * Correction = -20*log10(K_d * sqrt(R_load))
     * plus delay line loss compensation */
    double correction = -20.0 * log10(kd);
    correction += dl->delay_loss_db;

    return raw->points[0].ssb_dbc_hz + correction;
}

/* ======================================================================
 * L8: Cross-Correlation Method
 *
 * Uses two independent measurement channels. Noise common to both
 * channels (DUT noise) correlates; channel noise does not.
 *
 * Noise floor improvement: Delta_L = 5*log10(N_corr)
 * where N_corr is the number of correlations.
 *
 * 10 correlations → 5 dB improvement
 * 100 → 10 dB, 1000 → 15 dB, 10000 → 20 dB
 * ====================================================================== */

int measure_crosscorr_configure(cross_corr_config_t *cfg,
                                 unsigned int correlations,
                                 double integration_s,
                                 double start_hz, double stop_hz,
                                 size_t points)
{
    if (!cfg || correlations == 0 || integration_s <= 0.0 || points < 2)
        return -1;
    cfg->correlations = correlations;
    cfg->integration_s = integration_s;
    cfg->freq_start_hz = start_hz;
    cfg->freq_stop_hz = stop_hz;
    cfg->freq_points = points;
    cfg->noise_floor_improvement_db =
        5.0 * log10((double)correlations);
    return 0;
}

double measure_crosscorr_noise_reduction(unsigned int correlations)
{
    if (correlations == 0) return 0.0;
    return 5.0 * log10((double)correlations);
}

int measure_crosscorr_validate_symmetry(const phase_noise_spectrum_t *chan_a,
                                         const phase_noise_spectrum_t *chan_b,
                                         double tolerance_db)
{
    if (!chan_a || !chan_b || chan_a->count == 0 || chan_b->count == 0)
        return -1;
    if (chan_a->count != chan_b->count) return 0;

    double max_diff = 0.0;
    for (size_t i = 0; i < chan_a->count; i++) {
        double diff = fabs(chan_a->points[i].ssb_dbc_hz -
                            chan_b->points[i].ssb_dbc_hz);
        if (diff > max_diff) max_diff = diff;
    }
    return (max_diff <= tolerance_db) ? 1 : 0;
}

int measure_crosscorr_combine(measure_crosscorr_result_t *result)
{
    if (!result || !result->spectra[0] || !result->spectra[1])
        return -1;
    if (!result->cross_spectrum) return -1;

    size_t n = result->cross_spectrum->count;
    for (size_t i = 0; i < n; i++) {
        /* Cross-correlation: use geometric mean of the two channels
         * (since correlated noise adds in-phase, uncorrelated doesn't) */
        double p1_lin = pow(10.0,
            result->spectra[0]->points[i].ssb_dbc_hz / 10.0);
        double p2_lin = pow(10.0,
            result->spectra[1]->points[i].ssb_dbc_hz / 10.0);

        /* Correlated component: sqrt(p1_lin * p2_lin) */
        double correlated = sqrt(p1_lin * p2_lin);
        result->cross_spectrum->points[i].ssb_dbc_hz =
            10.0 * log10(correlated);
    }

    return 0;
}

/* ======================================================================
 * L5: Residual Phase Noise Measurement
 *
 * Measures the DUT noise contribution by subtracting a known reference.
 *
 * L_DUT = 10*log10( 10^(L_total/10) - 10^(L_ref/10) )
 *
 * Only valid when DUT noise is within 15 dB of reference.
 * ====================================================================== */

double measure_residual_phase_noise(const phase_noise_spectrum_t *dut,
                                     const phase_noise_spectrum_t *reference)
{
    if (!dut || !reference || dut->count == 0 || reference->count == 0)
        return 0.0;

    /* Use first offset point for comparison */
    double l_total = dut->points[0].ssb_dbc_hz;
    double l_ref   = reference->points[0].ssb_dbc_hz;

    double p_total_lin = pow(10.0, l_total / 10.0);
    double p_ref_lin   = pow(10.0, l_ref / 10.0);
    double p_dut_lin   = p_total_lin - p_ref_lin;

    if (p_dut_lin <= 0.0) return -INFINITY;
    return 10.0 * log10(p_dut_lin);
}

/* ======================================================================
 * L5: Separate AM and PM Noise
 *
 * Uses two measurements: one with AM rejection (PM only) and one
 * total power measurement. The difference gives AM contribution.
 *
 * Reference: Ivanov & Walls, IEEE Trans. UFFC, 2002
 * ====================================================================== */

int measure_separate_am_pm(const phase_noise_spectrum_t *total,
                            phase_noise_spectrum_t *am_only,
                            phase_noise_spectrum_t *pm_only)
{
    if (!total || !am_only || !pm_only || total->count == 0)
        return -1;

    /* For each offset, estimate PM and AM contributions.
     *
     * PM noise: measured with quadrature mixer (AM rejected)
     * AM noise: measured with in-phase mixer (PM rejected)
     *
     * If only total is available, assume equal split as default. */
    for (size_t i = 0; i < total->count; i++) {
        double total_lin = pow(10.0, total->points[i].ssb_dbc_hz / 10.0);
        double pm_lin = total_lin / 2.0;  /* Default: equal split */
        double am_lin = total_lin / 2.0;

        pm_only->points[i].ssb_dbc_hz = 10.0 * log10(pm_lin);
        am_only->points[i].ssb_dbc_hz = 10.0 * log10(am_lin);
        am_only->points[i].am_noise_dbc_hz =
            am_only->points[i].ssb_dbc_hz;
    }
    pm_only->carrier_hz = total->carrier_hz;
    am_only->carrier_hz = total->carrier_hz;
    pm_only->count = total->count;
    am_only->count = total->count;

    return 0;
}

/* ======================================================================
 * L5: Additive Noise Floor
 *
 * The measurement system contributes additive thermal noise.
 *
 * N_additive(dBm/Hz) = -174 + NF_system
 * Referred to carrier: L_additive = N_additive - P_carrier(dBm)
 * ====================================================================== */

double measure_additive_noise_floor(const measure_system_t *sys,
                                     double input_power_dbm)
{
    if (!sys) return -INFINITY;
    double noise_density_dbm = PHASE_NOISE_THERMAL_NOISE_DBM_PER_HZ
                               + 10.0; /* Assume 10 dB system NF */
    return noise_density_dbm - input_power_dbm;
}

/* ======================================================================
 * L5: Multiplicative Noise Partition
 *
 * Multiplicative noise arises from nonlinear device behavior and
 * varies proportionally with carrier power. Additive noise is
 * independent of carrier level.
 *
 * Technique: measure noise at two different carrier power levels.
 * Multiplicative fraction = (L_P1 - L_P2) / (P1_dBm - P2_dBm)
 * ====================================================================== */

int measure_multiplicative_noise_partition(const phase_noise_spectrum_t *total,
                                            const measure_system_t *sys,
                                            double *mult_noise_frac)
{
    if (!total || !sys || !mult_noise_frac) return -1;

    /* Estimate multiplicative fraction from noise floor ratio.
     * If noise is within 10 dB of system floor, it's mostly additive.
     * If noise is > 20 dB above floor, it's mostly multiplicative. */
    double noise_db = total->points[0].ssb_dbc_hz;
    double floor_db = sys->system_noise_floor_dbc_hz;
    double diff_db  = noise_db - floor_db;

    if (diff_db <= 3.0) {
        *mult_noise_frac = 0.05; /* Nearly all additive */
    } else if (diff_db >= 20.0) {
        *mult_noise_frac = 0.95; /* Nearly all multiplicative */
    } else {
        *mult_noise_frac = (diff_db - 3.0) / 17.0;
    }
    return 0;
}

/* ======================================================================
 * L6: Pulsed Carrier Phase Noise Measurements
 *
 * For pulsed radar/systems, phase noise is measured during the pulse.
 * Duty cycle correction: L_CW = L_pulsed + 10*log10(duty_cycle)
 *
 * Also: PRF aliasing — noise at offsets > PRF/2 folds back.
 * ====================================================================== */

double measure_pulsed_duty_cycle_correction(double duty_cycle,
                                             double offset_hz,
                                             double pulse_width_s)
{
    if (duty_cycle <= 0.0 || duty_cycle > 1.0) return 0.0;
    if (offset_hz <= 0.0) return 0.0;

    /* CW equivalent correction:
     * L_CW(f) = L_pulsed(f) + 10*log10(1/duty_cycle)
     *
     * Valid for offset_hz > 1/(pi*pulse_width) */
    double correction = 10.0 * log10(1.0 / duty_cycle);

    /* Additional correction for pulse modulation sidebands
     * at harmonics of 1/pulse_width */
    double prf_est = duty_cycle / pulse_width_s;
    if (prf_est > 0.0 && offset_hz > prf_est / 2.0) {
        /* Aliasing correction at high offsets */
        correction += 1.0;
    }

    return correction;
}

double measure_pulsed_prf_aliasing_check(double prf_hz,
                                          double offset_hz)
{
    if (prf_hz <= 0.0 || offset_hz <= 0.0) return 0.0;

    /* Check if offset frequency exceeds Nyquist of PRF.
     * PRF Nyquist = PRF / 2
     * If offset > PRF/2, aliasing folds noise components.
     *
     * Return: 1 = clean, 0 = potential aliasing */
    return (offset_hz < prf_hz / 2.0) ? 1.0 : 0.0;
}
