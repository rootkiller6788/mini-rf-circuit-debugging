/**
 * @file jitter_analysis.c
 * @brief Jitter Analysis from Phase Noise and Time-Domain Data
 *
 * Implements L5 (Algorithms/Methods) and L6 (Canonical Problems):
 *   - RMS jitter from phase noise integration
 *   - Period jitter, cycle-to-cycle jitter, TIE
 *   - N-period (long-term) jitter scaling
 *   - Peak-to-peak jitter estimation (BER extrapolation)
 *   - Eye diagram closure analysis
 *   - Bathtub curve Q-scale analysis
 *   - Jitter transfer and amplification
 *   - Complete jitter budget analysis
 *
 * References:
 *   - JEDEC JESD65B
 *   - M. P. Li, "Jitter, Noise, and Signal Integrity at High-Speed", 2007
 *   - ITU-T G.810, G.8262
 *   - Hajimiri, Limotyrakis, Lee, IEEE JSSC 1999
 */

#include "jitter_analysis.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

/* ======================================================================
 * L5: RMS Phase Jitter from Phase Noise Integration
 *
 * sigma_phi^2 = 2 * ∫_{f_start}^{f_stop} 10^(L(f)/10) df
 *
 * The factor of 2 converts from SSB to DSB (total phase noise).
 * ====================================================================== */

jitter_result_t jitter_from_phase_noise(const phase_noise_spectrum_t *pn,
                                         double carrier_hz,
                                         double intg_start_hz,
                                         double intg_stop_hz,
                                         jitter_type_t type)
{
    jitter_result_t result;
    memset(&result, 0, sizeof(result));
    result.type = type;

    if (!pn || carrier_hz <= 0.0) return result;

    double rms_phase_rad = jitter_rms_phase(pn, intg_start_hz, intg_stop_hz);
    double rms_time_s = rms_phase_rad / (2.0 * M_PI * carrier_hz);

    /* Different jitter types have different transfer functions from
     * phase noise to time jitter. */
    switch (type) {
    case JITTER_PHASE:
        result.rms_seconds = rms_time_s;
        break;
    case JITTER_PERIOD:
        /* Period jitter = phase difference over one cycle
         * Transfer function: |H(f)|^2 = 4*sin^2(pi*f/f_c) */
        result.rms_seconds = jitter_period_rms_from_pn(pn, carrier_hz,
                                intg_start_hz, intg_stop_hz);
        break;
    case JITTER_CYCLE_TO_CYCLE:
        result.rms_seconds = jitter_c2c_from_pn(pn, carrier_hz,
                                intg_start_hz, intg_stop_hz);
        break;
    case JITTER_TIE:
        result.rms_seconds = jitter_tie_rms_from_pn(pn, carrier_hz,
                                intg_start_hz, intg_stop_hz);
        break;
    case JITTER_N_PERIOD:
        result.rms_seconds = rms_time_s * sqrt(1.0);
        break;
    case JITTER_LONG_TERM:
        result.rms_seconds = jitter_long_term_floor(pn, carrier_hz,
                                intg_stop_hz / carrier_hz);
        break;
    }

    /* Unit interval conversion */
    double period = 1.0 / carrier_hz;
    result.rms_ui = result.rms_seconds / period;

    /* Peak-to-peak estimate at BER = 10^-12 (Q_ber ≈ 14) */
    result.peak_to_peak_s = result.rms_seconds * 14.0;

    /* 95% confidence interval */
    result.confidence_95 = 1.96 * result.rms_seconds;

    return result;
}

double jitter_rms_phase(const phase_noise_spectrum_t *pn,
                         double start_hz, double stop_hz)
{
    return phase_noise_integrate_rms_phase(pn, start_hz, stop_hz);
}

double jitter_rms_time(const phase_noise_spectrum_t *pn,
                        double carrier_hz,
                        double start_hz, double stop_hz)
{
    double rms_phase = jitter_rms_phase(pn, start_hz, stop_hz);
    return phase_noise_phase_to_time_jitter(rms_phase, carrier_hz);
}

/* ======================================================================
 * L5: Period Jitter from Phase Noise
 *
 * Period jitter arises from phase difference over one clock cycle.
 *
 * Transfer function:
 *   |H_per(f)|^2 = 4 * sin^2(pi * f / f_c)
 *
 * For f << f_c: |H|^2 ≈ (2*pi*f/f_c)^2 (high-pass, -20 dB/dec)
 *
 * Period jitter is insensitive to low-frequency phase noise.
 * ====================================================================== */

double jitter_period_rms_from_pn(const phase_noise_spectrum_t *pn,
                                  double carrier_hz,
                                  double start_hz, double stop_hz)
{
    if (!pn || !pn->points || pn->count < 2 || carrier_hz <= 0.0)
        return 0.0;

    double integral = 0.0;
    for (size_t i = 0; i < pn->count - 1; i++) {
        double f1 = pn->points[i].offset_hz;
        double f2 = pn->points[i + 1].offset_hz;
        if (f2 < start_hz) continue;
        if (f1 > stop_hz) break;

        double fa = (f1 < start_hz) ? start_hz : f1;
        double fb = (f2 > stop_hz) ? stop_hz : f2;
        if (fa >= fb) continue;

        /* Average |H(f)|^2 = 4*sin^2(pi*f/f_c) over [fa, fb]
         * Approximate with midpoint value */
        double f_mid = sqrt(fa * fb);
        double h_sq = 4.0 * sin(M_PI * f_mid / carrier_hz);
        h_sq *= h_sq;

        /* Interpolate phase noise */
        double L1 = pn->points[i].ssb_dbc_hz;
        double L2 = pn->points[i + 1].ssb_dbc_hz;
        double L_avg = 0.5 * (phase_noise_dbc_to_sphi(L1) +
                               phase_noise_dbc_to_sphi(L2));

        integral += L_avg * h_sq * (fb - fa);
    }

    /* sigma_t = sqrt(2 * integral) / (2*pi*f_c) */
    double sigma_t = sqrt(2.0 * integral) / (2.0 * M_PI * carrier_hz);
    return sigma_t;
}

/* ======================================================================
 * L5: Period Jitter from Time-Domain TIE Data
 *
 * Given TIE samples, period jitter = stddev of consecutive differences.
 * ====================================================================== */

double jitter_period_rms_from_tie(const double *tie_data, size_t n,
                                   double period)
{
    if (!tie_data || n < 2) return 0.0;

    double sum_sq = 0.0;
    for (size_t i = 0; i < n - 1; i++) {
        double period_i = period + (tie_data[i + 1] - tie_data[i]);
        double deviation = period_i - period;
        sum_sq += deviation * deviation;
    }
    return sqrt(sum_sq / (double)(n - 1));
}

/* ======================================================================
 * L5: Cycle-to-Cycle Jitter
 *
 * J_cc(k) = T_{k+1} - T_k
 *
 * From phase noise:
 *   |H_cc(f)|^2 = 16 * sin^4(pi * f / f_c)
 *   → high-pass with -40 dB/dec slope for f << f_c
 *
 * Cycle-to-cycle jitter strongly rejects close-in phase noise.
 * ====================================================================== */

double jitter_cycle_to_cycle_rms(const double *period_data, size_t n)
{
    if (!period_data || n < 2) return 0.0;

    double sum_sq = 0.0;
    for (size_t i = 0; i < n - 1; i++) {
        double diff = period_data[i + 1] - period_data[i];
        sum_sq += diff * diff;
    }
    return sqrt(sum_sq / (double)(n - 1));
}

double jitter_c2c_from_pn(const phase_noise_spectrum_t *pn,
                           double carrier_hz,
                           double start_hz, double stop_hz)
{
    if (!pn || !pn->points || pn->count < 2 || carrier_hz <= 0.0)
        return 0.0;

    double integral = 0.0;
    for (size_t i = 0; i < pn->count - 1; i++) {
        double f1 = pn->points[i].offset_hz;
        double f2 = pn->points[i + 1].offset_hz;
        if (f2 < start_hz) continue;
        if (f1 > stop_hz) break;

        double fa = (f1 < start_hz) ? start_hz : f1;
        double fb = (f2 > stop_hz) ? stop_hz : f2;
        if (fa >= fb) continue;

        double f_mid = sqrt(fa * fb);
        /* |H_cc(f)|^2 = 16*sin^4(pi*f/f_c) */
        double sin_term = sin(M_PI * f_mid / carrier_hz);
        double h_sq = 16.0 * sin_term * sin_term * sin_term * sin_term;

        double L1 = pn->points[i].ssb_dbc_hz;
        double L2 = pn->points[i + 1].ssb_dbc_hz;
        double L_avg = 0.5 * (phase_noise_dbc_to_sphi(L1) +
                               phase_noise_dbc_to_sphi(L2));

        integral += L_avg * h_sq * (fb - fa);
    }

    double sigma_t = sqrt(2.0 * integral) / (2.0 * M_PI * carrier_hz);
    return sigma_t;
}

/* ======================================================================
 * L5: Time Interval Error (TIE) from Phase Noise
 *
 * TIE is the accumulated phase error over time.
 *
 * |H_tie(f)|^2 = 1 / (2*pi*f)^2
 *
 * TIE emphasizes low-frequency phase noise.
 * This is why close-in phase noise matters for clock synchronization.
 * ====================================================================== */

double jitter_tie_rms_from_pn(const phase_noise_spectrum_t *pn,
                               double carrier_hz,
                               double start_hz, double stop_hz)
{
    if (!pn || !pn->points || pn->count < 2 || carrier_hz <= 0.0)
        return 0.0;

    double integral = 0.0;
    for (size_t i = 0; i < pn->count - 1; i++) {
        double f1 = pn->points[i].offset_hz;
        double f2 = pn->points[i + 1].offset_hz;
        if (f2 < start_hz) continue;
        if (f1 > stop_hz) break;

        double fa = (f1 < start_hz) ? start_hz : f1;
        double fb = (f2 > stop_hz) ? stop_hz : f2;
        if (fa >= fb) continue;

        double f_mid = sqrt(fa * fb);
        double h_sq = 1.0 / (2.0 * M_PI * f_mid * 2.0 * M_PI * f_mid);

        double L1 = pn->points[i].ssb_dbc_hz;
        double L2 = pn->points[i + 1].ssb_dbc_hz;
        double L_avg = 0.5 * (phase_noise_dbc_to_sphi(L1) +
                               phase_noise_dbc_to_sphi(L2));

        integral += L_avg * h_sq * (fb - fa);
    }

    double sigma_t = sqrt(2.0 * integral) / carrier_hz;
    return sigma_t;
}

/* ======================================================================
 * L5: TIE Accumulation from Period Data
 *
 * TIE[n] = Σ_{k=0}^{n-1} (T_k - T_ideal)
 * ====================================================================== */

int jitter_tie_accumulate(const double *period_data, size_t n,
                           double ideal_period,
                           double *tie_out)
{
    if (!period_data || !tie_out || n == 0) return -1;

    double accum = 0.0;
    for (size_t i = 0; i < n; i++) {
        accum += period_data[i] - ideal_period;
        tie_out[i] = accum;
    }
    return 0;
}

/* ======================================================================
 * L5: N-Period (Long-Term) Jitter
 *
 * For uncorrelated jitter: sigma_J(N) = sigma_J(1) * sqrt(N)
 * For correlated jitter (from low-frequency phase noise):
 *   sigma_J(N) = sigma_J(1) * N^alpha where alpha depends on noise type.
 *
 * Integration bandwidth scales: f_low = 1/(N*T), f_high unchanged.
 * ====================================================================== */

double jitter_n_period_rms(double period_jitter_rms, int n_periods)
{
    if (n_periods <= 0) return 0.0;
    return period_jitter_rms * sqrt((double)n_periods);
}

double jitter_n_period_from_pn(const phase_noise_spectrum_t *pn,
                                double carrier_hz,
                                double start_hz, double stop_hz,
                                int n_periods)
{
    /* For N-period jitter, the effective low-frequency cutoff is
     * reduced to f_low/N, capturing more phase noise. */
    double effective_start_hz = start_hz / (double)n_periods;
    if (effective_start_hz < 0.1) effective_start_hz = 0.1;
    return jitter_rms_time(pn, carrier_hz, effective_start_hz, stop_hz);
}

double jitter_long_term_floor(const phase_noise_spectrum_t *pn,
                               double carrier_hz,
                               double observation_time_s)
{
    /* Long-term jitter floor = TIE after observation_time.
     * f_low = 1/observation_time */
    double f_low = 1.0 / observation_time_s;
    double f_high = carrier_hz / 2.0;
    if (f_high > 100e6) f_high = 100e6;
    return jitter_tie_rms_from_pn(pn, carrier_hz, f_low, f_high);
}

/* ======================================================================
 * L5: Peak-to-Peak Jitter Estimation
 *
 * For Gaussian jitter: J_pp = alpha(BER) * J_rms
 *
 * BER = 0.5 * erfc( J_pp / (sqrt(8) * J_rms) )
 *
 * Q_ber = sqrt(2) * erfc_inv(2*BER)
 * J_pp = 2 * Q_ber * J_rms
 *
 * Common values:
 *   BER=1e-3  → Q=3.29,  J_pp = 6.58 * J_rms
 *   BER=1e-6  → Q=4.75,  J_pp = 9.50 * J_rms
 *   BER=1e-9  → Q=6.00,  J_pp = 12.0 * J_rms
 *   BER=1e-12 → Q=7.03,  J_pp = 14.1 * J_rms
 *   BER=1e-15 → Q=7.94,  J_pp = 15.9 * J_rms
 * ====================================================================== */

double jitter_rms_to_peak_peak(double rms_jitter, double ber_level)
{
    if (ber_level <= 0.0 || ber_level >= 0.5) return 0.0;

    /* Use approximation for Q_ber:
     * Q(BER) ≈ sqrt(-2*ln(sqrt(pi)*BER)) for BER < 1e-2
     * More accurate: use polynomial fit */
    double log_ber = log10(ber_level);
    double q_ber;

    /* Q_ber via piecewise linear interpolation in log10(BER) space.
     * Reference Q values (Q-function inverse):
     *   BER=1e-2 → Q=2.33, BER=1e-4 → Q=3.72, BER=1e-6 → Q=4.75
     *   BER=1e-8 → Q=5.61, BER=1e-10 → Q=6.36, BER=1e-12 → Q=7.03
     *   BER=1e-14 → Q=7.65, BER=1e-15 → Q=7.94
     */
    if (ber_level >= 1e-2) {
        q_ber = 2.33 + (log_ber + 2.0) * (3.72 - 2.33) / (-2.0);
    } else if (ber_level >= 1e-4) {
        q_ber = 3.72 + (log_ber + 4.0) * (4.75 - 3.72) / (-2.0);
    } else if (ber_level >= 1e-6) {
        q_ber = 4.75 + (log_ber + 6.0) * (5.61 - 4.75) / (-2.0);
    } else if (ber_level >= 1e-8) {
        q_ber = 5.61 + (log_ber + 8.0) * (6.36 - 5.61) / (-2.0);
    } else if (ber_level >= 1e-10) {
        q_ber = 6.36 + (log_ber + 10.0) * (7.03 - 6.36) / (-2.0);
    } else if (ber_level >= 1e-12) {
        q_ber = 7.03 + (log_ber + 12.0) * (7.65 - 7.03) / (-2.0);
    } else if (ber_level >= 1e-14) {
        q_ber = 7.65 + (log_ber + 14.0) * (7.94 - 7.65) / (-1.0);
    } else {
        q_ber = 7.94;
    }

    return 2.0 * q_ber * rms_jitter;
}

double jitter_peak_peak_from_pn(const phase_noise_spectrum_t *pn,
                                 double carrier_hz,
                                 double start_hz, double stop_hz,
                                 double ber_level)
{
    double rms_j = jitter_rms_time(pn, carrier_hz, start_hz, stop_hz);
    return jitter_rms_to_peak_peak(rms_j, ber_level);
}

/* ======================================================================
 * L5: Jitter Transfer Through PLL
 *
 * PLL can either attenuate or amplify jitter depending on its
 * loop bandwidth and peaking.
 *
 * J_out = J_in * |H(j*omega)|
 *
 * At frequencies near loop BW: peaking can amplify jitter.
 * ====================================================================== */

double jitter_transfer_pll_peaking(double input_jitter_rms,
                                    double peaking_db,
                                    double loop_bw_hz,
                                    double jitter_freq_hz)
{
    if (loop_bw_hz <= 0.0) return input_jitter_rms;

    double freq_ratio = jitter_freq_hz / loop_bw_hz;
    /* Simple second-order PLL transfer magnitude */
    double mag_sq = 1.0 / (1.0 + freq_ratio * freq_ratio);

    /* Add peaking near loop BW */
    if (freq_ratio > 0.1 && freq_ratio < 10.0) {
        double peaking_lin = pow(10.0, peaking_db / 20.0);
        mag_sq *= peaking_lin * peaking_lin;
    }

    return input_jitter_rms * sqrt(mag_sq);
}

/* ======================================================================
 * L5: Jitter Amplification Cascade
 *
 * For cascaded stages, uncorrelated jitter adds in quadrature.
 * Correlated jitter (from common supply, etc.) adds linearly.
 *
 * J_total^2 = Σ (J_k * G_k)^2  (uncorrelated assumption)
 * ====================================================================== */

double jitter_amplification_cascade(const double *stage_jitter,
                                     const double *stage_gain,
                                     size_t stages)
{
    if (!stage_jitter || !stage_gain || stages == 0) return 0.0;

    double sum_sq = 0.0;
    for (size_t i = 0; i < stages; i++) {
        double jitter_gained = stage_jitter[i] * stage_gain[i];
        sum_sq += jitter_gained * jitter_gained;
    }
    return sqrt(sum_sq);
}

/* ======================================================================
 * L5: Unit Interval Conversion
 * ====================================================================== */

double jitter_to_ui(double jitter_seconds, double bit_rate_bps)
{
    if (bit_rate_bps <= 0.0) return 0.0;
    double ui = 1.0 / bit_rate_bps;
    return jitter_seconds / ui;
}

double ui_to_jitter(double ui, double bit_rate_bps)
{
    if (bit_rate_bps <= 0.0) return 0.0;
    return ui / bit_rate_bps;
}

/* ======================================================================
 * L6: Eye Diagram Closure from Jitter
 *
 * Random jitter closes the eye diagram in both voltage and time.
 *
 * Eye width reduction: Delta_T = J_pp (at given BER)
 * Eye height reduction: proportional to RJ + DJ
 *
 * For an NRZ signal with rise time t_r:
 *   Eye height reduction ≈ 0.5 * J_pp / t_r
 * ====================================================================== */

double jitter_eye_closure_ui(double rms_jitter_ui, double ber_target)
{
    double j_pp = jitter_rms_to_peak_peak(rms_jitter_ui, ber_target);
    return j_pp; /* Eye closure in UI */
}

double jitter_eye_height_reduction(double rms_jitter_ui)
{
    /* Typical: RJ of 0.05 UI rms → ~0.7 UI eye height
     * (with 0.35 UI rise time assumption) */
    double j_pp = rms_jitter_ui * 14.0; /* BER=1e-12 */
    double t_rise_ui = 0.35;
    if (t_rise_ui <= 0.0) return 1.0;
    return fmin(1.0, j_pp / t_rise_ui);
}

double jitter_eye_width_reduction(double rms_jitter_ui,
                                   double unit_interval_s)
{
    (void)unit_interval_s;
    return 2.0 * rms_jitter_ui * 7.0; /* TJ at BER=1e-12 */
}

/* ======================================================================
 * L5: Bathtub Curve Q-Scale Analysis
 *
 * The bathtub curve plots BER vs sampling time offset.
 * On Q-scale (inverse normal CDF), RJ appears as straight line.
 * DJ causes deviation from linearity.
 *
 * Q(t) = sqrt(2) * erfc_inv(2*BER(t))
 * For pure RJ: Q(t) = (t - t0) / sigma  (linear)
 *
 * RJ = slope of Q-scale line
 * DJ = horizontal separation of extrapolated lines
 * ====================================================================== */

int jitter_bathtub_q_scale(const double *ber_levels, size_t n_bers,
                            const double *sampling_offsets_ui,
                            double *q_scale_out)
{
    if (!ber_levels || !sampling_offsets_ui || !q_scale_out || n_bers < 3)
        return -1;

    for (size_t i = 0; i < n_bers; i++) {
        double ber = ber_levels[i];
        if (ber <= 0.0 || ber >= 0.5) { q_scale_out[i] = 0.0; continue; }

        /* Q ≈ sqrt(2) * erfc_inv(2*BER)
         * Use approximation: Q ≈ 4.5 + log10(BER)/(−0.5) for BER < 1e-4 */
        q_scale_out[i] = -log10(ber);
    }
    return 0;
}

double jitter_extrapolate_ber(double rms_jitter_ui,
                               double sampling_offset_ui)
{
    /* Given RJ at sampling offset, estimate BER.
     * BER = 0.5 * erfc( (UI/2 - sampling_offset) / (sqrt(2) * RJ) ) */
    double arg = (0.5 - sampling_offset_ui) / (sqrt(2.0) * rms_jitter_ui);
    if (arg < 0.0) return 0.5;

    /* erfc approximation: erfc(x) ≈ exp(-x^2) / (x*sqrt(pi)) for x > 3 */
    double erfc_val;
    if (arg > 6.0) {
        erfc_val = exp(-arg * arg) / (arg * sqrt(M_PI));
    } else {
        /* Use complementary error function approximation */
        double t = 1.0 / (1.0 + 0.47047 * arg);
        double poly = t * (0.3480242 + t * (-0.0958798 + t * 0.7478556));
        erfc_val = poly * exp(-arg * arg);
    }

    return 0.5 * erfc_val;
}

/* ======================================================================
 * L6: Jitter Budget Totalization
 *
 * Combines random jitter (RJ) and deterministic jitter (DJ) components.
 *
 * Total Jitter (TJ) at BER:
 *   TJ(BER) = DJ_pp + 2 * Q_ber * RJ_rms
 *
 * DJ components: DCD, DDJ (ISI), PJ (periodic), BUJ (bounded uncorrelated)
 * RJ: Gaussian, adds in quadrature
 * ====================================================================== */

int jitter_budget_totalize(const jitter_budget_t *budget,
                            double ber_target,
                            double *tj_out,
                            double *rj_out,
                            double *dj_out)
{
    if (!budget || !tj_out || !rj_out || !dj_out) return -1;

    /* Random jitter (Gaussian, RMS addition) */
    double rj_total = budget->random_jitter_rms;
    *rj_out = rj_total;

    /* Deterministic jitter (peak-to-peak, linear addition) */
    double dj_total = budget->deterministic_jitter_pp
                    + budget->duty_cycle_distortion
                    + budget->data_dependent_jitter
                    + budget->periodic_jitter
                    + budget->crosstalk_jitter;
    *dj_out = dj_total;

    /* Q-factor for BER target */
    double q_ber;
    if (ber_target <= 1e-12)      q_ber = 7.03;
    else if (ber_target <= 1e-9)   q_ber = 6.00;
    else if (ber_target <= 1e-6)   q_ber = 4.75;
    else if (ber_target <= 1e-3)   q_ber = 3.29;
    else                           q_ber = 2.33;

    /* Total jitter: DJ + 2*Q*RJ */
    *tj_out = dj_total + 2.0 * q_ber * rj_total;

    return 0;
}
