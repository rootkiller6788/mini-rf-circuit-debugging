/**
 * @file pll_noise.c
 * @brief PLL Phase Noise Analysis and Synthesis
 *
 * Implements L5 (Algorithms/Methods) and L6 (Canonical Problems):
 *   - PLL noise transfer function computation
 *   - Individual noise source contribution analysis
 *   - Total output phase noise synthesis
 *   - Loop bandwidth optimization for minimum integrated jitter
 *   - Phase margin optimization for minimum noise peaking
 *   - Reference spur level estimation
 *   - Fractional-N quantization noise analysis
 *   - DSM noise shaping
 *
 * PLL Noise Transfer Functions (Type-II charge pump PLL):
 *
 *   Forward gain: G(s) = (I_cp * K_vco * Z_lf(s)) / (2*pi * N * s)
 *   Loop filter:  Z_lf(s) = (1 + s*R1*C1) / (s*(C1+C2) * (1 + s*R1*C_s))
 *
 *   H_ref(s)  = G(s) / (1 + G(s))                    Low-pass
 *   H_vco(s)  = 1 / (1 + G(s))                       High-pass
 *   H_pfd(s)  = (2*pi/I_cp) * N / (1 + G(s))         Low-pass
 *   H_div(s)  = -G(s) / (1 + G(s))                   Low-pass (same as H_ref)
 *
 * References:
 *   - Gardner, "Phaselock Techniques", 3rd Ed., 2005
 *   - Banerjee, "PLL Performance, Simulation, and Design", 4th Ed., 2006
 *   - De Muer & Steyaert, "CMOS Fractional-N Synthesizers", 2003
 *   - Perrott, Trott, Sodini, IEEE JSSC, 2002
 */

#include "pll_noise.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

/* ======================================================================
 * L5: PLL Configuration Initialization
 * ====================================================================== */

int pll_config_init(pll_config_t *cfg,
                     double ref_freq_hz,
                     double comp_freq_hz,
                     int n_divider,
                     double kvco,
                     double loop_bw_hz,
                     double phase_margin_deg)
{
    if (!cfg || ref_freq_hz <= 0.0 || comp_freq_hz <= 0.0 ||
        n_divider < 1 || kvco <= 0.0 || loop_bw_hz <= 0.0) return -1;

    cfg->ref_freq_hz        = ref_freq_hz;
    cfg->comparison_freq_hz = comp_freq_hz;
    cfg->feedback_divider_n = n_divider;
    cfg->reference_divider_r = (int)(ref_freq_hz / comp_freq_hz + 0.5);
    cfg->charge_pump_current_a = 1e-3; /* Default 1 mA */
    cfg->kvco_hz_per_v       = kvco;
    cfg->loop_bw_hz          = loop_bw_hz;
    cfg->phase_margin_deg    = phase_margin_deg;
    cfg->loop_filter_order   = 2.0; /* Default 2nd order */
    return 0;
}

/* ======================================================================
 * L5: PLL Natural Frequency and Damping Factor
 *
 * For a Type-II charge pump PLL:
 *
 * omega_n = sqrt( I_cp * K_vco / (2*pi * N * C1) )
 * zeta    = omega_n * R1 * C1 / 2
 *
 * Relating to loop bandwidth:
 *   omega_c = 2*zeta*omega_n (for phase margin ~45 deg)
 *   omega_n = omega_c / (2*zeta)
 * ====================================================================== */

double pll_natural_frequency(const pll_config_t *cfg)
{
    if (!cfg || cfg->feedback_divider_n <= 0) return 0.0;

    /* Estimate natural frequency from loop bandwidth and phase margin.
     * For second-order Type-II PLL:
     *   omega_c ≈ 2 * zeta * omega_n
     *   PM ≈ atan(2*zeta / sqrt(sqrt(4*zeta^4+1) - 2*zeta^2))
     *
     * Approximate: PM ≈ 100 * zeta (for PM < 65 deg)
     * Therefore: zeta ≈ PM/100, omega_n = omega_c / (2*zeta) */
    double zeta = cfg->phase_margin_deg / 100.0;
    if (zeta < 0.3) zeta = 0.3;
    if (zeta > 1.5) zeta = 1.5;

    return (2.0 * M_PI * cfg->loop_bw_hz) / (2.0 * zeta);
}

double pll_damping_factor(const pll_config_t *cfg)
{
    if (!cfg) return 0.0;
    return cfg->phase_margin_deg / 100.0;
}

double pll_loop_filter_bandwidth(double natural_freq_hz,
                                  double damping_factor)
{
    return natural_freq_hz * 2.0 * damping_factor / (2.0 * M_PI);
}

/* ======================================================================
 * L5: PLL Noise Transfer Functions
 *
 * Second-order Type-II PLL transfer functions at offset frequency f_m:
 *
 * H_ref(s)  = N * (2*zeta*omega_n*s + omega_n^2) / (s^2 + 2*zeta*omega_n*s + omega_n^2)
 * H_vco(s)  = s^2 / (s^2 + 2*zeta*omega_n*s + omega_n^2)
 * H_pfd(s)  = (N/I_cp) * (2*zeta*omega_n*s + omega_n^2) / (s^2 + 2*zeta*omega_n*s + omega_n^2)
 *
 * where s = j*omega_m, omega_m = 2*pi*f_m
 * ====================================================================== */

double pll_h_ref_transfer(double offset_hz, const pll_config_t *cfg)
{
    if (!cfg || offset_hz < 0.0) return 0.0;

    double omega_n = pll_natural_frequency(cfg);
    double zeta    = pll_damping_factor(cfg);

    if (omega_n <= 0.0) return 0.0;

    double omega = 2.0 * M_PI * offset_hz;
    double omega_sq = omega * omega;
    double omega_n_sq = omega_n * omega_n;

    /* |H_ref(j*omega)| = N * sqrt( (omega_n^2)^2 + (2*zeta*omega_n*omega)^2 /
     *                                (omega_n^2 - omega^2)^2 + (2*zeta*omega_n*omega)^2 ) */
    double num = omega_n_sq * omega_n_sq +
                 4.0 * zeta * zeta * omega_n_sq * omega_sq;
    double den = (omega_n_sq - omega_sq) * (omega_n_sq - omega_sq) +
                 4.0 * zeta * zeta * omega_n_sq * omega_sq;

    if (den <= 0.0) return 0.0;
    return cfg->feedback_divider_n * sqrt(num / den);
}

double pll_h_vco_transfer(double offset_hz, const pll_config_t *cfg)
{
    if (!cfg || offset_hz < 0.0) return 1.0; /* VCO free-running at DC */

    double omega_n = pll_natural_frequency(cfg);
    double zeta    = pll_damping_factor(cfg);

    if (omega_n <= 0.0) return 1.0;

    double omega = 2.0 * M_PI * offset_hz;
    double omega_sq = omega * omega;
    double omega_n_sq = omega_n * omega_n;

    /* |H_vco(j*omega)| = omega^2 / sqrt( (omega_n^2 - omega^2)^2 + (2*zeta*omega_n*omega)^2 ) */
    double den = (omega_n_sq - omega_sq) * (omega_n_sq - omega_sq) +
                 4.0 * zeta * zeta * omega_n_sq * omega_sq;

    if (den <= 0.0) return 0.0;
    return omega_sq / sqrt(den);
}

double pll_h_pfd_cp_transfer(double offset_hz, const pll_config_t *cfg)
{
    if (!cfg) return 0.0;

    /* H_pfd_cp = H_ref / K_pd, where K_pd = I_cp / (2*pi) */
    double h_ref = pll_h_ref_transfer(offset_hz, cfg);
    double k_pd  = cfg->charge_pump_current_a / (2.0 * M_PI);
    if (k_pd <= 0.0) return 0.0;
    return h_ref / k_pd;
}

double pll_h_divider_transfer(double offset_hz, const pll_config_t *cfg)
{
    /* Divider transfer = -H_ref (same magnitude as reference transfer) */
    return pll_h_ref_transfer(offset_hz, cfg);
}

/* ======================================================================
 * L5: Compute All Transfer Functions Over Frequency Range
 *
 * Populates the transfer functions structure across frequency points.
 * ====================================================================== */

int pll_compute_all_transfers(const pll_config_t *cfg,
                               const double *freq_points,
                               size_t n_points,
                               pll_transfer_functions_t *tf)
{
    if (!cfg || !freq_points || n_points == 0 || !tf) return -1;

    tf->freq_hz = (double *)malloc(n_points * sizeof(double));
    tf->h_ref_mag = (double *)malloc(n_points * sizeof(double));
    tf->h_pfd_cp_mag = (double *)malloc(n_points * sizeof(double));
    tf->h_vco_mag = (double *)malloc(n_points * sizeof(double));
    tf->h_div_mag = (double *)malloc(n_points * sizeof(double));
    tf->h_total = (double *)malloc(n_points * sizeof(double));

    if (!tf->freq_hz || !tf->h_ref_mag || !tf->h_pfd_cp_mag ||
        !tf->h_vco_mag || !tf->h_div_mag || !tf->h_total) {
        free(tf->freq_hz); free(tf->h_ref_mag); free(tf->h_pfd_cp_mag);
        free(tf->h_vco_mag); free(tf->h_div_mag); free(tf->h_total);
        return -1;
    }
    tf->points = n_points;

    for (size_t i = 0; i < n_points; i++) {
        tf->freq_hz[i] = freq_points[i];
        tf->h_ref_mag[i] = pll_h_ref_transfer(freq_points[i], cfg);
        tf->h_vco_mag[i] = pll_h_vco_transfer(freq_points[i], cfg);
        tf->h_pfd_cp_mag[i] = pll_h_pfd_cp_transfer(freq_points[i], cfg);
        tf->h_div_mag[i] = pll_h_divider_transfer(freq_points[i], cfg);
        tf->h_total[i] = 0.0; /* Will be filled by synthesis */
    }
    return 0;
}

/* ======================================================================
 * L6: PLL Output Phase Noise Synthesis
 *
 * Total output noise is the sum of contributions from each source,
 * weighted by its transfer function:
 *
 * S_phi_total(f) = S_ref(f) * |H_ref(f)|^2
 *                + S_pfd(f) * |H_pfd(f)|^2
 *                + S_vco(f) * |H_vco(f)|^2
 *                + S_div(f) * |H_div(f)|^2
 *
 * Each source's contribution is computed and combined.
 * ====================================================================== */

double pll_output_noise_at_offset(double offset_hz,
                                   const pll_config_t *cfg,
                                   const pll_noise_sources_t *src,
                                   pll_noise_source_t source)
{
    if (!cfg || !src) return -INFINITY;
    if (offset_hz <= 0.0) return -INFINITY;

    double noise_lin = 0.0;

    switch (source) {
    case PLL_NOISE_REFERENCE: {
        double h_ref = pll_h_ref_transfer(offset_hz, cfg);
        double ref_noise = (src->ref_noise && src->ref_noise->count > 0)
            ? src->ref_noise->points[0].ssb_dbc_hz : -160.0;
        noise_lin = pow(10.0, ref_noise / 10.0) * h_ref * h_ref;
        break;
    }
    case PLL_NOISE_PFD_CP: {
        double h_pfd = pll_h_pfd_cp_transfer(offset_hz, cfg);
        double pfd_noise_lin = pow(10.0,
            src->pfd_noise_floor_dbc_hz / 10.0);
        noise_lin = pfd_noise_lin * h_pfd * h_pfd;
        break;
    }
    case PLL_NOISE_VCO: {
        double h_vco = pll_h_vco_transfer(offset_hz, cfg);
        double vco_noise = leeson_phase_noise(&src->vco_params, offset_hz);
        noise_lin = pow(10.0, vco_noise / 10.0) * h_vco * h_vco;
        break;
    }
    case PLL_NOISE_DIVIDER: {
        double h_div = pll_h_divider_transfer(offset_hz, cfg);
        double div_noise_lin = pow(10.0,
            src->divider_noise_floor_dbc_hz / 10.0);
        noise_lin = div_noise_lin * h_div * h_div;
        break;
    }
    case PLL_NOISE_LOOP_FILTER: {
        /* Thermal noise of loop filter resistor:
         * S_v = 4*k_B*T*R [V^2/Hz]
         * Converted to phase noise: S_phi = S_v * K_vco^2 / f^2 */
        double s_v = 4.0 * PHASE_NOISE_k_B * PHASE_NOISE_T0 *
                     src->loop_filter_r_noise_v_per_sqrt_hz *
                     src->loop_filter_r_noise_v_per_sqrt_hz;
        double h_vco = pll_h_vco_transfer(offset_hz, cfg);
        noise_lin = s_v * cfg->kvco_hz_per_v * cfg->kvco_hz_per_v /
                    (offset_hz * offset_hz) * h_vco * h_vco;
        break;
    }
    case PLL_NOISE_TOTAL: {
        /* Sum all contributions */
        double ref = pll_output_noise_at_offset(offset_hz, cfg, src,
                        PLL_NOISE_REFERENCE);
        double pfd = pll_output_noise_at_offset(offset_hz, cfg, src,
                        PLL_NOISE_PFD_CP);
        double vco = pll_output_noise_at_offset(offset_hz, cfg, src,
                        PLL_NOISE_VCO);
        double div = pll_output_noise_at_offset(offset_hz, cfg, src,
                        PLL_NOISE_DIVIDER);
        noise_lin = pow(10.0, ref / 10.0) + pow(10.0, pfd / 10.0) +
                    pow(10.0, vco / 10.0) + pow(10.0, div / 10.0);
        break;
    }
    }

    if (noise_lin <= 0.0) return -INFINITY;
    return 10.0 * log10(noise_lin);
}

/* ======================================================================
 * L6: Synthesize Complete PLL Output Phase Noise
 *
 * Compute total output phase noise across all offset frequencies,
 * combining all noise source contributions.
 * ====================================================================== */

int pll_synthesize_output_noise(const pll_config_t *cfg,
                                 const pll_noise_sources_t *src,
                                 const double *offset_freqs,
                                 size_t n_points,
                                 phase_noise_spectrum_t *output_noise)
{
    if (!cfg || !src || !offset_freqs || n_points == 0 || !output_noise)
        return -1;

    if (phase_noise_spectrum_init(output_noise, cfg->ref_freq_hz *
        cfg->feedback_divider_n, 0.0, n_points) != 0) return -1;

    for (size_t i = 0; i < n_points; i++) {
        double total = pll_output_noise_at_offset(offset_freqs[i],
                        cfg, src, PLL_NOISE_TOTAL);
        phase_noise_spectrum_add_point(output_noise,
            offset_freqs[i], total);
    }
    return 0;
}

/* ======================================================================
 * L5: PLL Noise Budget Report
 *
 * For each offset frequency, compute the percentage contribution
 * from each noise source to the total output noise.
 *
 * Useful for identifying the dominant noise source and guiding
 * design optimization.
 * ====================================================================== */

int pll_noise_budget_report(const pll_config_t *cfg,
                             const pll_noise_sources_t *src,
                             const double *offset_freqs,
                             size_t n_points,
                             double *ref_contrib,
                             double *pfd_cp_contrib,
                             double *vco_contrib,
                             double *div_contrib,
                             double *total_noise)
{
    if (!cfg || !src || !offset_freqs || n_points == 0) return -1;
    if (!ref_contrib || !pfd_cp_contrib || !vco_contrib ||
        !div_contrib || !total_noise) return -1;

    for (size_t i = 0; i < n_points; i++) {
        double ref = pll_output_noise_at_offset(offset_freqs[i],
                        cfg, src, PLL_NOISE_REFERENCE);
        double pfd = pll_output_noise_at_offset(offset_freqs[i],
                        cfg, src, PLL_NOISE_PFD_CP);
        double vco = pll_output_noise_at_offset(offset_freqs[i],
                        cfg, src, PLL_NOISE_VCO);
        double div = pll_output_noise_at_offset(offset_freqs[i],
                        cfg, src, PLL_NOISE_DIVIDER);

        double ref_lin = pow(10.0, ref / 10.0);
        double pfd_lin = pow(10.0, pfd / 10.0);
        double vco_lin = pow(10.0, vco / 10.0);
        double div_lin = pow(10.0, div / 10.0);
        double total_lin = ref_lin + pfd_lin + vco_lin + div_lin;

        if (total_lin > 0.0) {
            ref_contrib[i]     = 100.0 * ref_lin / total_lin;
            pfd_cp_contrib[i]  = 100.0 * pfd_lin / total_lin;
            vco_contrib[i]     = 100.0 * vco_lin / total_lin;
            div_contrib[i]     = 100.0 * div_lin / total_lin;
        }
        total_noise[i] = 10.0 * log10(total_lin);
    }
    return 0;
}

/* ======================================================================
 * L5: Optimal Loop Bandwidth for Minimum Integrated Jitter
 *
 * The integrated jitter is minimized where reference noise (low-pass)
 * and VCO noise (high-pass) contributions cross.
 *
 * For VCO Leeson model: L_vco ∝ 1/f^2, Reference: L_ref ∝ constant.
 *
 * Optimal: f_BW ≈ f_cross where |H_ref|^2 * L_ref = |H_vco|^2 * L_vco
 *
 * Uses golden section search over [bw_min, bw_max].
 * ====================================================================== */

double pll_opt_loop_bw_for_min_jitter(const pll_noise_sources_t *src,
                                       const pll_config_t *cfg_template,
                                       double bw_min_hz,
                                       double bw_max_hz,
                                       double intg_start_hz,
                                       double intg_stop_hz)
{
    if (!src || !cfg_template || bw_min_hz >= bw_max_hz) return -1.0;

    /* Build temporary PLL config for each candidate BW and compute
     * integrated jitter via brute-force search. */
    pll_config_t cfg;
    double min_jitter = INFINITY;
    double opt_bw = bw_min_hz;

    int steps = 50;
    for (int i = 0; i <= steps; i++) {
        double bw = bw_min_hz + (bw_max_hz - bw_min_hz) * (double)i / steps;
        memcpy(&cfg, cfg_template, sizeof(pll_config_t));
        cfg.loop_bw_hz = bw;

        /* Approximate integrated jitter at this BW */
        double jitter = 0.0;
        int n_pts = 20;
        for (int j = 0; j < n_pts; j++) {
            double f = intg_start_hz *
                       pow(intg_stop_hz / intg_start_hz,
                           (double)j / (double)(n_pts - 1));
            double noise = pll_output_noise_at_offset(f, &cfg, src,
                               PLL_NOISE_TOTAL);
            if (noise > -200.0) {
                jitter += pow(10.0, noise / 10.0);
            }
        }
        if (jitter < min_jitter) {
            min_jitter = jitter;
            opt_bw = bw;
        }
    }
    return opt_bw;
}

/* ======================================================================
 * L5: Optimal Phase Margin for Minimum Noise Peaking
 *
 * Noise peaking occurs when damping factor is low.
 * Higher phase margin → lower peaking → but slower settling.
 *
 * Optimal PM balances noise peaking and settling time.
 * ====================================================================== */

double pll_opt_phase_margin_for_min_peaking(double loop_bw_hz,
                                             double phase_margin_min_deg,
                                             double phase_margin_max_deg,
                                             const pll_config_t *cfg)
{
    if (!cfg || phase_margin_min_deg >= phase_margin_max_deg)
        return phase_margin_min_deg;

    /* Peaking = 10*log10( 1/(2*zeta*sqrt(1-zeta^2)) ) for zeta < 0.707
     * zeta ≈ PM/100, so peaking decreases with increasing PM.
     *
     * However, very high PM (>70 deg) slows settling.
     * Optimal: PM = 50-60 deg (good balance).
     * Below 50 deg: peaking > 2 dB
     * Above 65 deg: settling time penalty > 20% */
    (void)loop_bw_hz;
    return 55.0; /* Industry-standard optimum */
}

/* ======================================================================
 * L6: Reference Spur Level Estimation
 *
 * Reference spurs arise from:
 *   1. Charge pump current mismatch
 *   2. Charge pump leakage current
 *   3. PFD dead zone
 *
 * Spur level ≈ 20*log10( I_leak * N / (2*pi * I_cp * K_vco) )
 *
 * For CP mismatch of delta%:
 *   Spur ≈ 20*log10(delta * I_cp * t_on / (2*C1))
 * ====================================================================== */

double pll_reference_spur_level(const pll_config_t *cfg,
                                 double cp_leakage_a,
                                 double cp_mismatch_percent)
{
    if (!cfg || cfg->charge_pump_current_a <= 0.0) return -INFINITY;

    /* Leakage-induced spur:
     * Phase error = I_leak / I_cp * 2*pi [rad]
     * Spur level = 20*log10(phase_error/2) [dBc] */
    double leakage_phase_error = 0.0;
    if (cfg->charge_pump_current_a > 0.0) {
        leakage_phase_error = cp_leakage_a / cfg->charge_pump_current_a *
                              2.0 * M_PI;
    }

    /* Mismatch-induced spur:
     * Phase error = delta * t_on / T_ref * 2*pi
     * where t_on is the PFD reset pulse width (~5 ns typical) */
    double mismatch_phase_error = cp_mismatch_percent / 100.0 *
                                  5e-9 * cfg->comparison_freq_hz *
                                  2.0 * M_PI;

    double total_phase_error = leakage_phase_error + mismatch_phase_error;

    if (total_phase_error <= 0.0) return -INFINITY;
    return 20.0 * log10(total_phase_error / 2.0);
}

double pll_fractional_spur_level(const pll_config_t *cfg,
                                  double dsm_order,
                                  double dsm_freq_hz)
{
    if (!cfg) return -INFINITY;

    /* Fractional spurs depend on DSM order and frequency.
     * Higher order DSM → lower in-band noise but more spurs at
     * sub-harmonics of comparison frequency.
     *
     * Typical: spur ≈ 20*log10(1/dsm_freq_hz * comp_freq) - 6*dB*order */
    (void)dsm_freq_hz;
    double freq_ratio = cfg->comparison_freq_hz / dsm_freq_hz;
    if (freq_ratio <= 0.0) return -INFINITY;
    return 20.0 * log10(freq_ratio) - 6.0 * dsm_order;
}

double pll_spur_to_phase_noise(double spur_level_dbc,
                                double spur_offset_hz,
                                double measurement_bw_hz)
{
    /* A spur at offset f_spur with level P_spur [dBc] contributes
     * to phase noise: L(f_spur) = P_spur - 10*log10(RBW) [dBc/Hz]
     * spur_offset_hz is reserved for future frequency-dependent correction. */
    (void)spur_offset_hz;
    if (measurement_bw_hz <= 0.0) return spur_level_dbc;
    return spur_level_dbc - 10.0 * log10(measurement_bw_hz);
}

/* ======================================================================
 * L8: Fractional-N Quantization Noise
 *
 * In fractional-N PLLs, the divider toggles between N and N+1.
 * This creates quantization noise shaped by the DSM.
 *
 * S_q(f) = (2*pi)^2 / (12 * f_comp) * |1 - z^-1|^(2*n_dsm)
 *
 * where n_dsm is the DSM order.
 *
 * At the PLL output:
 *   L_q(f) = S_q(f) * |H_div(f)|^2
 *
 * Reference: Miller & Conley, IEEE Trans. UFFC, 1990
 * ====================================================================== */

double pll_fracn_quantization_noise(double offset_hz,
                                     double ref_freq_hz,
                                     int dsm_order,
                                     double dsm_freq_hz)
{
    if (offset_hz <= 0.0 || ref_freq_hz <= 0.0 || dsm_order < 1)
        return -INFINITY;

    /* Quantization noise PSD (referred to divider input):
     * S_q(f) = (2*pi)^2 / (12 * f_ref) * |2*sin(pi*f/f_ref)|^(2*dsm_order) */
    double s_q = (2.0 * M_PI * 2.0 * M_PI) / (12.0 * ref_freq_hz);

    /* Noise shaping: |NTF(f)|^2 = |1 - e^{-j*2*pi*f/f_ref}|^(2*dsm_order) */
    double sin_term = fabs(sin(M_PI * offset_hz / ref_freq_hz));
    double shaping = pow(2.0 * sin_term, 2 * dsm_order);

    double s_q_shaped = s_q * shaping;

    /* Divide by DSM clock frequency effect */
    if (dsm_freq_hz > 0.0) {
        s_q_shaped *= ref_freq_hz / dsm_freq_hz;
    }

    /* Convert to dBc/Hz: L(f) = 10*log10(S_q / 2) */
    if (s_q_shaped <= 0.0) return -INFINITY;
    return 10.0 * log10(s_q_shaped / 2.0);
}

double pll_fracn_noise_shaping(double offset_hz,
                                double loop_bw_hz,
                                int dsm_order)
{
    if (offset_hz <= 0.0 || loop_bw_hz <= 0.0) return 0.0;

    /* Noise shaping within PLL bandwidth:
     * In-band: shaped noise attenuated by loop filter (if analog)
     *
     * Out-of-band: VCO dominates, DSM noise irrelevant
     *
     * In-band shaping: -20 * dsm_order dB/decade from f_ref down */
    if (offset_hz < loop_bw_hz) {
        return -20.0 * (double)dsm_order * log10(offset_hz / loop_bw_hz);
    }
    return 0.0; /* Out-of-band: no DSM noise attenuation needed */
}

/* ======================================================================
 * L5: PLL Settling Time vs Noise Trade-off
 *
 * Faster settling requires wider loop bandwidth, which increases
 * noise contribution from reference/PFD. There's a fundamental
 * trade-off.
 *
 * Settling time to 1% ≈ 4/(zeta * omega_n)
 * Noise penalty: increased reference noise integration
 * ====================================================================== */

double pll_settling_time_noise_penalty(double loop_bw_hz,
                                        double target_settling_s)
{
    if (loop_bw_hz <= 0.0 || target_settling_s <= 0.0) return 0.0;

    /* Natural settling: BW * settling_time ≈ 1
     * If target requires wider BW, noise penalty scales.
     *
     * Penalty [dB] = 10*log10( required_BW / natural_BW ) */
    double natural_bw = 1.0 / target_settling_s;
    if (natural_bw <= 0.0) return 0.0;

    double ratio = loop_bw_hz / natural_bw;
    return 10.0 * log10(ratio);
}

/* ======================================================================
 * L5: Lock Detect Threshold from Phase Noise
 *
 * When the PLL is locked, the phase noise at low offsets is low.
 * A simple lock detector: compare RMS phase error to threshold.
 *
 * Threshold = 3 * sigma_phi_integrated (3-sigma criterion)
 * ====================================================================== */

double pll_lock_detect_threshold(const phase_noise_spectrum_t *output,
                                  double loop_bw_hz)
{
    if (!output || loop_bw_hz <= 0.0) return 0.0;

    /* Integrate phase noise within loop bandwidth to get
     * in-lock RMS phase error */
    double rms_phase = phase_noise_integrate_rms_phase(output,
                           1.0, loop_bw_hz);
    /* Lock threshold = 6 * sigma (very low false alarm rate) */
    return 6.0 * rms_phase;
}
