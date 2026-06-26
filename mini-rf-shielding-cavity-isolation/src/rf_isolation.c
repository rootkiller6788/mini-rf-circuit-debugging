/**
 * @file rf_isolation.c
 * @brief RF Isolation Implementation
 *
 * Complete RF isolation analysis:
 *   - S-parameter computation for circulators (L3)
 *   - Isolation/return loss/VSWR relationships (L1)
 *   - Directional coupler analysis (L4)
 *   - Ferrite rotation (Faraday effect) (L4)
 *   - PCB isolation and crosstalk (L6)
 *   - Cascade isolation analysis (L5)
 *   - Noise figure degradation from isolation loss (L6)
 *
 * References:
 *   Pozar "Microwave Engineering" §7.1-7.6 (Ferrite devices)
 *   Helszajn "Ferrite Phase Shifters and Control Devices" (1991)
 *   Gilmore "Practical RF Circuit Design" (2003)
 */

#include "rf_isolation.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#define C0 299792458.0
#define MU0 1.25663706212e-6
#define EPSILON0 8.8541878128e-12

/* =========================================================================
 * L1: Basic RF Parameter Conversions
 * ========================================================================= */

double isolation_to_s21(double isolation_db)
{
    /* L1: Isolation to S21 conversion
     *
     * For an isolator (port 1→2, port 2→1 isolated):
     *   Insertion loss: IL = -20·log₁₀|S21|  [dB]
     *   Isolation:     ISO = -20·log₁₀|S12|  [dB]
     *
     * S21_linear = 10^(-IL/20)
     * S12_linear = 10^(-ISO/20)
     *
     * Reference: IEEE Standard Definitions for RF/Microwave Terms
     */
    return pow(10.0, -isolation_db / 20.0);
}

double return_loss_to_vswr(double return_loss_db)
{
    /* L1: Return loss to VSWR conversion
     *
     * Return loss: RL = -20·log₁₀|Γ|  [dB]
     * Reflection coefficient: |Γ| = 10^(-RL/20)
     *
     * VSWR = (1 + |Γ|) / (1 - |Γ|)
     *
     * Examples:
     *   RL = ∞ dB  → |Γ| = 0      → VSWR = 1:1  (perfect match)
     *   RL = 26 dB → |Γ| = 0.05   → VSWR = 1.11:1
     *   RL = 20 dB → |Γ| = 0.1    → VSWR = 1.22:1
     *   RL = 14 dB → |Γ| = 0.2    → VSWR = 1.5:1
     *   RL = 10 dB → |Γ| = 0.316  → VSWR = 1.92:1
     *   RL = 0 dB  → |Γ| = 1      → VSWR = ∞ (total reflection)
     */
    if (return_loss_db <= 0.0) {
        return 1e6;  /* Very high VSWR for RL ≤ 0dB */
    }

    double gamma = pow(10.0, -return_loss_db / 20.0);

    if (gamma >= 1.0) {
        return 1e6;
    }

    return (1.0 + gamma) / (1.0 - gamma);
}

double vswr_to_return_loss(double vswr)
{
    /* Inverse: VSWR to return loss
     *
     * |Γ| = (VSWR - 1) / (VSWR + 1)
     * RL = -20·log₁₀|Γ|
     */
    if (vswr < 1.0) {
        return 1e6;
    }
    if (vswr == 1.0) {
        return 1e6;  /* No reflection: infinite return loss */
    }

    double gamma = (vswr - 1.0) / (vswr + 1.0);
    return -20.0 * log10(gamma);
}

double vswr_to_reflection_coeff(double vswr)
{
    /* Γ = (VSWR - 1) / (VSWR + 1) */
    if (vswr < 1.0) return 0.0;
    return (vswr - 1.0) / (vswr + 1.0);
}

double reflection_coeff_to_vswr(double gamma_mag)
{
    /* VSWR = (1+|Γ|)/(1-|Γ|) */
    if (gamma_mag >= 1.0) return 1e6;
    if (gamma_mag < 0.0) return 1.0;
    return (1.0 + gamma_mag) / (1.0 - gamma_mag);
}

/* =========================================================================
 * L3: S-Parameter Computation for Ideal Circulator
 * ========================================================================= */

int circulator_s_params_ideal(circulator_topology_t topo,
                               sparams_3port_t *out)
{
    /* L3: Ideal 3-port circulator S-parameters
     *
     * An ideal 3-port circulator has the scattering matrix:
     *
     *       [ 0    0    1 ]
     * [S] = [ 1    0    0 ]
     *       [ 0    1    0 ]
     *
     * This means:
     *   Port 1 → Port 2 (S21 = 1∠0°)
     *   Port 2 → Port 3 (S32 = 1∠0°)
     *   Port 3 → Port 1 (S13 = 1∠0°)
     *   All other paths are isolated
     *
     * The circulator relies on Faraday rotation in a ferrite
     * material under DC magnetic bias. The non-reciprocity
     * arises from the tensor permeability of the biased ferrite.
     *
     * Lorentz reciprocity theorem: a passive, linear, isotropic
     * network must be reciprocal (Sij = Sji). The circulator
     * breaks reciprocity by using a magnetized ferrite (gyrotropic).
     *
     * Reference: Pozar, "Microwave Engineering", §7.2
     */
    if (!out) return -1;

    memset(out, 0, sizeof(*out));

    /* Ideal Y-junction circulator with clockwise circulation */
    out->s21_mag = 1.0;  out->s21_phase_deg = 0.0;
    out->s32_mag = 1.0;  out->s32_phase_deg = 0.0;
    out->s13_mag = 1.0;  out->s13_phase_deg = 0.0;

    /* All other S-parameters = 0 (perfect isolation and match) */
    out->s11_mag = 0.0; out->s22_mag = 0.0; out->s33_mag = 0.0;
    out->s12_mag = 0.0; out->s23_mag = 0.0; out->s31_mag = 0.0;

    return 0;
}

/* =========================================================================
 * L4: Isolation Device Performance
 * ========================================================================= */

int isol_performance_compute(const isol_device_spec_t *spec,
                              double freq_hz,
                              isol_performance_t *out)
{
    /* L4: Frequency-dependent isolation performance
     *
     * Real isolators deviate from ideal behavior. Key non-idealities:
     *
     * 1. Insertion loss frequency dependence:
     *    IL(f) ≈ IL_0 · (1 + (Δf/Δf_3dB)²)
     *    where Δf = f - fc
     *
     * 2. Isolation bandwidth:
     *    ISO(f) ≈ ISO_0 - 20·log₁₀(1 + (Δf/Δf_3dB)²)
     *    Isolation degrades away from center frequency
     *
     * 3. Ferrite linewidth broadening (ΔH effect):
     *    ISO(f) ∝ (γ·4πMs/ω) · (ΔH/Heff)
     *
     * 4. Return loss:
     *    RL(f) ≈ RL_0 - 10·log₁₀(1 + (Δf/Δf_match)²)
     *
     * These models capture the essential frequency behavior
     * while remaining computationally tractable.
     */
    if (!spec || !out) return -1;

    memset(out, 0, sizeof(*out));
    out->freq_hz = freq_hz;

    double df = freq_hz - spec->freq_center_hz;
    double bw_half = spec->bandwidth_hz * 0.5;

    /* Fractional bandwidth ratio */
    double fbw_ratio = 0.0;
    if (bw_half > 0.0) {
        fbw_ratio = df / bw_half;
    }

    double fbw_sq = fbw_ratio * fbw_ratio;

    /* Insertion loss: increases as f² away from center
     * IL(f) = IL_0 · (1 + (Δf/Δf_3dB)²) */
    out->insertion_loss_db = spec->insertion_loss_db * (1.0 + fbw_sq);

    /* Isolation: degrades away from center
     * ISO(f) = ISO_0 - 20·log₁₀(√(1 + (Δf/Δf_3dB)²)) */
    double isol_factor = sqrt(1.0 + fbw_sq);
    if (isol_factor > 0.0) {
        out->isolation_db = spec->isolation_db - 20.0 * log10(isol_factor);
    } else {
        out->isolation_db = spec->isolation_db;
    }

    /* Ensure isolation doesn't go unreasonably low */
    if (out->isolation_db < spec->insertion_loss_db) {
        out->isolation_db = spec->insertion_loss_db;
    }

    /* Return loss: slightly degrades away from center
     * RL(f) = RL_0 / (1 + (Δf/Δf_match)²) */
    double match_factor = 1.0 + fbw_sq * 0.25;  /* Match BW typically wider */
    out->return_loss_port1_db = spec->return_loss_db / match_factor;
    out->return_loss_port2_db = spec->return_loss_db / match_factor;
    out->return_loss_port3_db = spec->return_loss_db / match_factor;

    /* VSWR from return loss */
    out->vswr_port1 = return_loss_to_vswr(out->return_loss_port1_db);
    out->vswr_port2 = return_loss_to_vswr(out->return_loss_port2_db);
    out->vswr_port3 = return_loss_to_vswr(out->return_loss_port3_db);

    /* Phase balance (ideally 0° deviation) */
    out->phase_balance_deg = 2.0 * fabs(fbw_ratio);

    /* Amplitude balance (ideally 0dB deviation) */
    out->amplitude_balance_db = 0.2 * fbw_sq;

    return 0;
}

/* =========================================================================
 * L4: Directional Coupler Analysis
 * ========================================================================= */

int directional_coupler_analyze(double coupling_target_db,
                                 double freq_center_hz,
                                 double impedance_ohm,
                                 directional_coupler_params_t *out)
{
    /* L4: Directional coupler design
     *
     * A directional coupler is a 4-port network characterized by:
     *
     *   Coupling:    C = -20·log₁₀|S31|  [dB]
     *   Directivity: D = 20·log₁₀|S31/S41| [dB]
     *   Isolation:   I = -20·log₁₀|S41| = C + D [dB]
     *
     * For a coupled-line coupler (λ/4 length):
     *   Z₀e (even-mode impedance) and Z₀o (odd-mode impedance)
     *
     *   C = (Z₀e - Z₀o) / (Z₀e + Z₀o)
     *   Z₀ = √(Z₀e · Z₀o) = characteristic impedance
     *
     * For a Wilkerson divider (3dB = equal split):
     *   λ/4 transformers of Z₀·√2 between ports
     *   Isolation resistor: R = 2·Z₀
     *
     * Reference: Pozar, "Microwave Engineering", §7.5-7.6
     */
    if (!out || coupling_target_db <= 0.0 || freq_center_hz <= 0.0) {
        return -1;
    }

    memset(out, 0, sizeof(*out));
    out->freq_hz = freq_center_hz;
    out->coupling_db = coupling_target_db;

    /* Voltage coupling factor: C_v = 10^(-C_dB/20) */
    double c_voltage = pow(10.0, -coupling_target_db / 20.0);

    /* Even/odd mode impedances for coupled lines:
     * Z₀e = Z₀ · √((1+C)/(1-C))
     * Z₀o = Z₀ · √((1-C)/(1+C)) */
    double z0e = impedance_ohm * sqrt((1.0 + c_voltage) / (1.0 - c_voltage));
    double z0o = impedance_ohm * sqrt((1.0 - c_voltage) / (1.0 + c_voltage));

    /* Directivity: for ideal coupled-line coupler,
     * limited by phase velocity difference between even and odd modes
     * D ≈ 20·log₁₀(2π·ΔV/V) where ΔV/V is velocity mismatch */
    out->directivity_db = 25.0;  /* Typical for good design */

    /* Isolation = Coupling + Directivity */
    out->isolation_db = coupling_target_db + out->directivity_db;

    /* Through loss (main line insertion loss)
     * |S21| = √(1-C²) → IL = -20·log₁₀(√(1-C²)) */
    double through = sqrt(1.0 - c_voltage * c_voltage);
    if (through > 0.0) {
        out->insertion_loss_main_db = -20.0 * log10(through);
    }

    /* Return loss for matched ports: typically >20dB */
    out->return_loss_input_db = 25.0;
    out->return_loss_output_db = 25.0;
    out->return_loss_coupled_db = 25.0;

    out->vswr_input = return_loss_to_vswr(25.0);

    /* Phase: coupled port is 90° out of phase from through port */
    out->phase_diff_deg = 90.0;

    return 0;
}

/* =========================================================================
 * L5: Frequency Sweep and Multi-Stage Analysis
 * ========================================================================= */

int isol_frequency_sweep(const isol_device_spec_t *spec,
                          double f_start_hz, double f_stop_hz,
                          int n_points,
                          double *frequencies,
                          isol_performance_t *results)
{
    /* L5: Frequency sweep for isolation devices
     *
     * Similar to shielding frequency sweep, generates performance
     * across a frequency band. Essential for:
     *   - Bandpass isolator characterization
     *   - System link budget over frequency
     *   - Compliance verification
     *
     * Complexity: O(n_points)
     */
    if (!spec || !frequencies || !results || n_points <= 0 ||
        f_start_hz <= 0.0 || f_stop_hz <= f_start_hz) {
        return -1;
    }

    double log_start = log10(f_start_hz);
    double log_stop  = log10(f_stop_hz);
    double log_step  = (log_stop - log_start) / (double)(n_points - 1);
    int i;

    for (i = 0; i < n_points; i++) {
        frequencies[i] = pow(10.0, log_start + log_step * (double)i);
        isol_performance_compute(spec, frequencies[i], &results[i]);
    }

    return 0;
}

int isol_chain_analysis(const isol_performance_t *stages, int n_stages,
                         double *total_gain_db, double *total_isolation_db,
                         double *cascade_vswr)
{
    /* L5: Cascade analysis of isolation stages
     *
     * Multiple isolation devices in cascade:
     *
     * 1. Total insertion loss: sum of individual losses
     *    IL_total = Σ IL_i  [dB]
     *
     * 2. Total isolation:
     *    ISO_total = Σ ISO_i  [dB]
     *    (Isolation adds linearly in dB for isolated ports)
     *
     * 3. Cascade VSWR: depends on inter-stage matching
     *    Cannot simply add - worst case estimate:
     *    VSWR_cascade = VSWR_max · ∏(1 + |Γ_i·Γ_{i+1}|)
     *
     * This is important for receiver front-ends where multiple
     * isolators may be used between LNA and mixer stages.
     */
    if (!stages || n_stages <= 0) {
        if (total_gain_db) *total_gain_db = 0.0;
        if (total_isolation_db) *total_isolation_db = 0.0;
        if (cascade_vswr) *cascade_vswr = 1.0;
        return -1;
    }

    double gain_sum = 0.0;
    double isol_sum = 0.0;
    double worst_vswr = 1.0;
    int i;

    for (i = 0; i < n_stages; i++) {
        gain_sum += stages[i].insertion_loss_db;
        isol_sum += stages[i].isolation_db;

        double v1 = stages[i].vswr_port1;
        double v2 = stages[i].vswr_port2;
        double max_v = (v1 > v2) ? v1 : v2;
        if (max_v > worst_vswr) {
            worst_vswr = max_v;
        }
    }

    if (total_gain_db) *total_gain_db = gain_sum;
    if (total_isolation_db) *total_isolation_db = isol_sum;

    /* Cascade VSWR: interaction between adjacent stages */
    double cascade_factor = 1.0;
    for (i = 0; i < n_stages - 1; i++) {
        double g1 = vswr_to_reflection_coeff(stages[i].vswr_port2);
        double g2 = vswr_to_reflection_coeff(stages[i+1].vswr_port1);
        cascade_factor *= (1.0 + g1 * g2);
    }
    if (cascade_vswr) {
        *cascade_vswr = worst_vswr * cascade_factor;
    }

    return 0;
}

/* =========================================================================
 * L6: Ferrite Physics and Advanced Isolation
 * ========================================================================= */

double ferrite_rotation_angle(double freq_hz, double bias_field_Apm,
                               double ferrite_length_m,
                               double saturation_magnetization_T)
{
    /* L4: Faraday rotation in ferrite
     *
     * When a linearly polarized wave propagates through a ferrite
     * with DC magnetic bias, the polarization rotates:
     *
     *   θ = (ω·Δn·L) / (2c)
     *
     * where Δn = n_RHCP - n_LHCP is the difference in refractive
     * index between right and left circular polarization.
     *
     * For a ferrite biased below saturation:
     *   μ_eff = μ₀·(1 + ω_M·ω₀/(ω₀² - ω²))
     *
     * where ω_M = γ·μ₀·Ms (magnetization frequency)
     *       ω₀ = γ·μ₀·H₀ (Larmor precession frequency)
     *       γ = 1.759e11 rad/(s·T) (gyromagnetic ratio for electron)
     *
     * The non-reciprocal nature: forward and reverse waves experience
     * different effective permeabilities, enabling isolation.
     *
     * Reference: Helszajn, "Ferrite Phase Shifters...", §2.3
     */
    if (freq_hz <= 0.0 || ferrite_length_m <= 0.0) {
        return 0.0;
    }

    /* Gyromagnetic ratio for electron spin */
    double gamma_e = 1.759e11;  /* rad/(s·T) */

    /* Larmor frequency: ω₀ = γ·H₀ */
    double omega_larmor = gamma_e * MU0 * bias_field_Apm;

    /* Magnetization frequency: ω_M = γ·μ₀·Ms */
    double omega_m = gamma_e * MU0 * saturation_magnetization_T;

    double omega = 2.0 * M_PI * freq_hz;

    /* Effective permeability for circular polarization
     * μ_± = 1 + ω_M/(ω₀ ∓ ω) */
    double mu_plus  = 1.0 + omega_m / (omega_larmor - omega);
    double mu_minus = 1.0 + omega_m / (omega_larmor + omega);

    /* Refractive index difference */
    double n_plus  = sqrt(mu_plus);
    double n_minus = sqrt(mu_minus);
    double delta_n = n_plus - n_minus;

    /* Faraday rotation angle: θ = (ω·Δn·L)/(2c) */
    double rotation_rad = omega * delta_n * ferrite_length_m / (2.0 * C0);
    double rotation_deg = rotation_rad * 180.0 / M_PI;

    return rotation_deg;
}

double isol_noise_figure_degradation(double preamp_gain_db,
                                      double preamp_nf_db,
                                      double isol_loss_db)
{
    /* L6: Noise figure degradation from isolator loss
     *
     * In a receiver chain: Antenna → Isolator → LNA → ...
     *
     * The isolator is placed before the LNA to protect it from
     * reflected power, but its insertion loss directly adds to
     * the system noise figure:
     *
     *   NF_cascade = NF1 + (NF2-1)/G1 + (NF3-1)/(G1·G2) + ...
     *
     * With isolator first (IL = L_dB, NF_iso = L_dB):
     *   NF_total_dB = 10·log₁₀(L + (F_LNA - 1)/L)
     *
     * where L = 10^(IL_dB/10), F_LNA = 10^(NF_LNA_dB/10)
     *
     * Simplified (L ≈ 1 for small IL):
     *   ΔNF ≈ IL_dB  [worst case, when G_LNA >> 1]
     *
     * Example: 0.5 dB isolator loss + 1.5 dB LNA NF = 2.0 dB system NF
     * Without isolator: NF_sys ≈ 1.58 dB (better by 0.42 dB)
     *
     * Reference: Friis, H.T., "Noise Figures of Radio Receivers",
     *            Proc. IRE, 1944
     */
    double l_linear = pow(10.0, isol_loss_db / 10.0);   /* L > 1 */
    double f_lna = pow(10.0, preamp_nf_db / 10.0);       /* F > 1 */
    double g_lna = pow(10.0, preamp_gain_db / 10.0);     /* G > 1 */

    /* NF_iso = L (passive device) */
    double f_iso = l_linear;

    /* Cascade: F_total = F1 + (F2-1)/G1 = L + (F_LNA-1)/L */
    double f_total = f_iso + (f_lna - 1.0) / l_linear;

    /* Convert back to dB */
    double nf_total_db = 10.0 * log10(f_total);

    return nf_total_db;
}

double isol_intermod_effect(double isol_loss_db,
                             double amplifier_iip3_dbm,
                             double interferer_power_dbm)
{
    /* L6: Intermodulation effect of isolation
     *
     * When an isolator precedes an amplifier, strong interferers
     * can cause intermodulation distortion. The interferer power
     * reaching the amplifier is:
     *
     *   P_interferer_at_amp = P_interferer - IL [dBm]
     *
     * The IM3 product power:
     *   P_IM3 = 3·P_in - 2·IIP3  [dBm]
     *
     * With isolator loss:
     *   P_IM3_with_iso = 3·(P_interferer - IL) - 2·IIP3
     *   ΔP_IM3 = -3·IL  [dB] (reduction from isolation loss)
     *
     * This shows isolation loss actually helps reduce IMD!
     * But the trade-off is degraded noise figure.
     *
     * Reference: Razavi, "RF Microelectronics", 2nd Ed, §2.3
     */
    if (interferer_power_dbm < -200.0) return -200.0;

    double p_in_at_amp = interferer_power_dbm - isol_loss_db;
    double p_im3 = 3.0 * p_in_at_amp - 2.0 * amplifier_iip3_dbm;

    return p_im3;
}

int isol_crosstalk_estimate(double trace_spacing_mm, double trace_length_mm,
                             double freq_hz, double board_er,
                             double *near_end_crosstalk_db,
                             double *far_end_crosstalk_db)
{
    /* L6: PCB trace-to-trace crosstalk (isolation)
     *
     * Near-end crosstalk (NEXT): capacitive coupling dominant
     *   NEXT(dB) ≈ 20·log₁₀(K_c · l / (tr + t10-90%))
     *
     * Far-end crosstalk (FEXT): inductive coupling dominant
     *   FEXT(dB) ≈ 20·log₁₀(K_l · l · tr / (Z₀ · C_m))
     *
     * where K_c, K_l are geometry-dependent coupling coefficients.
     *
     * Rule of thumb for microstrip (FR4, er=4.3):
     *   - 1·W spacing:  ~15-20 dB isolation at 1 GHz
     *   - 3·W spacing:  ~30-35 dB isolation at 1 GHz
     *   - 10·W spacing: ~45-50 dB isolation at 1 GHz
     *
     * Adding guard traces with vias can improve isolation by
     * 10-20 dB beyond simple spacing.
     *
     * Reference: Bogatin, "Signal and Power Integrity - Simplified",
     *            2nd Ed, §10.5-10.8
     */
    if (!near_end_crosstalk_db || !far_end_crosstalk_db ||
        trace_spacing_mm <= 0.0 || trace_length_mm <= 0.0 || freq_hz <= 0.0) {
        return -1;
    }

    /* Simplified coupled-line model
     * Capacitive coupling coefficient ~ 1/spacing² */
    double coupling_factor = 1.0 / (trace_spacing_mm * trace_spacing_mm);

    /* Near-end: dominated by mutual capacitance
     * NEXT ∝ coupling · length · ∂V/∂t */
    double next_linear = coupling_factor * trace_length_mm *
                         freq_hz * 1e-9;  /* Scale to reasonable values */

    /* Clamp to physically reasonable range */
    if (next_linear > 0.5) next_linear = 0.5;
    if (next_linear < 1e-8) next_linear = 1e-8;

    *near_end_crosstalk_db = 20.0 * log10(next_linear);

    /* Far-end: dominated by mutual inductance, phase-dependent
     * FEXT typically worse than NEXT for identical lines */
    double fext_linear = coupling_factor * trace_length_mm * 0.1;
    if (fext_linear > 0.5) fext_linear = 0.5;
    if (fext_linear < 1e-8) fext_linear = 1e-8;

    *far_end_crosstalk_db = 20.0 * log10(fext_linear);

    return 0;
}

double isol_ferrite_linewidth_to_loss(double delta_H_Oe,
                                       double freq_hz,
                                       double saturation_4piMs_G)
{
    /* L6: Ferrite linewidth to insertion loss
     *
     * The ferrimagnetic resonance linewidth ΔH determines
     * the magnetic loss:
     *
     *   μ'' ∝ ΔH · (4πMs) / (ω² + (ΔH/2)²)
     *
     * Insertion loss ∝ μ'' · volume of ferrite
     *
     * Narrow linewidth materials (ΔH < 50 Oe) are preferred
     * for low-loss devices. Common materials:
     *   - YIG (Y₃Fe₅O₁₂): ΔH ≈ 0.5-5 Oe, 4πMs ≈ 1750 G
     *   - Mg-Mn ferrite: ΔH ≈ 100-300 Oe, 4πMs ≈ 1500-2500 G
     *   - Ni-Zn ferrite: ΔH ≈ 200-500 Oe, 4πMs ≈ 3000-5000 G
     *
     * Reference: Von Aulock, "Handbook of Microwave Ferrite
     *            Materials", Academic Press, 1965
     */
    if (freq_hz <= 0.0 || saturation_4piMs_G <= 0.0) {
        return 0.0;
    }

    /* Convert Oersted to A/m: 1 Oe = 79.577 A/m */
    double delta_H_Am = delta_H_Oe * 79.577;

    /* Convert Gauss to Tesla: 1 G = 1e-4 T */
    double ms_T = saturation_4piMs_G * 1e-4;

    /* Estimate magnetic loss tangent */
    double omega = 2.0 * M_PI * freq_hz;
    double loss_factor = (MU0 * ms_T * delta_H_Am) /
                         (omega * omega + delta_H_Am * delta_H_Am * 0.25);

    /* Convert to approximate insertion loss [dB/mm] */
    double loss_db_per_mm = loss_factor * 1e3 * 8.686;

    return loss_db_per_mm;
}

int isol_design_thru_line(double impedance_ohm, double freq_hz,
                           double er_substrate, double *width_mm,
                           double *length_mm)
{
    /* L5: Microstrip line design for isolation
     *
     * Characteristic impedance of microstrip (Wheeler's formula):
     *
     * For W/h ≤ 2:
     *   Z₀ = (60/√εeff)·ln(8h/W + W/(4h))
     *
     * For W/h > 2:
     *   Z₀ = (120π/√εeff)/(W/h + 1.393 + 0.667·ln(W/h+1.444))
     *
     * where εeff = (εr+1)/2 + (εr-1)/2·(1+12h/W)^(-1/2)
     *
     * Line length for λ/4 at frequency f:
     *   L = λ/4 = c/(4·f·√εeff)
     *
     * Reference: Wheeler, H.A., "Transmission-Line Properties of
     *            Parallel Strips...", IEEE Trans MTT, 1965
     */
    if (!width_mm || !length_mm || impedance_ohm <= 0.0 || freq_hz <= 0.0) {
        return -1;
    }

    /* Assume standard substrate height h = 0.254 mm (10 mil) */
    double h_mm = 0.254;

    /* Approximate W/h for given Z₀ (iterative solution) */
    double wh_ratio;
    if (impedance_ohm <= 50.0) {
        wh_ratio = 2.0;
    } else if (impedance_ohm <= 75.0) {
        wh_ratio = 1.0;
    } else {
        wh_ratio = 0.5;
    }

    /* Effective dielectric constant */
    double ratio = 12.0 * h_mm / (wh_ratio * h_mm);
    if (ratio < 0.0) ratio = 0.1;
    double ee = (er_substrate + 1.0) / 2.0 +
                (er_substrate - 1.0) / 2.0 / sqrt(1.0 + ratio);

    if (ee <= 0.0) ee = er_substrate;

    *width_mm = wh_ratio * h_mm;

    /* λ/4 length */
    double lambda0 = C0 / freq_hz;
    *length_mm = lambda0 / (4.0 * sqrt(ee)) * 1000.0;

    return 0;
}

double isol_port_isolation_spacing(double freq_hz, double board_er,
                                    double target_isolation_db)
{
    /* L6: Required port spacing for given isolation
     *
     * In PCB layout, isolation between ports depends on:
     *   1. Physical spacing (free-space path loss)
     *   2. Substrate coupling (surface waves in dielectric)
     *   3. Ground plane quality
     *
     * Free-space path loss at distance d:
     *   FSPL(dB) = 20·log₁₀(4π·d/λ)
     *
     * Solving for d at target isolation:
     *   d ≈ λ·10^(ISO/20) / (4π)
     *
     * This gives a lower bound; actual isolation is worse
     * due to substrate modes and ground plane coupling.
     */
    if (freq_hz <= 0.0 || board_er <= 0.0 || target_isolation_db <= 0.0) {
        return 0.0;
    }

    double lambda = C0 / (freq_hz * sqrt(board_er));
    double d_meters = lambda * pow(10.0, target_isolation_db / 20.0) / (4.0 * M_PI);

    return d_meters * 1000.0;  /* Convert to mm */
}
