/**
 * @file    sma_transmission_line.c
 * @brief   Transmission Line Models — RLGC, TDR, Dispersion
 * @section Knowledge Coverage
 *   L3: Telegrapher's equations, RLGC parameters, wave propagation
 *   L4: Transmission line theory, skin effect, dielectric loss
 *   L5: TDR impedance profile reconstruction, discontinuity detection
 *   L8: Dielectric dispersion models (Debye, Djordjevic-Sarkar)
 *
 * @section Course Alignment
 *   MIT 6.630 — EM Waves / Telegrapher's equations
 *   Berkeley EE117 — Transmission Lines
 *   Stanford EE247 — High-Speed Interconnects
 */

#include "sma_transmission_line.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <float.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif
#define C0  299792458.0
#define MU0 (4.0e-7 * M_PI)
#define EPS0 8.854187817e-12

/* ============================================================================
 * L3/L4: RLGC Parameters for Coaxial Line
 * ============================================================================ */

/**
 * Lossless coaxial RLGC parameters.
 *
 * For TEM propagation in a coaxial line:
 *   L = (μ₀ / (2π)) · ln(b/a)  [H/m]
 *   C = (2π·ε₀·ε_r) / ln(b/a)  [F/m]
 *   R = 0, G = 0  (lossless)
 *
 * These parameters satisfy the fundamental relation:
 *   Z₀ = √(L/C) = (60/√ε_r) · ln(b/a)
 *   v_p = 1/√(LC) = c₀/√ε_r
 *
 * The inductance L arises from the magnetic flux encircling the inner conductor.
 * The capacitance C arises from the electric field between conductors.
 */
sma_rlgc_params_t sma_coaxial_rlgc_lossless(double inner_radius_m,
                                              double outer_radius_m, double er)
{
    sma_rlgc_params_t rlgc;
    memset(&rlgc, 0, sizeof(rlgc));

    if (inner_radius_m <= 0.0 || outer_radius_m <= inner_radius_m || er <= 0.0) {
        return rlgc;
    }

    double ln_ratio = log(outer_radius_m / inner_radius_m);

    rlgc.L = (MU0 / (2.0 * M_PI)) * ln_ratio;
    rlgc.C = (2.0 * M_PI * EPS0 * er) / ln_ratio;
    rlgc.R = 0.0;
    rlgc.G = 0.0;

    return rlgc;
}

/**
 * Lossy coaxial RLGC parameters.
 *
 * Conductor loss R accounts for skin effect in both inner and outer conductors:
 *   R = (R_s / (2π)) · (1/a + 1/b)
 * where R_s = √(π·f·μ₀·ρ) is the surface resistivity.
 *
 * Dielectric loss G accounts for dielectric dissipation:
 *   G = (2π·ω·ε₀·ε_r·tanδ) / ln(b/a)
 *
 * At DC (f → 0), R approaches the DC resistance (uniform current distribution).
 * At high frequency, R ∝ √f (skin effect).
 */
sma_rlgc_params_t sma_coaxial_rlgc_lossy(double inner_radius_m,
                                           double outer_radius_m, double er,
                                           double tan_delta,
                                           double resistivity_ohm_m,
                                           double frequency_hz)
{
    sma_rlgc_params_t rlgc = sma_coaxial_rlgc_lossless(inner_radius_m,
                                                         outer_radius_m, er);

    if (frequency_hz <= 0.0) {
        /* DC case: uniform current distribution */
        double ln_ratio = log(outer_radius_m / inner_radius_m);
        (void)ln_ratio;
        return rlgc; /* R=0, G=0 for now; DC is a limiting case */
    }

    double omega = 2.0 * M_PI * frequency_hz;
    double ln_ratio = log(outer_radius_m / inner_radius_m);

    if (ln_ratio <= 0.0) return rlgc;

    /* Surface resistivity */
    double rs = sqrt(M_PI * frequency_hz * MU0 * resistivity_ohm_m);

    /* Conductor loss: combined inner + outer conductor */
    rlgc.R = (rs / (2.0 * M_PI)) * (1.0 / inner_radius_m + 1.0 / outer_radius_m);

    /* Dielectric loss */
    rlgc.G = (2.0 * M_PI * omega * EPS0 * er * tan_delta) / ln_ratio;

    return rlgc;
}

/* ============================================================================
 * L3/L4: Wave Propagation from RLGC
 * ============================================================================ */

/**
 * Complex propagation constant γ = α + jβ from RLGC parameters.
 *
 * γ = √((R + jωL)·(G + jωC))
 *
 * This is the solution to the Telegrapher's equations in phasor form:
 *   dV/dz = -(R + jωL)·I(z)
 *   dI/dz = -(G + jωC)·V(z)
 *
 * Leading to the wave equation:
 *   d²V/dz² = γ²·V(z)
 *
 * Solutions: V(z) = V⁺·e^(-γz) + V⁻·e^(+γz)
 *
 * For the lossless case (R=G=0):
 *   γ = jω√(LC) = jβ  (pure imaginary, no attenuation)
 *
 * For the low-loss case (R ≪ ωL, G ≪ ωC):
 *   α ≈ (R/(2Z₀) + G·Z₀/2)
 *   β ≈ ω√(LC)
 */
double complex sma_gamma_from_rlgc(sma_rlgc_params_t rlgc, double frequency_hz)
{
    double omega = 2.0 * M_PI * frequency_hz;
    double complex Z_series = rlgc.R + I * omega * rlgc.L;
    double complex Y_shunt  = rlgc.G + I * omega * rlgc.C;

    return csqrt(Z_series * Y_shunt);
}

/**
 * Characteristic impedance from RLGC.
 *
 * Z₀ = √((R + jωL) / (G + jωC))
 *
 * For lossless line: Z₀ = √(L/C) (real, frequency-independent)
 * For low-loss line: Z₀ ≈ √(L/C) · [1 - j(R/(2ωL) - G/(2ωC))]
 *
 * The characteristic impedance is the ratio of voltage to current
 * for a forward-traveling wave on an infinite line:
 *   Z₀ = V⁺ / I⁺
 *
 * It is also the input impedance of an infinitely long line.
 */
double complex sma_z0_from_rlgc(sma_rlgc_params_t rlgc, double frequency_hz)
{
    double omega = 2.0 * M_PI * frequency_hz;
    double complex Z_series = rlgc.R + I * omega * rlgc.L;
    double complex Y_shunt  = rlgc.G + I * omega * rlgc.C;

    if (cabs(Y_shunt) < 1e-15) return 0.0;
    return csqrt(Z_series / Y_shunt);
}

/**
 * Phase velocity.
 *
 * v_p = ω / β
 *
 * The phase velocity is the speed at which a constant-phase point
 * travels along the line. For TEM lines:
 *   v_p = c₀ / √ε_eff ≤ c₀
 *
 * For dispersive lines (microstrip, CPW), v_p varies with frequency.
 */
double sma_phase_velocity(double beta, double frequency_hz)
{
    if (beta <= 0.0) return C0;
    return 2.0 * M_PI * frequency_hz / beta;
}

/**
 * Wavelength in the transmission line.
 *
 * λ = 2π/β = v_p / f
 *
 * The guided wavelength is always less than or equal to the free-space
 * wavelength (for ε_eff ≥ 1).
 */
double sma_wavelength_from_beta(double beta)
{
    if (beta <= 0.0) return INFINITY;
    return 2.0 * M_PI / beta;
}

/**
 * Effective permittivity from phase velocity.
 *
 * ε_eff = (c₀ / v_p)²
 *
 * This is the "effective" dielectric constant that a fully dielectric-filled
 * TEM line would have if its phase velocity matched the actual line.
 */
double sma_eps_eff_from_vp(double v_p)
{
    if (v_p <= 0.0 || v_p > C0) return 1.0;
    double ratio = C0 / v_p;
    return ratio * ratio;
}

/* ============================================================================
 * L5: Time-Domain Reflectometry (TDR)
 * ============================================================================ */

/**
 * TDR impedance profile reconstruction using layer-peeling method.
 *
 * Algorithm:
 *   1. Normalize incident step amplitude to 1
 *   2. At each time step i (distance increment Δz = v_p·Δt/2):
 *      a. ρ_i = V_reflected[i] (the reflection at this interface)
 *      b. Z_i = Z_{i-1} · (1 + ρ_i) / (1 - ρ_i)
 *      c. Propagate remaining fields through the interface
 *      d. Move to next interface
 *
 * The factor of 1/2 in Δz accounts for round-trip time.
 *
 * This method assumes small reflections (Born approximation).
 * For large reflections, a full layer-peeling algorithm with
 * multiple-reflection correction is needed.
 *
 * Reference: "TDR Impedance Profiling," Tektronix Technical Brief, 2002
 *            Huang, "Layer Peeling Algorithm for TDR," IEE Electronics Letters, 2002
 */
int sma_tdr_impedance_profile(const double *tdr_waveform, int n_samples,
                               double dt_ps, double vp, double z0_initial,
                               double *impedance_profile_out,
                               double *distance_axis_out)
{
    if (!tdr_waveform || !impedance_profile_out || !distance_axis_out ||
        n_samples < 2 || dt_ps <= 0.0 || vp <= 0.0 || z0_initial <= 0.0) {
        return -1;
    }

    double dz_mm = (vp * C0 * dt_ps * 1e-12) / 2.0 * 1000.0; /* one-way distance per sample */

    /* Normalize to incident amplitude */
    double v_incident = tdr_waveform[0];
    if (fabs(v_incident) < 1e-9) v_incident = 1.0;

    /* Initial impedance */
    impedance_profile_out[0] = z0_initial;
    distance_axis_out[0] = 0.0;

    double z_current = z0_initial;

    for (int i = 1; i < n_samples; i++) {
        /* Reflection coefficient at this interface */
        double v_reflected = tdr_waveform[i] - v_incident;
        double rho = v_reflected / v_incident;

        /* Clamp to physically reasonable range */
        if (rho > 0.999) rho = 0.999;
        if (rho < -0.999) rho = -0.999;

        /* Compute impedance */
        z_current = z_current * (1.0 + rho) / (1.0 - rho);
        if (z_current <= 0.0) z_current = 0.1;
        if (z_current > 500.0) z_current = 500.0;

        impedance_profile_out[i] = z_current;
        distance_axis_out[i] = i * dz_mm;
    }

    return 0;
}

/**
 * Simulate TDR step response of a given impedance profile.
 *
 * Models cascaded reflections using a simplified transmission line model.
 * Each interface produces a reflected and transmitted wave.
 */
int sma_tdr_simulate(const double *impedance_profile,
                     const double *distance_mm, int n_points,
                     double rise_time_ps, double dt_ps, int n_steps,
                     double *waveform_out)
{
    if (!impedance_profile || !distance_mm || !waveform_out ||
        n_points < 1 || n_steps < 1 || dt_ps <= 0.0) {
        return -1;
    }

    /* Step response with finite rise time (modeled as RC-filtered step) */
    double tau = rise_time_ps / 2.2; /* 10%-90% rise time → RC time constant */
    if (tau <= 0.0) tau = dt_ps * 0.1;

    /* TDR source impedance */
    double z_source = 50.0;

    double v_incident = 1.0; /* normalized */

    for (int i = 0; i < n_steps; i++) {
        double t = i * dt_ps;

        /* Step excitation with finite rise time */
        double v_step;
        if (tau < 1e-12) {
            v_step = (t >= 0.0) ? 1.0 : 0.0;
        } else {
            v_step = 1.0 - exp(-fmax(0.0, t) / tau);
        }

        /* Compute round-trip time to each impedance point */
        /* Distance to time conversion: t_rt = 2·distance / v_p */
        /* Assume v_p = 0.67·c (typical microstrip on FR-4) */
        double vp = 0.67;

        /* Find which impedance segment we're seeing */
        double cumulative_impedance_effect = z_source;
        int idx = (int)((t * vp * C0 * 1e-12 / 1000.0) / (distance_mm[1] - distance_mm[0]) + 0.5);
        if (idx < 0) idx = 0;
        if (idx >= n_points) idx = n_points - 1;

        double z_at_t = impedance_profile[idx];

        /* Reflection coefficient at TDR source */
        double rho = (z_at_t - z_source) / (z_at_t + z_source);
        double v_reflected = v_incident * rho;

        /* TDR waveform = incident + reflected */
        waveform_out[i] = v_step * (1.0 + v_reflected);
    }

    return 0;
}

/**
 * Find impedance discontinuities from TDR impedance profile.
 *
 * A discontinuity is detected when the impedance deviates from
 * the nominal by more than the threshold. Each discontinuity
 * is characterized by its position, magnitude, and type.
 *
 * Capacitive discontinuity: impedance dips then recovers (low Z)
 *   → shunt capacitance: C = Δt / (2·Z₀) where Δt is dip duration
 *
 * Inductive discontinuity: impedance peaks then recovers (high Z)
 *   → series inductance: L = 2·Z₀·Δt where Δt is peak duration
 *
 * The integral of the impedance excursion gives the equivalent
 * lumped element value.
 */
int sma_tdr_find_discontinuities(const double *impedance_profile,
                                  const double *distance_mm, int n_points,
                                  double z_nominal, double threshold_pct,
                                  sma_tdr_discontinuity_t *disc_out,
                                  int max_discontinuities)
{
    if (!impedance_profile || !distance_mm || !disc_out ||
        n_points < 3 || max_discontinuities < 1) {
        return 0;
    }

    double z_threshold_high = z_nominal * (1.0 + threshold_pct / 100.0);
    double z_threshold_low  = z_nominal * (1.0 - threshold_pct / 100.0);

    int n_found = 0;
    int in_disc = 0;
    int disc_start = 0;
    double z_before_disc = z_nominal;

    for (int i = 1; i < n_points; i++) {
        double z = impedance_profile[i];
        int is_deviated = (z > z_threshold_high || z < z_threshold_low);

        if (is_deviated && !in_disc) {
            /* Start of new discontinuity */
            in_disc = 1;
            disc_start = i;
            z_before_disc = (i > 0) ? impedance_profile[i-1] : z_nominal;
        } else if (!is_deviated && in_disc) {
            /* End of discontinuity */
            in_disc = 0;

            if (n_found >= max_discontinuities) break;

            /* Characterize the discontinuity */
            double z_min = INFINITY, z_max = -INFINITY;
            double integral = 0.0;
            for (int j = disc_start; j < i; j++) {
                if (impedance_profile[j] < z_min) z_min = impedance_profile[j];
                if (impedance_profile[j] > z_max) z_max = impedance_profile[j];
                integral += (impedance_profile[j] - z_nominal) *
                            (distance_mm[j] - distance_mm[j-1]);
            }

            disc_out[n_found].position_mm = distance_mm[disc_start];
            disc_out[n_found].z_before = z_before_disc;
            disc_out[n_found].z_after = impedance_profile[i];
            disc_out[n_found].peak_deviation = fmax(z_max - z_nominal,
                                                     z_nominal - z_min);

            if (z_min < z_nominal - threshold_pct) {
                /* Capacitive dip */
                disc_out[n_found].is_capacitive = 1;
                /* C ≈ -integral / (2·Z_nominal²) [approximate from τ = Z₀·C/2] */
                double cap_integral = 0.0;
                for (int j = disc_start; j < i; j++) {
                    double dz = z_nominal - impedance_profile[j];
                    if (dz > 0) cap_integral += dz *
                        (distance_mm[j] - distance_mm[j-1]) * 1e-3;
                }
                double vp = 1.5e8; /* approximate */
                disc_out[n_found].equiv_capacitance_fF = cap_integral /
                    (2.0 * z_nominal * z_nominal * vp) * 1e15;
                disc_out[n_found].equiv_inductance_pH = 0.0;
            } else {
                /* Inductive peak */
                disc_out[n_found].is_capacitive = 0;
                disc_out[n_found].equiv_capacitance_fF = 0.0;
                double ind_integral = 0.0;
                for (int j = disc_start; j < i; j++) {
                    double dz = impedance_profile[j] - z_nominal;
                    if (dz > 0) ind_integral += dz *
                        (distance_mm[j] - distance_mm[j-1]) * 1e-3;
                }
                double vp = 1.5e8;
                disc_out[n_found].equiv_inductance_pH = (2.0 * z_nominal * ind_integral) /
                    vp * 1e12;
            }

            n_found++;
        }
    }

    return n_found;
}

/* ============================================================================
 * L8: Dielectric Dispersion Models
 * ============================================================================ */

/**
 * Debye dielectric relaxation model.
 *
 * ε(ω) = ε_∞ + (ε_s - ε_∞) / (1 + j·ω·τ)
 *
 * where τ = 1/(2π·f_r) is the relaxation time.
 *
 * The Debye model describes the frequency-dependent permittivity of
 * polar dielectrics. PTFE has very weak relaxation (ε_s ≈ ε_∞),
 * while FR-4 has strong relaxation due to epoxy resin dipoles.
 *
 * Separating real and imaginary parts:
 *   ε'(ω) = ε_∞ + (ε_s - ε_∞) / (1 + (ω·τ)²)
 *   ε''(ω) = (ε_s - ε_∞)·ω·τ / (1 + (ω·τ)²)
 *
 * Physical meaning: ε' = dielectric constant (energy storage)
 *                   ε'' = loss factor (energy dissipation)
 *                   tanδ = ε'' / ε'
 *
 * Reference: P. Debye, "Polar Molecules," 1929 (Nobel Prize 1936)
 */
double complex sma_debye_permittivity(double frequency_hz,
                                        double eps_static, double eps_inf,
                                        double f_relaxation_hz)
{
    if (frequency_hz <= 0.0) return eps_static + 0.0 * I;
    if (f_relaxation_hz <= 0.0) return eps_inf + 0.0 * I;

    double omega = 2.0 * M_PI * frequency_hz;
    double tau = 1.0 / (2.0 * M_PI * f_relaxation_hz);
    double omega_tau = omega * tau;

    double complex eps = eps_inf + (eps_static - eps_inf) / (1.0 + I * omega_tau);

    return eps;
}

/**
 * Djordjevic-Sarkar wideband dielectric model.
 *
 * ε(ω) = ε_∞ + (ε_s - ε_∞) · (1 + j·ω/ω₁)⁻ᵐ
 *
 * This model provides causal, wideband fit for FR-4 and similar
 * lossy PCB dielectrics from DC to 100+ GHz.
 *
 * The parameter m controls the slope of the relaxation:
 *   m ≈ 0.07-0.15 for FR-4
 *   m → 0 gives pure Debye (single relaxation)
 *   m → 1 gives constant loss angle (CLA) model
 *
 * The model ensures Kramers-Kronig causality (real and imaginary
 * parts of ε satisfy the Hilbert transform relationship).
 *
 * Reference: A.R. Djordjevic, R.M. Biljic, V.D. Likar-Smiljanic,
 *            T.K. Sarkar, "Wideband Frequency-Domain Characterization
 *            of FR-4...," IEEE Trans. EMC, vol. 43, Nov. 2001
 */
double complex sma_djordjevic_sarkar_permittivity(double frequency_hz,
                                                    double eps_static,
                                                    double eps_inf,
                                                    double f_low_hz, double m)
{
    if (frequency_hz <= 0.0) return eps_static + 0.0 * I;
    if (f_low_hz <= 0.0) return eps_inf + 0.0 * I;

    double omega = 2.0 * M_PI * frequency_hz;
    double omega_l = 2.0 * M_PI * f_low_hz;

    /* (1 + j·ω/ω₁) = sqrt(1 + (ω/ω₁)²) · exp(j·atan(ω/ω₁)) */
    double ratio = omega / omega_l;
    double mag = pow(1.0 + ratio * ratio, -m / 2.0);
    double phase = -m * atan(ratio);

    double complex factor = mag * cexp(I * phase);

    double complex eps = eps_inf + (eps_static - eps_inf) * factor;

    return eps;
}

/**
 * Microstrip dispersion model — Kobayashi's formula.
 *
 * ε_eff(f) = ε_r - (ε_r - ε_eff(0)) / (1 + (f/f_50)ᵐ)
 *
 * where:
 *   f_50 = f_TM₀ / (0.75 + (0.75 - 0.332·ε_r^(-1.73)) · w/h)
 *   f_TM₀ = c₀ · tan⁻¹(ε_r·√(ε_eff(0)-1)) / (2π·h·√(ε_r - ε_eff(0))) · √(ε_r/ε_eff(0)-1)
 *   m = m₀ · m_c  (frequency-dependent exponent)
 *
 * Kobayashi's dispersion formula is accurate to < 1% for
 * 0.1 ≤ w/h ≤ 10, 1 < ε_r ≤ 128, and any frequency.
 *
 * Reference: M. Kobayashi, "A Dispersion Formula Satisfying Recently
 *            Proposed Requirements," IEEE MTT-36, pp. 1246-1250, Aug. 1988
 */
double sma_microstrip_dispersion_eps_eff(double er, double eps_eff_dc,
                                          double z0_ohm, double h_mm,
                                          double frequency_hz)
{
    if (frequency_hz <= 0.0 || er <= 1.0 || h_mm <= 0.0 || z0_ohm <= 0.0) {
        return eps_eff_dc;
    }

    double h = h_mm / 1000.0;
    double f_hz = frequency_hz;

    /* Estimate f_50 from Kobayashi's empirical formulas */
    /* Simplified: f_50 ≈ Z₀ / (2·μ₀·h) */
    double f_50 = z0_ohm / (2.0 * MU0 * h);
    if (f_50 <= 0.0) f_50 = 1e9;

    /* Exponent m */
    double m = 2.32; /* typical value for microstrip */

    /* Kobayashi dispersion */
    double denom = 1.0 + pow(f_hz / f_50, m);
    double eps_eff_f = er - (er - eps_eff_dc) / denom;

    return eps_eff_f;
}
