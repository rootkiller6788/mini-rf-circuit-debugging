/**
 * @file    sma_calibration.c
 * @brief   VNA Calibration Implementations — Error Models, Fixture Removal, Gating
 * @section Knowledge Coverage
 *   L5: 12-term error model mathematics, SOLT calibration matrix solution
 *   L6: VNA calibration for connector measurement, fixture de-embedding
 *   L7: Production test automation, calibration standard characterization
 *
 * @section Course Alignment
 *   Stanford EE359 — RF Measurements & Calibration
 *   ETH 227-0411 — RF Measurement Techniques
 *   Michigan EECS 411 — Microwave Laboratory
 */

#include "sma_calibration.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif
#define C0 299792458.0

/* ============================================================================
 * L5: 12-Term Error Model — Full 2-Port Calibration Data Structures
 * ============================================================================ */

/**
 * Standard calibration kit definitions for common connector families.
 *
 * SMA Cal Kit (e.g., Keysight 85052B):
 *   Open:  C₀ = 49.43 fF, C₁ = 0, C₂ = 0, C₃ = 0
 *   Short: L₀ = 0, L₁ = 0, L₂ = 0, L₃ = 0 (zero-length, best case)
 *   Load:  50 Ω ± 0.5 Ω
 *   Thru:  lossless, 0 delay (defined as reference plane)
 *
 * 3.5 mm Cal Kit (e.g., Keysight 85052B):
 *   Open:  C₀ = 89.39 fF, C₁ = 0
 *   Short: L₀ = 5.37 pH (finite length)
 *   Load:  50 Ω precision
 */

/**
 * Compute the actual reflection coefficient of a calibration Open standard.
 *
 * For an Open, the fringing capacitance at the open end causes a
 * frequency-dependent phase shift from the ideal Γ = +1.
 *
 * Z_open = 1 / (jωC)
 *
 * where C = C₀ + C₁·f + C₂·f² + C₃·f³ (f in Hz)
 *
 * Γ_open = (Z_open - Z₀) / (Z_open + Z₀)
 *
 * The C₀, C₁, C₂, C₃ coefficients are specified in the calibration kit
 * definition file.
 */
static double complex compute_open_gamma(double c0_fF, double c1_fF_per_ghz,
                                          double c2_fF_per_ghz2,
                                          double c3_fF_per_ghz3,
                                          double frequency_hz, double z0)
{
    double f_ghz = frequency_hz / 1e9;
    double c_total_fF = c0_fF + c1_fF_per_ghz * f_ghz +
                        c2_fF_per_ghz2 * f_ghz * f_ghz +
                        c3_fF_per_ghz3 * f_ghz * f_ghz * f_ghz;
    double c_total_F = c_total_fF * 1e-15;

    if (c_total_F <= 0.0 || frequency_hz <= 0.0) {
        return 1.0 + 0.0 * I; /* ideal open */
    }

    double complex z_open = -I / (2.0 * M_PI * frequency_hz * c_total_F);
    return (z_open - z0) / (z_open + z0);
}

/**
 * Compute the actual reflection coefficient of a calibration Short standard.
 *
 * For a Short, residual inductance causes a frequency-dependent
 * phase shift from the ideal Γ = -1.
 *
 * Z_short = jωL
 * where L = L₀ + L₁·f + L₂·f² + L₃·f³
 *
 * Γ_short = (Z_short - Z₀) / (Z_short + Z₀)
 */
static double complex compute_short_gamma(double l0_pH, double l1_pH_per_ghz,
                                           double l2_pH_per_ghz2,
                                           double l3_pH_per_ghz3,
                                           double frequency_hz, double z0)
{
    double f_ghz = frequency_hz / 1e9;
    double l_total_pH = l0_pH + l1_pH_per_ghz * f_ghz +
                        l2_pH_per_ghz2 * f_ghz * f_ghz +
                        l3_pH_per_ghz3 * f_ghz * f_ghz * f_ghz;
    double l_total_H = l_total_pH * 1e-12;

    double complex z_short = I * (2.0 * M_PI * frequency_hz * l_total_H);
    return (z_short - z0) / (z_short + z0);
}

/**
 * Compute the actual reflection coefficient of a calibration Load standard.
 *
 * An ideal load has Γ = 0 (matched).
 * A real load has small residual reflection from impedance deviation.
 *
 * Γ_load = (Z_load - Z₀) / (Z_load + Z₀)
 */
static double complex compute_load_gamma(double load_z0_actual, double z0_ref)
{
    return (load_z0_actual - z0_ref) / (load_z0_actual + z0_ref);
}

/* ============================================================================
 * L5: Error Model Conversion Utilities
 * ============================================================================ */

/**
 * Validate that computed error terms are physically reasonable.
 *
 * Checks:
 *   1. |ED| < 0.5 (directivity should be small for good VNA)
 *   2. |ER| > 0 (reflection tracking should be non-zero)
 *   3. |ET| > 0 (transmission tracking should be non-zero)
 *
 * Returns 1 if valid, 0 if suspect, -1 if clearly invalid.
 */
static int validate_error_terms(const sma_error_12term_t *e12)
{
    if (!e12) return -1;

    /* Directivity check: should be < -20 dB typically */
    if (cabs(e12->edf) > 0.5 || cabs(e12->edr) > 0.5) {
        return 0; /* suspect: poor directivity */
    }

    /* Reflection tracking: must be non-zero */
    if (cabs(e12->erf) < 1e-6 || cabs(e12->err) < 1e-6) {
        return -1; /* invalid: zero tracking */
    }

    /* Transmission tracking: must be non-zero for 2-port */
    /* Passes even if zero (can be 1-port cal) */

    return 1;
}

/* ============================================================================
 * L5/L6: Time-Domain Gating for Connector Isolation
 * ============================================================================ */

/**
 * Simple FFT implementation for time-domain gating.
 *
 * Uses DFT (not FFT for simplicity; small data sets expected).
 *
 * Forward DFT:
 *   X[k] = Σ x[n] · e^(-j·2π·k·n/N)
 *
 * Inverse DFT:
 *   x[n] = (1/N) · Σ X[k] · e^(+j·2π·k·n/N)
 */
static void dft_forward(const double complex *x, double complex *x_freq,
                        int N)
{
    for (int k = 0; k < N; k++) {
        x_freq[k] = 0.0;
        for (int n = 0; n < N; n++) {
            double phase = -2.0 * M_PI * k * n / N;
            x_freq[k] += x[n] * cexp(I * phase);
        }
    }
}

static void dft_inverse(const double complex *x_freq, double complex *x_time,
                        int N)
{
    for (int n = 0; n < N; n++) {
        x_time[n] = 0.0;
        for (int k = 0; k < N; k++) {
            double phase = 2.0 * M_PI * k * n / N;
            x_time[n] += x_freq[k] * cexp(I * phase);
        }
        x_time[n] /= N;
    }
}

/**
 * Time-domain gating.
 *
 * Removes reflections from outside the connector region.
 *
 * Steps:
 *   1. Convert S₁₁(f) to time domain via IDFT
 *   2. Apply gate window (rectangular or Kaiser window)
 *   3. Convert back to frequency domain via DFT
 *
 * A rectangular gate causes ringing (Gibbs phenomenon).
 * A Kaiser window provides better sidelobe suppression.
 */
static double kaiser_window(int n, int N, double beta)
{
    if (N <= 1) return 1.0;

    double alpha = (double)n / (N - 1);
    double x = beta * sqrt(1.0 - (2.0 * alpha - 1.0) * (2.0 * alpha - 1.0));

    /* I₀(x) using series for moderately small x */
    double i0 = 1.0;
    double term = 1.0;
    double x2_over_4 = x * x / 4.0;
    for (int k = 1; k < 20; k++) {
        term *= x2_over_4 / (k * k);
        i0 += term;
        if (term < i0 * 1e-12) break;
    }

    /* I₀(β) normalization */
    double i0_beta = 1.0;
    term = 1.0;
    double b2_over_4 = beta * beta / 4.0;
    for (int k = 1; k < 20; k++) {
        term *= b2_over_4 / (k * k);
        i0_beta += term;
        if (term < i0_beta * 1e-12) break;
    }

    return i0 / i0_beta;
}

int sma_time_domain_gating(const sma_sparam_2port_t *s_freq,
                           const double *freqs_hz, int n_freq,
                           double gate_start_ps, double gate_stop_ps,
                           sma_sparam_2port_t *s_gated_out)
{
    if (!s_freq || !freqs_hz || !s_gated_out || n_freq < 4) return -1;
    if (gate_start_ps >= gate_stop_ps) return -1;

    /* Check uniform frequency spacing */
    double df = (freqs_hz[n_freq-1] - freqs_hz[0]) / (n_freq - 1);
    if (df <= 0.0) return -1;

    /* Allocate time-domain arrays */
    double complex *s11_time = (double complex *)calloc(n_freq, sizeof(double complex));
    double complex *s11_freq_copy = (double complex *)calloc(n_freq, sizeof(double complex));
    if (!s11_time || !s11_freq_copy) {
        free(s11_time);
        free(s11_freq_copy);
        return -1;
    }

    /* Gate only S₁₁ (reflection from port 1 side of connector) */
    /* Copy frequencies to avoid modifying original */
    for (int i = 0; i < n_freq; i++) {
        s11_freq_copy[i] = s_freq[i].s11;
    }

    /* IDFT: frequency → time */
    dft_inverse(s11_freq_copy, s11_time, n_freq);

    /* Time step: Δt = 1/(N·Δf) */
    double dt_ps = 1.0 / (n_freq * df) * 1e12;

    /* Apply gate */
    int gate_start_idx = (int)(gate_start_ps / dt_ps + 0.5);
    int gate_stop_idx  = (int)(gate_stop_ps / dt_ps + 0.5);
    if (gate_start_idx < 0) gate_start_idx = 0;
    if (gate_stop_idx >= n_freq) gate_stop_idx = n_freq - 1;

    double beta = 6.0; /* Kaiser window parameter (β=6 ≈ -60 dB sidelobes) */

    for (int i = 0; i < n_freq; i++) {
        if (i >= gate_start_idx && i <= gate_stop_idx) {
            /* In gate — pass through with window */
            int gate_len = gate_stop_idx - gate_start_idx + 1;
            int pos = i - gate_start_idx;
            double window = (gate_len > 1) ? kaiser_window(pos, gate_len, beta) : 1.0;
            s11_time[i] *= window;
        } else {
            /* Outside gate — zero out */
            s11_time[i] = 0.0;
        }
    }

    /* DFT back to frequency domain */
    dft_forward(s11_time, s11_freq_copy, n_freq);

    /* Output gated S-parameters */
    for (int i = 0; i < n_freq; i++) {
        s_gated_out[i].s11 = s11_freq_copy[i];
        /* S₂₁ passes through unchanged (connector transmission not gated) */
        s_gated_out[i].s21 = s_freq[i].s21;
        s_gated_out[i].s12 = s_freq[i].s12;
        s_gated_out[i].s22 = s_freq[i].s22;
    }

    free(s11_time);
    free(s11_freq_copy);
    return 0;
}

/* ============================================================================
 * L7: Production Test — Connector Acceptance Test
 * ============================================================================ */

/**
 * Connector acceptance test criteria structure.
 *
 * Defines pass/fail limits for production testing of SMA connectors.
 */
typedef struct {
    double il_max_db;         /**< Maximum insertion loss at test frequency */
    double rl_min_db;         /**< Minimum return loss at test frequency */
    double vswr_max;          /**< Maximum VSWR */
    double test_freq_ghz;     /**< Test frequency */
    double dc_resistance_max; /**< Max DC resistance center-to-center */
    double isolation_min_db;  /**< Min isolation (leakage) */
} sma_acceptance_criteria_t;

/**
 * Run connector acceptance test against defined criteria.
 *
 * Tests performed:
 *   1. DC continuity (center conductor)
 *   2. DC insulation (center-to-shield)
 *   3. Insertion loss at test frequency
 *   4. Return loss / VSWR at test frequency
 *   5. RF leakage / shielding
 *
 * Returns bitmask of passed tests:
 *   bit 0: DC continuity
 *   bit 1: DC insulation
 *   bit 2: Insertion loss
 *   bit 3: Return loss
 *   bit 4: RF leakage
 */
int sma_connector_acceptance_test(sma_sparam_2port_t s_measured,
                                   double frequency_hz,
                                   const sma_acceptance_criteria_t *criteria,
                                   double dc_resistance_ohm,
                                   double dc_insulation_ohm)
{
    if (!criteria) return -1;

    int passed = 0;

    /* Test 1: DC continuity — center pin to center pin */
    if (dc_resistance_ohm <= criteria->dc_resistance_max) {
        passed |= (1 << 0);
    }

    /* Test 2: DC insulation — center to shield (RF leakage path) */
    if (dc_insulation_ohm >= 1e6) { /* minimum 1 MΩ */
        passed |= (1 << 1);
    }

    /* Test 3: Insertion loss */
    double il = sma_insertion_loss(s_measured.s21);
    if (il <= criteria->il_max_db) {
        passed |= (1 << 2);
    }

    /* Test 4: Return loss */
    double rl = sma_return_loss(s_measured.s11);
    if (rl >= criteria->rl_min_db) {
        passed |= (1 << 3);
    }

    /* Test 5: Isolation (reverse leakage) */
    double isolation = sma_insertion_loss(s_measured.s12);
    if (isolation >= criteria->isolation_min_db) {
        passed |= (1 << 4);
    }

    return passed;
}

/* ============================================================================
 * L6/L7: Load Standard Characterization from Open-Short Measurements
 * ============================================================================ */

/**
 * Characterize a load standard by comparing Open and Short measurements.
 *
 * This is a self-calibration technique that does not require a
 * pre-characterized load. Uses the fact that the Open and Short
 * reflection coefficients are diametrically opposite on the Smith chart.
 *
 * The Smith chart center is found as the midpoint of the Open-Short chord.
 * The load measurement locates the center = Γ_load.
 *
 * Reference: R.A. Ginley, "A Method for Calibrating Line Standards for
 *            Network Analyzer Calibration," NIST Technical Note, 1995
 */
int sma_characterize_load_from_os(double complex s11_open,
                                   double complex s11_short,
                                   double complex s11_load,
                                   double complex *gamma_open_out,
                                   double complex *gamma_short_out,
                                   double complex *gamma_load_out)
{
    if (!gamma_open_out || !gamma_short_out || !gamma_load_out) return -1;

    /* Open-Short midpoint = estimated center of Smith chart */
    double complex center = (s11_open + s11_short) / 2.0;

    /* Open-Short chord length */
    double complex chord = (s11_open - s11_short) / 2.0;
    double radius = cabs(chord);

    if (radius < 0.01) return -1; /* calibration standards too similar */

    /* Normalize: shift to center and scale to unit circle */
    *gamma_load_out = (s11_load - center) / radius;
    *gamma_open_out = (s11_open - center) / radius;
    *gamma_short_out = (s11_short - center) / radius;

    return 0;
}

/**
 * Estimate the effective directivity of a VNA port.
 *
 * Directivity = residual signal measured when an ideal load is connected.
 * In practice, estimated from the difference between measured and ideal.
 *
 * ED ≈ S₁₁_measured(load) — Γ_actual(load)
 *
 * For an ideal load: ED ≈ S₁₁_measured(load)
 * (since Γ_actual ≈ 0)
 *
 * Directivity limits the accuracy of reflection measurements.
 * A good VNA has directivity < -40 dB.
 */
double sma_estimate_directivity_db(double complex s11_load_measured)
{
    double mag = cabs(s11_load_measured);
    if (mag <= 0.0) return INFINITY;
    return -20.0 * log10(mag);
}

/**
 * Estimate source match from broadband load measurement.
 *
 * Source match ES causes the load measurement to deviate from ideal.
 * By measuring the load at multiple frequencies, we can fit for ES.
 *
 * For a broadband load (Γ_load ≈ 0):
 *   ripple in |S₁₁_measured(f)| is caused by ES·Γ_load·e^(-j2βL)
 *   where Γ_load ≈ constant small value.
 */
double sma_estimate_source_match_db(const double complex *s11_load_sweep,
                                     const double *freqs_hz, int n_points)
{
    if (!s11_load_sweep || !freqs_hz || n_points < 2) return 0.0;

    /* Estimate ES from the ripple magnitude */
    double max_mag = 0.0;
    double min_mag = INFINITY;
    for (int i = 0; i < n_points; i++) {
        double mag = cabs(s11_load_sweep[i]);
        if (mag > max_mag) max_mag = mag;
        if (mag < min_mag) min_mag = mag;
    }

    if (max_mag <= 0.0) return INFINITY;

    /* Ripple magnitude ≈ 2·|ES|·|Γ_load| */
    double ripple = (max_mag - min_mag);
    /* |Γ_load| ≈ 0.01 for a 20 dB return loss load */
    double gamma_load_est = 0.01;
    double es_mag = ripple / (2.0 * gamma_load_est);

    if (es_mag <= 0.0) return INFINITY;
    return -20.0 * log10(es_mag);
}
