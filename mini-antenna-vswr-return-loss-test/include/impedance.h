/**
 * @file impedance.h
 * @brief Complex impedance and admittance types, operations, and matching theory
 *
 * Knowledge Coverage: L1 Definitions, L2 Core Concepts, L3 Mathematical Structures
 *
 * Reference: Pozar, "Microwave Engineering" (2012), Ch. 2-5
 * Reference: Balanis, "Antenna Theory" (2016), Ch. 14
 * Reference: Sedra & Smith, "Microelectronic Circuits" (2020), Ch. 9
 *
 * Key concepts:
 *   - Impedance Z = R + jX (Ω)
 *   - Admittance Y = G + jB = 1/Z (Siemens)
 *   - Quality factor Q = |X|/R for series, |B|/G for parallel
 *   - Series-parallel impedance transformation
 *   - Impedance matching condition: Z_L = Z_S* (conjugate match)
 */

#ifndef IMPEDANCE_H
#define IMPEDANCE_H

#include "antenna_vswr.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ── L1: Type Definitions ────────────────────────────────── */

/**
 * @brief Complex impedance Z = R + jX
 *
 * R = resistance (Ω), X = reactance (Ω)
 * X > 0: inductive reactance
 * X < 0: capacitive reactance
 */
typedef struct {
    double resistance;   /**< R in ohms */
    double reactance;    /**< X in ohms (positive = inductive) */
} impedance_t;

/**
 * @brief Complex admittance Y = G + jB
 *
 * G = conductance (S), B = susceptance (S)
 * B > 0: capacitive susceptance
 * B < 0: inductive susceptance
 */
typedef struct {
    double conductance;  /**< G in Siemens */
    double susceptance;  /**< B in Siemens (positive = capacitive) */
} admittance_t;

/**
 * @brief Impedance quality factor
 *
 * Q factor measures the ratio of stored energy to dissipated energy.
 * For an antenna, Q relates to bandwidth: BW = (VSWR-1)/(Q·√VSWR) approx.
 */
typedef struct {
    double q_factor;          /**< Quality factor */
    double resonant_freq_hz;  /**< Resonant frequency */
    double bandwidth_3db_hz;  /**< 3-dB bandwidth = f_res / Q */
    impedance_t at_resonance; /**< Impedance at resonance */
} quality_factor_t;

/**
 * @brief Impedance vs frequency data
 */
typedef struct {
    size_t num_points;
    double *frequencies_hz;
    impedance_t *impedances;  /**< Z(f) at each frequency */
    double self_resonant_freq;/**< Frequency where X=0 (if applicable) */
} impedance_sweep_t;

/* ── L2: Core Impedance Operations ───────────────────────── */

/**
 * @brief Create impedance from resistance and reactance
 */
impedance_t impedance_make(double r, double x);

/**
 * @brief Create admittance from conductance and susceptance
 */
admittance_t admittance_make(double g, double b);

/**
 * @brief Compute admittance from impedance: Y = 1/Z
 *
 * Y = G + jB where:
 *   G = R / (R² + X²)
 *   B = -X / (R² + X²)
 *
 * @complexity O(1)
 */
admittance_t impedance_to_admittance(impedance_t z);

/**
 * @brief Compute impedance from admittance: Z = 1/Y
 *
 * Z = R + jX where:
 *   R = G / (G² + B²)
 *   X = -B / (G² + B²)
 *
 * @complexity O(1)
 */
impedance_t admittance_to_impedance(admittance_t y);

/**
 * @brief Series combination of two impedances: Z_series = Z₁ + Z₂
 */
impedance_t impedance_series(impedance_t z1, impedance_t z2);

/**
 * @brief Parallel combination of two impedances: Z_parallel = Z₁·Z₂/(Z₁+Z₂)
 */
impedance_t impedance_parallel(impedance_t z1, impedance_t z2);

/**
 * @brief Parallel combination of two admittances: Y_parallel = Y₁ + Y₂
 */
admittance_t admittance_parallel(admittance_t y1, admittance_t y2);

/**
 * @brief Series combination of two admittances
 */
admittance_t admittance_series(admittance_t y1, admittance_t y2);

/**
 * @brief Compute magnitude of impedance |Z| = √(R² + X²)
 */
double impedance_magnitude(impedance_t z);

/**
 * @brief Compute phase angle of impedance: θ_Z = atan2(X, R)
 */
double impedance_phase_rad(impedance_t z);

/* ── L3: Mathematical Transformations ────────────────────── */

/**
 * @brief Series-to-parallel impedance transformation
 *
 * Converts series R_s + jX_s to equivalent parallel R_p || jX_p:
 *   R_p = R_s · (1 + Q²)
 *   X_p = X_s · (1 + 1/Q²)
 * where Q = |X_s| / R_s
 *
 * This is essential for matching network design using lumped elements.
 *
 * @complexity O(1)
 */
impedance_t impedance_series_to_parallel(impedance_t z_series);

/**
 * @brief Parallel-to-series impedance transformation
 *
 * Converts parallel R_p || jX_p to equivalent series R_s + jX_s:
 *   R_s = R_p / (1 + Q²)
 *   X_s = X_p · Q² / (1 + Q²)
 * where Q = R_p / |X_p|
 *
 * @complexity O(1)
 */
impedance_t impedance_parallel_to_series(impedance_t z_parallel);

/**
 * @brief Normalize impedance by characteristic impedance
 *
 * z_norm = Z / Z₀ = r + jx  (dimensionless)
 * Used for Smith chart entry.
 */
impedance_t impedance_normalize(impedance_t z, double z0);

/**
 * @brief Denormalize impedance
 *
 * Z = z_norm · Z₀
 */
impedance_t impedance_denormalize(impedance_t z_norm, double z0);

/* ── L4: Quality Factor and Bandwidth ────────────────────── */

/**
 * @brief Compute quality factor of a series impedance
 *
 * Q = |X| / R
 *
 * Interpretation: Q ≈ f_res / BW_3dB for resonant circuits.
 * Q < 0.5: overdamped, no resonance
 * Q = 0.5: critically damped
 * Q > 0.5: underdamped, resonant
 *
 * @complexity O(1)
 */
double impedance_q_series(impedance_t z);

/**
 * @brief Compute quality factor of a parallel impedance
 *
 * Q = R / |X|  (for parallel R-X equivalent)
 *
 * @complexity O(1)
 */
double impedance_q_parallel(impedance_t z);

/**
 * @brief Compute reactance from inductance at frequency f
 *
 * X_L = 2π·f·L
 */
double reactance_inductive(double frequency_hz, double inductance_h);

/**
 * @brief Compute reactance from capacitance at frequency f
 *
 * X_C = -1 / (2π·f·C)
 */
double reactance_capacitive(double frequency_hz, double capacitance_f);

/**
 * @brief Compute inductance from reactance at frequency f
 */
double inductance_from_reactance(double frequency_hz, double x);

/**
 * @brief Compute capacitance from reactance at frequency f
 */
double capacitance_from_reactance(double frequency_hz, double x);

/* ── L6: Impedance Matching Criterion ────────────────────── */

/**
 * @brief Check conjugate match condition
 *
 * Maximum power transfer occurs when Z_L = Z_S*
 * (Load impedance equals complex conjugate of source impedance).
 *
 * For purely real Z₀: condition becomes Z_L = Z₀ (resistive match).
 *
 * @return 1 if matched (within tolerance), 0 otherwise
 */
int impedance_is_conjugate_matched(impedance_t z_load, impedance_t z_source,
                                    double tolerance);

/**
 * @brief Compute the mismatch efficiency
 *
 * η = 4·R_S·R_L / |Z_S + Z_L|²
 *
 * This is the fraction of available source power delivered to the load.
 * For conjugate match: η = 1.0
 */
double mismatch_efficiency(impedance_t z_source, impedance_t z_load);

/**
 * @brief Reflection coefficient from source and load impedances
 *
 * Γ = (Z_L - Z_S*) / (Z_L + Z_S)
 *
 * This generalizes the formula to complex source impedance.
 */
complex_t reflection_coefficient_general(impedance_t z_load, impedance_t z_source);

/**
 * @brief Free impedance sweep data
 */
void impedance_sweep_free(impedance_sweep_t *sweep);

#ifdef __cplusplus
}
#endif

#endif /* IMPEDANCE_H */
