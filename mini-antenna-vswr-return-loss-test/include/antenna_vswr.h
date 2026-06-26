/**
 * @file antenna_vswr.h
 * @brief Core definitions for antenna VSWR, Return Loss, and Reflection Coefficient
 *
 * Knowledge Coverage: L1 Definitions, L2 Core Concepts, L4 Fundamental Laws
 *
 * Reference: Balanis, "Antenna Theory: Analysis and Design" (2016), Ch. 2, Ch. 14
 * Reference: Pozar, "Microwave Engineering" (2012), Ch. 2
 * Reference: Ulaby & Ravaioli, "Fundamentals of Applied Electromagnetics" (2015), Ch. 2
 *
 * Key theorems:
 *   - Reflection coefficient: Γ = (Z_L - Z₀) / (Z_L + Z₀)
 *   - VSWR: VSWR = (1 + |Γ|) / (1 - |Γ|)
 *   - Return Loss: RL(dB) = -20·log₁₀(|Γ|)
 *   - Mismatch Loss: ML(dB) = -10·log₁₀(1 - |Γ|²)
 *   - Power delivered: P_delivered = P_incident · (1 - |Γ|²)
 */

#ifndef ANTENNA_VSWR_H
#define ANTENNA_VSWR_H

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ── L1: Core Type Definitions ───────────────────────────── */

/**
 * @brief Complex number type for RF computations
 * Used throughout: reflection coefficient, impedance, admittance
 */
typedef struct {
    double real;
    double imag;
} complex_t;

/**
 * @brief VSWR measurement result
 *
 * VSWR (Voltage Standing Wave Ratio) is the ratio of maximum to minimum
 * voltage magnitude along a transmission line. A perfect match gives VSWR = 1.0.
 * Typical acceptable VSWR: < 2.0 (which corresponds to |Γ| < 0.333, RL > 9.5 dB)
 */
typedef struct {
    double vswr;
    double return_loss_db;
    double reflection_coeff_mag;
    double mismatch_loss_db;
    double power_delivered_ratio;
} vswr_result_t;

/**
 * @brief Standing wave pattern along a transmission line
 */
typedef struct {
    double distance_from_load;
    double voltage_magnitude;
    double voltage_min;
    double voltage_max;
    double position_vmin;
    double position_vmax;
} standing_wave_t;

/**
 * @brief Frequency-dependent VSWR sweep data
 */
typedef struct {
    size_t num_points;
    double *frequencies_hz;
    double *vswr;
    double *return_loss_db;
    double *reflection_coeff;
    double vswr_bandwidth_low;
    double vswr_bandwidth_high;
    double center_frequency;
    double min_vswr;
} vswr_sweep_t;

/**
 * @brief Antenna under test parameters
 */
typedef struct {
    double frequency_hz;
    double characteristic_impedance;
    complex_t load_impedance;
    complex_t source_impedance;
    double input_power_w;
} antenna_test_params_t;

/* ── L2: Core Concept Functions ──────────────────────────── */

/**
 * @brief Compute reflection coefficient Γ from load impedance
 *
 * Theorem: Γ = (Z_L - Z₀) / (Z_L + Z₀)
 */
complex_t reflection_coefficient_from_impedance(complex_t z_load, double z0);

/**
 * @brief Compute load impedance from reflection coefficient
 *
 * Inverse: Z_L = Z₀ · (1 + Γ) / (1 - Γ)
 */
complex_t impedance_from_reflection_coefficient(complex_t gamma, double z0);

/**
 * @brief Compute VSWR from reflection coefficient magnitude
 *
 * Theorem: VSWR = (1 + |Γ|) / (1 - |Γ|)
 */
double vswr_from_reflection_coefficient(double gamma_mag);

/**
 * @brief Compute reflection coefficient magnitude from VSWR
 *
 * |Γ| = (VSWR - 1) / (VSWR + 1)
 */
double reflection_coefficient_from_vswr(double vswr);

/**
 * @brief Compute Return Loss in dB from reflection coefficient magnitude
 *
 * RL(dB) = -20·log₁₀(|Γ|)
 */
double return_loss_db_from_reflection_coefficient(double gamma_mag);

/**
 * @brief Compute reflection coefficient magnitude from Return Loss in dB
 *
 * |Γ| = 10^(-RL_dB / 20)
 */
double reflection_coefficient_from_return_loss(double rl_db);

/**
 * @brief Compute Mismatch Loss in dB
 *
 * ML(dB) = -10·log₁₀(1 - |Γ|²)
 */
double mismatch_loss_db(double gamma_mag);

/**
 * @brief Compute power delivered ratio (P_delivered / P_incident)
 *
 * P_delivered / P_incident = 1 - |Γ|²
 */
double power_delivered_ratio(double gamma_mag);

/**
 * @brief Compute comprehensive VSWR result from load impedance
 */
vswr_result_t vswr_measure(complex_t z_load, double z0);

/**
 * @brief Compute VSWR directly from impedance magnitudes
 */
double vswr_from_impedance_magnitude(double z_load_mag, double z0);

/* ── L3: Standing Wave Analysis ──────────────────────────── */

/**
 * @brief Compute standing wave voltage magnitude at distance d from load
 *
 * |V(d)| = |V⁺| · √(1 + |Γ|² + 2·|Γ|·cos(2βd - θ_Γ))
 */
double standing_wave_voltage(complex_t gamma, double beta,
                              double distance, double v_incident);

/**
 * @brief Analyze full standing wave pattern
 */
standing_wave_t standing_wave_analyze(complex_t gamma, double beta,
                                       double distance, double v_incident);

/**
 * @brief Measure impedance using the standing wave method (slotted-line)
 */
complex_t impedance_from_standing_wave(double vswr_measured, double d_min,
                                        double beta, double z0);

/* ── L5: Frequency Sweep ─────────────────────────────────── */

typedef complex_t (*impedance_at_freq_fn)(double freq_hz, void *ctx);

int vswr_frequency_sweep(const antenna_test_params_t *params,
                          vswr_sweep_t *sweep,
                          impedance_at_freq_fn z_ant_func,
                          void *ctx);

/**
 * @brief Find VSWR bandwidth where VSWR ≤ target value
 */
int vswr_bandwidth_find(const vswr_sweep_t *sweep, double target_vswr,
                         double *f_low, double *f_high);

/**
 * @brief Free resources allocated by vswr_sweep_t
 */
void vswr_sweep_free(vswr_sweep_t *sweep);

/* ── Utility ──────────────────────────────────────────────── */

double complex_magnitude(complex_t c);
double complex_phase_rad(complex_t c);
complex_t complex_divide(complex_t c1, complex_t c2);
complex_t complex_multiply(complex_t c1, complex_t c2);
complex_t complex_add(complex_t c1, complex_t c2);
complex_t complex_subtract(complex_t c1, complex_t c2);
double db20_to_linear(double db);
double linear_to_db20(double x);
double db10_to_linear(double db);
double linear_to_db10(double x);

#ifdef __cplusplus
}
#endif

#endif /* ANTENNA_VSWR_H */
