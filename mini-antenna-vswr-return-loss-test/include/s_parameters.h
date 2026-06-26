/**
 * @file s_parameters.h
 * @brief S-parameter (Scattering Parameter) definitions and computations
 *
 * Knowledge Coverage: L1 Definitions, L2 Core Concepts, L3 Mathematical Structures
 *
 * Reference: Pozar, "Microwave Engineering" (2012), Ch. 4
 * Reference: Balanis, "Antenna Theory" (2016), Ch. 14
 *
 * S-parameters describe the input-output relationship of an N-port network
 * in terms of incident and reflected power waves, rather than voltages and currents.
 * They are the standard representation for RF/microwave measurements above ~100 MHz.
 *
 * Key definitions:
 *   a_i = (V_i + Z₀·I_i) / (2·√Z₀)  — incident power wave at port i
 *   b_i = (V_i - Z₀·I_i) / (2·√Z₀)  — reflected power wave at port i
 *   S_ij = b_i / a_j | a_k=0 for k≠j  — S-parameter from port j to port i
 */

#ifndef S_PARAMETERS_H
#define S_PARAMETERS_H

#include "antenna_vswr.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ── L1: Type Definitions ────────────────────────────────── */

/**
 * @brief S-parameter (complex)
 *
 * For a 1-port device (antenna): S11 = Γ (reflection coefficient)
 *   |S11|² = power reflected / power incident
 *
 * For a 2-port device:
 *   S11 = input reflection coefficient (output terminated in Z₀)
 *   S21 = forward transmission coefficient (output terminated in Z₀)
 *   S12 = reverse transmission coefficient (input terminated in Z₀)
 *   S22 = output reflection coefficient (input terminated in Z₀)
 */
typedef struct {
    complex_t s11;
    complex_t s21;
    complex_t s12;
    complex_t s22;
} s_params_2port_t;

/**
 * @brief 1-port S-parameter (reflection only)
 */
typedef struct {
    complex_t s11;
} s_params_1port_t;

/**
 * @brief S-parameter matrix for an N-port device
 */
typedef struct {
    size_t num_ports;
    complex_t *data;       /**< Row-major N×N matrix of S-parameters */
} s_params_nport_t;

/**
 * @brief S-parameter measurement with frequency
 */
typedef struct {
    double frequency_hz;
    s_params_2port_t s_params;
} s_param_point_t;

/**
 * @brief Frequency sweep of S-parameters
 */
typedef struct {
    size_t num_points;
    s_param_point_t *points;
    double z0;             /**< Reference impedance for all ports */
} s_param_sweep_t;

/**
 * @brief Stability analysis result
 */
typedef struct {
    double k_factor;       /**< Rollett stability factor K (K > 1 = unconditionally stable) */
    double delta_mag;      /**< |Δ| = |S11·S22 - S12·S21| */
    double mu_factor;      /**< μ factor (μ > 1 = unconditionally stable) */
    int is_unconditionally_stable;
} stability_result_t;

/* ── L2: Core S-Parameter Functions ──────────────────────── */

/**
 * @brief Convert S11 to input impedance
 *
 * Z_in = Z₀ · (1 + S11) / (1 - S11)
 *
 * This is the most common operation in antenna measurement:
 * a VNA measures S11, and we convert to antenna input impedance.
 */
complex_t s11_to_impedance(complex_t s11, double z0);

/**
 * @brief Convert input impedance to S11
 *
 * S11 = (Z_in - Z₀) / (Z_in + Z₀)
 */
complex_t impedance_to_s11(complex_t z_in, double z0);

/**
 * @brief Compute S11 magnitude in dB: 20·log₁₀(|S11|)
 *
 * This equals -Return_Loss:
 *   S11_dB = 20·log₁₀(|S11|) = -RL
 *   If S11_dB = -10 dB → |S11| = 0.316 → RL = 10 dB → VSWR = 1.92
 */
double s11_to_db(complex_t s11);

/**
 * @brief Compute S21 (forward gain) in dB: 20·log₁₀(|S21|)
 */
double s21_to_db(complex_t s21);

/**
 * @brief Convert S-parameters to Z-parameters (impedance matrix)
 *
 * For 2-port:
 *   Z11 = Z₀·((1+S11)(1-S22)+S12·S21) / Δ
 *   Z12 = Z₀·2·S12 / Δ
 *   Z21 = Z₀·2·S21 / Δ
 *   Z22 = Z₀·((1-S11)(1+S22)+S12·S21) / Δ
 * where Δ = (1-S11)(1-S22) - S12·S21
 */
typedef struct {
    complex_t z11, z12, z21, z22;
} z_params_2port_t;

z_params_2port_t s_to_z_params(const s_params_2port_t *s, double z0);

/**
 * @brief Convert Z-parameters to S-parameters (inverse of above)
 */
s_params_2port_t z_to_s_params(const z_params_2port_t *z, double z0);

/**
 * @brief Convert S-parameters to Y-parameters (admittance matrix)
 *
 * Y = (1/Z₀)·(I - S)·(I + S)^(-1)  in matrix form
 */
typedef struct {
    complex_t y11, y12, y21, y22;
} y_params_2port_t;

y_params_2port_t s_to_y_params(const s_params_2port_t *s, double z0);

/**
 * @brief Convert Y-parameters to S-parameters
 */
s_params_2port_t y_to_s_params(const y_params_2port_t *y, double z0);

/* ── L3: Multi-Port Operations ───────────────────────────── */

/**
 * @brief Cascade two 2-port networks (S-parameter multiplication)
 *
 * When network A drives network B:
 *   S11 = S11_A + (S12_A·S21_A·S11_B) / (1 - S22_A·S11_B)
 *   S21 = (S21_A·S21_B) / (1 - S22_A·S11_B)
 *   S12 = (S12_A·S12_B) / (1 - S22_A·S11_B)
 *   S22 = S22_B + (S12_B·S21_B·S22_A) / (1 - S22_A·S11_B)
 *
 * This is essential for de-embedding VNA measurements (removing cable effects).
 */
s_params_2port_t s_params_cascade(const s_params_2port_t *a,
                                   const s_params_2port_t *b);

/**
 * @brief De-embed network B from cascaded measurement A+B
 *
 * Given measurement M = cascade(A, B) and known B, recover A.
 * This is the mathematical inverse of cascade.
 */
s_params_2port_t s_params_deembed(const s_params_2port_t *m,
                                   const s_params_2port_t *b);

/* ── L4: Stability Analysis ──────────────────────────────── */

/**
 * @brief Compute Rollett stability factor K
 *
 * K = (1 - |S11|² - |S22|² + |Δ|²) / (2·|S12·S21|)
 * where Δ = S11·S22 - S12·S21
 *
 * Unconditional stability: K > 1 AND |Δ| < 1
 */
stability_result_t stability_analyze(const s_params_2port_t *s);

/**
 * @brief Compute maximum available gain (MAG) in dB
 *
 * MAG is defined only when K ≥ 1:
 *   MAG = 10·log₁₀(|S21|/|S12|) + 10·log₁₀(K - √(K²-1))
 *
 * For K < 1, maximum stable gain (MSG) is used:
 *   MSG = 10·log₁₀(|S21|/|S12|)
 */
double max_available_gain_db(const s_params_2port_t *s);

/* ── L7: File I/O for S-parameter Data ───────────────────── */

/**
 * @brief Read Touchstone format S-parameter file (.s1p or .s2p)
 *
 * Touchstone format is the industry standard for S-parameter data exchange.
 * Format: freq  |S11| ∠S11  |S21| ∠S21  |S12| ∠S12  |S22| ∠S22
 *         (Hz)   (linear) (deg)  ...
 *
 * @param filename  Path to .sNp file
 * @param z0        Reference impedance (default 50 if not in header)
 * @return Populated sweep, NULL on error. Caller must free with s_param_sweep_free.
 */
s_param_sweep_t *s_params_read_touchstone(const char *filename, double z0);

/**
 * @brief Write Touchstone format S-parameter file
 */
int s_params_write_touchstone(const char *filename, const s_param_sweep_t *sweep);

/**
 * @brief Free S-parameter sweep data
 */
void s_param_sweep_free(s_param_sweep_t *sweep);

/**
 * @brief Free N-port S-parameter matrix
 */
void s_params_nport_free(s_params_nport_t *sp);

#ifdef __cplusplus
}
#endif

#endif /* S_PARAMETERS_H */
