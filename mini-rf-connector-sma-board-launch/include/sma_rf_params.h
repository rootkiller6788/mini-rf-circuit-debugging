#ifndef SMA_RF_PARAMS_H
#define SMA_RF_PARAMS_H

/**
 * @file    sma_rf_params.h
 * @brief   RF Parameter Computation — S-parameters, VSWR, Impedance, De-embedding
 * @section Knowledge Coverage
 *   L1: VSWR, return loss, insertion loss, impedance mismatch
 *   L3: S-parameter math, impedance transformations, Smith chart utilities
 *   L4: Transmission line theory, reflection coefficient, power transfer
 *   L5: De-embedding algorithms (SOLT, TRL, LRRM)
 *   L6: VNA measurement, calibration, error correction
 *
 * @section Course Alignment
 *   MIT 6.630 — EM Waves (S-parameters)
 *   Stanford EE359 — Wireless (RF measurements)
 *   Berkeley EE117 — EM Waves (network parameters)
 *   ETH 227-0411 — RF Measurement Techniques
 */

#include <stddef.h>
#include <stdint.h>
#include <math.h>
#include <complex.h>
#include "sma_connector.h"
#include "sma_launch_geometry.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ============================================================================
 * L1: Core RF Definitions — Reflection, VSWR, Losses
 * ============================================================================ */

/**
 * Compute reflection coefficient from impedance.
 *
 * Γ = (Z_L - Z₀) / (Z_L + Z₀)
 *
 * @param z_load   Load impedance (Ω, complex)
 * @param z0       Reference impedance (Ω, real)
 * @return Complex reflection coefficient
 */
double complex sma_reflection_coefficient(double complex z_load, double z0);

/**
 * Compute VSWR from reflection coefficient magnitude.
 *
 * VSWR = (1 + |Γ|) / (1 - |Γ|)
 *
 * @param gamma  Reflection coefficient
 * @return VSWR (dimensionless, ≥ 1.0)
 */
double sma_vswr_from_gamma(double complex gamma);

/**
 * Compute reflection coefficient magnitude from VSWR.
 *
 * |Γ| = (VSWR - 1) / (VSWR + 1)
 *
 * @param vswr  Voltage standing wave ratio
 * @return Reflection coefficient magnitude
 */
double sma_gamma_mag_from_vswr(double vswr);

/**
 * Compute return loss from reflection coefficient.
 *
 * RL = -20·log₁₀(|Γ|)  dB
 *
 * @param gamma  Reflection coefficient
 * @return Return loss in dB (positive number, larger = better)
 */
double sma_return_loss(double complex gamma);

/**
 * Compute insertion loss from S₂₁.
 *
 * IL = -20·log₁₀(|S₂₁|)  dB
 *
 * @param s21  Transmission S-parameter
 * @return Insertion loss in dB
 */
double sma_insertion_loss(double complex s21);

/**
 * Compute mismatch loss.
 *
 * ML = -10·log₁₀(1 - |Γ|²)  dB
 *
 * Power lost due to impedance mismatch.
 *
 * @param gamma  Reflection coefficient
 * @return Mismatch loss in dB
 */
double sma_mismatch_loss(double complex gamma);

/**
 * Impedance from reflection coefficient.
 *
 * Z_L = Z₀ · (1 + Γ) / (1 - Γ)
 *
 * @param gamma  Reflection coefficient
 * @param z0     Reference impedance (Ω)
 * @return Load impedance (complex Ω)
 */
double complex sma_impedance_from_gamma(double complex gamma, double z0);

/* ============================================================================
 * L3: S-Parameter Mathematics
 * ============================================================================ */

/**
 * Check if a 2-port S-parameter matrix is passive.
 *
 * Conditions:
 *   |S₁₁|² + |S₂₁|² ≤ 1
 *   |S₁₂|² + |S₂₂|² ≤ 1
 *   Eigenvalues of (I - S^H S) ≥ 0
 *
 * @param s  S-parameter matrix
 * @return 1 if passive, 0 if not
 */
int sma_is_passive(sma_sparam_2port_t s);

/**
 * Check if a 2-port S-parameter matrix is reciprocal.
 *
 * Condition: S₁₂ = S₂₁
 *
 * @param s  S-parameter matrix
 * @param tolerance  Numerical tolerance
 * @return 1 if reciprocal within tolerance
 */
int sma_is_reciprocal(sma_sparam_2port_t s, double tolerance);

/**
 * Check if a 2-port S-parameter matrix is lossless.
 *
 * Condition: S^H · S = I
 *
 * @param s  S-parameter matrix
 * @param tolerance  Numerical tolerance
 * @return 1 if lossless within tolerance
 */
int sma_is_lossless(sma_sparam_2port_t s, double tolerance);

/**
 * Compute the stability factor (Rollet K-factor).
 *
 * K = (1 - |S₁₁|² - |S₂₂|² + |Δ|²) / (2·|S₁₂·S₂₁|)
 * where Δ = S₁₁·S₂₂ - S₁₂·S₂₁
 *
 * Unconditionally stable when K > 1 and |Δ| < 1.
 *
 * Reference: Rollett, "Stability and Power-Gain Invariants," IRE CT-9, 1962
 *
 * @param s  S-parameter matrix
 * @return Rollet K-factor
 */
double sma_rollet_k_factor(sma_sparam_2port_t s);

/**
 * Compute maximum available gain (MAG) in dB.
 *
 * MAG = 10·log₁₀(|S₂₁/S₁₂| · (K - √(K² - 1)))  for K ≥ 1
 *
 * @param s  S-parameter matrix
 * @return MAG in dB, or -INFINITY if conditionally unstable
 */
double sma_max_available_gain(sma_sparam_2port_t s);

/**
 * Compute group delay from S₂₁ phase.
 *
 * τ_g = -dφ/dω ≈ -(Δφ / Δω)
 *
 * @param s1  S-parameters at frequency f1
 * @param s2  S-parameters at frequency f2 (f2 > f1)
 * @param f1_hz  Lower frequency in Hz
 * @param f2_hz  Upper frequency in Hz
 * @return Group delay in seconds
 */
double sma_group_delay(sma_sparam_2port_t s1, sma_sparam_2port_t s2,
                       double f1_hz, double f2_hz);

/* ============================================================================
 * L3/L5: Smith Chart Utilities
 * ============================================================================ */

/**
 * Convert impedance to Smith chart normalized coordinates.
 *
 * z = r + jx = Z_L / Z₀
 *
 * Smith chart center: (0, 0)
 * Unit circle radius: 1
 * Real axis: r ≥ 0
 *
 * @param impedance  Impedance in Ω (complex)
 * @param z0         Reference impedance in Ω
 * @param r_out      Normalized resistance (output)
 * @param x_out      Normalized reactance (output)
 */
void sma_to_normalized_impedance(double complex impedance, double z0,
                                 double *r_out, double *x_out);

/**
 * Convert normalized impedance to reflection coefficient.
 *
 * Γ = (z - 1) / (z + 1)  where z = r + jx
 *
 * @param r  Normalized resistance
 * @param x  Normalized reactance
 * @return Complex reflection coefficient
 */
double complex sma_normalized_to_gamma(double r, double x);

/**
 * Compute the normalized impedance of a transmission line of length L.
 *
 * Z_in = Z₀ · (Z_L + j·Z₀·tan(βL)) / (Z₀ + j·Z_L·tan(βL))
 *
 * @param z_load    Load impedance (Ω, complex)
 * @param z0        Line characteristic impedance (Ω)
 * @param beta      Phase constant (rad/m)
 * @param length_m  Line length (m)
 * @return Input impedance (Ω, complex)
 */
double complex sma_tline_input_impedance(double complex z_load, double z0,
                                          double beta, double length_m);

/**
 * Compute the impedance at a distance d from the load along a transmission line.
 */
double complex sma_impedance_at_distance(double complex z_load, double z0,
                                          double beta, double distance_m);

/**
 * Quarter-wave transformer impedance.
 *
 * Z₁ = √(Z₀ · Z_L)
 *
 * @param z0    Source impedance (Ω)
 * @param zl    Load impedance (Ω)
 * @return Required quarter-wave line impedance (Ω)
 */
double sma_quarter_wave_z(double z0, double zl);

/* ============================================================================
 * L5: De-embedding Algorithms
 * ============================================================================ */

/**
 * Calibration standard types for VNA calibration.
 */
typedef enum {
    CAL_STANDARD_OPEN     = 0,  /**< Open circuit standard */
    CAL_STANDARD_SHORT    = 1,  /**< Short circuit standard */
    CAL_STANDARD_LOAD     = 2,  /**< Matched load (broadband) */
    CAL_STANDARD_THRU     = 3,  /**< Through connection */
    CAL_STANDARD_LINE     = 4,  /**< Delay line (TRL calibration) */
    CAL_STANDARD_REFLECT  = 5,  /**< Unknown reflect (TRL calibration) */
    CAL_STANDARD_COUNT    = 6
} sma_cal_standard_type_t;

/** Definition of a calibration standard */
typedef struct {
    sma_cal_standard_type_t type;
    double z0;                       /**< Characteristic impedance */
    double delay_ps;                 /**< Electrical delay (ps) */
    double loss_db_per_ghz_sqrt;     /**< Loss coefficient (dB/√GHz) */
    double c0_fF;                    /**< Open: fringe capacitance (fF) */
    double c1_fF_per_ghz;            /**< Open: frequency-dependent capacitance */
    double l0_pH;                    /**< Short: residual inductance (pH) */
    double l1_pH_per_ghz;            /**< Short: frequency-dependent inductance */
    double load_z0;                  /**< Load: actual impedance (may differ from 50 Ω) */
} sma_cal_standard_t;

/**
 * SOLT (Short-Open-Load-Thru) calibration.
 *
 * Solves 12-term error model for VNA measurement correction.
 * Removes systematic errors: directivity, source match, reflection tracking,
 * load match, and transmission tracking.
 *
 * The 12-term model:
 *   Reflection: S₁₁M = ED + ERT·S₁₁ / (1 - ES·S₁₁)
 *   Transmission: S₂₁M = ET + ERT·S₂₁ / (1 - ES·S₁₁) + ...
 *
 * Full 2-port error adapter model:
 *   [S₁₁M S₁₂M]   [ED1   0  ]   [ERT1  0  ] [S₁₁ S₁₂] [1-ES1·S₁₁  ...]⁻¹
 *   [S₂₁M S₂₂M] = [ 0  ED2  ] + [  0 ERT2 ] [S₂₁ S₂₂] [ ...  1-ES2·S₂₂]
 *
 * Reference: "Network Analyzer Calibration" — Agilent Application Note 1287-3
 *
 * @param s11_open     Measured S₁₁ with Open standard
 * @param s11_short    Measured S₁₁ with Short standard
 * @param s11_load     Measured S₁₁ with Load standard
 * @param s_thru       Measured 2-port S with Thru standard
 * @param std_open     Open standard definition
 * @param std_short    Short standard definition
 * @param std_load     Load standard definition
 * @param std_thru     Thru standard definition
 * @param err_terms_out  Output: 12 error terms array
 * @return 0 on success, -1 if calibration fails
 */
int sma_solt_calibration(sma_sparam_2port_t s11_open,
                         sma_sparam_2port_t s11_short,
                         sma_sparam_2port_t s11_load,
                         sma_sparam_2port_t s_thru,
                         const sma_cal_standard_t *std_open,
                         const sma_cal_standard_t *std_short,
                         const sma_cal_standard_t *std_load,
                         const sma_cal_standard_t *std_thru,
                         double complex err_terms_out[12]);

/**
 * TRL (Thru-Reflect-Line) calibration.
 *
 * Does not require fully known standards — only:
 *   - Thru: Z₀ known
 *   - Reflect: |Γ| = 1, phase ≈ known
 *   - Line: Z₀ known, phase difference from Thru known
 *
 * Reference: Engen & Hoer, "Thru-Reflect-Line: An Improved Technique for
 *            Calibrating the Dual Six-Port Automatic Network Analyzer," MTT-27, 1979
 *
 * @param s_thru       Measured Thru S-parameters
 * @param s_reflect    Measured Reflect S-parameters
 * @param s_line       Measured Line S-parameters
 * @param line_length_m  Line physical length difference from Thru
 * @param z0           Line characteristic impedance
 * @param er_eff       Effective dielectric constant
 * @param err_terms_out  Output: 12 error terms
 * @return 0 on success, -1 on failure (e.g., line too short/long for frequency)
 */
int sma_trl_calibration(sma_sparam_2port_t s_thru,
                        sma_sparam_2port_t s_reflect,
                        sma_sparam_2port_t s_line,
                        double line_length_m, double z0, double er_eff,
                        double complex err_terms_out[12]);

/**
 * Apply error correction (de-embed) to raw measured DUT S-parameters.
 *
 * Converts raw measured parameters to corrected (de-embedded) parameters
 * using the 12-term error model coefficients obtained from calibration.
 *
 * @param s_measured    Raw measured S-parameters
 * @param err_terms     12 error terms from calibration
 * @param s_corrected_out  De-embedded S-parameters output
 * @return 0 on success
 */
int sma_deembed(sma_sparam_2port_t s_measured,
                const double complex err_terms[12],
                sma_sparam_2port_t *s_corrected_out);

/**
 * Simple port extension / adapter removal by subtracting electrical delay.
 *
 * Removes the phase rotation and loss of a known adapter or fixture.
 *
 * @param s_measured     Measured S-parameters
 * @param delay_ps       Electrical delay of the adapter (ps)
 * @param loss_db_ghz_sqrt Loss coefficient (dB/√GHz)
 * @param frequency_hz   Measurement frequency
 * @return De-embedded S-parameters
 */
sma_sparam_2port_t sma_port_extension(sma_sparam_2port_t s_measured,
                                       double delay_ps,
                                       double loss_db_ghz_sqrt,
                                       double frequency_hz);

/* ============================================================================
 * L4: Power Transfer & Friis Equation for Connector Cascades
 * ============================================================================ */

/**
 * Compute available power gain through a connector cascade.
 *
 * G_avail = |S₂₁|² · (1 - |Γ_S|²) / (|1 - S₁₁·Γ_S|² · (1 - |Γ_out|²))
 *
 * where Γ_out = S₂₂ + S₁₂·S₂₁·Γ_S / (1 - S₁₁·Γ_S)
 *
 * @param s_connector    Connector S-parameters
 * @param gamma_source   Source reflection coefficient
 * @return Available power gain (linear, < 1 for passive)
 */
double sma_connector_power_gain(sma_sparam_2port_t s_connector,
                                double complex gamma_source);

/**
 * Compute transducer power gain of a connector.
 *
 * G_T = power delivered to load / power available from source
 *     = |S₂₁|² · (1 - |Γ_S|²) · (1 - |Γ_L|²) / |(1 - S₁₁·Γ_S)·(1 - S₂₂·Γ_L) - S₁₂·S₂₁·Γ_S·Γ_L|²
 *
 * @param s_connector  Connector S-parameters
 * @param gamma_source Source reflection coefficient
 * @param gamma_load   Load reflection coefficient
 * @return Transducer power gain (linear)
 */
double sma_transducer_gain(sma_sparam_2port_t s_connector,
                           double complex gamma_source,
                           double complex gamma_load);

/**
 * Friis noise figure cascade for connector + LNA.
 *
 * F_total = F₁ + (F₂ - 1)/G₁ + (F₃ - 1)/(G₁·G₂) + ...
 *
 * For a connector (passive), F = IL (in linear), G = 1/IL
 *
 * @param connector_il_db    Connector insertion loss in dB
 * @param lna_noise_fig_db   LNA noise figure in dB
 * @param lna_gain_db        LNA gain in dB
 * @return System noise figure in dB (referenced to connector input)
 */
double sma_cascade_noise_figure(double connector_il_db,
                                double lna_noise_fig_db,
                                double lna_gain_db);

/**
 * Compute the noise temperature contribution of a connector.
 *
 * T_connector = (L - 1) · T_physical
 *
 * where L = 10^(IL_dB/10) is the loss factor (linear >= 1)
 *
 * @param il_db         Connector insertion loss in dB
 * @param t_physical_k  Physical temperature in Kelvin
 * @return Connector noise temperature in K
 */
double sma_connector_noise_temperature(double il_db, double t_physical_k);

#ifdef __cplusplus
}
#endif

#endif /* SMA_RF_PARAMS_H */
