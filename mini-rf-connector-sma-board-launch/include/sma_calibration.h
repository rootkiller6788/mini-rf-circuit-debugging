#ifndef SMA_CALIBRATION_H
#define SMA_CALIBRATION_H

/**
 * @file    sma_calibration.h
 * @brief   VNA Calibration & Measurement — L5/L6
 * @section Knowledge Coverage
 *   L5: Full 2-port calibration algorithms, error model mathematics
 *   L6: VNA measurement of SMA connector launches, fixture characterization
 *   L7: Test equipment application, production testing
 *
 * @section Course Alignment
 *   Stanford EE359 — Wireless (RF measurements)
 *   ETH 227-0411 — RF Measurement Techniques
 *   Michigan EECS 411 — Microwave Circuits Laboratory
 */

#include <stddef.h>
#include <stdint.h>
#include <math.h>
#include <complex.h>
#include "sma_rf_params.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ============================================================================
 * L5: VNA Error Models
 * ============================================================================ */

/** 8-term error model (simplified, for TRL) */
typedef struct {
    double complex edf;   /**< Forward directivity */
    double complex erf;   /**< Forward reflection tracking */
    double complex esf;   /**< Forward source match */
    double complex edr;   /**< Reverse directivity */
    double complex err;   /**< Reverse reflection tracking */
    double complex esr;   /**< Reverse source match */
    double complex etf;   /**< Forward transmission tracking */
    double complex etr;   /**< Reverse transmission tracking */
} sma_error_8term_t;

/** 12-term error model (full 2-port SOLT) */
typedef struct {
    double complex edf;   /**< Forward directivity */
    double complex esf;   /**< Forward source match */
    double complex erf;   /**< Forward reflection tracking */
    double complex elf;   /**< Forward load match */
    double complex etf;   /**< Forward transmission tracking */
    double complex exf;   /**< Forward crosstalk (isolation) */
    double complex edr;   /**< Reverse directivity */
    double complex esr;   /**< Reverse source match */
    double complex err;   /**< Reverse reflection tracking */
    double complex elr;   /**< Reverse load match */
    double complex etr;   /**< Reverse transmission tracking */
    double complex exr;   /**< Reverse crosstalk (isolation) */
} sma_error_12term_t;

/**
 * Convert 12-term error model to 8-term.
 * Drops crosstalk terms (assumes negligible).
 */
sma_error_8term_t sma_12term_to_8term(const sma_error_12term_t *e12);

/**
 * Convert 8-term error model to 12-term.
 * Sets crosstalk to zero.
 */
sma_error_12term_t sma_8term_to_12term(const sma_error_8term_t *e8);

/* ============================================================================
 * L5: SOLT Calibration Mathematics
 * ============================================================================ */

/**
 * One-port SOL calibration.
 *
 * Solves three-term error model (ED, ES, ER) from
 * measured S₁₁ of Open, Short, and Load standards.
 *
 * The one-port error model:
 *   S₁₁M = ED + ER·Γ_actual / (1 - ES·Γ_actual)
 *
 * Three equations, three unknowns → direct solution.
 *
 * @param s11_measured    Measured S₁₁ [Open, Short, Load]
 * @param gamma_actual    Actual Γ of [Open, Short, Load]
 * @param edf_out         Forward directivity output
 * @param esf_out         Forward source match output
 * @param erf_out         Forward reflection tracking output
 * @return 0 on success
 */
int sma_one_port_sol(const double complex s11_measured[3],
                     const double complex gamma_actual[3],
                     double complex *edf_out,
                     double complex *esf_out,
                     double complex *erf_out);

/**
 * Full 2-port SOLT calibration — compute 12 error terms.
 *
 * Algorithm:
 *   1. One-port SOL on port 1 → EDf, ESf, ERf
 *   2. One-port SOL on port 2 → EDr, ESr, ERr
 *   3. Thru measurement → ETf, ELf (forward) and ETr, ELr (reverse)
 *   4. Crosstalk from isolation measurement (optional)
 *
 * @param s11_open      Measured S₁₁ with Open on port 1
 * @param s11_short     Measured S₁₁ with Short on port 1
 * @param s11_load      Measured S₁₁ with Load on port 1
 * @param s22_open      Measured S₂₂ with Open on port 2
 * @param s22_short     Measured S₂₂ with Short on port 2
 * @param s22_load      Measured S₂₂ with Load on port 2
 * @param s_thru        Measured full 2-port with Thru
 * @param gamma_open    Actual Γ of Open standard
 * @param gamma_short   Actual Γ of Short standard
 * @param gamma_load    Actual Γ of Load standard
 * @param e12_out       Computed 12-term error model
 * @return 0 on success
 */
int sma_full_2port_solt(sma_sparam_2port_t s11_open,
                        sma_sparam_2port_t s11_short,
                        sma_sparam_2port_t s11_load,
                        sma_sparam_2port_t s22_open,
                        sma_sparam_2port_t s22_short,
                        sma_sparam_2port_t s22_load,
                        sma_sparam_2port_t s_thru,
                        double complex gamma_open,
                        double complex gamma_short,
                        double complex gamma_load,
                        sma_error_12term_t *e12_out);

/**
 * Apply 12-term error correction to 2-port measurement.
 *
 * Converts raw measured S-parameters to true (de-embedded) S-parameters
 * using the error model obtained from calibration.
 *
 * The correction inverts the error model:
 *   S_corrected = f⁻¹(S_measured, error_terms)
 *
 * Reference: "Formulations of the Basic Vector Network Analyzer Error Model,"
 *            IEEE MTT-S International, 1997
 *
 * @param s_raw      Raw measured S-parameters
 * @param e12        12-term error model from calibration
 * @param s_corr_out Corrected S-parameters
 * @return 0 on success, -1 if correction fails
 */
int sma_correct_2port(sma_sparam_2port_t s_raw,
                      const sma_error_12term_t *e12,
                      sma_sparam_2port_t *s_corr_out);

/* ============================================================================
 * L6: Fixture Characterization — Adapter Removal
 * ============================================================================ */

/**
 * Adapter characterization using two known adapters.
 *
 * Given two adapters A and B with unknown S-parameters,
 * measure three configurations:
 *   1. A alone (1-port)
 *   2. B alone (1-port)
 *   3. A + B cascaded (2-port)
 *
 * Solve for individual adapter S-parameters using
 * ABCD matrix decomposition.
 *
 * Reference: "De-embedding and Embedding S-Parameter Networks Using
 *            a Vector Network Analyzer," Agilent AN 1364-1
 *
 * @param s_a_1port    Measured 1-port S of adapter A
 * @param s_b_1port    Measured 1-port S of adapter B
 * @param s_cascade    Measured 2-port S of A+B cascade
 * @param s_a_2port_out  De-embedded 2-port S of adapter A
 * @param s_b_2port_out  De-embedded 2-port S of adapter B
 * @return 0 on success
 */
int sma_adapter_characterization(sma_sparam_2port_t s_a_1port,
                                  sma_sparam_2port_t s_b_1port,
                                  sma_sparam_2port_t s_cascade,
                                  sma_sparam_2port_t *s_a_2port_out,
                                  sma_sparam_2port_t *s_b_2port_out);

/**
 * Fixture removal by through measurement.
 *
 * If two identical fixtures are available, measure:
 *   1. Fixture-DUT-Fixture
 *   2. Fixture-Fixture (back-to-back)
 *
 * De-embed DUT by removing one fixture at each port.
 *
 * @param s_measured      Fixture-DUT-Fixture measurement
 * @param s_fixture_thru  Fixture-Fixture measurement (back-to-back)
 * @param s_dut_out       De-embedded DUT S-parameters
 * @return 0 on success
 */
int sma_fixture_removal(sma_sparam_2port_t s_measured,
                        sma_sparam_2port_t s_fixture_thru,
                        sma_sparam_2port_t *s_dut_out);

/* ============================================================================
 * L6: Time-Domain Gating for Connector Isolation
 * ============================================================================ */

/**
 * Time-domain gating to isolate connector response.
 *
 * Applies a window in the time domain to select only the
 * connector contribution from a combined measurement.
 * Uses FFT to convert between frequency and time domains.
 *
 * Algorithm:
 *   1. S(f) → S(t) via inverse FFT
 *   2. Apply time-domain window (gate)
 *   3. S(t) → S(f) via forward FFT
 *
 * @param s_freq         Frequency-domain S-parameters [n_freq]
 * @param freqs_hz       Frequency array
 * @param n_freq         Number of frequency points
 * @param gate_start_ps  Gate start time (ps)
 * @param gate_stop_ps   Gate stop time (ps)
 * @param s_gated_out    Gated S-parameters output
 * @return 0 on success
 */
int sma_time_domain_gating(const sma_sparam_2port_t *s_freq,
                           const double *freqs_hz, int n_freq,
                           double gate_start_ps, double gate_stop_ps,
                           sma_sparam_2port_t *s_gated_out);

#ifdef __cplusplus
}
#endif

#endif /* SMA_CALIBRATION_H */
