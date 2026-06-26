#ifndef SMA_TRANSMISSION_LINE_H
#define SMA_TRANSMISSION_LINE_H

/**
 * @file    sma_transmission_line.h
 * @brief   Transmission Line Models for SMA Connector — L3/L4
 * @section Knowledge Coverage
 *   L3: Telegrapher's equations, distributed RLGC model, wave equation
 *   L4: Transmission line theory, phase velocity, dispersion, skin effect
 *   L5: Time-domain reflectometry (TDR), impedance profile reconstruction
 *   L6: Lossy line modeling, dielectric dispersion models (Debye, Djordjevic-Sarkar)
 *
 * @section Course Alignment
 *   MIT 6.630 — EM Waves (Telegrapher's equations)
 *   Berkeley EE117 — Transmission Lines
 *   Michigan EECS 411 — Microwave Engineering
 */

#include <stddef.h>
#include <stdint.h>
#include <math.h>
#include <complex.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ============================================================================
 * L1/L3: RLGC Per-Unit-Length Parameters
 * ============================================================================ */

/**
 * Per-unit-length RLGC parameters for a transmission line.
 *
 * These are the distributed circuit elements in Telegrapher's equations:
 *
 *   dV/dz = -(R + jωL)·I
 *   dI/dz = -(G + jωC)·V
 */
typedef struct {
    double R;  /**< Resistance per unit length (Ω/m) */
    double L;  /**< Inductance per unit length (H/m) */
    double G;  /**< Conductance per unit length (S/m) */
    double C;  /**< Capacitance per unit length (F/m) */
} sma_rlgc_params_t;

/**
 * Compute RLGC parameters for a lossless air-dielectric coaxial line.
 *
 * R = 0, G = 0 (lossless)
 * L = (μ₀/2π) · ln(b/a)
 * C = (2π·ε₀) / ln(b/a)
 *
 * @param inner_radius_m  Center conductor radius (a)
 * @param outer_radius_m  Outer conductor inner radius (b)
 * @param er              Dielectric relative permittivity
 * @return RLGC parameters
 */
sma_rlgc_params_t sma_coaxial_rlgc_lossless(double inner_radius_m,
                                              double outer_radius_m, double er);

/**
 * Compute RLGC parameters for a lossy coaxial line.
 *
 * Includes skin-effect resistance and dielectric loss.
 *
 * R = (R_s / (2π)) · (1/a + 1/b)  where R_s = √(π·f·μ₀·ρ)
 * G = 2π·ω·ε₀·ε_r·tanδ / ln(b/a)
 *
 * @param inner_radius_m  Center conductor radius
 * @param outer_radius_m  Outer conductor inner radius
 * @param er              Dielectric relative permittivity
 * @param tan_delta       Dielectric loss tangent
 * @param resistivity_ohm_m Conductor resistivity (Ω·m)
 * @param frequency_hz    Operating frequency
 * @return RLGC parameters
 */
sma_rlgc_params_t sma_coaxial_rlgc_lossy(double inner_radius_m,
                                           double outer_radius_m, double er,
                                           double tan_delta,
                                           double resistivity_ohm_m,
                                           double frequency_hz);

/* ============================================================================
 * L3/L4: Wave Propagation Parameters Derived from RLGC
 * ============================================================================ */

/**
 * Compute complex propagation constant γ from RLGC.
 *
 * γ = √((R + jωL)·(G + jωC)) = α + jβ
 *
 * where α = attenuation constant (Np/m), β = phase constant (rad/m)
 *
 * @param rlgc         RLGC parameters
 * @param frequency_hz Operating frequency
 * @return Complex propagation constant (Np/m + j·rad/m)
 */
double complex sma_gamma_from_rlgc(sma_rlgc_params_t rlgc, double frequency_hz);

/**
 * Compute characteristic impedance from RLGC.
 *
 * Z₀ = √((R + jωL)/(G + jωC))
 *
 * For lossless case: Z₀ = √(L/C)
 *
 * @param rlgc         RLGC parameters
 * @param frequency_hz Operating frequency
 * @return Complex characteristic impedance (Ω)
 */
double complex sma_z0_from_rlgc(sma_rlgc_params_t rlgc, double frequency_hz);

/**
 * Compute phase velocity from beta.
 *
 * v_p = ω / β
 *
 * @param beta            Phase constant (rad/m)
 * @param frequency_hz    Frequency (Hz)
 * @return Phase velocity (m/s)
 */
double sma_phase_velocity(double beta, double frequency_hz);

/**
 * Compute wavelength in the transmission line.
 *
 * λ = 2π / β = v_p / f
 *
 * @param beta  Phase constant (rad/m)
 * @return Wavelength (m)
 */
double sma_wavelength_from_beta(double beta);

/**
 * Compute effective permittivity from phase velocity.
 *
 * ε_eff = (c₀ / v_p)²
 *
 * @param v_p  Phase velocity (m/s)
 * @return Effective relative permittivity
 */
double sma_eps_eff_from_vp(double v_p);

/* ============================================================================
 * L5: Time-Domain Reflectometry (TDR)
 * ============================================================================ */

/**
 * TDR impedance profile reconstruction.
 *
 * From a measured TDR reflection waveform, reconstruct the impedance
 * profile along the transmission line.
 *
 * Algorithm (layer-peeling):
 *   For each time step i:
 *     Γ_i = (V_reflected[i] - V_reflected[i-1]) / V_incident
 *     Z_i = Z_{i-1} · (1 + Γ_i) / (1 - Γ_i)
 *
 * Reference: "TDR Impedance Measurements: A Foundation for Signal Integrity"
 *            Tektronix Application Note
 *
 * @param tdr_waveform   Sampled TDR voltage waveform
 * @param n_samples      Number of samples
 * @param dt_ps          Time step in picoseconds
 * @param vp             Phase velocity (fraction of c)
 * @param z0_initial     Initial impedance (Ω), typically 50
 * @param impedance_profile_out  Output impedance profile [n_samples]
 * @param distance_axis_out      Output distance axis in mm [n_samples]
 * @return 0 on success
 */
int sma_tdr_impedance_profile(const double *tdr_waveform, int n_samples,
                               double dt_ps, double vp, double z0_initial,
                               double *impedance_profile_out,
                               double *distance_axis_out);

/**
 * Simulate TDR response of an impedance discontinuity.
 *
 * Generates a simulated TDR waveform for a step-function excitation
 * encountering an impedance profile.
 *
 * @param impedance_profile  Array of impedances vs distance
 * @param distance_mm        Array of distance values in mm
 * @param n_points           Number of points
 * @param rise_time_ps       Step rise time (10%-90%) in ps
 * @param dt_ps              Output time step in ps
 * @param n_steps            Number of output time steps
 * @param waveform_out       Output TDR waveform
 * @return 0 on success
 */
int sma_tdr_simulate(const double *impedance_profile,
                     const double *distance_mm, int n_points,
                     double rise_time_ps, double dt_ps, int n_steps,
                     double *waveform_out);

/**
 * Locate and characterize impedance discontinuities from TDR.
 *
 * Analysis returns the position, magnitude, type (capacitive/inductive),
 * and equivalent lumped element of each discontinuity.
 */
typedef struct {
    double position_mm;          /**< Position along line */
    double z_before;             /**< Impedance before discontinuity */
    double z_after;              /**< Impedance after discontinuity */
    double peak_deviation;       /**< Peak impedance deviation */
    int    is_capacitive;        /**< 1 = capacitive dip, 0 = inductive peak */
    double equiv_capacitance_fF; /**< Equivalent capacitance (if capacitive) */
    double equiv_inductance_pH;  /**< Equivalent inductance (if inductive) */
} sma_tdr_discontinuity_t;

/**
 * Analyze TDR impedance profile for discontinuities.
 *
 * @param impedance_profile  Impedance vs distance
 * @param distance_mm        Distance axis
 * @param n_points           Number of points
 * @param z_nominal          Nominal impedance for thresholding
 * @param threshold_pct      Deviation threshold (% of Z_nominal)
 * @param disc_out           Output discontinuity array
 * @param max_discontinuities Maximum to find
 * @return Number of discontinuities found
 */
int sma_tdr_find_discontinuities(const double *impedance_profile,
                                  const double *distance_mm, int n_points,
                                  double z_nominal, double threshold_pct,
                                  sma_tdr_discontinuity_t *disc_out,
                                  int max_discontinuities);

/* ============================================================================
 * L8: Dielectric Dispersion Models
 * ============================================================================ */

/**
 * Debye dielectric relaxation model.
 *
 * ε_r(f) = ε_∞ + (ε_s - ε_∞) / (1 + j·f/f_r)
 *
 * where ε_s = static permittivity, ε_∞ = optical limit,
 * f_r = relaxation frequency
 *
 * @param frequency_hz    Frequency
 * @param eps_static      Static (low frequency) permittivity
 * @param eps_inf         High-frequency limit permittivity
 * @param f_relaxation_hz Relaxation frequency
 * @return Complex permittivity
 */
double complex sma_debye_permittivity(double frequency_hz,
                                        double eps_static, double eps_inf,
                                        double f_relaxation_hz);

/**
 * Djordjevic-Sarkar wideband dielectric model.
 *
 * ε_r(f) = ε_∞ + (ε_s - ε_∞) · (1 + j·f/f_l)⁻ᵐ
 *
 * Causal, fits measured FR-4 data from DC to 100 GHz.
 *
 * Reference: Djordjevic & Sarkar, "An Investigation of Wideband
 *            Characterization of Typical Dielectric Materials," EMC 2001
 *
 * @param frequency_hz  Frequency
 * @param eps_static    Static permittivity
 * @param eps_inf       High-frequency permittivity
 * @param f_low_hz      Lower corner frequency
 * @param m             Slope parameter (0 < m ≤ 1)
 * @return Complex permittivity
 */
double complex sma_djordjevic_sarkar_permittivity(double frequency_hz,
                                                    double eps_static,
                                                    double eps_inf,
                                                    double f_low_hz, double m);

/**
 * Frequency-dependent effective dielectric constant for microstrip.
 *
 * Accounts for dispersion: microstrip's effective permittivity varies with
 * frequency due to the hybrid nature of the propagating mode.
 *
 * ε_eff(f) = ε_r - (ε_r - ε_eff(0)) / (1 + G·(f/f_p)²)
 *
 * where f_p = Z₀/(2μ₀h) and G is a geometry-dependent factor.
 *
 * Reference: Kobayashi, "A Dispersion Formula Satisfying Recently
 *            Proposed Requirements," MTT-36, 1988
 *
 * @param er               Substrate relative permittivity
 * @param eps_eff_dc       Effective permittivity at DC (quasi-static)
 * @param z0_ohm           Characteristic impedance at DC
 * @param h_mm             Substrate height
 * @param frequency_hz     Frequency
 * @return Frequency-dependent effective permittivity
 */
double sma_microstrip_dispersion_eps_eff(double er, double eps_eff_dc,
                                          double z0_ohm, double h_mm,
                                          double frequency_hz);

/**
 * Compute the high-frequency impedance of a transmission line
 * incorporating dielectric dispersion.
 *
 * @param rlgc_dc     RLGC at low frequency (DC/quasi-static)
 * @param frequency_hz Frequency of interest
 * @param eps_eff_fn  Frequency-dependent ε_eff function
 * @return Frequency-dependent characteristic impedance (Ω)
 */
double complex sma_dispersive_z0(sma_rlgc_params_t rlgc_dc,
                                   double frequency_hz,
                                   double (*eps_eff_fn)(double));
/** Computes frequency-dependent Z₀ with user-supplied ε_eff(f) callback */

#ifdef __cplusplus
}
#endif

#endif /* SMA_TRANSMISSION_LINE_H */
