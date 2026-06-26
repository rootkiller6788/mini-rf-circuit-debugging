/**
 * match_stub.h -- Transmission Line Stub Matching Design
 *
 * L4 Fundamental Laws: Stub input impedance (open/short formulas),
 *     single-stub impedance matching, double-stub matching.
 * L5 Algorithms: Analytic stub design via Smith chart equations,
 *     quarter-wave transformer, tapered impedance transformers.
 *
 * Courses: MIT 6.630, Stanford EE359, Berkeley EE117,
 *           Michigan EECS 411, Georgia Tech ECE 6350
 * Reference: Pozar (2012) Ch. 5, Collin (2001) Ch. 5,
 *            Gonzalez (1997) Ch. 2, Vendelin et al. (2005) Ch. 4
 */

#ifndef MATCH_STUB_H
#define MATCH_STUB_H

#include "match_defs.h"
#include "match_math.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ==================================================================
 * L4: Stub Input Impedance Fundamentals
 * ================================================================== */

/** Input impedance of an open-circuited stub.
 *  L4: Z_in_open = -j*Z0*cot(beta*l)
 *  At l = lambda/4, Z_in = 0 (acts as short)
 *  At l = lambda/2, Z_in = infinity (acts as open)
 *  @param z0_stub    Characteristic impedance of stub [ohm]
 *  @param beta_l     Electrical length [rad]
 *  @param z_in       Output input impedance [ohm]
 *  Complexity: O(1) */
void stub_input_impedance_open(double z0_stub, double beta_l,
                                impedance_t *z_in);

/** Input impedance of a short-circuited stub.
 *  L4: Z_in_short = j*Z0*tan(beta*l)
 *  At l = lambda/4, Z_in = infinity (acts as open)
 *  At l = lambda/2, Z_in = 0 (acts as short)
 *  @param z0_stub    Stub characteristic impedance [ohm]
 *  @param beta_l     Electrical length [rad]
 *  @param z_in       Output input impedance [ohm]
 *  Complexity: O(1) */
void stub_input_impedance_short(double z0_stub, double beta_l,
                                 impedance_t *z_in);

/** Compute required stub length for a given target reactance.
 *  L4: For open stub: beta*l = arccot(-X_target/Z0)
 *      For short stub: beta*l = arctan(X_target/Z0)
 *  @param x_target         Target reactance [ohm] (+ inductive, - capacitive)
 *  @param z0_stub          Stub characteristic impedance [ohm]
 *  @param is_open          Non-zero for open stub, 0 for short
 *  @param electrical_length Output: beta*l [rad] in [0, pi/2]
 *  @return                 MATCH_OK or error code
 *  Complexity: O(1) */
int stub_length_for_reactance(double x_target, double z0_stub, int is_open,
                               double *electrical_length);

/** Convert electrical length to physical length.
 *  L = beta*l * c * vf / (2*pi*f) = electrical_length * lambda / (2*pi)
 *  @param electrical_length_rad Electrical length [rad]
 *  @param freq_hz               Frequency [Hz]
 *  @param velocity_factor       v/c
 *  @return                      Physical length [m] */
double electrical_to_physical_length(double electrical_length_rad,
                                      double freq_hz,
                                      double velocity_factor);

/** Compute stub characteristic impedance for microstrip realization.
 *  L5: Uses Wheeler's formula or Hammerstad-Jensen model.
 *  Given desired Z0 and substrate parameters, compute required W/h ratio.
 *  @param z0_desired         Desired characteristic impedance [ohm]
 *  @param er                  Relative permittivity of substrate
 *  @param substrate_height_m Substrate thickness [m]
 *  @param width_m            Output: required microstrip width [m]
 *  @return                   MATCH_OK or error code
 *  Complexity: O(1) */
int microstrip_line_width(double z0_desired, double er,
                           double substrate_height_m, double *width_m);

/** Compute effective dielectric constant for microstrip line.
 *  L5: For W/h <= 1:
 *    er_eff = (er+1)/2 + (er-1)/2 * [1/sqrt(1+12h/W) + 0.04*(1-W/h)^2]
 *  For W/h >= 1:
 *    er_eff = (er+1)/2 + (er-1)/2 * 1/sqrt(1+12h/W)
 *  @param er          Bulk dielectric constant
 *  @param width_m     Microstrip width [m]
 *  @param height_m    Substrate height [m]
 *  @return            Effective dielectric constant (1 < er_eff < er) */
double microstrip_effective_er(double er, double width_m, double height_m);

/** Compute stripline width for a given impedance.
 *  L5: Stripline has homogeneous dielectric (er_eff = er).
 *  Z0 = (30*pi/sqrt(er)) * (h / (W + 0.441*h)) for W/h > 0.35
 *  @param z0_desired  Desired impedance [ohm]
 *  @param er          Relative permittivity
 *  @param height_m    Ground plane spacing [m]
 *  @param width_m     Output: required stripline width [m]
 *  @return            MATCH_OK or error code */
int stripline_width(double z0_desired, double er, double height_m,
                     double *width_m);

/* ==================================================================
 * L5: Single-Stub Matching Design
 * ================================================================== */

/** Design a single shunt stub matching network.
 *  L5: Two solutions exist for any matchable load.
 *  Solution method (analytic):
 *    1. Compute load admittance Y_L = 1/Z_L
 *    2. Move distance d toward generator: Y(d) = Y0*(Y_L+j*Y0*t)/(Y0+j*Y_L*t)
 *       where t = tan(beta*d)
 *    3. Require Re{Y(d)} = Y0 (conductance match)
 *    4. Solve for d (quadratic equation in t)
 *    5. Stub susceptance B_s = -Im{Y(d)}
 *    6. Stub length from B_s = Y0_stub*tan(beta*l) or -Y0_stub*cot(beta*l)
 *
 *  @param spec    Design specification
 *  @param result  Output: result.single_stub_sol populated with 2 solutions
 *  @return        MATCH_OK or error code
 *  Complexity: O(1) */
int single_stub_shunt_design(const match_spec_t *spec, match_result_t *result);

/** Design a single series stub matching network.
 *  L5: Dual of shunt stub design—use impedance (not admittance).
 *  @param spec    Design specification
 *  @param result  Output design result
 *  @return        MATCH_OK or error code
 *  Complexity: O(1) */
int single_stub_series_design(const match_spec_t *spec, match_result_t *result);

/** Auto-select the best single-stub topology.
 *  L5: Evaluates both shunt and series stubs, open and short,
 *  selects the most realizable solution (shorter stubs preferred).
 *  @param spec   Design specification
 *  @param result Output design result
 *  @return       MATCH_OK or error code */
int single_stub_auto_design(const match_spec_t *spec, match_result_t *result);

/* ==================================================================
 * L5: Double-Stub Matching Design
 * ================================================================== */

/** Design a double-stub matching network (shunt stubs).
 *  L5: Double-stub tuner uses two shunt stubs separated by a fixed
 *  distance (typically lambda/8 or 3*lambda/8).
 *  Advantage: Fixed stub positions, tune by adjusting stub lengths.
 *  Disadvantage: Cannot match all loads (forbidden region exists).
 *
 *  Solution method:
 *    1. Transform Y_L by distance d1 to plane of first stub
 *    2. Add susceptance B1 of first stub
 *    3. Transform by distance d12 to plane of second stub
 *    4. Add susceptance B2 of second stub to achieve match
 *
 *  @param spec                Design specification
 *  @param d1_from_load_m      Distance from load to first stub [m]
 *  @param d12_between_stubs_m Distance between stubs [m]
 *  @param result              Output design result
 *  @return                    MATCH_OK or error code
 *  Complexity: O(1) */
int double_stub_shunt_design(const match_spec_t *spec,
                              double d1_from_load_m,
                              double d12_between_stubs_m,
                              match_result_t *result);

/** Check if a load is in the forbidden region for double-stub matching.
 *  L5: Forbidden region exists when the transformed admittance at the
 *  second stub plane has conductance > Y0 for all possible B1 values.
 *  @param spec                Design specification
 *  @param d12_between_stubs_m Stub spacing [m]
 *  @return                    1 if matchable, 0 if in forbidden region */
int double_stub_is_matchable(const match_spec_t *spec,
                              double d12_between_stubs_m);

/** Design a triple-stub matching network for full coverage.
 *  L5: Triple-stub tuner eliminates the forbidden region of double-stub.
 *  Three shunt stubs with adjustable lengths, spaced lambda/8 to lambda/4.
 *  @param spec   Design specification
 *  @param result Output design result
 *  @return       MATCH_OK or error code
 *  Complexity: O(1) */
int triple_stub_shunt_design(const match_spec_t *spec, match_result_t *result);

/* ==================================================================
 * L4: Quarter-Wave Transformer
 * ================================================================== */

/** Design a quarter-wave impedance transformer.
 *  L4: Z0_qwt = sqrt(Z0 * R_L) for real load impedance.
 *  Length = lambda/4 at design frequency.
 *  For complex loads: position qwt so that impedance at input is real.
 *  @param spec   Design specification
 *  @param result Output design result (qwt_z0, qwt_length_m populated)
 *  @return       MATCH_OK or error code
 *  Complexity: O(1) */
int quarter_wave_transformer_design(const match_spec_t *spec,
                                     match_result_t *result);

/** Compute quarter-wave transformer bandwidth.
 *  L4: BW fractional = 4/pi * arccos(|Z0_qwt - Z0|/(2*sqrt(Z0*R_L))*|Gamma_max|)
 *  Or simplified: BW = (2*f0/pi)*|(Z_L-Z0)/sqrt(Z_L*Z0)|
 *  @param spec        Design specification
 *  @param result      Design result from qwt_design
 *  @param target_vswr VSWR threshold
 *  @return            Bandwidth [Hz] */
double qwt_bandwidth(const match_spec_t *spec, const match_result_t *result,
                      double target_vswr);

/* ==================================================================
 * L5/L8: Stub Frequency Response Analysis
 * ================================================================== */

/** Compute VSWR vs frequency for a single-stub matching network.
 *  L5: Evaluates the complete stub + line network at each frequency.
 *  Accounts for frequency-dependent electrical length:
 *    beta(f)*l = 2*pi*f*l/(c*vf)
 *  @param spec        Design specification
 *  @param stub_sol    Stub solution to analyze
 *  @param freqs       Frequency array [Hz]
 *  @param n_freqs     Number of frequency points
 *  @param vswr_out    Output VSWR array (caller-allocated, n_freqs elements)
 *  @return            MATCH_OK or error code
 *  Complexity: O(N_freq) */
int stub_frequency_response(const match_spec_t *spec,
                             const single_stub_solution_t *stub_sol,
                             const double *freqs, int n_freqs,
                             double *vswr_out);

/** Compute VSWR vs frequency for a double-stub matching network.
 *  @param spec        Design specification
 *  @param stub_sol    Double-stub solution
 *  @param freqs       Frequency array [Hz]
 *  @param n_freqs     Number of points
 *  @param vswr_out    Output VSWR array
 *  @return            MATCH_OK or error code
 *  Complexity: O(N_freq) */
int double_stub_frequency_response(const match_spec_t *spec,
                                    const double_stub_solution_t *stub_sol,
                                    const double *freqs, int n_freqs,
                                    double *vswr_out);

/* ==================================================================
 * L8: Tapered Impedance Transformers
 * ================================================================== */

/** Design an exponential impedance taper.
 *  L8: Z(z) = Z0*exp(k*z), smooth high-pass reflection response.
 *  @param spec   Design specification
 *  @param taper  Output tapered line (section_lengths/impedances allocated)
 *  @return       MATCH_OK or error code
 *  Complexity: O(N_sections) */
int tapered_line_exponential(const match_spec_t *spec,
                              tapered_line_t *taper);

/** Design a triangular impedance taper.
 *  L8: Lower side-lobe reflection coefficient than exponential.
 *  @param spec   Design specification
 *  @param taper  Output tapered line
 *  @return       MATCH_OK or error code
 *  Complexity: O(N_sections) */
int tapered_line_triangular(const match_spec_t *spec,
                             tapered_line_t *taper);

#ifdef __cplusplus
}
#endif

#endif /* MATCH_STUB_H */