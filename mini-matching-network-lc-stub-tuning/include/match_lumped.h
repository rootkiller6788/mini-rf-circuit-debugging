/**
 * match_lumped.h -- Lumped-Element L-Network Matching Design
 *
 * L4 Fundamental Laws: Maximum power transfer via conjugate match.
 * L5 Algorithms: L-network analytic design equations, T/Pi network
 *                synthesis, quality factor control, bandwidth estimation.
 *
 * Courses: MIT 6.630, Stanford EE359, Berkeley EE117,
 *           Michigan EECS 411, Georgia Tech ECE 6350
 * Reference: Pozar (2012) Ch. 5, Ludwig & Bogdanov (2009) Ch. 7,
 *            Gonzalez (1997) Ch. 2, Bowick (1982) RF Circuit Design
 */

#ifndef MATCH_LUMPED_H
#define MATCH_LUMPED_H

#include "match_defs.h"
#include "match_math.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ==================================================================
 * L4/L5: L-Network Design Equations
 * ================================================================== */

/** Design an L-network to match Z_load to Z0.
 *  L4: Analytic solution using the conjugate match condition.
 *  Two solutions exist for each load (one from series element first,
 *  one from shunt element first).
 *
 *  For R_L < Z0 (series L, shunt C topology):
 *    Q = sqrt(Z0/R_L - 1)
 *    X_s = Q * R_L  (series reactance, positive => inductor)
 *    B_p = Q / Z0   (shunt susceptance, positive => capacitor)
 *
 *  For R_L > Z0 (shunt C, series L topology):
 *    Q = sqrt(R_L/Z0 - 1)
 *    B_p = Q / R_L  (shunt susceptance)
 *    X_s = Q * Z0   (series reactance)
 *
 *  @param spec   Design specification
 *  @param result Output design result (first valid topology)
 *  @return       MATCH_OK or error code.
 *  Complexity: O(1) */
int l_match_design(const match_spec_t *spec, match_result_t *result);

/** Design an L-network with a specific topology constraint.
 *  L4: Same analytic equations but constrained to one topology.
 *  @param spec     Design specification
 *  @param topology Specific L-match topology to use
 *  @param result   Output design result
 *  @return         MATCH_OK or error code
 *  Complexity: O(1) */
int l_match_design_topology(const match_spec_t *spec,
                             l_match_topology_t topology,
                             match_result_t *result);

/** Enumerate all viable L-network solutions for a given load.
 *  L5: Returns all topology/component combinations that satisfy
 *  R_L != Z0 (if R_L==Z0, no L-network needed—but may still need
 *  reactive compensation if X_L != 0).
 *  @param spec      Design specification
 *  @param solutions Output array of result structs (caller-allocated, >= 4)
 *  @param max_sol   Maximum number of solutions to return
 *  @param num_sol   Output: actual number of solutions found
 *  @return          MATCH_OK or error code
 *  Complexity: O(1) */
int l_match_enumerate_solutions(const match_spec_t *spec,
                                 match_result_t *solutions,
                                 int max_sol, int *num_sol);

/** Select best L-network topology automatically.
 *  L5: Selection criteria (in priority order):
 *    1. Component realizability (within min/max limits)
 *    2. Lowest component Q (for wider bandwidth)
 *    3. DC-blocking capability (series C preferred for active circuits)
 *    4. Fewest inductors (inductors are lossier and larger than capacitors)
 *  @param spec   Design specification
 *  @param result Output design result with auto-selected topology
 *  @return       MATCH_OK or error code
 *  Complexity: O(1) */
int l_match_auto_select(const match_spec_t *spec, match_result_t *result);

/* ==================================================================
 * L4: L-Network Component Value Calculation
 * ================================================================== */

/** Compute the required series and shunt reactances for an L-network.
 *  L4: Core equations from analytic matching theory.
 *  Q^2 = R_greater/R_lesser - 1, where R_greater = max(R_L, Z0).
 *  Then X_series and B_shunt follow from Q.
 *  @param r_load    Load resistance [ohm]
 *  @param z0        System impedance [ohm]
 *  @param x_series  Output: required series reactance [ohm]
 *  @param b_shunt   Output: required shunt susceptance [S]
 *  @param is_shunt_first Output: 1 if shunt-first topology, 0 if series-first
 *  @return          MATCH_OK or error code */
int l_match_calc_reactances(double r_load, double z0,
                             double *x_series, double *b_shunt,
                             int *is_shunt_first);

/** Convert reactance to inductance at a given frequency.
 *  L = X_L / (2*pi*f) for positive reactance.
 *  @param x_series  Reactance [ohm] (positive for inductor)
 *  @param freq_hz   Frequency [Hz]
 *  @return          Inductance [H], or -1.0 if X is negative */
double reactance_to_inductance(double x_series, double freq_hz);

/** Convert reactance to capacitance at a given frequency.
 *  C = -1 / (2*pi*f*X) for negative reactance.
 *  @param x_series  Reactance [ohm] (negative for capacitor)
 *  @param freq_hz   Frequency [Hz]
 *  @return          Capacitance [F], or -1.0 if X is positive */
double reactance_to_capacitance(double x_series, double freq_hz);

/** Convert susceptance to capacitance at a given frequency.
 *  C = B / (2*pi*f) for positive susceptance.
 *  @param b_shunt  Susceptance [S] (positive for capacitor)
 *  @param freq_hz  Frequency [Hz]
 *  @return         Capacitance [F], or -1.0 if B is negative */
double susceptance_to_capacitance(double b_shunt, double freq_hz);

/** Convert susceptance to inductance at a given frequency.
 *  L = -1 / (2*pi*f*B) for negative susceptance.
 *  @param b_shunt  Susceptance [S] (negative for inductor)
 *  @param freq_hz  Frequency [Hz]
 *  @return         Inductance [H], or -1.0 if B is positive */
double susceptance_to_inductance(double b_shunt, double freq_hz);

/* ==================================================================
 * L5: L-Network Performance Analysis
 * ================================================================== */

/** Compute loaded Q of an L-network.
 *  L5: Q_L = sqrt(R_greater/R_lesser - 1)
 *  Higher Q means narrower bandwidth.
 *  @param spec   Design specification
 *  @param result Design result (populated by l_match_design)
 *  @return       Loaded Q factor, or -1.0 on error */
double l_match_loaded_q(const match_spec_t *spec, const match_result_t *result);

/** Estimate 3dB bandwidth of an L-network.
 *  L5: BW_3dB approx = f0 / Q_L (for single resonator)
 *  More accurate: BW = f0/Q_L * sqrt((VSWR_target-1)/(VSWR_target+1))
 *  @param spec     Design specification
 *  @param result   Design result
 *  @param target_vswr  VSWR threshold for bandwidth definition
 *  @return         Bandwidth [Hz] */
double l_match_bandwidth_estimate(const match_spec_t *spec,
                                   const match_result_t *result,
                                   double target_vswr);

/** Compute insertion loss of an L-network including component losses.
 *  L5: Accounts for finite Q of inductors and capacitors.
 *  IL_dB = -10*log10(efficiency)
 *  @param spec   Design specification
 *  @param result Design result with component parameters
 *  @return       Insertion loss [dB] (positive = loss, 0 = ideal) */
double l_match_insertion_loss(const match_spec_t *spec,
                               const match_result_t *result);

/* ==================================================================
 * L5: T-Network and Pi-Network Design
 * ================================================================== */

/** Design a T-network (3-element) matching network.
 *  L5: T-network provides an extra degree of freedom to control Q
 *  independently of the impedance transformation ratio.
 *  Topology: element_series1 - element_shunt - element_series2
 *  Higher loaded Q => narrower bandwidth but better harmonic rejection.
 *  @param spec      Design specification
 *  @param q_desired Desired loaded Q (must be > Q_min from L-network)
 *  @param result    Output design result
 *  @return          MATCH_OK or error code
 *  Complexity: O(1) */
int t_network_design(const match_spec_t *spec, double q_desired,
                      match_result_t *result);

/** Design a Pi-network (3-element) matching network.
 *  L5: Pi-network is the dual of T-network.
 *  Topology: element_shunt1 - element_series - element_shunt2
 *  Often preferred at higher frequencies where shunt capacitors
 *  can absorb device parasitics.
 *  @param spec      Design specification
 *  @param q_desired Desired loaded Q (must be > Q_min)
 *  @param result    Output design result
 *  @return          MATCH_OK or error code
 *  Complexity: O(1) */
int pi_network_design(const match_spec_t *spec, double q_desired,
                       match_result_t *result);

/** Compute minimum possible Q for a given impedance transformation.
 *  L5: Q_min = sqrt(R_greater/R_lesser - 1)
 *  This is the Q of the simplest L-network for the given ratio.
 *  Any T or Pi network will have Q >= Q_min.
 *  @param r_load  Load resistance [ohm]
 *  @param z0      System impedance [ohm]
 *  @return        Minimum Q factor */
double min_q_for_transformation(double r_load, double z0);

/** Design an LC ladder network of N sections for broadband matching.
 *  L5/L8: Uses the Darlington synthesis method for doubly-terminated
 *  LC ladder networks to achieve Chebyshev or Butterworth response.
 *  @param spec       Design specification
 *  @param num_sections Number of LC sections
 *  @param ripple_db  Passband ripple for Chebyshev response [dB] (0=Butterworth)
 *  @param result     Output design result
 *  @return           MATCH_OK or error code
 *  Complexity: O(N^2) */
int lc_ladder_design(const match_spec_t *spec, int num_sections,
                      double ripple_db, match_result_t *result);

#ifdef __cplusplus
}
#endif

#endif /* MATCH_LUMPED_H */