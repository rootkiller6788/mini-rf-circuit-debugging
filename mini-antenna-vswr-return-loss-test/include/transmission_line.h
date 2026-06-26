/**
 * @file transmission_line.h
 * @brief Transmission line models for VSWR/return loss testing
 *
 * Knowledge Coverage: L1 Definitions, L2 Core Concepts, L3 Math, L4 Laws
 * Reference: Pozar (2012) Ch.2, Ulaby (2015) Ch.2, Balanis (2016) Ch.14
 *
 * Telegrapher's Equations: dV/dz = -(R+jwL)*I, dI/dz = -(G+jwC)*V
 * Propagation constant: gamma = sqrt((R+jwL)(G+jwC)) = alpha + j*beta
 * Characteristic impedance: Z0 = sqrt((R+jwL)/(G+jwC))
 */

#ifndef TRANSMISSION_LINE_H
#define TRANSMISSION_LINE_H

#include "antenna_vswr.h"
#include "impedance.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ©¤©¤ L1: Type Definitions ©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤ */

/** Distributed parameters of a transmission line (per unit length) */
typedef struct {
    double r_per_m, l_per_m, g_per_m, c_per_m;
} tl_distributed_params_t;

/** Common transmission line types */
typedef enum {
    TL_COAXIAL, TL_MICROSTRIP, TL_STRIPLINE,
    TL_TWIN_LEAD, TL_COPLANAR_WAVEGUIDE, TL_WAVEGUIDE_RECTANGULAR
} tl_type_t;

/** Physical geometry for coaxial line */
typedef struct {
    double inner_radius_m, outer_radius_m;
    double relative_permittivity, loss_tangent, conductivity_sm;
} tl_coax_geometry_t;

/** Physical geometry for microstrip line */
typedef struct {
    double width_m, height_m, thickness_m;
    double relative_permittivity, loss_tangent, conductivity_sm;
} tl_microstrip_geometry_t;

/** Complete transmission line model */
typedef struct {
    tl_type_t type;
    tl_distributed_params_t params;
    double characteristic_impedance;
    double propagation_constant_real;  /**< alpha (Np/m) */
    double propagation_constant_imag;  /**< beta (rad/m) */
    double phase_velocity_ms;
    double wavelength_m;
    double reference_frequency_hz;
} transmission_line_t;

/** Result of transmission line input impedance calculation */
typedef struct {
    impedance_t z_in;
    double vswr;
    complex_t reflection_at_load;
    complex_t reflection_at_input;
    double power_loss_db;
} tl_analysis_result_t;

/* ©¤©¤ L2: TL Modeling ©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤ */

/**
 * @brief Compute characteristic impedance of a coaxial line
 * Z0 = (60 / sqrt(er)) * ln(b/a)   [Balanis Eq. 2-54]
 */
double coax_characteristic_impedance(const tl_coax_geometry_t *geo);

/**
 * @brief Compute characteristic impedance of a microstrip line
 * Uses Wheeler's formulas for w/h <= 1 and w/h > 1 cases.
 */
double microstrip_characteristic_impedance(const tl_microstrip_geometry_t *geo);

/**
 * @brief Compute propagation constant alpha + j*beta at frequency
 * gamma = sqrt((R + jwL)(G + jwC))
 * Low-loss approx: alpha ~ R/(2*Z0) + G*Z0/2, beta ~ w*sqrt(LC)
 */
void tl_compute_propagation_constant(const tl_distributed_params_t *params,
                                      double frequency_hz,
                                      double *alpha_out, double *beta_out);

transmission_line_t tl_init_from_params(const tl_distributed_params_t *params,
                                         double frequency_hz);
transmission_line_t tl_init_coax(const tl_coax_geometry_t *geo, double freq_hz);
transmission_line_t tl_init_microstrip(const tl_microstrip_geometry_t *geo,
                                        double freq_hz);

/* ©¤©¤ L3: TL Analysis ©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤ */

/**
 * @brief Input impedance of a terminated transmission line
 *
 * Z_in(l) = Z0 * (Z_L + j*Z0*tan(beta*l)) / (Z0 + j*Z_L*tan(beta*l))
 *
 * Special cases:
 *   l = lambda/4: Z_in = Z0^2 / Z_L  (quarter-wave transformer)
 *   l = lambda/2: Z_in = Z_L        (half-wave repetition)
 *   Z_L = 0:      Z_in = j*Z0*tan(beta*l) (short circuit)
 *   Z_L = inf:    Z_in = -j*Z0*cot(beta*l) (open circuit)
 */
impedance_t tl_input_impedance(const transmission_line_t *tl,
                                impedance_t z_load, double distance_m);

/**
 * @brief Reflection coefficient at distance l from load
 * Gamma(l) = Gamma_L * exp(-2*j*beta*l)
 */
complex_t tl_reflection_at_distance(const transmission_line_t *tl,
                                     complex_t gamma_load, double distance_m);

/** @brief VSWR on the transmission line */
double tl_vswr(const transmission_line_t *tl, complex_t gamma_load);

/** @brief Full TL analysis: Z_in, Gamma, VSWR, loss */
tl_analysis_result_t tl_analyze(const transmission_line_t *tl,
                                 impedance_t z_load, double line_length_m);

/* ©¤©¤ L4: Fundamental TL Laws ©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤ */

/** @brief Quarter-wave transformer: Z_t = sqrt(Z_in * Z_out) */
double tl_quarter_wave_z0(double z_in, double z_out);

/** @brief Impedance transformation ratio for given electrical length */
double tl_impedance_transformation_ratio(double z_load_norm, double beta_l);

/** @brief Impedance period: repeats every lambda/2 */
double tl_impedance_period_m(const transmission_line_t *tl);

/** @brief Line loss: Loss(dB) = 8.686 * alpha(Np/m) * l(m) */
double tl_loss_db(const transmission_line_t *tl, double length_m);

/**
 * @brief Effective dielectric constant for microstrip
 * er_eff = (er+1)/2 + (er-1)/2 * 1/sqrt(1+12*h/w)
 */
double microstrip_effective_permittivity(double er, double w, double h);

double tl_wavelength(const transmission_line_t *tl);
double tl_phase_velocity(const transmission_line_t *tl);

#ifdef __cplusplus
}
#endif

#endif /* TRANSMISSION_LINE_H */
