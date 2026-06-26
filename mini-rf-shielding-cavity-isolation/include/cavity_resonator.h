/**
 * @file cavity_resonator.h
 * @brief RF/Microwave Cavity Resonator Theory
 *
 * Electromagnetic cavity resonators: rectangular, cylindrical, spherical.
 * Mode analysis, resonant frequency, quality factor Q, coupling.
 *
 * References:
 *   - Pozar, D.M., "Microwave Engineering", 4th Ed, Wiley, 2012
 *   - Balanis, C.A., "Advanced Engineering Electromagnetics", 2nd Ed, 2012
 *   - Collin, R.E., "Foundations for Microwave Engineering", 2nd Ed, 2001
 *
 * Knowledge Mapping:
 *   L1 - Definitions: cavity, resonant mode, Q factor, coupling coefficient
 *   L2 - Core Concepts: standing waves, energy storage, mode orthogonality
 *   L3 - Math Structures: Helmholtz equation, separation of variables
 *   L4 - Fundamental Laws: Resonance condition, cavity perturbation theory
 *
 * Courses:
 *   MIT 6.630 EM Waves · Berkeley EE117 EM · Illinois ECE 451 Microwave
 *   Michigan EECS 411 · Georgia Tech ECE 6350 · ETH 227-0455
 */

#ifndef CAVITY_RESONATOR_H
#define CAVITY_RESONATOR_H

#include <stddef.h>
#include <complex.h>

/* L1: Core Definitions */

typedef enum {
    CAVITY_RECTANGULAR = 0,
    CAVITY_CYLINDRICAL,
    CAVITY_SPHERICAL,
    CAVITY_COAXIAL,
    CAVITY_REENTRANT,
    CAVITY_DIELECTRIC,
    CAVITY_STRIPLINE,
    CAVITY_EVANESCENT
} cavity_geometry_t;

typedef enum {
    CAVITY_MODE_TE = 0,
    CAVITY_MODE_TM,
    CAVITY_MODE_TEM
} cavity_mode_type_t;

typedef enum {
    CAVITY_FILL_AIR = 0,
    CAVITY_FILL_DIELECTRIC,
    CAVITY_FILL_VACUUM,
    CAVITY_FILL_CUSTOM
} cavity_fill_t;

typedef struct {
    double a_m;
    double b_m;
    double d_m;
} rect_cavity_dims_t;

typedef struct {
    double radius_m;
    double length_m;
} cyl_cavity_dims_t;

typedef struct {
    int m;
    int n;
    int p;
    cavity_mode_type_t type;
} cavity_mode_indices_t;

typedef struct {
    cavity_mode_indices_t indices;
    double resonant_freq_hz;
    double free_space_wavelength_m;
    double guide_wavelength_m;
    double quality_factor_unloaded;
    double quality_factor_loaded;
    double quality_factor_external;
    double bandwidth_3db_hz;
    double stored_energy_J;
    double power_loss_W;
    double shunt_impedance_ohm;
} cavity_mode_t;

typedef struct {
    double wall_conductivity;
    double wall_permeability;
    double fill_epsilon_r;
    double fill_mu_r;
    double fill_loss_tangent;
    double surface_roughness_um;
    cavity_fill_t fill_type;
} cavity_material_t;

typedef struct {
    double coupling_coefficient;
    double coupling_aperture_m2;
    double loop_area_m2;
    double insertion_depth_m;
    double external_q_target;
    int    is_overcoupled;
    double vswr;
} cavity_coupling_t;

typedef struct {
    cavity_geometry_t geometry;
    union {
        rect_cavity_dims_t rect;
        cyl_cavity_dims_t  cyl;
    } dims;
    cavity_material_t material;
    cavity_coupling_t coupling;
} cavity_spec_t;

/* L2-L4: Cavity Resonator Functions */

double rect_cavity_resonant_freq(const rect_cavity_dims_t *dims,
                                  const cavity_mode_indices_t *mode,
                                  double er, double mur);

double cyl_cavity_resonant_freq(const cyl_cavity_dims_t *dims,
                                 const cavity_mode_indices_t *mode,
                                 double er, double mur);

double rect_cavity_quality_factor(const rect_cavity_dims_t *dims,
                                   double freq_hz, double sigma, double er);

double cyl_cavity_quality_factor(const cyl_cavity_dims_t *dims,
                                  double freq_hz, double sigma);

int cavity_mode_analyze(const cavity_spec_t *spec,
                         const cavity_mode_indices_t *mode,
                         cavity_mode_t *out);

double cavity_loaded_q(double q0, double beta);

double coupling_from_vswr(double vswr, int is_overcoupled);

double cavity_perturbation_shift(double f0_hz, double delta_vol,
                                  double cavity_vol,
                                  int at_e_field, int at_h_field,
                                  double eps_pert, double mu_pert);

int cavity_design_for_frequency(double target_freq_hz,
                                 cavity_geometry_t geometry,
                                 const cavity_mode_indices_t *mode,
                                 double er,
                                 void *out_dims);

double cavity_dominant_mode(const cavity_spec_t *spec,
                             cavity_mode_indices_t *mode);

int cavity_mode_chart(const cavity_spec_t *spec,
                      int max_m, int max_n, int max_p,
                      double *frequencies,
                      cavity_mode_indices_t *modes,
                      int max_count);

double cavity_temp_coefficient(double alpha_cte, double tau_eps);

double complex cavity_input_impedance(const cavity_spec_t *spec,
                                       const cavity_mode_indices_t *mode,
                                       double freq_hz);

double bessel_root(int m, int n, int is_derivative);

#endif /* CAVITY_RESONATOR_H */
