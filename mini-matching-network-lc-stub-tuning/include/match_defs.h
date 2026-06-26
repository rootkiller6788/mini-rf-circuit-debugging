/**
 * match_defs.h -- Core Type Definitions for Matching Network Design
 *
 * L1 Definitions: impedance, reflection coefficient, VSWR, S-parameters,
 * matching network topologies, stub types, component configurations.
 *
 * Courses: MIT 6.630, Stanford EE359, Berkeley EE117,
 *           Michigan EECS 411, Georgia Tech ECE 6350, ETH 227-0455
 * Reference: Pozar, Microwave Engineering (2012), Ch. 5
 *            Ludwig & Bogdanov, RF Circuit Design (2009), Ch. 7
 *            Gonzalez, Microwave Transistor Amplifiers (1997), Ch. 2
 */

#ifndef MATCH_DEFS_H
#define MATCH_DEFS_H

#include <stddef.h>
#include <stdint.h>
#include <math.h>
#include <complex.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ==================================================================
 * L1: Fundamental RF Impedance / Reflection Definitions
 * ================================================================== */

/** Complex impedance: Z = R + jX [ohms]
 *  R = resistance (real part), X = reactance (imag part)
 *  For series RL: X = omega*L (positive); series RC: X = -1/(omega*C) (negative)
 */
typedef struct {
    double r;      /* Resistance [ohm] */
    double x;      /* Reactance [ohm], positive=inductive, negative=capacitive */
} impedance_t;

/** Complex admittance: Y = G + jB [siemens]
 *  Y = 1/Z: G = R/(R^2+X^2), B = -X/(R^2+X^2)
 */
typedef struct {
    double g;      /* Conductance [S] */
    double b;      /* Susceptance [S] */
} admittance_t;

/** Reflection coefficient Gamma = |Gamma|*exp(j*theta)
 *  Gamma = (Z_L - Z_0) / (Z_L + Z_0), |Gamma| in [0,1] for passive loads
 */
typedef struct {
    double mag;    /* |Gamma| */
    double phase;  /* Phase angle [radians] */
} reflection_coeff_t;

/** Complex S-parameter descriptor */
typedef struct {
    double mag_db;    /* Magnitude [dB] */
    double phase_deg; /* Phase [degrees] */
    double mag_lin;   /* Linear magnitude */
} sparameter_t;

/** VSWR (Voltage Standing Wave Ratio) metrics
 *  VSWR = (1 + |Gamma|) / (1 - |Gamma|)
 */
typedef struct {
    double vswr;
    double return_loss_db;
    double mismatch_loss_db;
} vswr_metrics_t;

/* ==================================================================
 * L1: Matching Network Topology Enumerations
 * ================================================================== */

/** L-network topology: 4 canonical two-element configurations */
typedef enum {
    L_MATCH_SERIES_L_SHUNT_C   = 0,
    L_MATCH_SHUNT_C_SERIES_L   = 1,
    L_MATCH_SERIES_C_SHUNT_L   = 2,
    L_MATCH_SHUNT_L_SERIES_C   = 3,
    L_MATCH_AUTO_SELECT        = 4
} l_match_topology_t;

/** Multi-element matching network types */
typedef enum {
    MATCH_TYPE_L           = 0,
    MATCH_TYPE_T           = 1,
    MATCH_TYPE_PI          = 2,
    MATCH_TYPE_BRIDGED_T   = 3,
    MATCH_TYPE_LC_LADDER   = 4,
    MATCH_TYPE_STUB_SINGLE = 5,
    MATCH_TYPE_STUB_DOUBLE = 6,
    MATCH_TYPE_STUB_TRIPLE = 7,
    MATCH_TYPE_QWT         = 8,
    MATCH_TYPE_TAPERED     = 9
} match_network_type_t;

/** Stub type classification */
typedef enum {
    STUB_SHUNT_OPEN   = 0,
    STUB_SHUNT_SHORT  = 1,
    STUB_SERIES_OPEN  = 2,
    STUB_SERIES_SHORT = 3
} stub_type_t;

/** Transmission line type */
typedef enum {
    TL_COAXIAL      = 0,
    TL_MICROSTRIP   = 1,
    TL_STRIPLINE    = 2,
    TL_COPLANAR_WG  = 3,
    TL_WAVEGUIDE    = 4
} transmission_line_type_t;

/** Substrate material */
typedef enum {
    SUBSTRATE_FR4         = 0,
    SUBSTRATE_ROGERS_4350 = 1,
    SUBSTRATE_ROGERS_4003 = 2,
    SUBSTRATE_ALUMINA     = 3,
    SUBSTRATE_PTFE        = 4,
    SUBSTRATE_LTCC        = 5,
    SUBSTRATE_CUSTOM      = 6
} substrate_material_t;

/* ==================================================================
 * L1: Component Value & Specification Structures
 * ================================================================== */

/** Lumped element value descriptor */
typedef struct {
    double value;      /* L [H] or C [F] */
    double q_factor;   /* Quality factor at f0, 0 = ideal */
    double tolerance;  /* Manufacturing tolerance (fraction) */
    double esr;        /* Equivalent series resistance [ohm] */
} lumped_element_t;

/** L-network component specification */
typedef struct {
    lumped_element_t series_element;
    lumped_element_t shunt_element;
    l_match_topology_t topology;
} l_network_components_t;

/** Stub specification */
typedef struct {
    double electrical_length_rad;
    double physical_length_m;
    double z0_stub;
    stub_type_t type;
    double dist_from_load_m;
    transmission_line_type_t tl_type;
} stub_spec_t;

/** Single-stub matching solution */
typedef struct {
    stub_spec_t stub;
    double achieved_vswr;
    double bandwidth_hz;
} single_stub_solution_t;

/** Double-stub matching solution */
typedef struct {
    stub_spec_t stub1;
    stub_spec_t stub2;
    double d1_from_load_m;
    double d12_between_stubs_m;
    double achieved_vswr;
    double bandwidth_hz;
} double_stub_solution_t;

/* ==================================================================
 * L1: Design Specification and Result Structures
 * ================================================================== */

/** Complete matching network design specification */
typedef struct {
    double z0;
    impedance_t z_load;
    impedance_t z_source;
    double freq_hz;
    double target_vswr;
    double target_bandwidth_hz;
    double max_component_q;
    double min_inductance_h;
    double max_inductance_h;
    double min_capacitance_f;
    double max_capacitance_f;
    double er_eff;
    double velocity_factor;
    double loss_tangent;
    double conductor_sigma;
    substrate_material_t substrate;
    double substrate_height_m;
    double conductor_thickness_m;
} match_spec_t;

/** Matching network design result */
typedef struct {
    match_network_type_t network_type;
    l_match_topology_t l_topology;
    l_network_components_t lumped_components;
    single_stub_solution_t single_stub_sol[2];
    int single_stub_num_solutions;
    double_stub_solution_t double_stub_sol[2];
    int double_stub_num_solutions;
    double qwt_z0;
    double qwt_length_m;
    double achieved_vswr;
    double achieved_return_loss_db;
    double bandwidth_hz;
    double insertion_loss_db;
    double efficiency;
    double q_loaded;
    int num_freq_points;
    double *freq_array;
    double *vswr_array;
    double *s11_db_array;
    int converged;
    const char *error_msg;
} match_result_t;

/* ==================================================================
 * L2: Smith Chart Grid Definitions
 * ================================================================== */

/** Smith Chart impedance point in normalized coordinates */
typedef struct {
    double resistance_circle_center;
    double reactance_arc_offset;
    double gamma_real;
    double gamma_imag;
} smith_point_t;

/** Constant VSWR circle on Smith chart */
typedef struct {
    double vswr;
    double gamma_radius;
    int num_circle_points;
    double *circle_gamma_real;
    double *circle_gamma_imag;
} vswr_circle_t;

/** Constant conductance/susceptance circle for admittance Smith chart */
typedef struct {
    double g;
    double b;
    double center_real;
    double center_imag;
    double radius;
} admittance_circle_t;

/* ==================================================================
 * L1: Error Codes
 * ================================================================== */

typedef enum {
    MATCH_OK                        = 0,
    MATCH_ERR_INVALID_SPEC          = -1,
    MATCH_ERR_NO_SOLUTION           = -2,
    MATCH_ERR_COMPONENT_TOO_SMALL   = -3,
    MATCH_ERR_COMPONENT_TOO_LARGE   = -4,
    MATCH_ERR_BANDWIDTH_TOO_NARROW  = -5,
    MATCH_ERR_Q_TOO_HIGH            = -6,
    MATCH_ERR_STUB_UNREALIZABLE     = -7,
    MATCH_ERR_Z0_MISMATCH           = -8,
    MATCH_ERR_NULL_POINTER          = -9,
    MATCH_ERR_NUMERICAL             = -10,
    MATCH_ERR_OUT_OF_RANGE          = -11,
    MATCH_ERR_ALLOCATION            = -12,
    MATCH_ERR_DIMENSION             = -13,
    MATCH_ERR_STABILITY             = -14,
    MATCH_ERR_CONVERGENCE           = -15,
    MATCH_ERR_NOT_IMPLEMENTED       = -99
} match_error_t;

/* ==================================================================
 * L8: Broadband Matching Structures
 * ================================================================== */

/** Taper profile for tapered impedance transformers */
typedef enum {
    TAPER_EXPONENTIAL     = 0,
    TAPER_TRIANGULAR      = 1,
    TAPER_KLOPFENSTEIN    = 2,
    TAPER_HEURISTIC       = 3,
    TAPER_DOLPH_CHEBYSHEV = 4,
    TAPER_TAYLOR          = 5
} taper_profile_t;

/** Tapered line design parameters */
typedef struct {
    taper_profile_t profile;
    double z_start;
    double z_end;
    double length_m;
    int num_sections;
    double max_reflection;
    double bandwidth_start_hz;
    double bandwidth_stop_hz;
    double *section_lengths;
    double *section_impedances;
} tapered_line_t;

/** Antenna matching context */
typedef struct {
    impedance_t antenna_impedance;
    double antenna_efficiency;
    int requires_balun;
    double balun_ratio;
    double ground_plane_size_m;
    double antenna_height_m;
} antenna_match_context_t;

/** RF amplifier matching context */
typedef struct {
    impedance_t z_in_opt;
    impedance_t z_out_opt;
    sparameter_t s11, s12, s21, s22;
    double noise_figure_db;
    double gain_db;
    double p1db_dbm;
    double bias_vds_v;
    double bias_ids_ma;
} amplifier_match_context_t;

/** Stability parameters for two-port active networks */
typedef struct {
    double k_factor;
    double delta_mag;
    double mu_factor;
    double mu_prime;
    int is_unconditional;
} stability_parameters_t;

/** Bode-Fano theoretical bandwidth limit */
typedef struct {
    double integral_limit;
    double achievable_bw_hz;
    double optimal_center_freq_hz;
    double min_possible_vswr;
} bode_fano_limit_t;

#ifdef __cplusplus
}
#endif

#endif /* MATCH_DEFS_H */
