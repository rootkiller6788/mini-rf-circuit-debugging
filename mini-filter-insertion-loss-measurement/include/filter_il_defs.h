/**
 * @file filter_il_defs.h
 * @brief RF Filter Insertion Loss Measurement - Core Definitions (L1 Knowledge Layer)
 *
 * Covers L1 (Definitions): All fundamental types, enums, structs, and constants
 * for RF filter insertion loss measurement. Includes VNA measurement setup,
 * S-parameter data, calibration standards, and measurement result types.
 *
 * Reference Standards:
 *   - IEEE 287-2007: Precision Coaxial Connectors
 *   - IEEE 1785-2013: Waveguide S-parameter Measurements
 *   - NIST Technical Note 1520: VNA Uncertainty
 *   - Keysight AN 1287-3: Applying Error Correction to NA Measurements
 *
 * Course Mapping:
 *   - Stanford EE359: Wireless - S-parameter VNA
 *   - Berkeley EE117: EM - Scattering Parameters
 *   - Michigan EECS 411: Microwave Circuits - Filter Measurement
 *   - ETH 227-0455: EM Waves - Network Analyzer
 *   - TU Munich: High-Frequency Engineering - Filter Char
 */

#ifndef FILTER_IL_DEFS_H
#define FILTER_IL_DEFS_H

#include <stddef.h>
#include <stdint.h>
#include <math.h>

/* ========================================================================
 * Fundamental Constants
 * ======================================================================== */

/** Standard reference impedance for RF measurements (ohms) */
#define FILTER_IL_Z0         50.0

/** Conversion factor: 20*log10 for voltage/amplitude */
#define FILTER_IL_DB20_FACTOR  20.0

/** Conversion factor: 10*log10 for power */
#define FILTER_IL_DB10_FACTOR  10.0

/** Speed of light in vacuum (m/s), used for electrical delay */
#define FILTER_IL_C0          299792458.0

/** Maximum frequency points in a sweep */
#define FILTER_IL_MAX_SWEEP_POINTS  16001

/** Maximum calibration standards */
#define FILTER_IL_MAX_CAL_STANDARDS  8

/** Maximum polynomial fit order */
#define FILTER_IL_MAX_POLY_ORDER    16

/** Maximum filter order in synthesis */
#define FILTER_IL_MAX_FILTER_ORDER  20

/** Minimum valid S-parameter magnitude (linear) */
#define FILTER_IL_S_MIN_VALID  1e-12

/** Double precision epsilon threshold */
#define FILTER_IL_EPSILON      1e-15

/* ========================================================================
 * Enumerations — L1 Core Definitions
 * ======================================================================== */

/** Filter response approximation type */
typedef enum {
    FILTER_TYPE_BUTTERWORTH = 0,
    FILTER_TYPE_CHEBYSHEV_I,
    FILTER_TYPE_CHEBYSHEV_II,
    FILTER_TYPE_BESSEL,
    FILTER_TYPE_ELLIPTIC,
    FILTER_TYPE_GAUSSIAN,
    FILTER_TYPE_LEGENDRE,
    FILTER_TYPE_CUSTOM
} filter_type_t;

/** Filter physical topology */
typedef enum {
    FILTER_TOPOLOGY_LADDER_LC = 0,
    FILTER_TOPOLOGY_MICROSTRIP,
    FILTER_TOPOLOGY_STRIpline,
    FILTER_TOPOLOGY_STRIPLINE,
    FILTER_TOPOLOGY_CAVITY,
    FILTER_TOPOLOGY_WAVEGUIDE,
    FILTER_TOPOLOGY_SAW,
    FILTER_TOPOLOGY_BAW,
    FILTER_TOPOLOGY_COAXIAL,
    FILTER_TOPOLOGY_DIELECTRIC,
    FILTER_TOPOLOGY_ACTIVE,
    FILTER_TOPOLOGY_UNKNOWN
} filter_topology_t;

/** Calibration standard type */
typedef enum {
    CAL_STD_OPEN = 0,
    CAL_STD_SHORT,
    CAL_STD_LOAD,
    CAL_STD_THRU,
    CAL_STD_SLIDING_LOAD,
    CAL_STD_ATTENUATOR,
    CAL_STD_AIRLINE,
    CAL_STD_UNKNOWN
} cal_standard_type_t;

/** Calibration method */
typedef enum {
    CAL_METHOD_RESPONSE = 0,
    CAL_METHOD_RESPONSE_ISO,
    CAL_METHOD_ONE_PORT,
    CAL_METHOD_SOLT_FULL,
    CAL_METHOD_TRL,
    CAL_METHOD_LRM,
    CAL_METHOD_LRRM,
    CAL_METHOD_E_CAL
} cal_method_t;

/** De-embedding method */
typedef enum {
    DEEMBED_NONE = 0,
    DEEMBED_PORT_EXTENSION,
    DEEMBED_OPEN_SHORT,
    DEEMBED_TWO_PORT_ABCD,
    DEEMBED_TWO_PORT_T,
    DEEMBED_AFR,
    DEEMBED_SFD
} deembed_method_t;

/** Uncertainty type per GUM */
typedef enum {
    UNCERT_TYPE_A = 0,
    UNCERT_TYPE_B
} uncertainty_type_t;

/** Sweep type */
typedef enum {
    SWEEP_LINEAR = 0,
    SWEEP_LOG,
    SWEEP_SEGMENTED,
    SWEEP_CW
} sweep_type_t;

/* ========================================================================
 * Complex Number — L3 Math Structure
 * ======================================================================== */

typedef struct {
    double re;
    double im;
} complex_t;

/* ========================================================================
 * S-Parameter Data Structures
 * ======================================================================== */

/** 2-port S-parameters at a single frequency */
typedef struct {
    complex_t s11; /**< Input reflection */
    complex_t s21; /**< Forward transmission */
    complex_t s12; /**< Reverse transmission */
    complex_t s22; /**< Output reflection */
} s_params_2port_t;

/** S-parameter frequency sweep dataset */
typedef struct {
    double   freq_start_hz;
    double   freq_stop_hz;
    int32_t  num_points;
    double  *freq_array_hz;
    s_params_2port_t *s_data;
    double   z0;
} s_params_sweep_t;

/* ========================================================================
 * Filter Specification
 * ======================================================================== */

/** Filter design specification / target parameters */
typedef struct {
    filter_type_t     type;
    filter_topology_t topology;
    int32_t           order;
    double            f_center_hz;
    double            f_cutoff_low_hz;
    double            f_cutoff_high_hz;
    double            passband_ripple_db;
    double            stopband_attn_db;
    double            stopband_freq_hz;
    double            z_in_ohm;
    double            z_out_ohm;
    double            group_delay_ns;
} filter_spec_t;

/* ========================================================================
 * Calibration Standard Model
 * ======================================================================== */

/** Electrical model of a VNA calibration standard */
typedef struct {
    cal_standard_type_t type;
    char   label[32];
    double delay_ps;
    double z0_ohm;
    double loss_db_per_sqrt_ghz;
    double c0_ff, c1_ff_per_ghz, c2_ff_per_ghz2, c3_ff_per_ghz3;
    double l0_ph, l1_ph_per_ghz, l2_ph_per_ghz2, l3_ph_per_ghz3;
    double r_dc_ohm, r_rf_ohm;
} cal_standard_t;

/** Full calibration kit */
typedef struct {
    char    kit_name[64];
    char    connector_type[32];
    double  max_freq_hz;
    double  min_freq_hz;
    cal_standard_t open_std;
    cal_standard_t short_std;
    cal_standard_t load_std;
    cal_standard_t thru_std;
    int32_t num_extra_standards;
    cal_standard_t extra_standards[FILTER_IL_MAX_CAL_STANDARDS];
} cal_kit_t;

/* ========================================================================
 * Measurement Setup and Results
 * ======================================================================== */

/** VNA measurement setup parameters */
typedef struct {
    double   freq_start_hz;
    double   freq_stop_hz;
    int32_t  num_points;
    sweep_type_t sweep_type;
    double   if_bandwidth_hz;
    double   source_power_dbm;
    int32_t  num_averages;
    cal_method_t cal_method;
    deembed_method_t deembed;
    double   port1_extension_ps;
    double   port2_extension_ps;
} measurement_setup_t;

/** Insertion loss measurement result summary */
typedef struct {
    double insertion_loss_db;
    double return_loss_input_db;
    double return_loss_output_db;
    double reverse_isolation_db;
    double bw_3db_hz;
    double bw_6db_hz;
    double bw_30db_hz;
    double bw_60db_hz;
    double shape_factor_60_3;
    double shape_factor_30_3;
    double f_center_measured_hz;
    double f_low_3db_hz;
    double f_high_3db_hz;
    double passband_ripple_db;
    double stopband_attn_db;
    double quality_factor;
    double group_delay_ns;
    double group_delay_variation_ns;
    double vswr_input;
    double vswr_output;
    double insertion_phase_deg;
    double phase_linearity_deg;
} measurement_result_t;

/* ========================================================================
 * Uncertainty Budget
 * ======================================================================== */

/** Single uncertainty contribution per GUM */
typedef struct {
    char   source_name[64];
    uncertainty_type_t u_type;
    double standard_uncertainty;
    double sensitivity_coeff;
    double degrees_of_freedom;
    double distribution_divisor;
} uncertainty_contrib_t;

/** Full uncertainty budget */
typedef struct {
    int32_t num_contributions;
    uncertainty_contrib_t contribs[64];
    double combined_std_uncertainty_db;
    double expanded_uncertainty_db;
    double coverage_factor;
    double effective_dof;
} uncertainty_budget_t;

/* ========================================================================
 * De-embedding Fixture Model
 * ======================================================================== */

/** Test fixture model for de-embedding */
typedef struct {
    s_params_sweep_t left_half;
    s_params_sweep_t right_half;
    deembed_method_t method;
    int32_t port_ref_plane_left;
    int32_t port_ref_plane_right;
    double left_delay_ps;
    double right_delay_ps;
} deembed_fixture_t;

/* ========================================================================
 * Error Box Models — for VNA error correction
 * ======================================================================== */

/** 12-term error model (SOLT calibration) */
typedef struct {
    complex_t edf, esf, erf, elf, etf, exf;
    complex_t edr, esr, err, elr, etr, exr;
} error_box_12term_t;

/** 8-term error model (TRL calibration) */
typedef struct {
    complex_t x11, x12, x21, x22;
    complex_t y11, y12, y21, y22;
} error_box_8term_t;

/** TRL calibration measurement data */
typedef struct {
    s_params_sweep_t thru_meas;
    s_params_sweep_t reflect_meas;
    s_params_sweep_t line_meas;
    double line_length_m;
    double line_offset_delay_ps;
    double reflect_gamma_estimate;
    double effective_er;
} trl_measurement_data_t;

/* ========================================================================
 * ABCD and T Parameters — for network cascading
 * ======================================================================== */

/** ABCD (cascade) matrix: [V1,I1]^T = [[A,B],[C,D]] * [V2,-I2]^T */
typedef struct {
    complex_t a; /**< Dimensionless voltage ratio */
    complex_t b; /**< Transfer impedance (Ohm) */
    complex_t c; /**< Transfer admittance (Siemens) */
    complex_t d; /**< Dimensionless current ratio */
} abcd_params_t;

/** T-parameters (transfer scattering): [b1,a1]^T = T * [a2,b2]^T */
typedef struct {
    complex_t t11, t12, t21, t22;
} t_params_t;

/* ========================================================================
 * Math Utility Function Declarations
 * ======================================================================== */

complex_t complex_make(double re, double im);
double   complex_mag(const complex_t *z);
double   complex_phase_rad(const complex_t *z);
double   complex_phase_deg(const complex_t *z);
complex_t complex_add(const complex_t *a, const complex_t *b);
complex_t complex_sub(const complex_t *a, const complex_t *b);
complex_t complex_mul(const complex_t *a, const complex_t *b);
complex_t complex_div(const complex_t *a, const complex_t *b);
complex_t complex_conj(const complex_t *z);
complex_t complex_recip(const complex_t *z);
complex_t complex_exp(const complex_t *z);
complex_t complex_scale(const complex_t *z, double s);
complex_t complex_sqrt(const complex_t *z);

double db20_to_linear(double db);
double linear_to_db20(double x);
double db10_to_linear(double db);
double linear_to_db10(double x);
double gamma_to_vswr(double gamma_mag);
double vswr_to_gamma(double vswr);
double s21_to_il_db(const complex_t *s21);
double s11_to_rl_db(const complex_t *s11);
double group_delay_from_phase(double delta_phase_rad, double delta_freq_hz);

int s_params_sweep_validate(const s_params_sweep_t *s);
int s_params_check_passive(const s_params_2port_t *s);
int s_params_check_reciprocal(const s_params_2port_t *s, double tolerance);
int s_params_check_lossless(const s_params_2port_t *s, double tolerance);
int filter_spec_validate(const filter_spec_t *spec);
int cal_standard_validate(const cal_standard_t *std);
int measurement_setup_validate(const measurement_setup_t *setup);

#endif /* FILTER_IL_DEFS_H */
