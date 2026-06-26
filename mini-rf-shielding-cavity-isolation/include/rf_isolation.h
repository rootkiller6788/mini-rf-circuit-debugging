/**
 * @file rf_isolation.h
 * @brief RF Signal Isolation Theory and Computation
 *
 * Port-to-port isolation, ferrite circulators/isolators, reverse isolation
 * in amplifiers, cross-talk between RF channels, and PCB isolation techniques.
 *
 * References:
 *   - Pozar, D.M., "Microwave Engineering", 4th Ed, Wiley, 2012
 *   - Vendelin, G.D., "Microwave Circuit Design Using Linear and Nonlinear
 *     Techniques", 2nd Ed, Wiley, 2005
 *   - Gilmore, R., "Practical RF Circuit Design for Modern Wireless
 *     Systems", Artech House, 2003
 *
 * Knowledge Mapping:
 *   L1 - Definitions: isolation, insertion loss, return loss, VSWR
 *   L2 - Core Concepts: circulator, isolator, directional coupler
 *   L3 - Math Structures: S-parameters, scattering matrix
 *   L4 - Fundamental Laws: Lorentz reciprocity, Faraday rotation
 *
 * Courses:
 *   Stanford EE359 · Berkeley EE117 · Michigan EECS 411
 *   Georgia Tech ECE 6601 · TU Munich High-Frequency Engineering
 */

#ifndef RF_ISOLATION_H
#define RF_ISOLATION_H

#include <stddef.h>
#include <complex.h>

/* L1: Core Definitions */

typedef enum {
    ISOL_DEVICE_CIRCULATOR = 0,
    ISOL_DEVICE_ISOLATOR,
    ISOL_DEVICE_DIRECTIONAL_COUPLER,
    ISOL_DEVICE_HYBRID_COUPLER,
    ISOL_DEVICE_WILKINSON_DIVIDER,
    ISOL_DEVICE_DUPLEXER,
    ISOL_DEVICE_SWITCH,
    ISOL_DEVICE_ATTENUATOR
} isol_device_type_t;

typedef enum {
    ISOL_TECH_FERRITE = 0,
    ISOL_TECH_ACTIVE,
    ISOL_TECH_TRANSFORMER,
    ISOL_TECH_COUPLED_LINE,
    ISOL_TECH_RESISTIVE,
    ISOL_TECH_RESONANT,
    ISOL_TECH_LANGE,
    ISOL_TECH_SLOTLINE
} isol_technology_t;

typedef enum {
    CIRC_3PORT_Y = 0,
    CIRC_4PORT,
    CIRC_3PORT_T,
    CIRC_NPORT
} circulator_topology_t;

typedef struct {
    double s11_mag;    double s11_phase_deg;
    double s12_mag;    double s12_phase_deg;
    double s13_mag;    double s13_phase_deg;
    double s21_mag;    double s21_phase_deg;
    double s22_mag;    double s22_phase_deg;
    double s23_mag;    double s23_phase_deg;
    double s31_mag;    double s31_phase_deg;
    double s32_mag;    double s32_phase_deg;
    double s33_mag;    double s33_phase_deg;
} sparams_3port_t;

typedef struct {
    int    num_ports;
    double **s_mag;
    double **s_phase_deg;
} sparams_nport_t;

typedef struct {
    isol_device_type_t device_type;
    isol_technology_t  technology;
    double freq_center_hz;
    double bandwidth_hz;
    double insertion_loss_db;
    double isolation_db;
    double return_loss_db;
    double vswr;
    double power_handling_dbm;
    double impedance_ohm;
    double temperature_coeff_ppm;
} isol_device_spec_t;

typedef struct {
    double freq_hz;
    double insertion_loss_db;
    double isolation_db;
    double return_loss_port1_db;
    double return_loss_port2_db;
    double return_loss_port3_db;
    double vswr_port1;
    double vswr_port2;
    double vswr_port3;
    double phase_balance_deg;
    double amplitude_balance_db;
} isol_performance_t;

typedef struct {
    double freq_hz;
    double coupling_db;
    double insertion_loss_main_db;
    double isolation_db;
    double directivity_db;
    double return_loss_input_db;
    double return_loss_output_db;
    double return_loss_coupled_db;
    double vswr_input;
    double phase_diff_deg;
} directional_coupler_params_t;

/* L2-L4: RF Isolation Functions */

int circulator_s_params_ideal(circulator_topology_t topo,
                               sparams_3port_t *out);

double isolation_to_s21(double isolation_db);

double return_loss_to_vswr(double return_loss_db);

double vswr_to_return_loss(double vswr);

double vswr_to_reflection_coeff(double vswr);

double reflection_coeff_to_vswr(double gamma_mag);

int isol_performance_compute(const isol_device_spec_t *spec,
                              double freq_hz,
                              isol_performance_t *out);

int directional_coupler_analyze(double coupling_target_db,
                                 double freq_center_hz,
                                 double impedance_ohm,
                                 directional_coupler_params_t *out);

int isol_frequency_sweep(const isol_device_spec_t *spec,
                          double f_start_hz, double f_stop_hz,
                          int n_points,
                          double *frequencies,
                          isol_performance_t *results);

double ferrite_rotation_angle(double freq_hz, double bias_field_Apm,
                               double ferrite_length_m,
                               double saturation_magnetization_T);

int isol_design_thru_line(double impedance_ohm, double freq_hz,
                           double er_substrate, double *width_mm,
                           double *length_mm);

double isol_port_isolation_spacing(double freq_hz, double board_er,
                                    double target_isolation_db);

int isol_chain_analysis(const isol_performance_t *stages, int n_stages,
                         double *total_gain_db, double *total_isolation_db,
                         double *cascade_vswr);

double isol_noise_figure_degradation(double preamp_gain_db,
                                      double preamp_nf_db,
                                      double isol_loss_db);

double isol_intermod_effect(double isol_loss_db,
                             double amplifier_iip3_dbm,
                             double interferer_power_dbm);

int isol_crosstalk_estimate(double trace_spacing_mm, double trace_length_mm,
                             double freq_hz, double board_er,
                             double *near_end_crosstalk_db,
                             double *far_end_crosstalk_db);

double isol_ferrite_linewidth_to_loss(double delta_H_Oe,
                                       double freq_hz,
                                       double saturation_4piMs_G);

#endif /* RF_ISOLATION_H */
