/**
 * @file matching_network.h
 * @brief Impedance matching network design and synthesis
 *
 * Knowledge Coverage: L5 Algorithms, L6 Canonical Problems, L8 Advanced Topics
 *
 * Reference: Pozar, "Microwave Engineering" (2012), Ch. 5
 * Reference: Balanis, "Antenna Theory" (2016), Ch. 14
 * Reference: Bowick, "RF Circuit Design" (2008), Ch. 4
 *
 * Impedance matching maximizes power transfer from source to load.
 * A matching network transforms the load impedance to the source impedance
 * (typically 50 Ohm for RF systems).
 */

#ifndef MATCHING_NETWORK_H
#define MATCHING_NETWORK_H

#include "antenna_vswr.h"
#include "impedance.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ©¤©¤ L1: Type Definitions ©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤ */

typedef enum {
    MATCH_TYPE_L_NETWORK,
    MATCH_TYPE_PI_NETWORK,
    MATCH_TYPE_T_NETWORK,
    MATCH_TYPE_SINGLE_STUB,
    MATCH_TYPE_DOUBLE_STUB,
    MATCH_TYPE_QUARTER_WAVE,
    MATCH_TYPE_CHEBYSHEV_TAPER
} matching_network_type_t;

typedef struct {
    int is_inductor;
    double value;
    double q_factor;
} matching_element_t;

typedef struct {
    impedance_t z_source;
    impedance_t z_load;
    double frequency_hz;
    matching_element_t series_element;
    matching_element_t shunt_element;
    int shunt_on_source_side;
    double q_network;
    double bw_percent;
} l_network_t;

typedef struct {
    impedance_t z_source;
    impedance_t z_load;
    double frequency_hz;
    matching_element_t shunt_input;
    matching_element_t series_middle;
    matching_element_t shunt_output;
    double q_network;
    double bw_percent;
} pi_network_t;

typedef struct {
    impedance_t z_source;
    impedance_t z_load;
    double frequency_hz;
    matching_element_t series_input;
    matching_element_t shunt_middle;
    matching_element_t series_output;
    double q_network;
    double bw_percent;
} t_network_t;

typedef struct {
    impedance_t z_source;
    impedance_t z_load;
    double frequency_hz;
    double z0_line;
    double line_length_m;
    double stub_length_m;
    int stub_is_shunt;
    int stub_is_open;
    double wavelength_m;
} stub_matching_t;

typedef struct {
    double z0_input;
    double z0_output;
    double z0_transformer;
    double length_m;
    double frequency_hz;
    double bw_percent;
} quarter_wave_t;

typedef struct {
    size_t num_sections;
    double *z0_sections;
    double passband_ripple_db;
    double fractional_bw;
    double gamma_max;
} chebyshev_transformer_t;

/* ©¤©¤ L5: Matching Network Synthesis ©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤ */

l_network_t l_network_design(impedance_t z_load, impedance_t z_source,
                              double freq_hz, int highpass);

pi_network_t pi_network_design(impedance_t z_load, impedance_t z_source,
                                double freq_hz, double q_desired);

t_network_t t_network_design(impedance_t z_load, impedance_t z_source,
                              double freq_hz, double q_desired);

stub_matching_t single_stub_design(impedance_t z_load, double z0,
                                    double frequency_hz, int shunt_stub,
                                    int open_stub);

int double_stub_design(impedance_t z_load, double z0, double frequency_hz,
                        double spacing_m, double *l1_out, double *l2_out);

quarter_wave_t quarter_wave_design(double z_in_real, double z_out_real,
                                    double frequency_hz, double velocity_factor);

chebyshev_transformer_t chebyshev_transformer_design(
    double z_in, double z_out, double freq_hz,
    double frac_bw, double ripple_db, size_t n_sections);

/* ©¤©¤ L6: Matching Network Analysis ©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤ */

impedance_t l_network_input_impedance(const l_network_t *ln, impedance_t z_load);

double l_network_vswr_at_freq(const l_network_t *ln, impedance_t z_load,
                               double freq_hz);

double pi_network_vswr_at_freq(const pi_network_t *pn, impedance_t z_load,
                                double freq_hz);

double l_network_bandwidth(const l_network_t *ln, double vswr_threshold);

double matching_network_loss_db(const l_network_t *ln, double freq_hz);

int l_network_monte_carlo(const l_network_t *ln, impedance_t z_load,
                           double freq_hz, double tolerance_pct,
                           size_t num_trials,
                           double *mean_vswr, double *worst_vswr,
                           double *stddev_vswr);

void chebyshev_transformer_free(chebyshev_transformer_t *ct);

#ifdef __cplusplus
}
#endif

#endif /* MATCHING_NETWORK_H */
