/**
 * @file measurement_circuit.h
 * @brief RF amplifier measurement and characterization circuits
 *
 * L1-L6: VNA measurement setups, bias tee design,
 * DC measurement circuits, stability verification methods.
 */
#ifndef MEASUREMENT_CIRCUIT_H
#define MEASUREMENT_CIRCUIT_H

#include "bias_types.h"
#include "stability_factors.h"
#include <stdbool.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef struct {
    double start_freq_hz;
    double stop_freq_hz;
    int n_points;
    double if_bandwidth_hz;
    double source_power_dbm;
    int averages;
    double z0;
} VNASetup;

typedef struct {
    double rf_freq_min_hz;
    double rf_freq_max_hz;
    double inductance_h;
    double capacitance_f;
    double dc_current_max;
    double dc_voltage_max;
    double rf_insertion_loss_db;
    double rf_isolation_db;
    double dc_resistance;
} BiasTee;

typedef struct {
    double vcc_measured;
    double icc_measured;
    double vce_measured;
    double vbe_measured;
    double ib_measured;
    double power_dc;
} DCMeasurement;

typedef struct {
    double freq_hz;
    double p_in_dbm;
    double p_out_dbm;
    double gain_db;
    double pae_percent;
    double drain_efficiency;
    double p_dc;
} RFPowerMeasurement;

typedef struct {
    bool oscillation_detected;
    double oscillation_freq_hz;
    double oscillation_power_dbm;
    double harmonic_freqs_hz[5];
    int n_harmonics;
} OscillationDetection;

VNASetup vna_setup_default(double start_freq, double stop_freq, int n_points);
BiasTee bias_tee_design(double freq_min, double freq_max, double dc_current);
DCMeasurement measure_dc_operating_point(double vcc, double icc,
                                          double vce, double vbe, double ib);
RFPowerMeasurement measure_rf_power(double freq_hz, double p_in_dbm,
                                     double p_out_dbm, double p_dc);
OscillationDetection detect_oscillations(const double *freq_spectrum,
                                          const double *power_spectrum,
                                          int n_points,
                                          double threshold_dbm);
double compute_output_p1db(const RFPowerMeasurement *sweep, int n_points);
double compute_ip3_from_two_tone(double p_f1_out, double p_2f1_f2_out,
                                  double delta_p_in);
void print_measurement_report(const DCMeasurement *dc,
                               const RFPowerMeasurement *rf,
                               const OscillationDetection *osc);

#ifdef __cplusplus
}
#endif

#endif /* MEASUREMENT_CIRCUIT_H */
