/**
 * @file bias_network.h
 * @brief Bias network design and analysis for RF amplifiers
 *
 * L1-L5: Bias network topologies, resistor value calculation,
 * stability against beta variation, and RF isolation design.
 *
 * @section course_mapping
 * - Berkeley EE105: Analog circuits - biasing
 * - MIT 6.630: RF amplifier - bias network design
 */
#ifndef BIAS_NETWORK_H
#define BIAS_NETWORK_H

#include "bias_types.h"
#include <stdbool.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef struct {
    double S_beta;
    double S_vbe;
    double S_ico;
    double beta_sensitivity;
    bool is_beta_stable;
} BiasStability;

typedef struct {
    BJTBiasNetwork network;
    BiasingPoint achieved_bias;
    BiasStability stability;
    double actual_ic;
    double actual_vce;
    double power_consumption;
} BiasDesign;

typedef struct {
    double vcc;
    double target_ic;
    double target_vce;
    BJTBiasTopology topology;
    double min_beta;
    double max_beta;
    double nominal_beta;
    double vbe_typical;
    double stability_target;
    double z0;
} BiasSpecifications;

typedef struct {
    double operating_freq_hz;
    double rf_choke_impedance;
    double bypass_impedance;
    double choke_inductance;
    double bypass_capacitance;
    double isolation_db;
    double choke_srf_hz;
    double bypass_srf_hz;
} RFIsolation;

typedef struct {
    bool uses_diode_compensation;
    int n_diodes;
    double diode_forward_voltage;
    double diode_tcvf;
    double compensation_accuracy;
    double ntc_resistance_25c;
    double ntc_beta_constant;
} TemperatureCompensation;

BiasDesign design_bjt_bias_network(const BiasSpecifications *spec,
                                    const BJTModelParams *bjt);
BiasStability compute_bias_stability(const BJTBiasNetwork *network,
                                      const BJTModelParams *bjt,
                                      double nominal_beta);
BiasingPoint analyze_bjt_bias_point(const BJTBiasNetwork *network,
                                     const BJTModelParams *bjt,
                                     double vcc);
RFIsolation design_rf_isolation(double freq_hz, double z0,
                                 double choke_z_target,
                                 double bypass_z_target);
TemperatureCompensation design_temp_compensation(
    const BJTBiasNetwork *network,
    const BJTModelParams *bjt,
    double temp_min, double temp_max,
    double target_ic_variation_percent);
bool validate_bias_network(const BJTBiasNetwork *network,
                            const BiasingPoint *bp,
                            double vcc, double ic_tolerance);
void bias_network_sweep_beta(const BJTBiasNetwork *network,
                              const BJTModelParams *bjt,
                              double beta_min, double beta_max,
                              int n_steps,
                              double *ic_values,
                              double *vce_values);
BJTModelParams bjt_model_update_for_temperature(const BJTModelParams *nominal,
                                                  double temperature,
                                                  const TemperatureCoefficients *tc);

#ifdef __cplusplus
}
#endif

#endif /* BIAS_NETWORK_H */
