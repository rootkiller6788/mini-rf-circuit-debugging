/**
 * @file rf_amplifier_model.h
 * @brief Complete RF amplifier model for bias-stability analysis
 *
 * L1-L7: Unified amplifier model combining bias, S-parameters,
 * thermal effects, and nonlinear behavior.
 */
#ifndef RF_AMPLIFIER_MODEL_H
#define RF_AMPLIFIER_MODEL_H

#include "bias_types.h"
#include "stability_factors.h"
#include "thermal_analysis.h"
#include <stdbool.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef struct {
    BiasingPoint bias;
    SMatrix s_params;
    NoiseParameters noise;
    LinearityMetrics linearity;
    ThermalModel thermal;
    RollettStability stability;
    double operating_freq_hz;
    double z0;
    DeviceType device_type;
    AmplifierClass amp_class;
    char designator[32];
} RFAmplifier;

typedef struct {
    double freq_hz;
    double s11_re, s11_im;
    double s12_re, s12_im;
    double s21_re, s21_im;
    double s22_re, s22_im;
    double nf_db;
    double gain_db;
    double p1db_out;
    double oip3;
    double vce;
    double ic;
    double power_diss;
    double tjunction;
    double K_factor;
    double mu_factor;
} AmplifierState;

RFAmplifier rf_amplifier_init(void);
void rf_amplifier_set_bias(RFAmplifier *amp, const BiasingPoint *bp);
void rf_amplifier_set_s_params(RFAmplifier *amp, const SMatrix *s, double freq_hz);
void rf_amplifier_set_noise(RFAmplifier *amp, const NoiseParameters *np);
void rf_amplifier_set_thermal(RFAmplifier *amp, const ThermalModel *tm);
AmplifierState rf_amplifier_get_state(const RFAmplifier *amp);
bool rf_amplifier_is_stable(const RFAmplifier *amp);
double rf_amplifier_pae(const RFAmplifier *amp, double p_in_dbm, double p_out_dbm);
void rf_amplifier_sweep_frequency(RFAmplifier *amp,
                                   const double *freqs_hz,
                                   const SMatrix *s_params_at_freq,
                                   int n_freqs,
                                   AmplifierState *states_out);
void rf_amplifier_export_touchstone(const RFAmplifier *amp,
                                     const char *filename);
int rf_amplifier_compare(const RFAmplifier *a, const RFAmplifier *b);

#ifdef __cplusplus
}
#endif

#endif /* RF_AMPLIFIER_MODEL_H */
