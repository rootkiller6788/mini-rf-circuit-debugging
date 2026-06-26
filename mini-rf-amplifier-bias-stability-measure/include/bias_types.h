/**
 * @file bias_types.h
 * @brief Core bias type definitions for RF amplifier analysis
 *
 * Defines data structures for DC operating points, amplifier classes,
 * and bias conditions essential to RF power amplifier design.
 *
 * @section L1_Definitions Level 1 - Core Definitions
 * - Q-point (quiescent point): (Vce, Ic) for BJT, (Vds, Id) for FET
 * - Amplifier classes: A, B, AB, C, D, E, F
 * - Conduction angle: fraction of RF cycle device conducts
 * - Bias network types: resistive divider, active bias, constant current
 *
 * @section course_mapping Course Alignment
 * - MIT 6.630: RF amplifier design
 * - Stanford EE314: RF integrated circuits
 * - Berkeley EE142: RF circuit design
 * - ETH 227-0455: High-frequency electronics
 * - Georgia Tech ECE 6350: EM and RF design
 */
#ifndef BIAS_TYPES_H
#define BIAS_TYPES_H

#include <stdint.h>
#include <stdbool.h>
#include <math.h>

#ifdef __cplusplus
extern "C" {
#endif

/** Amplifier operating class based on conduction angle */
typedef enum {
    BIAS_CLASS_A   = 0,  /**< Full cycle, angle 360 deg, eta_max 25-50% */
    BIAS_CLASS_B   = 1,  /**< Half cycle, angle 180 deg, eta_max 78.5% */
    BIAS_CLASS_AB  = 2,  /**< Between 180-360 deg, eta_max 50-78.5% */
    BIAS_CLASS_C   = 3,  /**< Below 180 deg, eta_max >78.5% */
    BIAS_CLASS_D   = 4,  /**< Switching push-pull */
    BIAS_CLASS_E   = 5,  /**< Switching with shunt C for ZVS */
    BIAS_CLASS_F   = 6,  /**< Harmonic tuning */
    BIAS_CLASS_J   = 7,  /**< Continuous mode */
    BIAS_CLASS_COUNT = 8
} AmplifierClass;

/** Transistor device type */
typedef enum {
    DEVICE_BJT_NPN  = 0, DEVICE_BJT_PNP  = 1,
    DEVICE_MOS_NCH  = 2, DEVICE_MOS_PCH  = 3,
    DEVICE_MESFET   = 4, DEVICE_HEMT     = 5,
    DEVICE_HBT      = 6, DEVICE_TYPE_COUNT = 7
} DeviceType;

/** BJT bias topologies */
typedef enum {
    BJT_BIAS_FIXED_BASE = 0,
    BJT_BIAS_COLLECTOR_FEEDBACK = 1,
    BJT_BIAS_EMITTER_DEGENERATE = 2,
    BJT_BIAS_VOLTAGE_DIVIDER = 3,
    BJT_BIAS_DIODE_COMPENSATION = 4,
    BJT_BIAS_ACTIVE_CURRENT_SOURCE = 5,
    BJT_BIAS_COUNT = 6
} BJTBiasTopology;

/** FET bias topologies */
typedef enum {
    FET_BIAS_FIXED_GATE = 0,
    FET_BIAS_SELF_BIAS = 1,
    FET_BIAS_GATE_DIVIDER = 2,
    FET_BIAS_ACTIVE_CURRENT_SOURCE = 3,
    FET_BIAS_ZERO_GATE = 4,
    FET_BIAS_COUNT = 5
} FETBiasTopology;

/** Stability classification */
typedef enum {
    STABILITY_ABSOLUTELY_STABLE = 0,
    STABILITY_CONDITIONALLY_STABLE = 1,
    STABILITY_UNCONDITIONALLY_UNSTABLE = 2,
    STABILITY_MARGINAL = 3
} StabilityClass;

/**
 * @brief DC bias point (Q-point) for RF amplifier
 * L1: Q-point = DC voltage-current at active device with no RF.
 */
typedef struct {
    double vce, ic, ib, vbe;
    double power_diss, vcc, gm, r_pi;
    DeviceType device;
} BiasingPoint;

/** Conduction angle analysis */
typedef struct {
    double conduction_angle_rad, conduction_angle_deg;
    AmplifierClass amp_class;
    double efficiency_theoretical, bias_voltage_offset;
} ConductionAngle;

/**
 * @brief BJT model parameters for bias analysis
 * L1: Is=saturation, beta=gain, VA=Early voltage, Vt=kT/q.
 */
typedef struct {
    double is_saturation, beta_f, beta_r, va_early, vbe_on;
    double c_je, c_jc, c_js, rb, re, rc, tf, tr;
    double eg_bandgap, xti, vaf, bf_ideal, nf_ideality;
    double ise_leakage, isc_leakage, ne_ideality, nc_ideality;
    double ikf_knee, ikr_reverse, tnom_nominal;
} BJTModelParams;

/** FET model parameters */
typedef struct {
    double vth, kp, lambda_clm, w_gate, l_gate, tox;
    double vgs_max, id_max, idss;
    double cgs, cgd, cds, rg, rs, rd, tnom_nominal;
} FETModelParams;

/** BJT bias network components */
typedef struct {
    double r1, r2, rc, re, rb, rf_choke;
    double cb, ce, cc, ci;
    BJTBiasTopology topo;
} BJTBiasNetwork;

/** FET bias network components */
typedef struct {
    double rg1, rg2, rd, rs, rg_rf_choke, rd_rf_choke, ls;
    double cg, cs, cd, ci;
    FETBiasTopology topo;
} FETBiasNetwork;

/** S-parameters in polar form */
typedef struct {
    double freq_hz;
    double s11_mag, s11_phase, s21_mag, s21_phase;
    double s12_mag, s12_phase, s22_mag, s22_phase;
} SParameters;

/** S-matrix in rectangular complex form */
typedef struct {
    double freq_hz;
    double s11_re, s11_im, s12_re, s12_im;
    double s21_re, s21_im, s22_re, s22_im;
} SMatrix;

/** Noise parameters */
typedef struct {
    double freq_hz, f_min, gamma_opt_mag, gamma_opt_phase, rn, z0;
} NoiseParameters;

/** Gain compression and linearity metrics */
typedef struct {
    double p1db_in, p1db_out, iip3, oip3;
    double gain_db, gain_flatness_db, nf_db, p_sat, pae;
} LinearityMetrics;

/** Temperature coefficients */
typedef struct {
    double tcvbe, tcbeta, tcvth, tcidss, tc_rb, tc_kp;
} TemperatureCoefficients;

/* API prototypes */
BiasingPoint bias_point_init_default(double vcc, double ic_target, DeviceType device);
BJTModelParams bjt_model_init_default_small_signal(void);
BJTModelParams bjt_model_init_rf_power(void);
FETModelParams fet_model_init_default(DeviceType type);
ConductionAngle compute_conduction_angle_bjt(const BiasingPoint *bp,
                                              double rf_amplitude,
                                              const BJTModelParams *model);
double theoretical_max_efficiency(AmplifierClass amp_class);


/* S-parameter utility functions */
double transducer_gain(const SMatrix *sm, double gs_re, double gs_im, double gl_re, double gl_im);
#ifdef __cplusplus
}
#endif

#endif /* BIAS_TYPES_H */
