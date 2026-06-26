#include "bias_types.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

#define BOLTZMANN_K 1.380649e-23
#define ELECTRON_Q  1.602176634e-19
#define CELSIUS_OFFSET 273.15


double thermal_voltage(double tc) {
    return BOLTZMANN_K * (tc + CELSIUS_OFFSET) / ELECTRON_Q;
}

BiasingPoint bias_point_init_default(double vcc, double ic_target, DeviceType device) {
    BiasingPoint bp; memset(&bp, 0, sizeof(bp));
    bp.vcc = vcc; bp.ic = ic_target;
    bp.vce = vcc / 2.0; bp.device = device;
    if (device == DEVICE_BJT_NPN || device == DEVICE_BJT_PNP) {
        bp.vbe = 0.7; bp.ib = ic_target / 100.0;
        bp.gm = ic_target / 0.026; bp.r_pi = 100.0 / bp.gm;
    } else if (device == DEVICE_MOS_NCH || device == DEVICE_MOS_PCH) {
        bp.vbe = 2.5; bp.ib = 0.0; bp.gm = 0.1; bp.r_pi = 1e12;
    } else if (device == DEVICE_MESFET || device == DEVICE_HEMT) {
        bp.vbe = -0.5; bp.ib = 0.0; bp.gm = 0.15; bp.r_pi = 1e12;
    } else if (device == DEVICE_HBT) {
        bp.vbe = 1.3; bp.ib = ic_target / 80.0;
        bp.gm = ic_target / 0.026; bp.r_pi = 80.0 / bp.gm;
    }
    bp.power_diss = bp.vce * bp.ic;
    return bp;
}

BJTModelParams bjt_model_init_default_small_signal(void) {
    BJTModelParams m; memset(&m, 0, sizeof(m));
    m.is_saturation = 6.734e-15; m.beta_f = 200.0; m.beta_r = 2.0;
    m.va_early = 75.0; m.vbe_on = 0.7; m.c_je = 8.0e-12;
    m.c_jc = 4.0e-12; m.rb = 10.0; m.re = 0.5; m.rc = 1.0;
    m.tf = 3.0e-10; m.tr = 1.0e-8; m.eg_bandgap = 1.12;
    m.xti = 3.0; m.vaf = 75.0; m.bf_ideal = 300.0;
    m.nf_ideality = 1.0; m.ise_leakage = 6.734e-15;
    m.ne_ideality = 1.5; m.nc_ideality = 2.0;
    m.ikf_knee = 0.1; m.ikr_reverse = 0.01; m.tnom_nominal = 27.0;
    return m;
}

BJTModelParams bjt_model_init_rf_power(void) {
    BJTModelParams m; memset(&m, 0, sizeof(m));
    m.is_saturation = 3.0e-13; m.beta_f = 40.0; m.beta_r = 0.5;
    m.va_early = 50.0; m.vbe_on = 0.75; m.c_je = 80.0e-12;
    m.c_jc = 30.0e-12; m.c_js = 5.0e-12; m.rb = 2.0;
    m.re = 0.1; m.rc = 0.3; m.tf = 5.0e-11; m.tr = 1.0e-8;
    m.eg_bandgap = 1.12; m.xti = 3.0; m.vaf = 50.0;
    m.bf_ideal = 50.0; m.nf_ideality = 1.0; m.ise_leakage = 3.0e-13;
    m.ne_ideality = 1.5; m.nc_ideality = 2.0;
    m.ikf_knee = 2.0; m.ikr_reverse = 0.1; m.tnom_nominal = 27.0;
    return m;
}

FETModelParams fet_model_init_default(DeviceType type) {
    FETModelParams m; memset(&m, 0, sizeof(m)); m.tnom_nominal = 27.0;
    if (type == DEVICE_MOS_NCH) {
        m.vth = 0.7; m.kp = 2.0e-4; m.lambda_clm = 0.02;
        m.w_gate = 100.0; m.l_gate = 0.18; m.tox = 4.0e-9;
        m.vgs_max = 3.3; m.id_max = 0.1; m.cgs = 2.0e-13;
        m.cgd = 5.0e-14; m.cds = 3.0e-14;
    } else if (type == DEVICE_MESFET) {
        m.vth = -1.5; m.kp = 1.0e-3; m.lambda_clm = 0.05;
        m.w_gate = 200.0; m.l_gate = 0.5; m.idss = 0.05;
        m.cgs = 5.0e-13; m.cgd = 1.0e-13; m.cds = 5.0e-14;
    } else if (type == DEVICE_HEMT) {
        m.vth = -2.0; m.kp = 5.0e-3; m.lambda_clm = 0.01;
        m.w_gate = 400.0; m.l_gate = 0.25; m.idss = 0.5;
        m.cgs = 2.0e-12; m.cgd = 3.0e-13; m.cds = 2.0e-13;
    } else {
        m.vth = -1.0; m.kp = 5.0e-4; m.lambda_clm = 0.03;
        m.w_gate = 100.0; m.l_gate = 0.35; m.idss = 0.02;
    }
    m.rg = 5.0; m.rs = 2.0; m.rd = 3.0;
    return m;
}

/* ============================================================================
 * L2: Load Line and Q-Point Analysis Extensions
 * ============================================================================ */

typedef struct {
    double vce_max;
    double ic_max;
    double slope;
    double swing_vpp;
    double swing_ipp;
} LoadLine;

LoadLine compute_dc_load_line(double vcc, double rc, double re) {
    LoadLine ll;
    ll.vce_max = vcc;
    ll.ic_max = vcc / (rc + re);
    ll.slope = -1.0 / (rc + re);
    ll.swing_vpp = vcc;
    ll.swing_ipp = ll.ic_max;
    return ll;
}

LoadLine compute_ac_load_line(double vcc, double rc, double re, double rl) {
    LoadLine ll;
    double rac = (rc * rl) / (rc + rl);
    ll.slope = -1.0 / (rac + re);
    ll.vce_max = vcc;
    ll.ic_max = vcc / (rac + re);
    ll.swing_vpp = 2.0 * vcc * rac / (rac + re);
    ll.swing_ipp = ll.ic_max;
    return ll;
}

BiasingPoint select_class_a_qpoint(double vcc, double ic_target,
                                    double rc, double re, DeviceType device) {
    (void)rc; (void)re;
    BiasingPoint bp = bias_point_init_default(vcc, ic_target, device);
    bp.vce = vcc / 2.0;
    bp.power_diss = bp.vce * ic_target;
    return bp;
}

BiasingPoint select_class_ab_qpoint(double vcc, double ic_peak,
                                     double idle_percent, DeviceType device) {
    double ic_idle = ic_peak * idle_percent / 100.0;
    BiasingPoint bp = bias_point_init_default(vcc, ic_idle, device);
    bp.vce = vcc / 2.0;
    bp.power_diss = bp.vce * ic_idle;
    return bp;
}

double compute_dc_power(double vcc, double ic) {
    return vcc * ic;
}

double compute_rf_output_power_class_a(double vcc, double rl) {
    if (rl <= 0.0) return 0.0;
    return (vcc * vcc) / (8.0 * rl);
}

double compute_pae_percent(double p_out, double p_in, double p_dc) {
    if (p_dc <= 0.0) return 0.0;
    return 100.0 * (p_out - p_in) / p_dc;
}

double compute_drain_efficiency_percent(double p_out, double p_dc) {
    if (p_dc <= 0.0) return 0.0;
    return 100.0 * p_out / p_dc;
}

double compute_1db_compression_point(double gain_small_signal,
                                      double p_out_saturated) {
    (void)gain_small_signal;
    return p_out_saturated - 1.0;
}

double compute_oip3_from_p1db(double p1db_out) {
    return p1db_out + 10.6;
}

double compute_iip3_from_oip3(double oip3_dbm, double gain_db) {
    return oip3_dbm - gain_db;
}

double friis_cascade_noise_factor(double f1, double g1,
                                   double f2, double g2,
                                   double f3, double g3) {
    (void)g3;
    return f1 + (f2 - 1.0) / g1 + (f3 - 1.0) / (g1 * g2);
}

double compute_msg_linear(double s21_mag, double s12_mag) {
    if (s12_mag < 1e-30) return 1e30;
    return s21_mag / s12_mag;
}

double compute_b1_stability(double s11_mag, double s22_mag, double delta_mag) {
    return 1.0 + s11_mag * s11_mag - s22_mag * s22_mag - delta_mag * delta_mag;
}

double compute_vswr_from_s11(double s11_mag) {
    if (s11_mag >= 1.0) return 1e30;
    return (1.0 + s11_mag) / (1.0 - s11_mag);
}

double compute_return_loss_db(double gamma_mag) {
    if (gamma_mag <= 0.0) return 200.0;
    return -20.0 * log10(gamma_mag);
}

double required_vbe_for_ic(double ic_target, const BJTModelParams *bjt,
                            double temperature) {
    double Vt = 1.380649e-23 * (temperature + 273.15) / 1.602176e-19;
    if (ic_target <= 0.0 || Vt <= 0.0) return 0.0;
    return Vt * log(ic_target / bjt->is_saturation);
}

double compute_ic_sensitivity_to_vbe(double ic, double temperature) {
    double Vt = 1.380649e-23 * (temperature + 273.15) / 1.602176e-19;
    if (Vt <= 0.0) return 0.0;
    return ic / Vt;
}

bool validate_bias_soa(const BiasingPoint *bp, double ic_max,
                        double vce_max, double p_max) {
    if (!bp) return false;
    if (bp->ic > ic_max) return false;
    if (bp->vce > vce_max) return false;
    if (bp->power_diss > p_max) return false;
    return true;
}

double estimate_rth_ja_fr4(double copper_area_cm2) {
    if (copper_area_cm2 <= 0.0) return 500.0;
    return 500.0 / copper_area_cm2;
}

/* ============================================================================
 * L5: Bias sequencing and protection functions
 * ============================================================================ */

/**
 * @brief Check proper bias sequencing for depletion-mode FET
 *
 * L7: Depletion-mode FETs (GaN HEMT, GaAs MESFET) require
 * negative gate voltage BEFORE drain voltage is applied.
 * Improper sequencing destroys the device.
 *
 * Application: SpaceX Starlink phased array, F-35 AESA radar.
 */
bool check_depletion_mode_sequence(double vgs, double vds,
                                    double vgs_threshold, double vds_max) {
    if (vds > 0.1 && vgs > vgs_threshold) {
        return false;  /* Drain applied before gate - DANGER */
    }
    if (vds > vds_max) {
        return false;  /* Drain overvoltage */
    }
    return true;
}

/**
 * @brief Compute soft-start ramp time for bias supply
 *
 * L6: Slow bias ramp prevents current surges that can
 * damage RF transistors. Typical ramp time: 1-10 ms.
 *
 * The bias voltage follows: V(t) = V_final * (1 - exp(-t/tau))
 */
double compute_bias_ramp_time(double v_final, double v_threshold,
                               double tau_seconds) {
    if (v_final <= v_threshold) return 0.0;
    return -tau_seconds * log(1.0 - v_threshold / v_final);
}

/**
 * @brief Compute the bias point shift due to self-heating
 *
 * L2: As the device heats up, Vbe decreases (~-2mV/K) and
 * beta increases. This shifts the Q-point. The equilibrium
 * is found by solving the coupled electrical-thermal system.
 */
BiasingPoint compute_self_heated_bias_point(const BiasingPoint *cold_bias,
                                              const BJTModelParams *bjt_cold,
                                              double rth_ja) {
    BiasingPoint hot_bias = *cold_bias;
    double temp = 25.0;
    /* Simple iterative thermal-electrical coupling */
    for (int iter = 0; iter < 20; iter++) {
        double p_diss = hot_bias.vce * hot_bias.ic;
        temp = 25.0 + p_diss * rth_ja;
        double Vt = 1.380649e-23 * (temp + 273.15) / 1.602176e-19;
        double ic_new = bjt_cold->is_saturation *
            exp((hot_bias.vbe + 2e-3*(temp-25.0)) / Vt);
        if (fabs(ic_new - hot_bias.ic) < 1e-6) break;
        hot_bias.ic = ic_new;
        hot_bias.power_diss = hot_bias.vce * ic_new;
    }
    hot_bias.gm = hot_bias.ic / 0.026;
    hot_bias.r_pi = bjt_cold->beta_f * 0.026 / hot_bias.ic;
    return hot_bias;
}

/**
 * @brief Compute optimal bias for minimum noise figure
 *
 * L2: For BJT LNAs, minimum NF occurs at Ic where:
 * Ic_opt = Vt * sqrt(1 + 2*gm*Rb) / (2*Rb)
 *
 * Typically 1-5 mA for SiGe HBT at 2 GHz.
 * Reference: GPS LNA design, Tsui "GPS Receivers", 2005.
 */
double compute_optimal_ic_for_min_noise(double vce, double freq_hz,
                                         const BJTModelParams *bjt) {
    (void)vce;
    double Vt = 0.026;
    double gm_target = 2.0 * M_PI * freq_hz * bjt->c_je;
    double ic_opt = gm_target * Vt;
    if (ic_opt < 1e-3) ic_opt = 1e-3;
    if (ic_opt > 0.1) ic_opt = 0.1;
    return ic_opt;
}

/* ============================================================================
 * L3: Additional BJT/FET device physics functions
 * ============================================================================ */

/**
 * @brief Compute Early voltage effect on output resistance
 *
 * L3: ro = VA / Ic (BJT output resistance from Early effect)
 * This finite output resistance limits voltage gain.
 */
double bjt_output_resistance(double va_early, double ic) {
    if (ic <= 0.0) return 1e12;
    return va_early / ic;
}

/**
 * @brief Compute intrinsic voltage gain of BJT
 *
 * L3: A_v0 = gm * ro = VA / Vt
 * For VA=75V, Vt=26mV: A_v0 ~ 2880 (69 dB)
 * This is the maximum achievable voltage gain from a single BJT stage.
 */
double bjt_intrinsic_gain(double va_early, double temperature) {
    double Vt = thermal_voltage(temperature);
    if (Vt <= 0.0) return 0.0;
    return va_early / Vt;
}

/**
 * @brief Compute the transconductance efficiency
 *
 * L2: gm/Id ratio measures how efficiently current is converted
 * to transconductance. For BJT: gm/Ic = 1/Vt ~ 38.5 S/A (constant).
 * For MOSFET in weak inversion: gm/Id ~ 1/(n*Vt) up to ~30 S/A.
 * For MOSFET in strong inversion: gm/Id = 2/(Vgs-Vth) (decreases).
 *
 * Higher gm/Id = more gain for given current = better for low power.
 */
double bjt_gm_over_id(double temperature) {
    double Vt = thermal_voltage(temperature);
    if (Vt <= 0.0) return 0.0;
    return 1.0 / Vt;
}

/**
 * @brief Compute MOSFET gm/Id ratio
 *
 * L3: In strong inversion: gm/Id = 2/(Vgs - Vth)
 * In weak inversion: gm/Id approaches BJT value.
 */
double mosfet_gm_over_id(const FETModelParams *fet, double vgs, double id) {
    if (id <= 0.0 && vgs > fet->vth) {
        return 2.0 / (vgs - fet->vth);
    }
    if (id > 0.0) {
        double gm = fet->kp * (fet->w_gate / fet->l_gate) * (vgs - fet->vth);
        return gm / id;
    }
    return 0.0;
}
