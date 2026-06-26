#include "bias_network.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>


BiasDesign design_bjt_bias_network(const BiasSpecifications *spec,
                                    const BJTModelParams *bjt) {
    BiasDesign design;
    memset(&design, 0, sizeof(design));
    if (!spec || !bjt) return design;
    BJTBiasNetwork *net = &design.network;
    net->topo = spec->topology;
    double Vcc = spec->vcc, Ic = spec->target_ic;
    double Vce = spec->target_vce, beta = spec->nominal_beta;
    double Vbe = spec->vbe_typical, Ib = Ic / beta, Ie = Ic + Ib;
    switch (spec->topology) {
        case BJT_BIAS_FIXED_BASE:
            net->rb = (Vcc - Vbe) / Ib; net->rc = (Vcc - Vce) / Ic; net->re = 0.0; break;
        case BJT_BIAS_COLLECTOR_FEEDBACK:
            net->rc = (Vcc - Vce) / (Ic + Ib); net->rb = (Vce - Vbe) / Ib; break;
        case BJT_BIAS_EMITTER_DEGENERATE: {
            double Ve = Vcc * 0.1; net->re = Ve / Ie;
            net->rb = (Vcc - Vbe - Ve) / Ib; net->rc = (Vcc - Vce - Ve) / Ic; break; }
        case BJT_BIAS_VOLTAGE_DIVIDER: {
            double Ve = Vcc * 0.1; net->re = Ve / Ie; double Vb = Vbe + Ve;
            net->r2 = Vb / (11.0 * Ib); net->r1 = (Vcc - Vb) / (10.0 * Ib);
            net->rc = (Vcc - Vce - Ve) / Ic; break; }
        default:
            net->rc = (Vcc - Vce) / Ic; net->re = 0.0; break;
    }
    design.actual_ic = Ic; design.actual_vce = Vce;
    design.power_consumption = Vcc * (Ic + Ib);
    design.achieved_bias.ic = Ic; design.achieved_bias.vce = Vce;
    design.achieved_bias.ib = Ib; design.achieved_bias.vbe = Vbe;
    design.achieved_bias.power_diss = Vce * Ic;
    design.achieved_bias.vcc = Vcc; design.achieved_bias.gm = Ic / 0.026;
    design.achieved_bias.r_pi = beta * 0.026 / Ic;
    design.achieved_bias.device = DEVICE_BJT_NPN;
    design.stability = compute_bias_stability(net, bjt, beta);
    return design;
}

BiasStability compute_bias_stability(const BJTBiasNetwork *net,
                                      const BJTModelParams *bjt,
                                      double nominal_beta) {
    BiasStability bs; memset(&bs, 0, sizeof(bs));
    if (!net || !bjt) return bs;
    double re = net->re, rb = net->rb, rc = net->rc, S = 0.0;
    switch (net->topo) {
        case BJT_BIAS_FIXED_BASE: S = 1.0 + rb/(re+1e-6); break;
        case BJT_BIAS_COLLECTOR_FEEDBACK:
            S = 1.0 + (rc+rb)/(re+rc/nominal_beta+1e-6); break;
        case BJT_BIAS_EMITTER_DEGENERATE: case BJT_BIAS_VOLTAGE_DIVIDER:
            S = 1.0/(1.0+re/(rb/nominal_beta+1e-6)); break;
        default: S = 5.0; break;
    }
    bs.S_beta = S; bs.S_vbe = -1.0/(bjt->vbe_on+re*bjt->beta_f/(rc+1e-6)+1e-6);
    bs.S_ico = S; bs.beta_sensitivity = S*100.0/nominal_beta;
    bs.is_beta_stable = (S < 0.1); return bs;
}


BiasingPoint analyze_bjt_bias_point(const BJTBiasNetwork *net,
                                     const BJTModelParams *bjt, double vcc) {
    BiasingPoint bp; memset(&bp, 0, sizeof(bp));
    if (!net || !bjt) return bp;
    bp.vcc = vcc; bp.device = DEVICE_BJT_NPN;
    double Vbe = bjt->vbe_on, Ib = 0.0, Ic = 0.0;
    switch (net->topo) {
        case BJT_BIAS_FIXED_BASE:
            Ib = (vcc - Vbe) / (net->rb + 1e-6);
            Ic = Ib * bjt->beta_f; bp.vce = vcc - Ic * net->rc; break;
        case BJT_BIAS_EMITTER_DEGENERATE:
            Ib = (vcc - Vbe) / (net->rb + (bjt->beta_f+1)*net->re + 1e-6);
            Ic = Ib * bjt->beta_f; bp.vce = vcc - Ic*(net->rc+net->re); break;
        case BJT_BIAS_VOLTAGE_DIVIDER: {
            double Vth = vcc * net->r2 / (net->r1 + net->r2);
            double Rth = (net->r1*net->r2) / (net->r1+net->r2);
            Ib = (Vth - Vbe) / (Rth + (bjt->beta_f+1)*net->re + 1e-6);
            Ic = Ib * bjt->beta_f;
            bp.vce = vcc - Ic*net->rc - (Ic+Ib)*net->re; break; }
        default:
            Ic = vcc/(net->rc+1000.0); bp.vce = vcc - Ic*net->rc; break;
    }
    if (Ic < 0.0) Ic = 0.0;
    if (bp.vce < 0.0) bp.vce = 0.0;
    bp.ic = Ic; bp.ib = Ib; bp.vbe = Vbe;
    bp.power_diss = bp.vce * Ic;
    bp.gm = Ic / 0.026; bp.r_pi = bjt->beta_f*0.026/(Ic+1e-12);
    return bp;
}

RFIsolation design_rf_isolation(double freq_hz, double z0_unused,
                                 double choke_z_target, double bypass_z_target) {
    RFIsolation iso; memset(&iso, 0, sizeof(iso));
    (void)z0_unused;
    iso.operating_freq_hz = freq_hz;
    double omega = 2.0 * M_PI * freq_hz;
    iso.rf_choke_impedance = choke_z_target;
    iso.bypass_impedance = bypass_z_target;
    iso.choke_inductance = choke_z_target / omega;
    iso.bypass_capacitance = 1.0 / (omega * bypass_z_target);
    iso.isolation_db = 20.0 * log10(choke_z_target / bypass_z_target);
    iso.choke_srf_hz = freq_hz * 3.0;
    iso.bypass_srf_hz = freq_hz * 5.0;
    return iso;
}

TemperatureCompensation design_temp_compensation(
    const BJTBiasNetwork *net, const BJTModelParams *bjt,
    double temp_min, double temp_max, double target_variation_pct) {
    (void)net; (void)bjt; (void)temp_min; (void)temp_max;
    TemperatureCompensation tc; memset(&tc, 0, sizeof(tc));
    tc.n_diodes = 1; tc.diode_forward_voltage = 0.7;
    tc.diode_tcvf = -2.0e-3;
    tc.compensation_accuracy = target_variation_pct * 0.5;
    tc.uses_diode_compensation = true;
    return tc;
}

bool validate_bias_network(const BJTBiasNetwork *net, const BiasingPoint *bp,
                            double vcc, double ic_tolerance) {
    if (!net || !bp) return false;
    double ic_expected = vcc / (net->rc + net->re + 100.0);
    return fabs(bp->ic - ic_expected) < ic_tolerance;
}

void bias_network_sweep_beta(const BJTBiasNetwork *net, const BJTModelParams *bjt,
                              double beta_min, double beta_max, int n_steps,
                              double *ic_values, double *vce_values) {
    if (!net || !bjt || !ic_values || !vce_values || n_steps <= 0) return;
    double step = (beta_max - beta_min) / (n_steps - 1);
    BJTModelParams bjt_var = *bjt;
    for (int i = 0; i < n_steps; i++) {
        bjt_var.beta_f = beta_min + i * step;
        BiasingPoint bp = analyze_bjt_bias_point(net, &bjt_var, 12.0);
        ic_values[i] = bp.ic; vce_values[i] = bp.vce;
    }
}

BJTModelParams bjt_model_update_for_temperature(const BJTModelParams *nominal,
                                                  double temperature,
                                                  const TemperatureCoefficients *tc) {
    BJTModelParams m = *nominal;
    if (!tc) return m;
    double dT = temperature - m.tnom_nominal;
    m.vbe_on += tc->tcvbe * dT;
    m.beta_f *= (1.0 + tc->tcbeta * dT);
    m.rb += tc->tc_rb * dT;
    m.is_saturation *= exp(dT * 0.0693);
    return m;
}

FETBiasNetwork design_fet_self_bias(const FETModelParams *fet,
                                     double vdd, double id_target) {
    (void)fet;
    FETBiasNetwork net; memset(&net, 0, sizeof(net));
    net.topo = FET_BIAS_SELF_BIAS;
    net.rs = 0.5 / id_target; net.rd = (vdd * 0.5) / id_target;
    return net;
}

FETBiasNetwork design_fet_gate_divider(const FETModelParams *fet,
                                        double vdd, double vgs_target,
                                        double id_target) {
    (void)fet;
    FETBiasNetwork net; memset(&net, 0, sizeof(net));
    net.topo = FET_BIAS_GATE_DIVIDER;
    double ratio = vgs_target / vdd;
    net.rg2 = 10000.0; net.rg1 = net.rg2 * (1.0 - ratio) / ratio;
    net.rd = (vdd * 0.5) / id_target; net.rs = 0.0;
    return net;
}

double compute_bias_input_impedance(double freq_hz,
                                     double choke_h, double bypass_f) {
    double omega = 2.0 * M_PI * freq_hz;
    double zl = omega * choke_h, zc = 1.0 / (omega * bypass_f);
    return (zl * zc) / fabs(zc - zl + 1e-30);
}

double compute_coupling_capacitor(double fc_hz, double rin) {
    if (fc_hz <= 0.0 || rin <= 0.0) return 1e-6;
    return 1.0 / (2.0 * M_PI * fc_hz * rin);
}

double compute_emitter_bypass_capacitor(double freq_hz, double re) {
    if (freq_hz <= 0.0 || re <= 0.0) return 1e-6;
    return 1.0 / (2.0 * M_PI * freq_hz * (re / 10.0));
}

double compute_input_impedance_ce(const BJTModelParams *bjt,
                                   double ic, double re, double freq_hz) {
    double gm = ic / 0.026;
    double r_pi = bjt->beta_f / gm;
    double z_low = r_pi + (bjt->beta_f + 1.0) * re;
    double xc = 1.0 / (2.0 * M_PI * freq_hz * bjt->c_je + 1e-30);
    return (z_low * xc) / sqrt(z_low*z_low + xc*xc);
}

double compute_miller_capacitance(double c_cb, double voltage_gain) {
    return c_cb * (1.0 + fabs(voltage_gain));
}

bool verify_resistor_values(const BJTBiasNetwork *net, double vcc) {
    if (!net) return false;
    if ((vcc*vcc)/(net->r1+1e-6) > 0.25) return false;
    if ((vcc*vcc)/(net->r2+1e-6) > 0.25) return false;
    if ((vcc*vcc)/(net->rc+1e-6) > 0.25) return false;
    return true;
}

double compute_collector_resistor(double vcc, double vce, double ic, double ve) {
    if (ic <= 0.0) return 1e6;
    return (vcc - vce - ve) / ic;
}

double compute_emitter_resistor(double ve, double ie) {
    if (ie <= 0.0) return 0.0;
    return ve / ie;
}

double nearest_e24_resistor(double r) {
    static const double e24[] = {
        1.0, 1.1, 1.2, 1.3, 1.5, 1.6, 1.8, 2.0, 2.2, 2.4,
        2.7, 3.0, 3.3, 3.6, 3.9, 4.3, 4.7, 5.1, 5.6, 6.2,
        6.8, 7.5, 8.2, 9.1
    };
    if (r <= 0.0) return 1.0;
    double decade = 1.0;
    while (r >= 10.0) { r /= 10.0; decade *= 10.0; }
    while (r < 1.0)  { r *= 10.0; decade /= 10.0; }
    double best = 1.0, best_diff = 1e30;
    for (int i = 0; i < 24; i++) {
        double d = fabs(r - e24[i]);
        if (d < best_diff) { best_diff = d; best = e24[i]; }
    }
    return best * decade;
}

double nearest_e12_capacitor(double c) {
    static const double e12[] = {
        1.0, 1.2, 1.5, 1.8, 2.2, 2.7, 3.3, 3.9, 4.7, 5.6, 6.8, 8.2
    };
    if (c <= 0.0) return 1e-12;
    double decade = 1.0;
    while (c >= 10.0) { c /= 10.0; decade *= 10.0; }
    while (c < 1.0)  { c *= 10.0; decade /= 10.0; }
    double best = 1.0, best_diff = 1e30;
    for (int i = 0; i < 12; i++) {
        double d = fabs(c - e12[i]);
        if (d < best_diff) { best_diff = d; best = e12[i]; }
    }
    return best * decade;
}

int design_ce_rf_amplifier_bias(double vcc, double ic_target,
                                 double vce_target, double freq_hz,
                                 const BJTModelParams *bjt,
                                 BJTBiasNetwork *net,
                                 BiasingPoint *bp,
                                 RFIsolation *iso) {
    if (!bjt || !net || !bp || !iso) return -1;
    double Ve = vcc * 0.1;
    double Ie = ic_target * (1.0 + 1.0 / bjt->beta_f);
    double re = Ve / Ie;
    double rc = (vcc - vce_target - Ve) / ic_target;
    double Vb = bjt->vbe_on + Ve;
    double Ib = ic_target / bjt->beta_f;
    double r2 = Vb / (10.0 * Ib);
    double r1 = (vcc - Vb) / (11.0 * Ib);
    memset(net, 0, sizeof(*net));
    net->topo = BJT_BIAS_VOLTAGE_DIVIDER;
    net->r1 = nearest_e24_resistor(r1);
    net->r2 = nearest_e24_resistor(r2);
    net->rc = nearest_e24_resistor(rc);
    net->re = nearest_e24_resistor(re);
    net->rb = 100.0;
    *iso = design_rf_isolation(freq_hz, 50.0, 500.0, 5.0);
    net->rf_choke = iso->choke_inductance;
    double fc = freq_hz / 100.0;
    net->cb = compute_coupling_capacitor(fc, 50.0);
    net->ce = compute_emitter_bypass_capacitor(freq_hz, re);
    net->cc = compute_coupling_capacitor(fc, 50.0);
    net->ci = compute_coupling_capacitor(fc, 50.0);
    *bp = analyze_bjt_bias_point(net, bjt, vcc);
    return 0;
}

double compute_base_resistor_for_target_ib(double vbb, double vbe, double ib) {
    if (ib <= 0.0) return 1e6;
    return (vbb - vbe) / ib;
}

double bias_divider_current_ratio(double r1, double r2, double ib) {
    double i_divider = (r1 + r2 > 0.0) ? 1.0 / (r1 + r2) : 0.0;
    return ib / (i_divider + 1e-12);
}
