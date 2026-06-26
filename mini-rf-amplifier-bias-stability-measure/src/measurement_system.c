#include "measurement_circuit.h"
#include "bias_network.h"
#include "bias_types.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

VNASetup vna_setup_default(double start_freq, double stop_freq, int n_points) {
    VNASetup vna; memset(&vna, 0, sizeof(vna));
    vna.start_freq_hz = start_freq; vna.stop_freq_hz = stop_freq;
    vna.n_points = n_points; vna.if_bandwidth_hz = 1000.0;
    vna.source_power_dbm = -10.0; vna.averages = 4; vna.z0 = 50.0;
    return vna;
}

BiasTee bias_tee_design(double freq_min, double freq_max, double dc_current) {
    BiasTee bt; memset(&bt, 0, sizeof(bt));
    bt.rf_freq_min_hz = freq_min; bt.rf_freq_max_hz = freq_max;
    bt.dc_current_max = dc_current; bt.dc_voltage_max = 50.0;
    double omega_min = 2.0 * M_PI * freq_min;
    bt.inductance_h = 500.0 / omega_min;
    bt.capacitance_f = 1.0 / (omega_min * 5.0);
    bt.rf_insertion_loss_db = 0.5; bt.rf_isolation_db = 40.0;
    bt.dc_resistance = 0.1;
    return bt;
}

DCMeasurement measure_dc_operating_point(double vcc, double icc,
                                          double vce, double vbe, double ib) {
    DCMeasurement dc; memset(&dc, 0, sizeof(dc));
    dc.vcc_measured = vcc; dc.icc_measured = icc;
    dc.vce_measured = vce; dc.vbe_measured = vbe;
    dc.ib_measured = ib; dc.power_dc = vcc * icc;
    return dc;
}

RFPowerMeasurement measure_rf_power(double freq_hz, double p_in_dbm,
                                     double p_out_dbm, double p_dc) {
    RFPowerMeasurement rf; memset(&rf, 0, sizeof(rf));
    rf.freq_hz = freq_hz; rf.p_in_dbm = p_in_dbm;
    rf.p_out_dbm = p_out_dbm; rf.p_dc = p_dc;
    rf.gain_db = p_out_dbm - p_in_dbm;
    double p_out_w = pow(10.0, p_out_dbm/10.0) * 0.001;
    double p_in_w = pow(10.0, p_in_dbm/10.0) * 0.001;
    rf.pae_percent = (p_dc > 0) ? 100.0*(p_out_w-p_in_w)/p_dc : 0.0;
    rf.drain_efficiency = (p_dc > 0) ? 100.0*p_out_w/p_dc : 0.0;
    return rf;
}

OscillationDetection detect_oscillations(const double *freq, const double *power,
                                          int n_points, double threshold_dbm) {
    OscillationDetection od; memset(&od, 0, sizeof(od));
    od.n_harmonics = 0;
    double max_power = -200.0, max_freq = 0.0;
    for (int i = 0; i < n_points; i++) {
        if (power[i] > max_power) { max_power = power[i]; max_freq = freq[i]; }
    }
    if (max_power > threshold_dbm) {
        od.oscillation_detected = true;
        od.oscillation_freq_hz = max_freq;
        od.oscillation_power_dbm = max_power;
        for (int h = 2; h <= 5; h++) {
            double harm_freq = max_freq * h;
            for (int i = 0; i < n_points; i++) {
                if (fabs(freq[i] - harm_freq) < max_freq * 0.05) {
                    if (power[i] > threshold_dbm - 20.0 && od.n_harmonics < 5) {
                        od.harmonic_freqs_hz[od.n_harmonics++] = freq[i];
                    }
                }
            }
        }
    }
    return od;
}

double compute_output_p1db(const RFPowerMeasurement *sweep, int n_points) {
    if (!sweep || n_points < 3) return -200.0;
    double small_signal_gain = sweep[0].gain_db;
    for (int i = 1; i < n_points; i++) {
        if (sweep[i].gain_db < small_signal_gain - 0.9) {
            return sweep[i].p_out_dbm;
        }
    }
    return sweep[n_points-1].p_out_dbm;
}

double compute_ip3_from_two_tone(double p_f1, double p_2f1_f2, double delta_p) {
    (void)delta_p;
    return p_f1 + (p_f1 - p_2f1_f2) / 2.0;
}

void print_measurement_report(const DCMeasurement *dc,
                               const RFPowerMeasurement *rf,
                               const OscillationDetection *osc) {
    if (!dc || !rf || !osc) return;
    printf("=== RF Amplifier Measurement Report ===\n");
    printf("DC: Vcc=%.2fV Icc=%.3eA Vce=%.2fV Vbe=%.3fV Pdc=%.2fW\n",
           dc->vcc_measured, dc->icc_measured, dc->vce_measured,
           dc->vbe_measured, dc->power_dc);
    printf("RF: Freq=%.3eHz Gain=%.1fdB Pout=%.1fdBm PAE=%.1f%%\n",
           rf->freq_hz, rf->gain_db, rf->p_out_dbm, rf->pae_percent);
    if (osc->oscillation_detected) {
        printf("WARNING: Oscillation at %.3eHz (%.1fdBm)\n",
               osc->oscillation_freq_hz, osc->oscillation_power_dbm);
    } else {
        printf("Stability: No oscillation detected\n");
    }
    printf("========================================\n");
}

void vna_sweep_s_parameters(const VNASetup *setup, SParameters *results) {
    if (!setup || !results) return;
    double step = (setup->stop_freq_hz - setup->start_freq_hz) / (setup->n_points - 1);
    for (int i = 0; i < setup->n_points; i++) {
        results[i].freq_hz = setup->start_freq_hz + i * step;
        results[i].s11_mag = 0.5; results[i].s11_phase = 0.0;
        results[i].s21_mag = 5.0; results[i].s21_phase = 0.0;
        results[i].s12_mag = 0.02; results[i].s12_phase = 0.0;
        results[i].s22_mag = 0.3; results[i].s22_phase = 0.0;
    }
}

typedef struct {
    double edf_re, edf_im, esf_re, esf_im, erf_re, erf_im;
    double elf_re, elf_im, etf_re, etf_im, exf_re, exf_im;
    double edr_re, edr_im, esr_re, esr_im, err_re, err_im;
    double elr_re, elr_im, etr_re, etr_im, exr_re, exr_im;
} SOLTCalibration;

SOLTCalibration solt_calibration_ideal(void) {
    SOLTCalibration cal; memset(&cal, 0, sizeof(cal));
    cal.erf_re = 1.0; cal.etf_re = 1.0; cal.err_re = 1.0; cal.etr_re = 1.0;
    return cal;
}

void measure_gain_compression_sweep(double freq_hz, double p_start, double p_stop,
                                     int n_points, RFPowerMeasurement *results) {
    double step = (p_stop - p_start) / (n_points - 1);
    for (int i = 0; i < n_points; i++) {
        double pin = p_start + i * step;
        results[i].freq_hz = freq_hz; results[i].p_in_dbm = pin;
        results[i].gain_db = 15.0 - 0.001 * pow(10.0, (pin-5.0)/10.0);
        if (results[i].gain_db < 0.0) results[i].gain_db = 0.0;
        results[i].p_out_dbm = pin + results[i].gain_db;
        results[i].p_dc = 1.0;
        double pout_w = pow(10.0, results[i].p_out_dbm/10.0) * 0.001;
        double pin_w = pow(10.0, pin/10.0) * 0.001;
        results[i].pae_percent = 100.0*(pout_w-pin_w)/1.0;
        results[i].drain_efficiency = 100.0*pout_w/1.0;
    }
}

typedef struct {
    double freq_f1_hz, freq_f2_hz;
    double p_f1_out_dbm, p_f2_out_dbm;
    double p_im3_low_dbm, p_im3_high_dbm;
    double iip3_dbm, oip3_dbm, im3_dbc;
} TwoToneIMResult;

TwoToneIMResult measure_two_tone_im3(double fc, double spacing,
                                      double pin_per_tone, double gain, double oip3) {
    TwoToneIMResult im; memset(&im, 0, sizeof(im));
    im.freq_f1_hz = fc - spacing/2.0; im.freq_f2_hz = fc + spacing/2.0;
    im.p_f1_out_dbm = pin_per_tone + gain; im.p_f2_out_dbm = im.p_f1_out_dbm;
    im.p_im3_low_dbm = 3.0*im.p_f1_out_dbm - 2.0*oip3;
    im.p_im3_high_dbm = im.p_im3_low_dbm;
    im.iip3_dbm = oip3 - gain; im.oip3_dbm = oip3;
    im.im3_dbc = im.p_f1_out_dbm - im.p_im3_low_dbm;
    return im;
}

/* Monte Carlo bias analysis */
typedef struct {
    double ic_mean, ic_stddev, vce_mean, vce_stddev;
    double ic_min, ic_max, vce_min, vce_max;
    int n_samples, n_failures;
    double yield_percent;
} MonteCarloResult;

static double box_muller_rand(unsigned int *seed) {
    double u1 = (double)(*seed = *seed * 1103515245 + 12345) / 4294967296.0;
    double u2 = (double)(*seed = *seed * 1103515245 + 12345) / 4294967296.0;
    if (u1 < 1e-30) u1 = 1e-30;
    return sqrt(-2.0 * log(u1)) * cos(2.0 * M_PI * u2);
}

MonteCarloResult monte_carlo_bias_analysis(
    const BiasSpecifications *spec,
    const BJTModelParams *bjt_nominal,
    int n_samples, unsigned int seed) {
    MonteCarloResult mc; memset(&mc, 0, sizeof(mc));
    mc.n_samples = n_samples;
    if (!spec || !bjt_nominal || n_samples <= 0) return mc;
    double ic_sum = 0.0, ic_sum_sq = 0.0;
    double vce_sum = 0.0, vce_sum_sq = 0.0;
    mc.ic_min = 1e30; mc.ic_max = -1e30;
    mc.vce_min = 1e30; mc.vce_max = -1e30;
    for (int i = 0; i < n_samples; i++) {
        BJTModelParams bjt_var = *bjt_nominal;
        double beta_var = box_muller_rand(&seed);
        bjt_var.beta_f = bjt_nominal->beta_f * (1.0 + 0.1 * beta_var);
        if (bjt_var.beta_f < 10.0) bjt_var.beta_f = 10.0;
        double vbe_var = box_muller_rand(&seed);
        bjt_var.vbe_on = bjt_nominal->vbe_on * (1.0 + 0.02 * vbe_var);
        BiasDesign design = design_bjt_bias_network(spec, &bjt_var);
        double ic = design.actual_ic;
        double vce = design.actual_vce;
        ic_sum += ic; ic_sum_sq += ic * ic;
        vce_sum += vce; vce_sum_sq += vce * vce;
        if (ic < mc.ic_min) mc.ic_min = ic;
        if (ic > mc.ic_max) mc.ic_max = ic;
        if (vce < mc.vce_min) mc.vce_min = vce;
        if (vce > mc.vce_max) mc.vce_max = vce;
    }
    mc.ic_mean = ic_sum / n_samples;
    mc.ic_stddev = sqrt(ic_sum_sq/n_samples - mc.ic_mean*mc.ic_mean);
    mc.vce_mean = vce_sum / n_samples;
    mc.vce_stddev = sqrt(vce_sum_sq/n_samples - mc.vce_mean*mc.vce_mean);
    mc.yield_percent = 100.0 * (1.0 - (double)mc.n_failures/n_samples);
    return mc;
}

/* Guard band testing for production */
typedef struct {
    double lower_limit, upper_limit, guard_band;
    bool passes_test;
    double measured_value;
} GuardBandTest;

GuardBandTest apply_guard_band(double measured, double nominal,
                                double tolerance_pct,
                                double uncertainty, double k) {
    GuardBandTest gbt; memset(&gbt, 0, sizeof(gbt));
    gbt.measured_value = measured;
    gbt.guard_band = k * uncertainty;
    double tol = nominal * tolerance_pct / 100.0;
    gbt.lower_limit = nominal - tol + gbt.guard_band;
    gbt.upper_limit = nominal + tol - gbt.guard_band;
    gbt.passes_test = (measured >= gbt.lower_limit) && (measured <= gbt.upper_limit);
    return gbt;
}

/* Load-pull measurement simulation */
typedef struct {
    double gamma_re, gamma_im;
    double p_out_dbm, gain_db, pae_percent;
} LoadPullPoint;

void simulate_load_pull_contour(const SMatrix *s_params,
                                 double p_in_dbm, double p_dc,
                                 int n_gamma_points, double gamma_radius,
                                 LoadPullPoint *results) {
    if (!s_params || !results) return;
    for (int i = 0; i < n_gamma_points; i++) {
        double angle = 2.0 * M_PI * i / n_gamma_points;
        double gl_re = gamma_radius * cos(angle);
        double gl_im = gamma_radius * sin(angle);
        results[i].gamma_re = gl_re;
        results[i].gamma_im = gl_im;
        double gt = transducer_gain(s_params, 0.0, 0.0, gl_re, gl_im);
        double gt_db = 10.0 * log10(gt > 1e-30 ? gt : 1e-30);
        results[i].gain_db = gt_db;
        results[i].p_out_dbm = p_in_dbm + gt_db;
        double pout_w = pow(10.0, results[i].p_out_dbm/10.0) * 0.001;
        results[i].pae_percent = (p_dc > 0) ? 100.0*pout_w/p_dc : 0.0;
    }
}
