/**
 * @file rf_amplifier_model.c
 * @brief Complete RF amplifier model implementation
 *
 * L7: Unified amplifier model combining bias, S-parameters,
 * thermal, noise, and linearity for system-level analysis.
 *
 * Applications: GPS receiver LNA, WiFi PA, satellite comms.
 */
#include "rf_amplifier_model.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

RFAmplifier rf_amplifier_init(void) {
    RFAmplifier amp;
    memset(&amp, 0, sizeof(amp));
    amp.z0 = 50.0;
    amp.operating_freq_hz = 1.0e9;
    amp.device_type = DEVICE_BJT_NPN;
    amp.amp_class = BIAS_CLASS_A;
    snprintf(amp.designator, sizeof(amp.designator), "AMP-001");
    return amp;
}

void rf_amplifier_set_bias(RFAmplifier *amp, const BiasingPoint *bp) {
    if (!amp || !bp) return;
    amp->bias = *bp;
    amp->thermal.power_diss = bp->power_diss;
    amp->thermal.tjunction = amp->thermal.tambient +
        bp->power_diss * amp->thermal.rth_ja;
}

void rf_amplifier_set_s_params(RFAmplifier *amp, const SMatrix *s, double freq) {
    if (!amp || !s) return;
    amp->s_params = *s;
    amp->operating_freq_hz = freq;
    amp->stability = compute_rollett_stability(s);
    double s21_mag = sqrt(s->s21_re*s->s21_re + s->s21_im*s->s21_im);
    amp->linearity.gain_db = 20.0 * log10(s21_mag);
}

void rf_amplifier_set_noise(RFAmplifier *amp, const NoiseParameters *np) {
    if (!amp || !np) return;
    amp->noise = *np;
    amp->linearity.nf_db = 10.0 * log10(np->f_min);
}

void rf_amplifier_set_thermal(RFAmplifier *amp, const ThermalModel *tm) {
    if (!amp || !tm) return;
    amp->thermal = *tm;
}

AmplifierState rf_amplifier_get_state(const RFAmplifier *amp) {
    AmplifierState state;
    memset(&state, 0, sizeof(state));
    if (!amp) return state;
    state.freq_hz = amp->operating_freq_hz;
    state.s11_re = amp->s_params.s11_re;
    state.s11_im = amp->s_params.s11_im;
    state.s12_re = amp->s_params.s12_re;
    state.s12_im = amp->s_params.s12_im;
    state.s21_re = amp->s_params.s21_re;
    state.s21_im = amp->s_params.s21_im;
    state.s22_re = amp->s_params.s22_re;
    state.s22_im = amp->s_params.s22_im;
    state.nf_db = amp->linearity.nf_db;
    state.gain_db = amp->linearity.gain_db;
    state.p1db_out = amp->linearity.p1db_out;
    state.oip3 = amp->linearity.oip3;
    state.vce = amp->bias.vce;
    state.ic = amp->bias.ic;
    state.power_diss = amp->bias.power_diss;
    state.tjunction = amp->thermal.tjunction;
    state.K_factor = amp->stability.K;
    state.mu_factor = 0.0;
    return state;
}

bool rf_amplifier_is_stable(const RFAmplifier *amp) {
    if (!amp) return false;
    return amp->stability.is_unconditionally_stable;
}

double rf_amplifier_pae(const RFAmplifier *amp, double p_in_dbm, double p_out_dbm) {
    if (!amp) return 0.0;
    double p_out_w = pow(10.0, p_out_dbm/10.0) * 0.001;
    double p_in_w = pow(10.0, p_in_dbm/10.0) * 0.001;
    return compute_pae_percent(p_out_w, p_in_w, amp->bias.power_diss);
}

void rf_amplifier_sweep_frequency(RFAmplifier *amp,
                                   const double *freqs,
                                   const SMatrix *s_at_freq,
                                   int n_freqs,
                                   AmplifierState *states) {
    if (!amp || !freqs || !s_at_freq || !states) return;
    for (int i = 0; i < n_freqs; i++) {
        RFAmplifier tmp = *amp;
        rf_amplifier_set_s_params(&tmp, &s_at_freq[i], freqs[i]);
        states[i] = rf_amplifier_get_state(&tmp);
    }
}

void rf_amplifier_export_touchstone(const RFAmplifier *amp,
                                     const char *filename) {
    if (!amp || !filename) return;
    FILE *f = fopen(filename, "w");
    if (!f) return;
    fprintf(f, "! Touchstone file - %s\n", amp->designator);
    fprintf(f, "# GHz S MA R 50\n");
    double freq_ghz = amp->operating_freq_hz / 1e9;
    fprintf(f, "%.6f %.6f %.3f %.6f %.3f %.6f %.3f %.6f %.3f\n",
            freq_ghz,
            amp->s_params.s11_mag, amp->s_params.s11_phase * 180.0 / M_PI,
            amp->s_params.s21_mag, amp->s_params.s21_phase * 180.0 / M_PI,
            amp->s_params.s12_mag, amp->s_params.s12_phase * 180.0 / M_PI,
            amp->s_params.s22_mag, amp->s_params.s22_phase * 180.0 / M_PI);
    fclose(f);
}

int rf_amplifier_compare(const RFAmplifier *a, const RFAmplifier *b) {
    if (!a || !b) return -1;
    double ga = a->linearity.gain_db;
    double gb = b->linearity.gain_db;
    if (ga > gb) return 1;
    if (ga < gb) return -1;
    return 0;
}
