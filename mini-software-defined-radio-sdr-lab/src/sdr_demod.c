/**
 * @file    sdr_demod.c
 * @brief   SDR Demodulators (L6: Canonical Problems)
 *
 * Implements AM, FM, PM demodulation; BPSK/QPSK Costas loops;
 * Gardner and Mueller-Muller timing recovery; AGC; IQ imbalance
 * correction; DC offset removal; FLL; and PLL loop filter.
 *
 * Reference:
 * - Proakis & Salehi "Digital Communications" (2008) Ch. 5-6
 * - Gardner, F.M. IEEE TCOM (1986) - Timing Error Detector
 * - Costas, J.P. Proc. IRE (1956) - Synchronous Communications
 * - Valkama et al., IEEE TSP (2001) - IQ Imbalance Compensation
 */
#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <math.h>
#include "sdr_demod.h"

/*============================================================================
 * L6: AM Envelope Detection
 *
 * envelope = |I + jQ| = sqrt(I^2 + Q^2)
 *
 * For real-only input, this is equivalent to absolute value + LPF.
 * The analytic signal approach gives better results.
 *============================================================================*/
double am_envelope_detect(iq_sample_t s) {
    return sqrt(s.i * s.i + s.q * s.q);
}

/*============================================================================
 * L6: AM Coherent Demodulator
 *
 * Uses a digital PLL to track the carrier, then multiplies the
 * input by the recovered carrier and low-pass filters.
 *============================================================================*/
void am_coherent_init(am_demod_t *demod, double carrier_freq, double fs,
                      double lp_alpha) {
    if (!demod) return;
    memset(demod, 0, sizeof(*demod));
    demod->carrier_freq = carrier_freq;
    demod->sample_rate = fs;
    demod->lp_alpha = lp_alpha;
    demod->pll_freq = carrier_freq;
}

double am_coherent_demod(am_demod_t *demod, double input) {
    if (!demod) return 0.0;
    /* NCO for carrier recovery */
    demod->pll_phase += 2.0 * M_PI * demod->pll_freq / demod->sample_rate;
    if (demod->pll_phase > M_PI) demod->pll_phase -= 2.0 * M_PI;

    double lo = cos(demod->pll_phase);
    double mixed = input * lo;

    /* Simple PLL: track zero crossings for frequency correction */
    demod->last_output = demod->lp_alpha * mixed +
                         (1.0 - demod->lp_alpha) * demod->last_output;
    return demod->last_output;
}

/*============================================================================
 * L6: FM Demodulation via Arctan Discriminator
 *
 * Instantaneous frequency = (fs / (2*pi)) * phase_difference
 *
 * Uses: f_inst[n] = (fs/2*pi) * atan2( cross, dot )
 *   where cross = I[n-1]*Q[n] - Q[n-1]*I[n]
 *         dot   = I[n-1]*I[n] + Q[n-1]*Q[n]
 *
 * This is the exact arctan discriminator, robust for all deviation levels.
 * Reference: Tretter, S. "FM Demodulation Using Digital Techniques" (2001)
 *============================================================================*/
void fm_demod_init(fm_demod_t *demod, double fs, double max_dev) {
    if (!demod) return;
    memset(demod, 0, sizeof(*demod));
    demod->sample_rate = fs;
    demod->deviation_gain = max_dev;
    demod->lp_alpha = 0.95;
}

double fm_demodulate(fm_demod_t *demod, iq_sample_t s) {
    if (!demod) return 0.0;
    /* Cross and dot products */
    double cross = demod->prev_sample.i * s.q - demod->prev_sample.q * s.i;
    double dot   = demod->prev_sample.i * s.i + demod->prev_sample.q * s.q;
    demod->prev_sample = s;

    /* Phase difference = atan2(cross, dot) */
    double dphase = atan2(cross, dot);

    /* Instantaneous frequency */
    double freq = dphase * demod->sample_rate / (2.0 * M_PI);

    /* Low-pass filter the output */
    demod->last_output = demod->lp_alpha * freq +
                         (1.0 - demod->lp_alpha) * demod->last_output;
    return demod->last_output;
}

/*============================================================================
 * L6: FM Demodulation ? Approximate (No Arctan)
 *
 * Uses the differential approximation:
 *   f_inst ~ (I*dQ - Q*dI) / (I^2 + Q^2)
 *
 * Faster than arctan method but less accurate at large deviations.
 *============================================================================*/
double fm_demodulate_approx(fm_demod_t *demod, iq_sample_t s) {
    if (!demod) return 0.0;
    double di = s.i - demod->prev_sample.i;
    double dq = s.q - demod->prev_sample.q;
    demod->prev_sample = s;

    double mag_sq = s.i * s.i + s.q * s.q;
    if (mag_sq < 1e-15) return demod->last_output;

    double freq = (s.i * dq - s.q * di) / mag_sq * demod->sample_rate / (2.0 * M_PI);
    demod->last_output = demod->lp_alpha * freq +
                         (1.0 - demod->lp_alpha) * demod->last_output;
    return demod->last_output;
}

/*============================================================================
 * L6: PM Demodulation
 *
 * Phase = atan2(Q, I). Direct phase extraction from IQ sample.
 *============================================================================*/
double pm_demodulate(iq_sample_t s) {
    return atan2(s.q, s.i);
}

/*============================================================================
 * L6: Differential PM Demodulation
 *
 * DPSK-style demod: phase difference between consecutive symbols.
 *============================================================================*/
double pm_demodulate_diff(iq_sample_t curr, iq_sample_t prev) {
    iq_sample_t prod;
    prod.i = curr.i * prev.i + curr.q * prev.q;
    prod.q = curr.q * prev.i - curr.i * prev.q;
    return atan2(prod.q, prod.i);
}

/*============================================================================
 * L6: BPSK Costas Loop
 *
 * The Costas loop recovers the suppressed carrier in BPSK signals.
 * Error signal: e = I * Q = d^2 * sin(2*delta_phi) ~ 2*d^2 * delta_phi
 *
 * Loop dynamics: 2nd-order PI filter controls NCO frequency and phase.
 * Lock range depends on loop bandwidth; typically BLT ? 1/100 of symbol rate.
 *
 * Reference: Costas, J.P. "Synchronous Communications" Proc. IRE (1956)
 *            Proakis & Salehi (2008) Section 6.3
 *============================================================================*/
void costas_bpsk_init(costas_bpsk_t *c, double fs, double loop_bw) {
    if (!c) return;
    memset(c, 0, sizeof(*c));
    c->sample_rate = fs;
    c->loop_bw = loop_bw;
    /* 2nd-order PI loop filter gains (critically damped, damping=0.707) */
    double theta = loop_bw / fs;
    c->damping = 0.707;
    double den = 1.0 + 2.0 * c->damping * theta + theta * theta;
    c->alpha = (4.0 * c->damping * theta) / den;
    c->beta = (4.0 * theta * theta) / den;
}

iq_sample_t costas_bpsk_update(costas_bpsk_t *c, iq_sample_t input,
                               double *demod_output) {
    iq_sample_t rot;
    if (!c) { iq_sample_t z = {0,0}; return z; }

    /* Rotate input by current NCO phase (derotate) */
    double cos_p = cos(c->nco_phase);
    double sin_p = sin(c->nco_phase);
    rot.i = input.i * cos_p + input.q * sin_p;
    rot.q = input.q * cos_p - input.i * sin_p;

    /* Phase error: I * Q (BPSK discriminator) */
    double error = rot.i * rot.q;

    /* Loop filter */
    c->integrator += c->beta * error;
    double correction = c->alpha * error + c->integrator;

    /* Update NCO frequency and phase */
    c->nco_freq += correction;
    c->nco_phase += 2.0 * M_PI * c->nco_freq / c->sample_rate;
    if (c->nco_phase > M_PI) c->nco_phase -= 2.0 * M_PI;
    if (c->nco_phase < -M_PI) c->nco_phase += 2.0 * M_PI;

    c->last_error = error;
    if (demod_output) *demod_output = rot.i;
    return rot;
}

/*============================================================================
 * L6: QPSK Costas Loop
 *
 * Generalized Costas loop for QPSK constellation.
 * Error signal: e = sign(I)*Q - sign(Q)*I
 *
 * This removes the 4-fold phase ambiguity of QPSK, allowing
 * the loop to lock at 0, 90, 180, or 270 degrees.
 *============================================================================*/
void costas_qpsk_init(costas_qpsk_t *c, double fs, double loop_bw) {
    if (!c) return;
    memset(c, 0, sizeof(*c));
    c->sample_rate = fs;
    c->loop_bw = loop_bw;
    double theta = loop_bw / fs;
    c->damping = 0.707;
    double den = 1.0 + 2.0 * c->damping * theta + theta * theta;
    c->alpha = (4.0 * c->damping * theta) / den;
    c->beta = (4.0 * theta * theta) / den;
}

iq_sample_t costas_qpsk_update(costas_qpsk_t *c, iq_sample_t input,
                               double *di, double *dq) {
    iq_sample_t rot;
    if (!c) { iq_sample_t z = {0,0}; return z; }

    double cos_p = cos(c->nco_phase);
    double sin_p = sin(c->nco_phase);
    rot.i = input.i * cos_p + input.q * sin_p;
    rot.q = input.q * cos_p - input.i * sin_p;

    /* QPSK error: sign(I)*Q - sign(Q)*I */
    double sign_i = (rot.i >= 0) ? 1.0 : -1.0;
    double sign_q = (rot.q >= 0) ? 1.0 : -1.0;
    double error = sign_i * rot.q - sign_q * rot.i;

    c->integrator += c->beta * error;
    double correction = c->alpha * error + c->integrator;
    c->nco_freq += correction;
    c->nco_phase += 2.0 * M_PI * c->nco_freq / c->sample_rate;
    if (c->nco_phase > M_PI) c->nco_phase -= 2.0 * M_PI;
    if (c->nco_phase < -M_PI) c->nco_phase += 2.0 * M_PI;

    if (di) *di = rot.i;
    if (dq) *dq = rot.q;
    return rot;
}

/*============================================================================
 * L6: Gardner Timing Error Detector
 *
 * Requires 2 samples per symbol. Error computed at strobe:
 *   e[n] = Re{ (x[n] - x[n-2]) * conj(x[n-1]) }
 *
 * This is a non-data-aided (NDA) timing error detector that works
 * for BPSK and QPSK without carrier phase knowledge.
 *
 * Reference: Gardner, F.M. "A BPSK/QPSK Timing-Error Detector"
 *            IEEE Trans. Communications (1986)
 *============================================================================*/
void gardner_ted_init(gardner_ted_t *g, double fs, double symbol_rate) {
    if (!g) return;
    memset(g, 0, sizeof(*g));
    g->sample_rate = fs;
    g->samples_per_symbol = (int)(fs / symbol_rate + 0.5);
    g->timing_period = fs / symbol_rate;
    g->timing_phase = 0.0;
    g->loop_bw = symbol_rate * 0.01;
    double theta = g->loop_bw / fs;
    g->alpha = 0.5 * theta;
    g->beta = 0.1 * theta * theta;
}

int gardner_ted_update(gardner_ted_t *g, iq_sample_t input,
                       iq_sample_t *symbol_out) {
    if (!g) return 0;
    g->symbol_counter++;

    /* Gardner error: interpolate to get mid-sample, then compute error */
    if (g->symbol_counter >= 2 * g->samples_per_symbol) {
        /* Strobed output at symbol timing */
        iq_sample_t mid = g->prev_mid_sample;
        iq_sample_t prev = g->prev_symbol;

        /* Gardner TED error for this symbol */
        double error = (input.i - prev.i) * mid.i +
                       (input.q - prev.q) * mid.q;

        /* Loop filter */
        g->integrator += g->beta * error;
        g->timing_phase += g->alpha * error + g->integrator;

        g->prev_symbol = input;
        g->symbol_counter = 0;

        if (symbol_out) *symbol_out = input;
        return 1;
    }

    g->prev_mid_sample = input;
    return 0;
}

/*============================================================================
 * L6: Mueller-Muller Timing Error Detector
 *
 * Uses one sample per symbol (no oversampling required).
 * Error: e[n] = x[n] * d_hat[n-1] - x[n-1] * d_hat[n]
 * where d_hat is the symbol decision.
 *
 * Reference: Mueller & Muller, IEEE Trans. COM (1976)
 *============================================================================*/
void mm_ted_init(mm_ted_t *m, double symbol_rate, double fs, double loop_bw) {
    if (!m) return;
    memset(m, 0, sizeof(*m));
    m->samples_per_symbol = (int)(fs / symbol_rate);
    m->timing_period = fs / symbol_rate;
    double theta = loop_bw / fs;
    m->alpha = 0.5 * theta;
    m->beta = 0.05 * theta * theta;
}

int mm_ted_update(mm_ted_t *m, iq_sample_t input, iq_sample_t *sym_out,
                  int *decision) {
    if (!m) return 0;

    /* Make current decision */
    int d_curr = (input.i >= 0) ? 1 : -1;

    /* Error: x[n]*d_hat[n-1] - x[n-1]*d_hat[n] */
    double error = input.i * (m->prev_sample.i >= 0 ? 1.0 : -1.0) -
                   m->prev_sample.i * d_curr;

    m->integrator += m->beta * error;
    m->timing_phase += m->alpha * error + m->integrator;

    m->prev_sample = input;

    if (sym_out) *sym_out = input;
    if (decision) *decision = d_curr;
    return 1;
}

/*============================================================================
 * L5: AGC - Automatic Gain Control
 *
 * Feedforward AGC: estimates power over a block, adjusts gain.
 * Feedback AGC: continuously updates gain to track target level.
 *
 * gain[n+1] = gain[n] + mu * (target^2 - |x[n]|^2)
 *
 * Reference: Proakis & Salehi (2008) Section 6.2
 *============================================================================*/
void agc_init(agc_state_t *agc, double target_level, double alpha,
              double max_gain_db, double min_gain_db) {
    if (!agc) return;
    memset(agc, 0, sizeof(*agc));
    agc->target_level = target_level;
    agc->alpha = alpha;
    agc->gain = 1.0;
    agc->max_gain = pow(10.0, max_gain_db / 20.0);
    agc->min_gain = pow(10.0, min_gain_db / 20.0);
    agc->attack_rate = 0.1;
    agc->decay_rate = 0.001;
}

iq_sample_t agc_process(agc_state_t *agc, iq_sample_t input) {
    if (!agc) return input;

    /* Estimate power */
    double power = input.i * input.i + input.q * input.q;
    agc->power_est = agc->alpha * power + (1.0 - agc->alpha) * agc->power_est;

    /* Error relative to target */
    double target_power = agc->target_level * agc->target_level;
    double error = target_power - agc->power_est;

    /* Attack/decay: faster attack, slower decay */
    double mu = (power > agc->power_est) ? agc->attack_rate : agc->decay_rate;
    agc->gain += mu * error;

    /* Clamp gain */
    if (agc->gain > agc->max_gain) agc->gain = agc->max_gain;
    if (agc->gain < agc->min_gain) agc->gain = agc->min_gain;

    iq_sample_t out;
    out.i = input.i * agc->gain;
    out.q = input.q * agc->gain;
    return out;
}

/*============================================================================
 * L5: IQ Imbalance Estimation (Gram-Schmidt)
 *
 * Estimates gain and phase imbalance from IQ samples.
 * Corrected Q = gain_corr * (Q - phase_corr * I)
 *
 * Reference: Valkama et al., IEEE TSP (2001)
 *============================================================================*/
void iq_imbalance_estimate(const iq_sample_t *samples, size_t n,
                           iq_correction_t *corr) {
    if (!samples || !corr || n < 2) return;
    double sum_ii = 0.0, sum_qq = 0.0, sum_iq = 0.0;
    for (size_t k = 0; k < n; k++) {
        sum_ii += samples[k].i * samples[k].i;
        sum_qq += samples[k].q * samples[k].q;
        sum_iq += samples[k].i * samples[k].q;
    }
    if (sum_ii < 1e-15) return;
    corr->gain_corr = sqrt(sum_ii / sum_qq);
    corr->phase_corr = sum_iq / sum_ii;
    corr->estimated = 1;
}

void iq_imbalance_apply(const iq_sample_t *in, iq_sample_t *out, size_t n,
                        const iq_correction_t *corr) {
    if (!in || !out || !corr || !corr->estimated) {
        if (out && in) memcpy(out, in, n * sizeof(iq_sample_t));
        return;
    }
    for (size_t k = 0; k < n; k++) {
        out[k].i = in[k].i;
        out[k].q = corr->gain_corr * (in[k].q - corr->phase_corr * in[k].i);
    }
}

/*============================================================================
 * L5: DC Offset Removal
 *
 * Exponential moving average estimator for DC offset.
 * y[n] = x[n] - dc_est[n]
 * dc_est[n+1] = alpha * x[n] + (1-alpha) * dc_est[n]
 *============================================================================*/
void dc_block_init(dc_block_t *dc, double alpha) {
    if (!dc) return;
    memset(dc, 0, sizeof(*dc));
    dc->alpha = alpha;
}

iq_sample_t dc_block_process(dc_block_t *dc, iq_sample_t s) {
    if (!dc) return s;
    dc->dc_i = dc->alpha * s.i + (1.0 - dc->alpha) * dc->dc_i;
    dc->dc_q = dc->alpha * s.q + (1.0 - dc->alpha) * dc->dc_q;
    iq_sample_t out;
    out.i = s.i - dc->dc_i;
    out.q = s.q - dc->dc_q;
    return out;
}

/*============================================================================
 * L5: FLL ? Frequency-Locked Loop
 *
 * Cross-product discriminator:
 *   error = I[n-1]*Q[n] - Q[n-1]*I[n] = |A|^2 * sin(delta_phase)
 *
 * For small angle errors, sin(d_phi) ~ d_phi.
 * The FLL tracks frequency offsets (Doppler, LO drift).
 *============================================================================*/
void fll_init(fll_state_t *f, double fs, double loop_bw) {
    if (!f) return;
    memset(f, 0, sizeof(*f));
    f->sample_rate = fs;
    double theta = loop_bw / fs;
    f->alpha = 0.7 * theta;
    f->beta = 0.3 * theta * theta;
}

double fll_update(fll_state_t *f, iq_sample_t s) {
    if (!f) return 0.0;
    double cross = f->prev_sample.i * s.q - f->prev_sample.q * s.i;
    f->prev_sample = s;
    f->integrator += f->beta * cross;
    f->freq_est += f->alpha * cross + f->integrator;
    return f->freq_est;
}

/*============================================================================
 * L6: Symbol Decision / Slicer
 *============================================================================*/
int bpsk_decide(double i_value) {
    return (i_value >= 0.0) ? 1 : -1;
}

void qpsk_decide(double i_value, double q_value, int *bit_i, int *bit_q) {
    if (bit_i) *bit_i = (i_value >= 0.0) ? 1 : 0;
    if (bit_q) *bit_q = (q_value >= 0.0) ? 1 : 0;
}

/*============================================================================
 * L2: Error Vector Magnitude (EVM)
 *
 * EVM_rms = sqrt( avg(|rx - ideal|^2) / avg(|ideal|^2) )
 *
 * EVM measures modulation quality. Typical requirements:
 *   QPSK: < 17.5% (3GPP)
 *   64QAM: < 8%
 *   256QAM: < 3.5%
 *============================================================================*/
double compute_evm(const iq_sample_t *received, const iq_sample_t *ideal,
                   size_t n) {
    if (!received || !ideal || n == 0) return 0.0;
    double err_sum = 0.0, ideal_sum = 0.0;
    for (size_t k = 0; k < n; k++) {
        double di = received[k].i - ideal[k].i;
        double dq = received[k].q - ideal[k].q;
        err_sum += di * di + dq * dq;
        ideal_sum += ideal[k].i * ideal[k].i + ideal[k].q * ideal[k].q;
    }
    if (ideal_sum < 1e-15) return 0.0;
    return sqrt(err_sum / ideal_sum);
}

/*============================================================================
 * L5: PLL Loop Filter (Universal 2nd-Order PI)
 *
 * Transfer function: F(z) = alpha + beta/(1 - z^{-1})
 * Continuous-time equivalent: F(s) = Kp + Ki/s
 *
 * Used by all carrier and timing recovery loops.
 *============================================================================*/
void pll_loop_init(pll_loop_filter_t *p, double fs, double loop_bw,
                   double damping) {
    if (!p) return;
    memset(p, 0, sizeof(*p));
    p->sample_rate = fs;
    p->loop_bw = loop_bw;
    p->damping = damping;
    double theta = loop_bw / fs;
    double den = 1.0 + 2.0 * damping * theta + theta * theta;
    p->alpha = (4.0 * damping * theta) / den;
    p->beta = (4.0 * theta * theta) / den;
}

double pll_loop_update(pll_loop_filter_t *p, double error) {
    if (!p) return 0.0;
    p->integrator += p->beta * error;
    return p->alpha * error + p->integrator;
}

/*============================================================================
 * L6: Squaring Loop for BPSK Carrier Recovery
 *
 * Squares the BPSK input to remove modulation:
 *   (d * cos(wt))^2 = d^2 * cos^2(wt) = d^2 * (1 + cos(2wt))/2
 *
 * Then a PLL locks to 2*wt, and frequency divide-by-2 recovers carrier.
 *
 * Alternative to Costas loop; simpler but noisier (squaring loss).
 * Reference: Proakis & Salehi (2008) Section 6.3.2
 *============================================================================*/
void squaring_loop_init(squaring_loop_t *s, double fs, double loop_bw) {
    if (!s) return;
    memset(s, 0, sizeof(*s));
    s->sample_rate = fs;
    pll_loop_init(&s->pll, fs, loop_bw * 2.0, 0.707);
}

iq_sample_t squaring_loop_update(squaring_loop_t *s, iq_sample_t input,
                                 double *demod_output) {
    iq_sample_t out = { 0.0, 0.0 };
    if (!s) return out;

    /* Square the input to remove BPSK modulation */
    iq_sample_t squared = iq_mul(input, input);

    /* Phase-lock to 2x carrier frequency */
    double error = squared.i * squared.q;
    double corr = pll_loop_update(&s->pll, error);
    s->nco_phase += 2.0 * M_PI * (s->pll.loop_bw + corr) / s->sample_rate;
    if (s->nco_phase > M_PI) s->nco_phase -= 2.0 * M_PI;

    /* Frequency divide-by-2 to get carrier */
    double carrier_phase = s->nco_phase / 2.0;
    double cos_c = cos(carrier_phase);
    double sin_c = sin(carrier_phase);

    out.i = input.i * cos_c + input.q * sin_c;
    out.q = input.q * cos_c - input.i * sin_c;
    if (demod_output) *demod_output = out.i;
    return out;
}
