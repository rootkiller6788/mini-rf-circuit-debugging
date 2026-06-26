/**
 * @file    sdr_filter.c
 * @brief   SDR Digital Filter Implementations (L3-L5)
 *
 * FIR filter design by window method, CIC (Hogenauer) decimation,
 * half-band filter, polyphase decomposition, rational resampling,
 * Kaiser window with Bessel I0, and RRC pulse shaping.
 *
 * Reference:
 * - Oppenheim & Schafer "Discrete-Time Signal Processing" (2010) Ch.7,10
 * - Hogenauer, E. IEEE Trans. ASSP (1981) - CIC Filter
 * - Kaiser & Schafer IEEE ASSP (1980) - Kaiser Window
 * - Crochiere & Rabiner "Multirate DSP" (1983)
 */
#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <math.h>
#include "sdr_filter.h"

/*============================================================================
 * L3: Window Function Computation
 *
 * Generates window coefficients for FIR filter design.
 * Supported types: rectangular, Hann, Hamming, Blackman, Kaiser.
 *
 * Hann:   w[n] = 0.5*(1 - cos(2*pi*n/(N-1)))
 * Hamming: w[n] = 0.54 - 0.46*cos(2*pi*n/(N-1))
 * Blackman: w[n] = 0.42 - 0.5*cos(2*pi*n/(N-1)) + 0.08*cos(4*pi*n/(N-1))
 *
 * Reference: Harris, F.J. "On the Use of Windows for Harmonic Analysis"
 *            Proc. IEEE (1978)
 *============================================================================*/
void compute_window(double *w, int n, window_type_t type, double beta) {
    if (!w || n <= 0) return;
    switch (type) {
        case WINDOW_RECTANGULAR:
            for (int i = 0; i < n; i++) w[i] = 1.0;
            break;
        case WINDOW_HANN:
            for (int i = 0; i < n; i++)
                w[i] = 0.5 * (1.0 - cos(2.0 * M_PI * i / (n - 1)));
            break;
        case WINDOW_HAMMING:
            for (int i = 0; i < n; i++)
                w[i] = 0.54 - 0.46 * cos(2.0 * M_PI * i / (n - 1));
            break;
        case WINDOW_BLACKMAN:
            for (int i = 0; i < n; i++)
                w[i] = 0.42 - 0.5 * cos(2.0 * M_PI * i / (n - 1))
                       + 0.08 * cos(4.0 * M_PI * i / (n - 1));
            break;
        case WINDOW_KAISER: {
            double denom = bessel_i0(beta);
            for (int i = 0; i < n; i++) {
                double x = 2.0 * i / (n - 1) - 1.0;
                w[i] = bessel_i0(beta * sqrt(1.0 - x * x)) / denom;
            }
            break;
        }
        default:
            for (int i = 0; i < n; i++) w[i] = 1.0;
    }
}

/*============================================================================
 * L3: Modified Bessel Function I0(x)
 *
 * I0(x) = sum_{k=0}^{inf} (x^2/4)^k / (k!)^2
 *
 * Used by the Kaiser window to provide a near-optimal tradeoff between
 * main-lobe width and side-lobe level.
 *
 * Series converges rapidly for typical x values (beta <= 10).
 * Complexity: O(1) with 25-term series (accuracy ~ 1e-15)
 *============================================================================*/
double bessel_i0(double x) {
    double sum = 1.0;
    double term = 1.0;
    double x2 = x * x / 4.0;
    for (int k = 1; k <= 25; k++) {
        term *= x2 / (k * k);
        sum += term;
        if (term < 1e-15 * sum) break;
    }
    return sum;
}

/*============================================================================
 * L3: Kaiser Beta Parameter from Attenuation
 *
 * Empirical formula (Kaiser & Schafer 1980):
 *   If A <= 21 dB:     beta = 0
 *   If 21 < A <= 50:   beta = 0.5842*(A-21)^0.4 + 0.07886*(A-21)
 *   If A > 50:         beta = 0.1102*(A-8.7)
 *
 * where A = -20*log10(delta) is the stopband attenuation in dB.
 *============================================================================*/
double kaiser_beta_for_attenuation(double stopband_atten_db) {
    double A = stopband_atten_db;
    if (A <= 21.0) return 0.0;
    if (A <= 50.0)
        return 0.5842 * pow(A - 21.0, 0.4) + 0.07886 * (A - 21.0);
    return 0.1102 * (A - 8.7);
}

/*============================================================================
 * L5: Low-Pass FIR Filter Design (Window Method)
 *
 *   h[n] = h_ideal[n] * w[n]
 *   h_ideal[n] = 2*fc * sinc(2*fc*(n - (N-1)/2))
 *   where sinc(x) = sin(pi*x) / (pi*x)
 *
 * The window limits the impulse response to N taps and reduces
 * Gibbs phenomenon (ringing at cutoff).
 *
 * Normalized cutoff fc is relative to fs/2: fc = f_cutoff / (fs/2)
 * Complexity: O(N)
 *============================================================================*/
fir_filter_t fir_design_lpf(double cutoff, int num_taps, window_type_t window,
                            double beta) {
    fir_filter_t f;
    memset(&f, 0, sizeof(f));
    if (num_taps < 1 || cutoff <= 0.0 || cutoff >= 1.0) return f;

    f.num_taps = num_taps;
    f.taps = (double *)calloc(num_taps, sizeof(double));
    f.delay_line = (double *)calloc(num_taps, sizeof(double));
    if (!f.taps || !f.delay_line) { fir_free(&f); return f; }

    double *win = (double *)malloc(num_taps * sizeof(double));
    compute_window(win, num_taps, window, beta);

    double center = (num_taps - 1) / 2.0;
    for (int n = 0; n < num_taps; n++) {
        double x = n - center;
        if (fabs(x) < 1e-12)
            f.taps[n] = 2.0 * cutoff;
        else
            f.taps[n] = sin(2.0 * M_PI * cutoff * x) / (M_PI * x);
        f.taps[n] *= win[n];
    }
    free(win);
    f.head = 0;
    return f;
}

/*============================================================================
 * L5: Band-Pass FIR Filter Design
 *
 * h_bp[n] = 2*f_high*sinc(2*f_high*x) - 2*f_low*sinc(2*f_low*x)
 *
 * Where x = n - (N-1)/2. The BPF is the difference of two LPFs.
 *============================================================================*/
fir_filter_t fir_design_bpf(double low, double high, int num_taps,
                            window_type_t window, double beta) {
    fir_filter_t f;
    memset(&f, 0, sizeof(f));
    if (num_taps < 1) return f;
    f.num_taps = num_taps;
    f.taps = (double *)calloc(num_taps, sizeof(double));
    f.delay_line = (double *)calloc(num_taps, sizeof(double));
    if (!f.taps || !f.delay_line) { fir_free(&f); return f; }

    double *win = (double *)malloc(num_taps * sizeof(double));
    compute_window(win, num_taps, window, beta);

    double center = (num_taps - 1) / 2.0;
    for (int n = 0; n < num_taps; n++) {
        double x = n - center;
        if (fabs(x) < 1e-12)
            f.taps[n] = 2.0 * (high - low);
        else
            f.taps[n] = (sin(2.0 * M_PI * high * x) - sin(2.0 * M_PI * low * x)) / (M_PI * x);
        f.taps[n] *= win[n];
    }
    free(win);
    f.head = 0;
    return f;
}

/*============================================================================
 * L5: High-Pass FIR Filter Design
 *
 * h_hp[n] = delta[n] - h_lp[n]
 * where delta[n] is the Kronecker delta at n = center.
 *============================================================================*/
fir_filter_t fir_design_hpf(double cutoff, int num_taps, window_type_t window,
                            double beta) {
    fir_filter_t f = fir_design_lpf(cutoff, num_taps, window, beta);
    if (f.taps) {
        int center = num_taps / 2;
        f.taps[center] = 1.0 - f.taps[center];
        for (int n = 0; n < num_taps; n++) {
            if (n != center) f.taps[n] = -f.taps[n];
        }
    }
    return f;
}

/*============================================================================
 * L5: Band-Stop FIR Filter Design
 *
 * h_bs[n] = delta[n] - h_bp[n]
 *============================================================================*/
fir_filter_t fir_design_bsf(double low, double high, int num_taps,
                            window_type_t window, double beta) {
    fir_filter_t f = fir_design_bpf(low, high, num_taps, window, beta);
    if (f.taps) {
        int center = num_taps / 2;
        f.taps[center] = 1.0 - f.taps[center];
        for (int n = 0; n < num_taps; n++) {
            if (n != center) f.taps[n] = -f.taps[n];
        }
    }
    return f;
}

/*============================================================================
 * L5: FIR Filter Application
 *
 * Direct-form convolution with circular delay line:
 *   y[n] = sum_{k=0}^{N-1} h[k] * x[n-k]
 *
 * Complexity: O(N) per sample
 *============================================================================*/
double fir_apply(fir_filter_t *f, double input) {
    if (!f || !f->taps || f->num_taps <= 0) return input;
    f->delay_line[f->head] = input;
    double output = 0.0;
    for (int k = 0; k < f->num_taps; k++) {
        int idx = (f->head - k + f->num_taps) % f->num_taps;
        output += f->taps[k] * f->delay_line[idx];
    }
    f->head = (f->head + 1) % f->num_taps;
    return output;
}

/*============================================================================
 * L5: FIR Filter on IQ Block
 *
 * Applies the same FIR filter to both I and Q streams independently.
 * Complexity: O(N * num_taps)
 *============================================================================*/
void fir_apply_iq_block(fir_filter_t *f, const iq_sample_t *in,
                        iq_sample_t *out, size_t n) {
    if (!f || !in || !out) return;
    fir_filter_t f_copy = *f;
    for (size_t k = 0; k < n; k++) {
        out[k].i = fir_apply(&f_copy, in[k].i);
    }
    f_copy = *f;
    for (size_t k = 0; k < n; k++) {
        out[k].q = fir_apply(&f_copy, in[k].q);
    }
}

/*============================================================================
 * L5: Free FIR Filter
 *============================================================================*/
void fir_free(fir_filter_t *f) {
    if (!f) return;
    free(f->taps); f->taps = NULL;
    free(f->delay_line); f->delay_line = NULL;
    f->num_taps = 0;
}

/*============================================================================
 * L5: CIC Filter Initialization
 *
 * CIC (Cascaded Integrator-Comb) filter for efficient decimation.
 *
 * Transfer function: H(z) = [(1 - z^{-R*M}) / (1 - z^{-1})]^N
 *   N = number of stages, R = decimation factor, M = differential delay.
 *
 * The CIC filter is a cascade of N integrators at the high rate,
 * a decimation by R, and N comb stages at the low rate.
 *
 * Gain at DC: (R*M)^N. Must be compensated to avoid overflow.
 *
 * Reference: Hogenauer, E. IEEE Trans. ASSP-29(2), 1981
 * Complexity: O(1) for init
 *============================================================================*/
cic_filter_t cic_init(int num_stages, int decimation, int diff_delay) {
    cic_filter_t c;
    memset(&c, 0, sizeof(c));
    c.num_stages = num_stages;
    c.decimation = decimation;
    c.diff_delay = diff_delay;
    c.integrator = (double *)calloc(num_stages, sizeof(double));
    c.comb = (double *)calloc(num_stages * diff_delay, sizeof(double));
    c.comb_pos = (int *)calloc(num_stages, sizeof(int));
    if (!c.integrator || !c.comb || !c.comb_pos) {
        cic_free(&c); return c;
    }
    return c;
}

/*============================================================================
 * L5: CIC Decimation
 *
 * Processes one input sample through the CIC decimator.
 * Returns 1 when a decimated output is ready, 0 otherwise.
 *
 * The CIC operates as follows:
 * 1. N integrator stages at input rate (accumulate)
 * 2. Decimate by R (take every R-th sample)
 * 3. N comb stages at output rate (differentiate)
 *
 * This avoids multipliers entirely?only add/subtract operations.
 *============================================================================*/
int cic_decimate(cic_filter_t *c, double input, double *output) {
    if (!c || !c->integrator) return 0;

    /* Integrator stages: y_k[n] = y_k[n-1] + y_{k-1}[n] */
    double val = input;
    for (int i = 0; i < c->num_stages; i++) {
        c->integrator[i] += val;
        val = c->integrator[i];
    }

    c->counter++;
    if (c->counter < c->decimation) return 0;
    c->counter = 0;

    /* Comb stages: y_k[n] = x[n] - x[n - M] */
    double comb_in = val;
    for (int i = 0; i < c->num_stages; i++) {
        int pos = c->comb_pos[i];
        double delayed = c->comb[i * c->diff_delay + pos];
        c->comb[i * c->diff_delay + pos] = comb_in;
        c->comb_pos[i] = (pos + 1) % c->diff_delay;
        comb_in = comb_in - delayed;
    }

    if (output) *output = comb_in;
    return 1;
}

/*============================================================================
 * L5: CIC Interpolation
 *
 * Interpolates by zero-stuffing then filtering.
 * For each input sample, R output samples are generated.
 * The strobe mechanism signals when a new input is needed.
 *============================================================================*/
double cic_interpolate(cic_filter_t *c, int *strobe) {
    *strobe = 0;
    return 0.0; /* Stub: full interpolation requires zero-stuff + comb + integrator */
}

/*============================================================================
 * L5: CIC Magnitude Response
 *
 * |H(f)| = | sin(pi * f * R * M) / sin(pi * f) |^N
 *
 * where f is normalized frequency (cycles/sample at input rate).
 *
 * The CIC has a sinc^N-shaped magnitude response.
 * The nulls are at f = k/(R*M) for k = 1, 2, ...
 *
 * Droop at band edge: for a signal of bandwidth B, the attenuation
 * at B relative to DC is approximately (pi*B*R*M)^N.
 *============================================================================*/
double cic_magnitude_response(cic_filter_t *c, double freq, double fs) {
    if (!c) return 1.0;
    double f_norm = freq / fs;
    double num = sin(M_PI * f_norm * c->decimation * c->diff_delay);
    double den = sin(M_PI * f_norm);
    if (fabs(den) < 1e-15) {
        /* Limit at DC: |H(0)| = (R*M)^N */
        return pow((double)(c->decimation * c->diff_delay), c->num_stages);
    }
    return pow(fabs(num / den), c->num_stages);
}

/*============================================================================
 * L5: Free CIC Filter
 *============================================================================*/
void cic_free(cic_filter_t *c) {
    if (!c) return;
    free(c->integrator); c->integrator = NULL;
    free(c->comb); c->comb = NULL;
    free(c->comb_pos); c->comb_pos = NULL;
}

/*============================================================================
 * L5: Half-Band Filter Design
 *
 * A half-band FIR filter has the property that every other coefficient
 * (except the center) is zero: h[2k] = 0 for k != center/2.
 *
 * This means ~50% of multiply-accumulate operations can be skipped.
 * Combined with decimate-by-2, computation is ~75% less than full FIR.
 *
 * Must have length 4K-1 (e.g., 7, 11, 15, 19, 23 taps).
 *============================================================================*/
halfband_filter_t halfband_design(int num_taps, window_type_t window) {
    halfband_filter_t h;
    memset(&h, 0, sizeof(h));
    if (num_taps < 7) num_taps = 7;
    if (num_taps % 2 == 0) num_taps++;
    h.num_taps = num_taps;
    h.taps = (double *)calloc(num_taps, sizeof(double));
    h.delay_line = (double *)calloc(num_taps, sizeof(double));
    if (!h.taps || !h.delay_line) { halfband_free(&h); return h; }

    /* Design via window method: ideal LPF with fc = 0.25 (fs/4) */
    double *win = (double *)malloc(num_taps * sizeof(double));
    compute_window(win, num_taps, window, 0.0);
    double center = (num_taps - 1) / 2.0;
    for (int n = 0; n < num_taps; n++) {
        double x = n - center;
        if (fabs(x) < 1e-12)
            h.taps[n] = 0.5;  /* center tap */
        else
            h.taps[n] = sin(M_PI * 0.5 * x) / (M_PI * x);
        /* Force zero at even-indexed taps (except center) */
        if (n % 2 == 0 && n != (int)center)
            h.taps[n] = 0.0;
        h.taps[n] *= win[n];
    }
    free(win);
    return h;
}

/*============================================================================
 * L5: Half-Band Decimation
 *
 * Decimates by 2: accepts input every sample, outputs every other sample.
 * The half-band filter's zero coefficients allow skipping half the MAC ops.
 *============================================================================*/
int halfband_decimate(halfband_filter_t *h, double input, double *output) {
    if (!h || !h->taps) return 0;
    h->delay_line[h->head] = input;
    static int out_toggle = 0;
    out_toggle = !out_toggle;
    h->head = (h->head + 1) % h->num_taps;
    if (!out_toggle) return 0;

    double sum = 0.0;
    /* Sum only odd-indexed taps (non-zero) plus center */
    int center = h->num_taps / 2;
    for (int k = 0; k < h->num_taps; k++) {
        if (k == center || k % 2 == 1) {
            int idx = ((h->head - 1 - k) + h->num_taps) % h->num_taps;
            sum += h->taps[k] * h->delay_line[idx];
        }
    }
    if (output) *output = sum;
    return 1;
}

/*============================================================================
 * L5: Free Half-Band Filter
 *============================================================================*/
void halfband_free(halfband_filter_t *h) {
    if (!h) return;
    free(h->taps); h->taps = NULL;
    free(h->delay_line); h->delay_line = NULL;
}

/*============================================================================
 * L5: Polyphase FIR from Full FIR
 *
 * Decomposes an N-tap FIR filter into M polyphase sub-filters.
 * Sub-filter k: h_k[m] = h[k + m*M]
 *
 * Each sub-filter operates at 1/M the input rate, reducing
 * computational load by a factor of M.
 *
 * Complexity: O(num_taps) for decomposition
 *============================================================================*/
polyphase_fir_t polyphase_from_fir(const double *taps, int num_taps, int decimation) {
    polyphase_fir_t p;
    memset(&p, 0, sizeof(p));
    if (!taps || num_taps < decimation || decimation < 1) return p;
    p.phases = decimation;
    p.taps_per_phase = (num_taps + decimation - 1) / decimation;
    p.polyphase = (double **)calloc(decimation, sizeof(double *));
    p.delay_line = (double *)calloc(p.taps_per_phase, sizeof(double));
    if (!p.polyphase || !p.delay_line) { polyphase_free(&p); return p; }
    for (int m = 0; m < decimation; m++) {
        p.polyphase[m] = (double *)calloc(p.taps_per_phase, sizeof(double));
        if (!p.polyphase[m]) { polyphase_free(&p); return p; }
        for (int k = 0; k < p.taps_per_phase; k++) {
            int idx = m + k * decimation;
            p.polyphase[m][k] = (idx < num_taps) ? taps[idx] : 0.0;
        }
    }
    return p;
}

/*============================================================================
 * L5: Polyphase Decimation
 *
 * Commutator model: the input commutator rotates through M sub-filters
 * at the input rate. Each sub-filter operates at 1/M rate.
 * Output is produced when the commutator completes a full cycle.
 *============================================================================*/
int polyphase_decimate(polyphase_fir_t *p, double input, double *output) {
    if (!p || !p->polyphase) return 0;
    /* Shift delay line */
    for (int k = p->taps_per_phase - 1; k > 0; k--)
        p->delay_line[k] = p->delay_line[k - 1];
    p->delay_line[0] = input;

    p->phase_idx = (p->phase_idx + 1) % p->phases;
    if (p->phase_idx != 0) return 0;

    /* Compute all polyphase contributions */
    double sum = 0.0;
    for (int m = 0; m < p->phases; m++) {
        double *subfilter = p->polyphase[(m + 1) % p->phases];
        for (int k = 0; k < p->taps_per_phase; k++)
            sum += subfilter[k] * p->delay_line[k];
    }
    if (output) *output = sum;
    return 1;
}

/*============================================================================
 * L5: Free Polyphase Filter
 *============================================================================*/
void polyphase_free(polyphase_fir_t *p) {
    if (!p) return;
    if (p->polyphase) {
        for (int m = 0; m < p->phases; m++) free(p->polyphase[m]);
        free(p->polyphase);
    }
    free(p->delay_line);
    memset(p, 0, sizeof(*p));
}

/*============================================================================
 * L5: Rational Resampler Initialization
 *
 * Designs an L/M sample rate converter using a polyphase approach.
 * The prototype filter is a low-pass with cutoff = min(1/L, 1/M).
 *============================================================================*/
resampler_t resampler_init(int L, int M, int filter_len) {
    resampler_t r;
    memset(&r, 0, sizeof(r));
    r.L = L; r.M = M;
    r.step = (double)L / (double)M;
    r.proto_len = filter_len;
    r.delay_len = (filter_len + L - 1) / L;
    r.proto_taps = (double *)calloc(filter_len, sizeof(double));
    r.delay_line = (double *)calloc(r.delay_len, sizeof(double));
    if (!r.proto_taps || !r.delay_line) { resampler_free(&r); return r; }
    /* Design prototype LPF: cutoff = min(1/L, 1/M) relative to fs */
    double cutoff = (L < M) ? (1.0 / L) : (1.0 / M);
    cutoff *= 0.5; /* relative to output rate */
    double center = (filter_len - 1) / 2.0;
    double beta = kaiser_beta_for_attenuation(60.0);
    for (int n = 0; n < filter_len; n++) {
        double x = n - center;
        if (fabs(x) < 1e-12)
            r.proto_taps[n] = 2.0 * cutoff;
        else
            r.proto_taps[n] = sin(2.0 * M_PI * cutoff * x) / (M_PI * x);
        /* Kaiser window */
        double kx = 2.0 * n / (filter_len - 1) - 1.0;
        r.proto_taps[n] *= bessel_i0(beta * sqrt(1.0 - kx * kx)) / bessel_i0(beta);
    }
    return r;
}

/*============================================================================
 * L5: Rational Resampler Process
 *
 * Processes one input sample. May produce 0, 1, or multiple output samples
 * depending on the L/M ratio.
 *============================================================================*/
int resampler_process(resampler_t *r, double input, double *output) {
    if (!r || !r->proto_taps) return 0;
    /* Shift delay line */
    for (int k = r->delay_len - 1; k > 0; k--)
        r->delay_line[k] = r->delay_line[k - 1];
    r->delay_line[0] = input;
    r->time_accum += r->step;
    int num_out = 0;
    while (r->time_accum >= 1.0) {
        r->time_accum -= 1.0;
        double frac = r->time_accum;
        double sum = 0.0;
        for (int k = 0; k < r->delay_len && k < r->proto_len; k++) {
            int poly_idx = (int)(frac * r->L) % r->L;
            int tap_idx = k * r->L + poly_idx;
            if (tap_idx < r->proto_len)
                sum += r->proto_taps[tap_idx] * r->delay_line[k];
        }
        if (output) output[num_out] = sum;
        num_out++;
    }
    return num_out;
}

/*============================================================================
 * L5: Free Resampler
 *============================================================================*/
void resampler_free(resampler_t *r) {
    if (!r) return;
    free(r->proto_taps); free(r->delay_line);
    memset(r, 0, sizeof(*r));
}

/*============================================================================
 * L5: CIC Compensation FIR Design
 *
 * CIC filters have a sinc^N frequency droop in the passband.
 * A compensation FIR restores flat passband response.
 *
 * The compensation filter approximates the inverse of the CIC response:
 *   |H_comp(f)| ~ |N * sin(pi*f) / sin(pi*f*R*M)|^N for f near DC
 *
 * Reference: Xilinx CIC Compiler Application Note
 *============================================================================*/
fir_filter_t cic_compensation_design(int cic_stages, int cic_decim,
                                      int cic_delay, double fs, int ntaps) {
    fir_filter_t f;
    memset(&f, 0, sizeof(f));
    f.num_taps = ntaps;
    f.taps = (double *)calloc(ntaps, sizeof(double));
    f.delay_line = (double *)calloc(ntaps, sizeof(double));
    if (!f.taps || !f.delay_line) { fir_free(&f); return f; }
    double center = (ntaps - 1) / 2.0;
    double beta = kaiser_beta_for_attenuation(70.0);
    for (int n = 0; n < ntaps; n++) {
        double x = n - center;
        if (fabs(x) < 1e-12) {
            f.taps[n] = 1.0;
        } else {
            /* Inverse sinc compensation */
            double f_norm = 0.25 / cic_decim;
            double num = M_PI * f_norm * x;
            double den = sin(num);
            if (fabs(den) < 1e-15) f.taps[n] = 1.0;
            else f.taps[n] = pow(fabs(num / den), cic_stages);
        }
        double kx = 2.0 * n / (ntaps - 1) - 1.0;
        f.taps[n] *= bessel_i0(beta * sqrt(1.0 - kx * kx)) / bessel_i0(beta);
    }
    return f;
}

/*============================================================================
 * L6: Root-Raised-Cosine (RRC) Pulse Shaping Filter
 *
 * The RRC filter is used in digital communications for pulse shaping
 * to minimize ISI (intersymbol interference) while limiting bandwidth.
 *
 * Impulse response:
 *   h(t) = 4*beta/(pi*sqrt(T)) * (cos((1+beta)*pi*t/T) + sin((1-beta)*pi*t/T)/(4*beta*t/T)) / (1-(4*beta*t/T)^2)
 *
 * where beta = roll-off factor (0..1), T = symbol period, sps = samples per symbol.
 *
 * Reference: Proakis & Salehi (2008) Section 9.2
 *============================================================================*/
fir_filter_t rrc_design(double beta, double sps, int span, int num_taps) {
    fir_filter_t f;
    memset(&f, 0, sizeof(f));
    if (num_taps < 1) num_taps = (int)(span * sps) + 1;
    if (num_taps % 2 == 0) num_taps++;
    f.num_taps = num_taps;
    f.taps = (double *)calloc(num_taps, sizeof(double));
    f.delay_line = (double *)calloc(num_taps, sizeof(double));
    if (!f.taps || !f.delay_line) { fir_free(&f); return f; }

    double T = sps; /* symbol period in samples */
    double center = (num_taps - 1) / 2.0;
    for (int n = 0; n < num_taps; n++) {
        double t = (n - center) / T;
        if (fabs(t) < 1e-12) {
            f.taps[n] = (1.0 + beta * (4.0 / M_PI - 1.0)) / sqrt(T);
        } else if (fabs(fabs(4.0 * beta * t) - 1.0) < 1e-12) {
            f.taps[n] = beta / sqrt(2.0 * T) *
                        ((1.0 + 2.0 / M_PI) * sin(M_PI / (4.0 * beta)) +
                         (1.0 - 2.0 / M_PI) * cos(M_PI / (4.0 * beta)));
        } else {
            double a = 4.0 * beta * t;
            f.taps[n] = (sin(M_PI * t * (1.0 - beta)) +
                         4.0 * beta * t * cos(M_PI * t * (1.0 + beta))) /
                        (M_PI * sqrt(T) * t * (1.0 - a * a));
        }
    }
    return f;
}

/*============================================================================
 * L5: DC Blocking Filter
 *
 * Simple first-order DC blocker: y[n] = x[n] - x[n-1] + alpha*y[n-1]
 * Transfer function: H(z) = (1 - z^{-1}) / (1 - alpha*z^{-1})
 *
 * alpha close to 1: narrow notch at DC (slow settling)
 * alpha = 0.95: moderate roll-off, fast settling
 *============================================================================*/
fir_filter_t dc_blocking_fir(double alpha) {
    fir_filter_t f;
    memset(&f, 0, sizeof(f));
    f.num_taps = 2;
    f.taps = (double *)calloc(2, sizeof(double));
    f.delay_line = (double *)calloc(2, sizeof(double));
    f.taps[0] = 1.0;
    f.taps[1] = -alpha;
    return f;
}
