/**
 * @file    sdr_core.c
 * @brief   Core SDR Operations (L1-L4: Definitions, Concepts, Math, Laws)
 *
 * Implements the fundamental building blocks of Software Defined Radio:
 * IQ arithmetic, ADC quantization models, thermal noise, link budget,
 * frequency planning, FFT-based spectrum analysis, Hilbert transform,
 * and analytic signal generation.
 *
 * Each function implements one independent knowledge point.
 *
 * Reference:
 * - Mitola, J. "Software Radio Architecture" (2000)
 * - Kester, W. "The Data Conversion Handbook" Analog Devices (2005)
 * - Friis, H.T. "Noise Figures of Radio Receivers" Proc. IRE (1944)
 * - Cooley & Tukey "FFT Algorithm" Math. Comp. (1965)
 * - Oppenheim & Schafer "Discrete-Time Signal Processing" (2010)
 */

#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <math.h>
#include "sdr_defs.h"

/*============================================================================
 * L4: Friis Cascaded Noise Figure
 *
 * Friis Formula (1944): Total noise factor of cascaded stages:
 *   F_total = F1 + (F2-1)/G1 + (F3-1)/(G1*G2) + ...
 * where F_i and G_i are linear (not dB).
 *
 * This determines receiver sensitivity: earlier stages dominate noise figure.
 * Complexity: O(N)
 *============================================================================*/
double friis_cascade_nf_linear(const double *F_linear, const double *G_linear,
                               int num_stages) {
    if (!F_linear || !G_linear || num_stages <= 0) return 1.0;
    double F_total = F_linear[0];
    double G_cascade = G_linear[0];
    for (int i = 1; i < num_stages; i++) {
        if (G_cascade <= 1e-15) break;
        F_total += (F_linear[i] - 1.0) / G_cascade;
        G_cascade *= G_linear[i];
    }
    return F_total;
}

/*============================================================================
 * L1: ADC Quantization Model
 *
 * Models the nonlinear staircase transfer function of an ADC.
 *   quantized = round(input * 2^(N-1)) / 2^(N-1)
 * Quantization error power = delta^2 / 12 (uniform quantizer assumption).
 *
 * Reference: Widrow & Kollar "Quantization Noise" (2008)
 * Complexity: O(1)
 *============================================================================*/
double adc_quantize(double input, int bits) {
    if (bits < 1) return 0.0;
    if (input > 1.0) input = 1.0;
    if (input < -1.0) input = -1.0;
    double levels = (double)(1LL << (bits - 1));
    double scaled = input * levels;
    double quantized = round(scaled);
    return quantized / levels;
}

/*============================================================================
 * L1: Image Rejection Ratio
 *
 * For zero-IF receivers with gain imbalance g_err and phase imbalance phi_err:
 *   IRR_linear = [1 - 2g*cos(phi) + g^2] / [1 + 2g*cos(phi) + g^2]
 *   IRR_dB = -10 * log10(IRR_linear)
 * where g = 1 + gain_imbalance.
 *
 * Reference: Razavi "RF Microelectronics" (2012) Section 4.4
 * Complexity: O(1)
 *============================================================================*/
double calc_image_rejection_ratio(double gain_imbalance, double phase_imbalance) {
    double g = 1.0 + gain_imbalance;
    double cos_phi = cos(phase_imbalance);
    double num = 1.0 - 2.0 * g * cos_phi + g * g;
    double den = 1.0 + 2.0 * g * cos_phi + g * g;
    if (den <= 0.0) return -200.0;
    double irr_linear = num / den;
    if (irr_linear <= 1e-15) return -200.0;
    return -10.0 * log10(irr_linear);
}

/*============================================================================
 * L1: Apply IQ Imbalance to Samples
 *
 * Simulates non-ideal zero-IF downconversion:
 *   I_out = I_in + dc_i
 *   Q_out = g * (Q_in*cos(phi) + I_in*sin(phi)) + dc_q
 *
 * This models the analog impairments that SDR must compensate for digitally.
 * Complexity: O(N)
 *============================================================================*/
void apply_iq_imbalance(iq_sample_t *samples, size_t n, iq_imbalance_t *imb) {
    if (!samples || !imb) return;
    double g = 1.0 + imb->gain_imbalance;
    double cos_phi = cos(imb->phase_imbalance);
    double sin_phi = sin(imb->phase_imbalance);
    for (size_t k = 0; k < n; k++) {
        double i_in = samples[k].i;
        double q_in = samples[k].q;
        samples[k].i = i_in + imb->dc_offset_i;
        samples[k].q = g * (q_in * cos_phi + i_in * sin_phi) + imb->dc_offset_q;
    }
}

/*============================================================================
 * L1: Frequency Plan Validation
 *
 * Validates an SDR frequency plan by checking:
 * 1. LO harmonics (K*f_lo for K=2..5) do not fall within signal bandwidth
 * 2. Aliased harmonics also avoid the signal band
 * 3. Computes the aliased IF frequency from Nyquist zone placement
 *
 * Returns: 0=valid, -1=harmonic collision, -2=invalid parameters
 * Complexity: O(1)
 *============================================================================*/
int freq_plan_validate(freq_plan_t *plan, sdr_rx_params_t *rx) {
    if (!plan || !rx) return -2;
    if (plan->nyquist_zone < 1) return -2;
    double half_bw = rx->bw / 2.0;
    plan->harmonic_ok = 1;
    for (int K = 2; K <= 5; K++) {
        double harmonic = K * plan->lo_freq;
        double delta = fabs(harmonic - plan->rf_center);
        if (delta < half_bw) { plan->harmonic_ok = 0; return -1; }
        double alias_delta = fabs(harmonic - rx->fs - plan->rf_center);
        if (alias_delta < half_bw) { plan->harmonic_ok = 0; return -1; }
        alias_delta = fabs(harmonic + rx->fs - plan->rf_center);
        if (alias_delta < half_bw) { plan->harmonic_ok = 0; return -1; }
    }
    plan->if_center = fabs(plan->rf_center - plan->lo_freq);
    if (plan->nyquist_zone % 2 == 0) {
        plan->aliased_if = rx->fs - fmod(plan->if_center, rx->fs);
    } else {
        plan->aliased_if = fmod(plan->if_center, rx->fs);
    }
    if (plan->aliased_if > rx->fs / 2.0)
        plan->aliased_if = rx->fs - plan->aliased_if;
    return 0;
}

/*============================================================================
 * L4: ADC Total Noise (Thermal + Quantization)
 *
 * Total noise = thermal_noise + quantization_noise (in linear domain).
 * Quantization noise power = Vfs^2 / (12 * 2^(2N)).
 * Thermal noise = k * T * fs.
 *
 * Returns total noise floor in dBm.
 * Complexity: O(1)
 *============================================================================*/
double adc_calc_thermal_noise(double fs, double noise_figure, int bits) {
    double thermal_dbm = -174.0 + 10.0 * log10(fs) + noise_figure;
    double fs_sine_dbm = 10.0;
    double snr_ideal = 6.02 * bits + 1.76;
    double quant_dbm = fs_sine_dbm - snr_ideal;
    double total_linear = pow(10.0, thermal_dbm / 10.0) + pow(10.0, quant_dbm / 10.0);
    return 10.0 * log10(total_linear);
}

/*============================================================================
 * L4: SDR Link Budget
 *
 *    P_rx = P_tx + G_tx - L_path + G_rx   (all dB)
 *    SNR  = P_rx - (-174 + 10*log10(BW) + NF)
 *
 * Combines Friis transmission equation with Shannon-Hartley noise floor.
 *
 * Reference: Friis (1946), Shannon (1948)
 * Complexity: O(1)
 *============================================================================*/
double sdr_link_budget(double tx_power_dbm, double tx_gain_db, double path_loss_db,
                       double rx_gain_db, double noise_figure_db, double bw_hz) {
    double rx_power_dbm = tx_power_dbm + tx_gain_db - path_loss_db + rx_gain_db;
    double noise_power_dbm = -174.0 + 10.0 * log10(bw_hz) + noise_figure_db;
    return rx_power_dbm - noise_power_dbm;  /* SNR in dB */
}

/*============================================================================
 * L2: IQ to Polar Conversion
 *
 * Converts Cartesian IQ to polar (magnitude, phase).
 * magnitude = sqrt(I^2 + Q^2), phase = atan2(Q, I)
 * Complexity: O(1)
 *============================================================================*/
iq_polar_t iq_to_polar(iq_sample_t s) {
    iq_polar_t p;
    p.magnitude = sqrt(s.i * s.i + s.q * s.q);
    p.phase = atan2(s.q, s.i);
    return p;
}

/*============================================================================
 * L2: Polar to IQ Conversion
 *
 * I = magnitude * cos(phase), Q = magnitude * sin(phase)
 * Complexity: O(1)
 *============================================================================*/
iq_sample_t polar_to_iq(iq_polar_t p) {
    iq_sample_t s;
    s.i = p.magnitude * cos(p.phase);
    s.q = p.magnitude * sin(p.phase);
    return s;
}

/*============================================================================
 * L2: IQ Rotation ? multiply by e^{j*theta}
 *
 *   I_out = I*cos(theta) - Q*sin(theta)
 *   Q_out = I*sin(theta) + Q*cos(theta)
 *
 * This is the fundamental frequency translation operation: multiplying
 * by e^{j*2*pi*f*n/fs} shifts the spectrum by frequency f.
 * Complexity: O(1)
 *============================================================================*/
iq_sample_t iq_rotate(iq_sample_t s, double theta) {
    double c = cos(theta);
    double si = sin(theta);
    iq_sample_t r;
    r.i = s.i * c - s.q * si;
    r.q = s.i * si + s.q * c;
    return r;
}

/*============================================================================
 * L2: IQ Normalization ? scale to unity RMS
 *
 * Divides by RMS magnitude so that output has RMS = 1.
 * Used before symbol decision to remove amplitude variations.
 * Complexity: O(N)
 *============================================================================*/
void iq_normalize(iq_sample_t *samples, size_t n) {
    if (!samples || n == 0) return;
    double sum_sq = 0.0;
    for (size_t k = 0; k < n; k++)
        sum_sq += samples[k].i * samples[k].i + samples[k].q * samples[k].q;
    double rms = sqrt(sum_sq / n);
    if (rms < 1e-20) return;
    double inv = 1.0 / rms;
    for (size_t k = 0; k < n; k++) {
        samples[k].i *= inv;
        samples[k].q *= inv;
    }
}

/*============================================================================
 * L2: Signal Power Computation
 *
 * Average power of IQ samples: P = (1/N) * sum(|s[k]|^2)
 * For a complex sinusoid of amplitude A, this returns A^2.
 * Complexity: O(N)
 *============================================================================*/
double iq_power(const iq_sample_t *samples, size_t n) {
    if (!samples || n == 0) return 0.0;
    double sum_sq = 0.0;
    for (size_t k = 0; k < n; k++)
        sum_sq += samples[k].i * samples[k].i + samples[k].q * samples[k].q;
    return sum_sq / (double)n;
}

/*============================================================================
 * L2: Generate Complex Sinusoid (IQ Tone)
 *
 * s[n] = A * e^{j*(2*pi*f*n/fs + phi0)}
 *
 * This is the basic SDR test signal for calibrating frequency response.
 * Complexity: O(N)
 *============================================================================*/
void iq_generate_tone(iq_sample_t *buffer, size_t n, double fs, double freq,
                      double amplitude, double phase_offset) {
    if (!buffer) return;
    double omega = 2.0 * M_PI * freq / fs;
    for (size_t k = 0; k < n; k++) {
        double theta = omega * k + phase_offset;
        buffer[k].i = amplitude * cos(theta);
        buffer[k].q = amplitude * sin(theta);
    }
}

/*============================================================================
 * L2: Generate Real Sinusoid
 *
 * x[n] = A * cos(2*pi*f*n/fs + phi0)
 *
 * Used for IF sampling simulation where ADC digitizes a real IF signal.
 * Complexity: O(N)
 *============================================================================*/
void gen_real_tone(double *buffer, size_t n, double fs, double freq,
                   double amplitude, double phase_offset) {
    if (!buffer) return;
    double omega = 2.0 * M_PI * freq / fs;
    for (size_t k = 0; k < n; k++)
        buffer[k] = amplitude * cos(omega * k + phase_offset);
}

/*============================================================================
 * L2: IQ Interleave / Deinterleave
 *
 * Many SDR hardware interfaces deliver I and Q as separate streams.
 * These functions convert between interleaved and planar formats.
 * Complexity: O(N)
 *============================================================================*/
void iq_interleave(const double *i_buf, const double *q_buf,
                   iq_sample_t *out, size_t n) {
    if (!i_buf || !q_buf || !out) return;
    for (size_t k = 0; k < n; k++) { out[k].i = i_buf[k]; out[k].q = q_buf[k]; }
}

void iq_deinterleave(const iq_sample_t *in, double *i_buf, double *q_buf, size_t n) {
    if (!in || !i_buf || !q_buf) return;
    for (size_t k = 0; k < n; k++) { i_buf[k] = in[k].i; q_buf[k] = in[k].q; }
}

/*============================================================================
 * L3: Radix-2 Cooley-Tukey FFT (Decimation in Time)
 *
 * Implements the classic FFT for complex (IQ) input data.
 * Bit-reversal permutation followed by in-place butterfly computations.
 *
 * Twiddle factor: W_N^k = e^{-j*2*pi*k/N}
 * Butterfly: X' = A + W*B, Y' = A - W*B
 *
 * Reference: Cooley & Tukey (1965)
 * Complexity: O(N * log2(N))
 *============================================================================*/
static int is_power_of_two(int n) {
    return n > 0 && (n & (n - 1)) == 0;
}

static void fft_radix2(iq_sample_t *x, int n, int inverse) {
    if (n < 2 || !is_power_of_two(n)) return;

    /* Bit-reversal permutation */
    int j = 0;
    for (int i = 0; i < n; i++) {
        if (i < j) { iq_sample_t t = x[i]; x[i] = x[j]; x[j] = t; }
        int m = n >> 1;
        while (m >= 1 && j >= m) { j -= m; m >>= 1; }
        j += m;
    }

    /* Butterfly stages */
    double sign = inverse ? 1.0 : -1.0;
    int stages = (int)(log2(n) + 0.5);
    for (int stage = 1; stage <= stages; stage++) {
        int step = 1 << stage;
        int half = step >> 1;
        for (int m = 0; m < half; m++) {
            /* Compute W_N^m = e^{-j*sign*2*pi*m/step} */
            double wm_angle = sign * 2.0 * M_PI * m / step;
            iq_sample_t wm = { cos(wm_angle), sin(wm_angle) };
            for (int k = m; k < n; k += step) {
                int k2 = k + half;
                iq_sample_t t = iq_mul(wm, x[k2]);
                x[k2].i = x[k].i - t.i;
                x[k2].q = x[k].q - t.q;
                x[k].i += t.i;
                x[k].q += t.q;
            }
        }
    }

    if (inverse) {
        for (int i = 0; i < n; i++) {
            x[i].i /= n;
            x[i].q /= n;
        }
    }
}

/*============================================================================
 * L3: Forward FFT
 *
 * Computes the Discrete Fourier Transform of complex (IQ) input.
 * X[k] = sum_{n=0}^{N-1} x[n] * e^{-j*2*pi*k*n/N}
 * Complexity: O(N*logN)
 *============================================================================*/
int fft_forward(iq_sample_t *x, int n) {
    if (!x || n < 2 || !is_power_of_two(n)) return -1;
    fft_radix2(x, n, 0);
    return 0;
}

/*============================================================================
 * L3: Inverse FFT
 *
 * x[n] = (1/N) * sum_{k=0}^{N-1} X[k] * e^{j*2*pi*k*n/N}
 * Complexity: O(N*logN)
 *============================================================================*/
int fft_inverse(iq_sample_t *x, int n) {
    if (!x || n < 2 || !is_power_of_two(n)) return -1;
    fft_radix2(x, n, 1);
    return 0;
}

/*============================================================================
 * L3: Power Spectral Density (PSD) via Periodogram
 *
 * PSD[k] = |FFT{x[n]}|^2 / (N * fs)   [Watts/Hz]
 *
 * The periodogram is the simplest spectral estimator.
 * Frequency resolution: delta_f = fs / N
 *
 * Complexity: O(N*logN)
 *============================================================================*/
int compute_psd(const iq_sample_t *samples, size_t n, double fs,
                double *freqs, double *psd, size_t psd_len) {
    if (!samples || !freqs || !psd || n < 2 || psd_len < n) return -1;

    int nfft = 1;
    while (nfft < (int)n) nfft <<= 1;

    iq_sample_t *fft_in = (iq_sample_t *)calloc(nfft, sizeof(iq_sample_t));
    if (!fft_in) return -1;
    memcpy(fft_in, samples, n * sizeof(iq_sample_t));

    fft_radix2(fft_in, nfft, 0);

    for (int k = 0; k < nfft; k++) {
        double mag_sq = fft_in[k].i * fft_in[k].i + fft_in[k].q * fft_in[k].q;
        psd[k] = mag_sq / (double)n;
    }

    for (int k = 0; k < nfft / 2; k++)
        freqs[k] = (double)k * fs / (double)nfft;
    for (int k = nfft / 2; k < nfft; k++)
        freqs[k] = (double)(k - nfft) * fs / (double)nfft;

    free(fft_in);
    return nfft;
}

/*============================================================================
 * L2: Peak Detection in Spectrum
 *
 * Finds the frequency and power of the strongest spectral component.
 * Basic spectrum sensing for signal detection in SDR.
 * Complexity: O(N)
 *============================================================================*/
int detect_peak(const double *psd, const double *freqs, size_t n,
                double *peak_freq, double *peak_power) {
    if (!psd || !freqs || n == 0 || !peak_freq || !peak_power) return -1;
    size_t peak_idx = 0;
    double max_val = psd[0];
    for (size_t k = 1; k < n; k++) {
        if (psd[k] > max_val) { max_val = psd[k]; peak_idx = k; }
    }
    *peak_freq = freqs[peak_idx];
    *peak_power = max_val;
    return 0;
}

/*============================================================================
 * L2: SNR Computation from PSD
 *
 * SNR_dB = 10 * log10(P_signal / P_noise)
 * where P_signal = sum of PSD in signal bins,
 *       P_noise = sum of PSD in noise bins.
 * Complexity: O(N)
 *============================================================================*/
double compute_snr_from_psd(const double *psd, const int *signal_bins,
                            int num_signal, const int *noise_bins, int num_noise) {
    double sig_power = 0.0, noise_power = 0.0;
    for (int i = 0; i < num_signal; i++) sig_power += psd[signal_bins[i]];
    for (int i = 0; i < num_noise; i++) noise_power += psd[noise_bins[i]];
    if (noise_power <= 0.0) return 200.0;
    return 10.0 * log10(sig_power / noise_power);
}

/*============================================================================
 * L3: Hilbert Transform FIR Design
 *
 * The Hilbert transform frequency response: H(f) = -j*sign(f)
 * Impulse response: h[n] = (2/pi) * sin^2(pi*n/2) / n for n != 0, h[0] = 0
 *
 * For odd-length FIR, h[n] has odd symmetry: h[-n] = -h[n].
 * Applied with Hamming window to reduce Gibbs phenomenon.
 *
 * Reference: Oppenheim & Schafer (2010) Section 11.4
 * Complexity: O(N)
 *============================================================================*/
int hilbert_fir_design(double *taps, int num_taps) {
    if (!taps || num_taps < 3 || num_taps % 2 == 0) return -1;
    int center = num_taps / 2;
    for (int n = 0; n < num_taps; n++) {
        int k = n - center;
        if (k == 0) taps[n] = 0.0;
        else if (k % 2 == 0) taps[n] = 0.0;
        else taps[n] = 2.0 / (M_PI * k);
    }
    for (int n = 0; n < num_taps; n++)
        taps[n] *= 0.54 - 0.46 * cos(2.0 * M_PI * n / (num_taps - 1));
    return 0;
}

/*============================================================================
 * L2: Analytic Signal via Hilbert Transform
 *
 * Analytic signal: xa[n] = x[n] + j * H{x[n]}
 * The analytic signal contains only positive frequency components.
 *
 * Enables envelope and instantaneous frequency detection from real signals.
 * Complexity: O(N * M) where M = filter length
 *============================================================================*/
void analytic_signal(const double *real_sig, iq_sample_t *analytic, size_t n,
                     const double *hilbert_taps, int ntaps) {
    if (!real_sig || !analytic) return;
    int delay = ntaps / 2;
    for (size_t k = 0; k < n; k++) {
        analytic[k].i = ((int)k >= delay) ? real_sig[k - delay] : 0.0;
        analytic[k].q = 0.0;
        for (int m = 0; m < ntaps; m++) {
            int idx = (int)k - m;
            if (idx >= 0 && idx < (int)n)
                analytic[k].q += real_sig[idx] * hilbert_taps[m];
        }
    }
}

/*============================================================================
 * L2: Envelope Detection via Hilbert Transform
 *
 * envelope[n] = sqrt(x[n]^2 + H{x}[n]^2)
 *
 * This is the classic envelope detection method used in AM demodulation.
 * More robust than simple rectification + LPF.
 * Complexity: O(N)
 *============================================================================*/
void envelope_hilbert(const double *real_sig, double *envelope, size_t n) {
    if (!real_sig || !envelope || n < 7) return;
    double htaps[7];
    hilbert_fir_design(htaps, 7);
    iq_sample_t *analytic = (iq_sample_t *)malloc(n * sizeof(iq_sample_t));
    if (!analytic) return;
    analytic_signal(real_sig, analytic, n, htaps, 7);
    for (size_t k = 0; k < n; k++)
        envelope[k] = sqrt(analytic[k].i * analytic[k].i + analytic[k].q * analytic[k].q);
    free(analytic);
}

/*============================================================================
 * L2: IQ Zero Buffer
 *============================================================================*/
void iq_zero_buffer(iq_sample_t *buf, size_t n) {
    if (!buf) return;
    for (size_t k = 0; k < n; k++) { buf[k].i = 0.0; buf[k].q = 0.0; }
}

/*============================================================================
 * L1: ADC Spec Initialization
 *
 * Fills an adc_spec_t with derived metrics from basic parameters.
 * SNR_ideal = 6.02*N + 1.76
 * ENOB = (SINAD - 1.76) / 6.02
 * Noise floor = full_scale_dbm - SNR_ideal - 10*log10(fs/2)
 *============================================================================*/
void adc_spec_init(adc_spec_t *adc, int bits, double fs, double full_scale_dbm) {
    if (!adc) return;
    adc->bits = bits;
    adc->fs = fs;
    adc->full_scale_dbm = full_scale_dbm;
    adc->snr_ideal = 6.02 * bits + 1.76;
    adc->sinad = adc->snr_ideal;
    adc->enob = bits;
    adc->sfdr = adc->snr_ideal;
    adc->noise_floor = full_scale_dbm - adc->snr_ideal - 10.0 * log10(fs / 2.0);
    adc->jitter_rms = 0.0;
}

/*============================================================================
 * L2: Complex Dot Product
 *
 * dot = sum_{k=0}^{N-1} a[k] * conj(b[k])
 *
 * Used in matched filtering and cross-correlation for SDR.
 * Complexity: O(N)
 *============================================================================*/
iq_sample_t iq_dot_product(const iq_sample_t *a, const iq_sample_t *b, size_t n) {
    iq_sample_t result = { 0.0, 0.0 };
    if (!a || !b) return result;
    for (size_t k = 0; k < n; k++) {
        result.i += a[k].i * b[k].i + a[k].q * b[k].q;
        result.q += a[k].q * b[k].i - a[k].i * b[k].q;
    }
    return result;
}

/*============================================================================
 * L2: Complex Cross-Correlation
 *
 * R[k] = sum_{n=0}^{N-1-k} x[n+k] * conj(y[n])
 *
 * Finds the lag at which two signals best match. Fundamental to
 * preamble detection and time synchronization in SDR receivers.
 * Complexity: O(N^2)
 *============================================================================*/
void iq_xcorr(const iq_sample_t *x, size_t nx, const iq_sample_t *y, size_t ny,
              double *corr_mag) {
    if (!x || !y || !corr_mag) return;
    for (size_t lag = 0; lag < nx; lag++) {
        iq_sample_t sum = { 0.0, 0.0 };
        for (size_t n = 0; n < ny && (n + lag) < nx; n++) {
            sum.i += x[n + lag].i * y[n].i + x[n + lag].q * y[n].q;
            sum.q += x[n + lag].q * y[n].i - x[n + lag].i * y[n].q;
        }
        corr_mag[lag] = sqrt(sum.i * sum.i + sum.q * sum.q);
    }
}

/*============================================================================
 * L4: Free-Space Path Loss (Friis Transmission Equation)
 *
 * PL_dB = 20*log10(4*pi*d/lambda)
 *       = 20*log10(d) + 20*log10(f) + 20*log10(4*pi/c)
 *       = 20*log10(d_km) + 20*log10(f_MHz) + 32.45
 *
 * Reference: Friis, H.T. Proc. IRE (1946)
 * Complexity: O(1)
 *============================================================================*/
double free_space_path_loss(double distance_m, double freq_hz) {
    double lambda = SDR_C / freq_hz;
    return 20.0 * log10(4.0 * M_PI * distance_m / lambda);
}

/*============================================================================
 * L4: Shannon-Hartley Channel Capacity
 *
 * C = B * log2(1 + S/N)   [bits per second]
 *
 * where B = bandwidth in Hz, S/N = linear SNR.
 * This is the theoretical maximum error-free data rate.
 *
 * Reference: Shannon, C.E. (1948)
 * Complexity: O(1)
 *============================================================================*/
double shannon_capacity(double bandwidth_hz, double snr_linear) {
    if (bandwidth_hz <= 0.0 || snr_linear <= 0.0) return 0.0;
    return bandwidth_hz * log2(1.0 + snr_linear);
}
