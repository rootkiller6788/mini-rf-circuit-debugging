/**
 * @file    sdr_channelizer.c
 * @brief   SDR Channelizer and Spectrum Analysis (L5-L7)
 *
 * Implements FFT-based channelizer, polyphase filter bank channelizer,
 * spectrum sweep, Welch PSD estimation, and signal detection.
 *
 * A channelizer splits a wideband input into multiple narrowband
 * channels - essential for multi-carrier receivers and spectrum
 * monitoring applications.
 *
 * Reference:
 * - Harris, F. "Multirate Signal Processing for Communication Systems" (2004)
 * - Vaidyanathan, P.P. "Multirate Systems and Filter Banks" (1993)
 * - Welch, P.D. "The Use of FFT for Power Spectrum Estimation" (1967)
 */
#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <math.h>
#include "sdr_defs.h"
#include "sdr_filter.h"

/* Forward declaration for fft_forward (defined in sdr_core.c) */
extern int fft_forward(iq_sample_t *x, int n);

/*============================================================================
 * L5: FFT-Based Channelizer
 *
 * Splits wideband FFT into K equally-spaced channels.
 * Each FFT bin corresponds to one channel.
 *
 * Channel k center frequency: f_k = (k/K) * fs (0 <= k < K/2)
 * Channel bandwidth: fs / K
 *
 * This is the simplest channelizer - a rectangular window FFT.
 * Windowing (Hann, etc.) reduces spectral leakage between channels.
 *
 * Reference: Harris (2004) Ch. 6 - Channelization
 *============================================================================*/

/** FFT Channelizer State */
typedef struct {
    int      fft_size;       /**< FFT length (number of channels) */
    double   fs;             /**< Input sample rate */
    double  *window;         /**< Window coefficients */
    iq_sample_t *buffer;     /**< Input buffer for FFT */
    iq_sample_t *fft_out;    /**< FFT output (channelized data) */
} fft_channelizer_t;

/** Initialize FFT channelizer.
 *  @param num_channels Number of frequency channels (power of 2)
 *  @param fs           Sample rate in Hz
 *  @return Initialized channelizer state
 */
fft_channelizer_t *fft_channelizer_init(int num_channels, double fs) {
    /* Ensure power of 2 */
    int nfft = 1;
    while (nfft < num_channels) nfft <<= 1;

    fft_channelizer_t *fc = (fft_channelizer_t *)malloc(sizeof(fft_channelizer_t));
    if (!fc) return NULL;
    memset(fc, 0, sizeof(*fc));
    fc->fft_size = nfft;
    fc->fs = fs;
    fc->window = (double *)malloc(nfft * sizeof(double));
    fc->buffer = (iq_sample_t *)calloc(nfft, sizeof(iq_sample_t));
    fc->fft_out = (iq_sample_t *)malloc(nfft * sizeof(iq_sample_t));
    if (!fc->window || !fc->buffer || !fc->fft_out) {
        free(fc->window); free(fc->buffer); free(fc->fft_out); free(fc);
        return NULL;
    }
    /* Hann window for spectral leakage reduction */
    for (int i = 0; i < nfft; i++)
        fc->window[i] = 0.5 * (1.0 - cos(2.0 * M_PI * i / (nfft - 1)));
    return fc;
}

/** Compute channel center frequencies.
 *  @param fc      Channelizer state
 *  @param freqs   Output array of length fc->fft_size
 */
void fft_channelizer_freqs(fft_channelizer_t *fc, double *freqs) {
    if (!fc || !freqs) return;
    for (int k = 0; k < fc->fft_size / 2; k++)
        freqs[k] = k * fc->fs / fc->fft_size;
    for (int k = fc->fft_size / 2; k < fc->fft_size; k++)
        freqs[k] = (k - fc->fft_size) * fc->fs / fc->fft_size;
}

/** Process a block of samples through the channelizer.
 *  Accumulates samples into FFT buffer. When buffer is full,
 *  performs FFT and outputs channelized data.
 *
 *  @param fc       Channelizer state
 *  @param input    Input IQ samples
 *  @param n        Number of input samples
 *  @param channels Output channel data (fft_size complex values)
 *  @return 1 if channel data ready, 0 if still buffering
 */
int fft_channelizer_process(fft_channelizer_t *fc, const iq_sample_t *input,
                            size_t n, iq_sample_t *channels) {
    if (!fc || !input || !channels) return 0;
    static int buf_pos = 0;

    for (size_t k = 0; k < n && buf_pos < fc->fft_size; k++) {
        fc->buffer[buf_pos] = input[k];
        buf_pos++;
    }

    if (buf_pos < fc->fft_size) return 0;

    /* Apply window */
    for (int i = 0; i < fc->fft_size; i++) {
        fc->fft_out[i].i = fc->buffer[i].i * fc->window[i];
        fc->fft_out[i].q = fc->buffer[i].q * fc->window[i];
    }

    /* FFT (reuse core FFT implementation) */
    extern int fft_forward(iq_sample_t *x, int n);
    fft_forward(fc->fft_out, fc->fft_size);

    /* Copy channel output */
    memcpy(channels, fc->fft_out, fc->fft_size * sizeof(iq_sample_t));

    buf_pos = 0;
    return 1;
}

/** Free channelizer resources. */
void fft_channelizer_free(fft_channelizer_t *fc) {
    if (!fc) return;
    free(fc->window);
    free(fc->buffer);
    free(fc->fft_out);
    free(fc);
}

/*============================================================================
 * L5: Polyphase Filter Bank Channelizer
 *
 * Superior to FFT channelizer: uses a prototype FIR filter to shape
 * each channel's frequency response independently.
 *
 * Architecture: M-path polyphase filter + M-point FFT.
 * Each path: decimate by M/D, then polyphase filter, then FFT.
 *
 * The prototype filter design determines:
 * - Passband ripple
 * - Stopband attenuation
 * - Transition bandwidth between adjacent channels
 *
 * Reference: Harris & Dickes "Polyphase Channelizer" (2000)
 *============================================================================*/

typedef struct {
    int             num_channels;  /**< Number of channels M */
    int             decimation;    /**< Decimation per channel D */
    polyphase_fir_t polyphase;     /**< Polyphase FIR filter */
    iq_sample_t    *fft_buffer;    /**< Buffer for FFT */
    iq_sample_t    *delay_input;   /**< Input delay buffer */
    int             delay_pos;
} polyphase_channelizer_t;

/* Forward declaration */
void polyphase_channelizer_free(polyphase_channelizer_t *pc);

/** Initialize polyphase channelizer.
 *  @param num_channels Number of channels (power of 2)
 *  @param proto_taps   Prototype FIR filter coefficients
 *  @param ntaps        Number of prototype taps
 *  @param decimation   Decimation factor (<= num_channels)
 */
polyphase_channelizer_t *polyphase_channelizer_init(
        int num_channels, const double *proto_taps, int ntaps, int decimation) {
    if (num_channels < 2 || ntaps < num_channels) return NULL;

    polyphase_channelizer_t *pc = (polyphase_channelizer_t *)
        malloc(sizeof(polyphase_channelizer_t));
    if (!pc) return NULL;
    memset(pc, 0, sizeof(*pc));

    pc->num_channels = num_channels;
    pc->decimation = decimation;
    pc->polyphase = polyphase_from_fir(proto_taps, ntaps, num_channels);
    pc->fft_buffer = (iq_sample_t *)calloc(num_channels, sizeof(iq_sample_t));
    pc->delay_input = (iq_sample_t *)calloc(num_channels, sizeof(iq_sample_t));

    if (!pc->fft_buffer || !pc->delay_input) {
        polyphase_channelizer_free(pc);
        return NULL;
    }
    return pc;
}

/** Process samples through polyphase channelizer.
 *  Returns number of channel outputs produced (0 or num_channels/decimation).
 */
int polyphase_channelizer_process(polyphase_channelizer_t *pc,
                                  const iq_sample_t *input, size_t n,
                                  iq_sample_t *channels) {
    if (!pc || !input || !channels) return 0;

    /* Accumulate input into delay buffer for polyphase processing */
    size_t copied = 0;
    while (copied < n && pc->delay_pos < pc->num_channels) {
        pc->delay_input[pc->delay_pos++] = input[copied++];
    }

    if (pc->delay_pos < pc->num_channels) return 0;

    /* Polyphase filtering + FFT */
    for (int m = 0; m < pc->num_channels; m++) {
        iq_sample_t sum = { 0.0, 0.0 };
        for (int k = 0; k < pc->polyphase.taps_per_phase; k++) {
            int idx = (pc->delay_pos - 1 - k * pc->num_channels - m);
            while (idx < 0) idx += pc->num_channels;
            idx = idx % pc->num_channels;
            double tap = pc->polyphase.polyphase[m][k];
            sum.i += pc->delay_input[idx].i * tap;
            sum.q += pc->delay_input[idx].q * tap;
        }
        pc->fft_buffer[m] = sum;
    }

    extern int fft_forward(iq_sample_t *x, int n);
    fft_forward(pc->fft_buffer, pc->num_channels);

    int out_count = pc->num_channels / pc->decimation;
    memcpy(channels, pc->fft_buffer, out_count * sizeof(iq_sample_t));

    pc->delay_pos = 0;
    return out_count;
}

void polyphase_channelizer_free(polyphase_channelizer_t *pc) {
    if (!pc) return;
    polyphase_free(&pc->polyphase);
    free(pc->fft_buffer);
    free(pc->delay_input);
    free(pc);
}

/*============================================================================
 * L5: Welch Power Spectral Density Estimation
 *
 * Welch's method reduces PSD variance by averaging multiple periodograms
 * from overlapping windowed segments.
 *
 * Overlap (typically 50%) recovers information lost by windowing.
 * Variance reduction: var(PSD) ~ var(periodogram) / K where K = num_segments
 *
 * Reference: Welch, P.D. "The Use of Fast Fourier Transform for the
 *            Estimation of Power Spectra" IEEE Trans. AU (1967)
 *============================================================================*/
int welch_psd(const iq_sample_t *samples, size_t n, double fs,
              int segment_len, int overlap, double *freqs, double *psd,
              int psd_len) {
    if (!samples || !freqs || !psd || n < (size_t)segment_len || psd_len < segment_len)
        return -1;

    /* Make segment_len power of 2 */
    int nfft = 1;
    while (nfft < segment_len) nfft <<= 1;
    int step = segment_len - overlap;
    if (step <= 0) step = segment_len / 2;

    /* Window */
    double *window = (double *)malloc(nfft * sizeof(double));
    if (!window) return -1;
    for (int i = 0; i < nfft; i++)
        window[i] = 0.5 * (1.0 - cos(2.0 * M_PI * i / (nfft - 1)));

    iq_sample_t *segment = (iq_sample_t *)calloc(nfft, sizeof(iq_sample_t));
    double *psd_accum = (double *)calloc(nfft, sizeof(double));
    if (!segment || !psd_accum) {
        free(window); free(segment); free(psd_accum);
        return -1;
    }

    int num_segments = 0;
    double window_power = 0.0;
    for (int i = 0; i < nfft; i++) window_power += window[i] * window[i];

    for (size_t start = 0; start + segment_len <= n; start += step) {
        /* Copy segment and apply window */
        for (int i = 0; i < segment_len; i++) {
            double w = (i < nfft) ? window[i] : 0.0;
            segment[i].i = samples[start + i].i * w;
            segment[i].q = samples[start + i].q * w;
        }

        extern int fft_forward(iq_sample_t *x, int n);
        fft_forward(segment, nfft);

        /* Accumulate power */
        for (int k = 0; k < nfft; k++) {
            double mag_sq = segment[k].i * segment[k].i +
                            segment[k].q * segment[k].q;
            psd_accum[k] += mag_sq;
        }
        num_segments++;
    }

    /* Normalize */
    double scale = 1.0 / (num_segments * fs * window_power);
    for (int k = 0; k < nfft; k++) {
        psd[k] = psd_accum[k] * scale;
    }

    /* Frequency axis (unnormalized, 0 to fs/2) */
    for (int k = 0; k < nfft / 2; k++)
        freqs[k] = k * fs / nfft;
    for (int k = nfft / 2; k < nfft; k++)
        freqs[k] = (k - nfft) * fs / nfft;

    free(window);
    free(segment);
    free(psd_accum);
    return nfft;
}

/*============================================================================
 * L6: Signal Detection via Energy Detection
 *
 * Simple radiometer: compares energy in band to threshold.
 * Probability of false alarm and detection are determined by
 * the threshold and the number of averaged samples.
 *
 * Reference: Urkowitz, H. "Energy Detection of Unknown Deterministic
 *            Signals" Proc. IEEE (1967)
 *============================================================================*/
int energy_detect(const iq_sample_t *samples, size_t n, double threshold,
                  double *energy) {
    if (!samples) return 0;
    double sum_sq = 0.0;
    for (size_t k = 0; k < n; k++)
        sum_sq += samples[k].i * samples[k].i + samples[k].q * samples[k].q;
    double avg_energy = sum_sq / n;
    if (energy) *energy = avg_energy;
    return (avg_energy > threshold) ? 1 : 0;
}

/*============================================================================
 * L7: Spectrum Sweep (scanning receiver)
 *
 * Sweeps across a frequency range by setting NCO frequency,
 * capturing a block, computing PSD, and advancing to next band.
 *
 * Applications: spectrum monitoring, interference hunting, SIGINT.
 *============================================================================*/
void spectrum_sweep_plan(double start_freq, double stop_freq, double bw_per_step,
                         double *freqs, int max_steps, int *num_steps) {
    if (!freqs || !num_steps) return;
    double range = stop_freq - start_freq;
    int steps = (int)(range / bw_per_step + 0.5) + 1;
    if (steps > max_steps) steps = max_steps;
    for (int i = 0; i < steps; i++)
        freqs[i] = start_freq + i * bw_per_step * 0.8; /* 80% overlap */
    *num_steps = steps;
}
