/**
 * @file    fm_demod.c
 * @brief   FM Radio Demodulation Example (L6/L7)
 *
 * Demonstrates FM demodulation from IQ samples.
 * Simulates an FM signal with 75 kHz deviation (broadcast FM standard),
 * applies FM discrimination, and outputs the recovered audio.
 *
 * Reference: Tretter, S. "FM Demodulation Using Digital Techniques" (2001)
 *
 * Build: make examples
 * Run:   ./examples/fm_demod
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "sdr_demod.h"

int main(void) {
    printf("=== FM Demodulation Example ===\n");
    printf("Simulating FM broadcast signal...\n\n");

    double fs = 250e3;         /* 250 kHz sample rate */
    double carrier_freq = 0.0; /* Baseband IQ (already downconverted) */
    double max_dev = 75e3;     /* FM broadcast max deviation */
    double duration = 0.01;    /* 10 ms */
    size_t N = (size_t)(fs * duration);

    /* Generate a test message: 1 kHz sine wave */
    double msg_freq = 1000.0;
    iq_sample_t *fm_signal = (iq_sample_t *)malloc(N * sizeof(iq_sample_t));
    if (!fm_signal) { fprintf(stderr, "malloc failed\n"); return 1; }

    for (size_t n = 0; n < N; n++) {
        double t = n / fs;
        double message = sin(2.0 * M_PI * msg_freq * t);
        /* FM: phase = 2*pi * integral(f_dev * message) */
        double phase = 2.0 * M_PI * max_dev / msg_freq * (-cos(2.0 * M_PI * msg_freq * t));
        fm_signal[n].i = cos(phase);
        fm_signal[n].q = sin(phase);
    }

    /* FM Demodulation */
    fm_demod_t demod;
    fm_demod_init(&demod, fs, max_dev);

    double *recovered = (double *)malloc(N * sizeof(double));
    if (!recovered) { free(fm_signal); return 1; }

    for (size_t n = 0; n < N; n++) {
        recovered[n] = fm_demodulate(&demod, fm_signal[n]);
    }

    /* Analyze recovered signal */
    double max_val = 0.0;
    for (size_t n = N / 4; n < N; n++) { /* Skip startup transient */
        if (fabs(recovered[n]) > max_val) max_val = fabs(recovered[n]);
    }

    printf("Results:\n");
    printf("  Sample rate:    %.0f Hz\n", fs);
    printf("  Message freq:   %.0f Hz\n", msg_freq);
    printf("  FM deviation:   %.0f Hz\n", max_dev);
    printf("  Samples:        %zu\n", N);
    printf("  Recovered peak: %.3f Hz (expected: %.0f Hz)\n",
           max_val, max_dev);
    printf("  Demod accuracy: %.1f%%\n",
           100.0 * (1.0 - fabs(max_val - max_dev) / max_dev));

    free(fm_signal);
    free(recovered);
    printf("\nFM demodulation example complete.\n");
    return 0;
}
