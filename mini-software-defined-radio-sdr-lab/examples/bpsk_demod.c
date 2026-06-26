/**
 * @file    bpsk_demod.c
 * @brief   BPSK Demodulation with Costas Loop (L6)
 *
 * Demonstrates BPSK demodulation with carrier recovery via Costas loop.
 * Generates a BPSK signal with carrier frequency offset, then uses
 * the Costas loop to recover the carrier and demodulate symbols.
 *
 * Reference: Costas, J.P. "Synchronous Communications" Proc. IRE (1956)
 *
 * Build: make examples
 * Run:   ./examples/bpsk_demod
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "sdr_demod.h"

int main(void) {
    printf("=== BPSK Demodulation with Costas Loop ===\n\n");

    double fs = 1e6;            /* 1 MHz sample rate */
    double symbol_rate = 100e3; /* 100 ksps */
    double carrier_offset = 500.0; /* 500 Hz carrier offset */
    int sps = (int)(fs / symbol_rate); /* samples per symbol */
    int num_symbols = 1000;
    size_t N = num_symbols * sps;

    /* Generate random BPSK symbols */
    int *symbols = (int *)malloc(num_symbols * sizeof(int));
    iq_sample_t *bpsk_signal = (iq_sample_t *)malloc(N * sizeof(iq_sample_t));
    if (!symbols || !bpsk_signal) {
        fprintf(stderr, "malloc failed\n"); return 1;
    }

    srand(42);
    for (int i = 0; i < num_symbols; i++)
        symbols[i] = (rand() % 2) ? 1 : -1;

    /* Generate BPSK waveform with carrier offset */
    double phase = 0.0;
    for (size_t n = 0; n < N; n++) {
        int sym_idx = n / sps;
        double sym = (sym_idx < num_symbols) ? symbols[sym_idx] : 0.0;
        /* Carrier with frequency offset and modulation */
        phase += 2.0 * M_PI * carrier_offset / fs;
        if (phase > M_PI) phase -= 2.0 * M_PI;
        bpsk_signal[n].i = sym * cos(phase + 0.3); /* +0.3 rad phase offset */
        bpsk_signal[n].q = sym * sin(phase + 0.3);
    }

    /* Costas Loop Demodulation */
    costas_bpsk_t costas;
    costas_bpsk_init(&costas, fs, 500.0); /* 500 Hz loop BW */

    double *demod_output = (double *)malloc(N * sizeof(double));
    int correct = 0, total = 0;

    for (size_t n = 0; n < N; n++) {
        double demod;
        costas_bpsk_update(&costas, bpsk_signal[n], &demod);
        demod_output[n] = demod;

        /* Sample at symbol center */
        if (n % sps == sps / 2 && n / sps < (size_t)num_symbols) {
            int decided = bpsk_decide(demod);
            if (decided == symbols[n / sps] || decided == -symbols[n / sps])
                correct++; /* Costas has 180-degree ambiguity */
            total++;
        }
    }

    printf("Configuration:\n");
    printf("  Sample rate:     %.0f Hz\n", fs);
    printf("  Symbol rate:     %.0f Hz\n", symbol_rate);
    printf("  Carrier offset:  %.0f Hz\n", carrier_offset);
    printf("  Modulation:      BPSK\n");
    printf("  Symbols:          %d\n", num_symbols);
    printf("\nResults:\n");
    printf("  Costas lock:     %.6f rad freq est\n", costas.nco_freq);
    printf("  Symbol errors:   %d/%d\n", total - correct, total);
    printf("  BER:             %.4f\n",
           (total > 0) ? (double)(total - correct) / total : 0.0);
    printf("  NCO phase:       %.3f rad\n", costas.nco_phase);

    free(symbols);
    free(bpsk_signal);
    free(demod_output);
    printf("\nBPSK demodulation example complete.\n");
    return 0;
}
