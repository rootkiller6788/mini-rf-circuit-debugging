/**
 * @file    spectrum_scan.c
 * @brief   Spectrum Scanner / Waterfall Example (L7: Application)
 *
 * Simulates a spectrum scanning receiver: sweeps across a frequency
 * range, captures IQ data at each step, computes PSD, and reports
 * detected signals.
 *
 * Application: spectrum monitoring, interference detection, SIGINT.
 * Real-world equivalents: RTL-SDR spectrum scanner, HackRF sweep.
 *
 * Build: make examples
 * Run:   ./examples/spectrum_scan
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "sdr_defs.h"

int main(void) {
    printf("=== SDR Spectrum Scanner ===\n");
    printf("Simulating spectrum sweep from 88 MHz to 108 MHz (FM band)\n\n");

    double start_freq = 88e6;
    double stop_freq  = 108e6;
    double step_bw    = 2e6;    /* 2 MHz per step */
    double fs         = 2.4e6;  /* 2.4 MSPS */
    size_t fft_size   = 1024;
    double noise_floor = -100.0; /* dBm */

    int num_steps = (int)((stop_freq - start_freq) / (step_bw * 0.75)) + 1;

    /* Simulated FM station frequencies */
    double stations[] = { 88.5e6, 90.1e6, 92.3e6, 94.7e6, 96.9e6,
                          98.5e6, 101.1e6, 103.5e6, 105.7e6, 107.9e6 };
    int num_stations = 10;
    double station_power[] = { -50, -55, -48, -60, -52, -58, -45, -62, -57, -53 };

    printf("Scanning %d steps from %.1f to %.1f MHz...\n\n",
           num_steps, start_freq / 1e6, stop_freq / 1e6);
    printf("%-12s %-10s %-10s %s\n", "Freq (MHz)", "Power(dBm)", "SNR(dB)", "Station?");
    printf("------------------------------------------------\n");

    int detected = 0;

    for (int step = 0; step < num_steps; step++) {
        double center = start_freq + step * step_bw * 0.75;
        if (center > stop_freq) break;

        /* Simulate spectrum at this center frequency */
        iq_sample_t *buffer = (iq_sample_t *)malloc(fft_size * sizeof(iq_sample_t));
        double *freqs = (double *)malloc(fft_size * sizeof(double));
        double *psd = (double *)malloc(fft_size * sizeof(double));
        if (!buffer || !freqs || !psd) { fprintf(stderr, "malloc fail\n"); return 1; }

        /* Fill with noise + any station signals */
        iq_zero_buffer(buffer, fft_size);

        for (int s = 0; s < num_stations; s++) {
            if (fabs(stations[s] - center) < step_bw * 0.6) {
                double freq_offset = stations[s] - center;
                double power_linear = pow(10.0, station_power[s] / 10.0);
                double amp = sqrt(power_linear);
                /* Add station signal to buffer */
                iq_sample_t tone_buf[1024];
                iq_generate_tone(tone_buf, fft_size, fs, freq_offset, amp, 0.0);
                for (size_t k = 0; k < fft_size && k < 1024; k++) {
                    buffer[k] = iq_add(buffer[k], tone_buf[k]);
                }
            }
        }

        /* Compute PSD */
        compute_psd(buffer, fft_size, fs, freqs, psd, fft_size);

        /* Find peak */
        double peak_freq, peak_power;
        detect_peak(psd, freqs, fft_size, &peak_freq, &peak_power);

        /* Convert to dBm */
        double peak_dbm = 10.0 * log10(peak_power + 1e-15) - 30.0;
        double actual_freq = center + peak_freq;
        double snr = peak_dbm - noise_floor;

        /* Check against known stations */
        const char *label = "";
        for (int s = 0; s < num_stations; s++) {
            if (fabs(actual_freq - stations[s]) < 50e3 && peak_dbm > -90) {
                label = "DETECTED";
                detected++;
                break;
            }
        }

        printf("%-12.3f %-10.1f %-10.1f %s\n",
               actual_freq / 1e6, peak_dbm, snr, label);

        free(buffer); free(freqs); free(psd);
    }

    printf("\nDetected %d/%d stations\n", detected, num_stations);
    printf("Spectrum scan complete.\n");
    return 0;
}
