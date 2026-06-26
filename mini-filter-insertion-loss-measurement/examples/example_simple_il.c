/**
 * @file example_simple_il.c
 * @brief Example: Simple insertion loss measurement of a Butterworth BPF.
 *
 * Demonstrates the complete measurement pipeline for a simulated
 * 3rd-order Butterworth bandpass filter at 2.45 GHz (WiFi band).
 *
 * This is a L6 (Canonical Problems) example showing:
 *   - S-parameter sweep simulation
 *   - Full filter characterization
 *   - Specification comparison
 *   - Results reporting
 *
 * Compile: see Makefile targets
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "../include/filter_il_defs.h"
#include "../include/filter_il_theory.h"
#include "../include/filter_il_measure.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

int main(void) {
    printf("============================================================\n");
    printf("  Simple Filter Insertion Loss Measurement\n");
    printf("  Butterworth BPF @ 2.45 GHz, BW=100 MHz\n");
    printf("============================================================\n\n");

    /* Generate simulated S21 data for Butterworth BPF */
    int n_pts = 401;
    double f_start = 2.0e9;
    double f_stop = 3.0e9;
    double f_center = 2.45e9;
    double bw = 100e6;
    int order = 3;

    s_params_sweep_t sweep;
    sweep.freq_start_hz = f_start;
    sweep.freq_stop_hz = f_stop;
    sweep.num_points = n_pts;
    sweep.z0 = 50.0;
    sweep.freq_array_hz = (double*)malloc(n_pts * sizeof(double));
    sweep.s_data = (s_params_2port_t*)malloc(n_pts * sizeof(s_params_2port_t));

    if (!sweep.freq_array_hz || !sweep.s_data) {
        fprintf(stderr, "Memory allocation failed\n");
        return 1;
    }

    for (int i = 0; i < n_pts; i++) {
        double f = f_start + (f_stop - f_start) * i / (n_pts - 1);
        sweep.freq_array_hz[i] = f;

        /* BPF magnitude from lowpass prototype mapping */
        double w_norm = (f / f_center - f_center / f) * f_center / bw;
        double mag = 1.0 / sqrt(1.0 + pow(w_norm, 2.0 * order));
        double phase = -order * atan(w_norm);

        sweep.s_data[i].s21 = complex_make(mag * cos(phase), mag * sin(phase));
        sweep.s_data[i].s12 = sweep.s_data[i].s21;

        /* S11 from reflection: |S11|^2 = 1 - |S21|^2 for lossless */
        double s11_mag = sqrt(1.0 - mag * mag);
        sweep.s_data[i].s11 = complex_make(s11_mag, 0.0);
        sweep.s_data[i].s22 = sweep.s_data[i].s11;
    }

    /* Filter specification */
    filter_spec_t spec;
    memset(&spec, 0, sizeof(spec));
    spec.type = FILTER_TYPE_BUTTERWORTH;
    spec.order = order;
    spec.f_center_hz = f_center;
    spec.f_cutoff_low_hz = f_center - bw / 2;
    spec.f_cutoff_high_hz = f_center + bw / 2;
    spec.passband_ripple_db = 0.1;
    spec.stopband_attn_db = 30.0;
    spec.stopband_freq_hz = f_center + bw;
    spec.z_in_ohm = 50.0;
    spec.z_out_ohm = 50.0;

    /* Run full measurement */
    measurement_result_t result;
    if (measure_filter_full(&sweep, &spec, &result) != 0) {
        fprintf(stderr, "Measurement failed\n");
        free(sweep.freq_array_hz);
        free(sweep.s_data);
        return 1;
    }

    /* Report results */
    printf("Measurement Results:\n");
    printf("  Filter Type:         Butterworth (N=%d)\n", order);
    printf("  Center Frequency:    %.2f MHz\n", result.f_center_measured_hz / 1e6);
    printf("  3-dB Bandwidth:      %.2f MHz\n", result.bw_3db_hz / 1e6);
    printf("  Insertion Loss:      %.3f dB\n", result.insertion_loss_db);
    printf("  Return Loss (in):    %.1f dB\n", result.return_loss_input_db);
    printf("  Return Loss (out):   %.1f dB\n", result.return_loss_output_db);
    printf("  BW 30dB / BW 3dB:    %.2f\n", result.shape_factor_30_3);
    printf("  Loaded Q:            %.1f\n", result.quality_factor);
    printf("  Passband Ripple:     %.3f dB\n", result.passband_ripple_db);
    printf("  Stopband Attenuation: %.1f dB\n", result.stopband_attn_db);
    printf("  VSWR (in):           %.2f:1\n", result.vswr_input);
    printf("  Group Delay:         %.3f ns\n", result.group_delay_ns);
    printf("  GD Variation:        %.3f ns\n", result.group_delay_variation_ns);

    /* Compare to specification */
    int failures = compare_to_spec(&result, &spec);
    printf("\nSpecification Compliance:\n");
    if (failures == 0) {
        printf("  ALL CHECKS PASSED - filter meets specifications.\n");
    } else {
        printf("  FAILURES DETECTED (mask: 0x%02X)\n", failures);
        if (failures & (1 << 0)) printf("    - IL too high\n");
        if (failures & (1 << 1)) printf("    - Return loss insufficient\n");
        if (failures & (1 << 2)) printf("    - Bandwidth out of spec\n");
        if (failures & (1 << 3)) printf("    - Passband ripple too high\n");
        if (failures & (1 << 4)) printf("    - Stopband attenuation too low\n");
        if (failures & (1 << 5)) printf("    - Group delay variation too high\n");
        if (failures & (1 << 6)) printf("    - VSWR too high\n");
    }

    /* Cleanup */
    free(sweep.freq_array_hz);
    free(sweep.s_data);

    return 0;
}
