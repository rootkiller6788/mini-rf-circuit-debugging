/**
 * @file example_filter_characterize.c
 * @brief Example: Complete filter characterization with uncertainty budget.
 *
 * Demonstrates:
 *   - Simulating a Chebyshev bandpass filter response
 *   - Adding measurement noise and mismatch effects
 *   - Full measurement pipeline extraction
 *   - Building an uncertainty budget
 *   - Monte Carlo uncertainty propagation
 *   - Comparison of multiple filter types
 *
 * L6 Canonical Problem: Characterizing an unknown bandpass filter.
 * L7 Application: Uncertainty analysis for 5G NR n78 band (3.3-3.8 GHz) filter.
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

/* Forward declarations for filter_il_uncertainty.c */
int build_filter_il_uncertainty_budget(double freq_hz,
    const measurement_setup_t *setup, const s_params_2port_t *dut,
    double cal_residual_db, uncertainty_budget_t *budget);
int uncertainty_budget_report(const uncertainty_budget_t *budget,
    char *buffer, size_t buf_size);
int monte_carlo_il_uncertainty(const uncertainty_budget_t *budget,
    double nominal_il_db, int num_trials,
    double *mean_il_db, double *std_il_db);

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* Simulate a Chebyshev bandpass filter with measurement imperfections */
static void simulate_filter_sweep(s_params_sweep_t *sweep,
                                  double f_start, double f_stop, int n_pts,
                                  double f_center, double bw, int order,
                                  double ripple_db, double noise_level) {
    sweep->freq_start_hz = f_start;
    sweep->freq_stop_hz = f_stop;
    sweep->num_points = n_pts;
    sweep->z0 = 50.0;

    for (int i = 0; i < n_pts; i++) {
        double f = f_start + (f_stop - f_start) * i / (n_pts - 1);
        sweep->freq_array_hz[i] = f;

        /* Chebyshev BPF: map from LPF prototype */
        double eps = sqrt(pow(10.0, ripple_db / 10.0) - 1.0);
        double w_norm = (f / f_center - f_center / f) * f_center / bw;
        double tn = chebyshev_polynomial(order, w_norm);
        double mag = 1.0 / sqrt(1.0 + eps * eps * tn * tn);
        double phase = -atan(eps * tn);

        /* Add noise */
        double noise_re = noise_level * ((double)rand() / RAND_MAX - 0.5);
        double noise_im = noise_level * ((double)rand() / RAND_MAX - 0.5);

        sweep->s_data[i].s21 = complex_make(mag * cos(phase) + noise_re,
                                            mag * sin(phase) + noise_im);
        sweep->s_data[i].s12 = sweep->s_data[i].s21;

        /* S11: reflection from mismatch */
        double s11_mag = sqrt(fmax(0.0, 1.0 - mag * mag));
        sweep->s_data[i].s11 = complex_make(s11_mag * 0.8, s11_mag * 0.2);
        sweep->s_data[i].s22 = complex_make(s11_mag * 0.7, s11_mag * 0.3);
    }
}

int main(void) {
    printf("============================================================\n");
    printf("  Complete Filter Characterization\n");
    printf("  5G NR n78 Band Filter (3.3-3.8 GHz)\n");
    printf("============================================================\n\n");

    srand(12345);

    /* Create sweep data */
    int n_pts = 501;
    s_params_sweep_t sweep;
    sweep.freq_array_hz = (double*)malloc(n_pts * sizeof(double));
    sweep.s_data = (s_params_2port_t*)malloc(n_pts * sizeof(s_params_2port_t));

    if (!sweep.freq_array_hz || !sweep.s_data) {
        fprintf(stderr, "Memory allocation error\n");
        return 1;
    }

    /* 5G NR n78: 3.3-3.8 GHz, 500 MHz bandwidth */
    simulate_filter_sweep(&sweep, 3.0e9, 4.1e9, n_pts,
                          3.55e9, 500e6, 5, 0.1, 0.002);

    /* Filter specification */
    filter_spec_t spec;
    memset(&spec, 0, sizeof(spec));
    spec.type = FILTER_TYPE_CHEBYSHEV_I;
    spec.order = 5;
    spec.f_center_hz = 3.55e9;
    spec.f_cutoff_low_hz = 3.3e9;
    spec.f_cutoff_high_hz = 3.8e9;
    spec.passband_ripple_db = 0.1;
    spec.stopband_attn_db = 40.0;
    spec.stopband_freq_hz = 4.0e9;
    spec.z_in_ohm = 50.0;
    spec.z_out_ohm = 50.0;
    spec.group_delay_ns = 5.0;

    /* Run measurement */
    measurement_result_t result;
    if (measure_filter_full(&sweep, &spec, &result) != 0) {
        fprintf(stderr, "Measurement pipeline failed\n");
        free(sweep.freq_array_hz);
        free(sweep.s_data);
        return 1;
    }

    /* Print results */
    printf("--- Measurement Results ---\n");
    printf("Filter Type:            Chebyshev Type I, N=%d\n", spec.order);
    printf("Design Center:          %.3f GHz\n", spec.f_center_hz / 1e9);
    printf("Measured Center:        %.3f GHz\n", result.f_center_measured_hz / 1e9);
    printf("3-dB Bandwidth:         %.1f MHz\n", result.bw_3db_hz / 1e6);
    printf("30-dB Bandwidth:        %.1f MHz\n", result.bw_30db_hz / 1e6);
    printf("60-dB Bandwidth:        %.1f MHz\n", result.bw_60db_hz / 1e6);
    printf("Shape Factor 30/3:      %.2f\n", result.shape_factor_30_3);
    printf("Shape Factor 60/3:      %.2f\n", result.shape_factor_60_3);
    printf("Insertion Loss:         %.3f dB\n", result.insertion_loss_db);
    printf("Return Loss (input):    %.1f dB\n", result.return_loss_input_db);
    printf("Return Loss (output):   %.1f dB\n", result.return_loss_output_db);
    printf("Passband Ripple:        %.4f dB\n", result.passband_ripple_db);
    printf("Stopband Attenuation:   %.1f dB\n", result.stopband_attn_db);
    printf("Loaded Q:               %.1f\n", result.quality_factor);
    printf("VSWR (input):           %.2f:1\n", result.vswr_input);
    printf("VSWR (output):          %.2f:1\n", result.vswr_output);
    printf("Insertion Phase:        %.1f deg\n", result.insertion_phase_deg);
    printf("Phase Linearity RMS:    %.2f deg\n", result.phase_linearity_deg);
    printf("Group Delay (avg):      %.3f ns\n", result.group_delay_ns);
    printf("GD Variation (pk-pk):   %.3f ns\n", result.group_delay_variation_ns);

    /* Specification comparison */
    int failures = compare_to_spec(&result, &spec);
    printf("\n--- Specification Compliance ---\n");
    printf("Failures detected: %d\n", failures);
    printf("%s\n", failures == 0 ? "FILTER PASSES SPECIFICATION" : "FILTER FAILS SPECIFICATION");

    /* Uncertainty analysis */
    printf("\n--- Uncertainty Budget ---\n");
    measurement_setup_t setup;
    memset(&setup, 0, sizeof(setup));
    setup.freq_start_hz = 3.0e9;
    setup.freq_stop_hz = 4.1e9;
    setup.num_points = 501;
    setup.if_bandwidth_hz = 10000.0;
    setup.num_averages = 16;
    setup.source_power_dbm = -10.0;

    uncertainty_budget_t budget;
    if (build_filter_il_uncertainty_budget(spec.f_center_hz, &setup,
                                            &sweep.s_data[n_pts/2],
                                            0.05, &budget) == 0) {
        printf("Combined std uncertainty u_c: %.4f dB\n",
               budget.combined_std_uncertainty_db);
        printf("Effective DOF nu_eff:        %.0f\n", budget.effective_dof);
        printf("Coverage factor k:           %.2f\n", budget.coverage_factor);
        printf("Expanded uncertainty U95:    %.4f dB\n",
               budget.expanded_uncertainty_db);

        /* Full report */
        char report_buf[2048];
        if (uncertainty_budget_report(&budget, report_buf, sizeof(report_buf)) > 0) {
            printf("\n%s", report_buf);
        }

        printf("\nFinal result: IL = %.3f +/- %.4f dB (95%% confidence)\n",
               result.insertion_loss_db, budget.expanded_uncertainty_db);
    }

    /* Monte Carlo verification */
    printf("\n--- Monte Carlo Uncertainty (5000 trials) ---\n");
    double mc_mean, mc_std;
    if (monte_carlo_il_uncertainty(&budget, result.insertion_loss_db,
                                   5000, &mc_mean, &mc_std) == 0) {
        printf("MC mean IL:         %.3f dB\n", mc_mean);
        printf("MC std deviation:   %.4f dB\n", mc_std);
        printf("MC expanded (k=2):  %.4f dB\n", mc_std * 2.0);
    }

    /* Compare filter types at normalized frequency */
    printf("\n--- Filter Type Comparison at f/fc=1.5 ---\n");
    double fc = 3.55e9;
    double ftest = fc * 1.5;
    printf("Butterworth (N=5):   %.1f dB\n",
           butterworth_lpf_il_db(ftest, fc, 5));
    printf("Chebyshev 0.1dB (N=5): %.1f dB\n",
           chebyshev1_lpf_il_db(ftest, fc, 5, 0.1));
    printf("Chebyshev 0.5dB (N=5): %.1f dB\n",
           chebyshev1_lpf_il_db(ftest, fc, 5, 0.5));

    /* Estimate filter order from slope */
    int est_order = estimate_filter_order_from_slope(&sweep,
                                                      result.f_high_3db_hz,
                                                      4.0e9);
    printf("\nEstimated filter order from roll-off: N=%d\n", est_order);

    /* Cleanup */
    free(sweep.freq_array_hz);
    free(sweep.s_data);

    return 0;
}
