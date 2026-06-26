/**
 * @file example_vna_calibration.c
 * @brief Example: VNA SOLT calibration and error correction applied to filter measurement.
 *
 * Demonstrates:
 *   - Calibration kit definition (simplified Keysight 85052B 3.5mm)
 *   - One-port SOL calibration
 *   - Full 2-port SOLT calibration
 *   - Applying 12-term error correction to a filter sweep
 *   - Calibration quality assessment
 *
 * L6 Canonical Problem: Calibrating a VNA with SOLT standards.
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
#include "../include/filter_il_calibrate.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* Simplified 85052B 3.5mm calibration kit definition */
static void define_cal_kit(cal_kit_t *kit) {
    memset(kit, 0, sizeof(cal_kit_t));
    strncpy(kit->kit_name, "Keysight 85052B (simplified)", 63);
    strncpy(kit->connector_type, "3.5 mm", 31);
    kit->max_freq_hz = 26.5e9;
    kit->min_freq_hz = 45e6;

    /* OPEN: 3.5mm female */
    kit->open_std.type = CAL_STD_OPEN;
    strncpy(kit->open_std.label, "3.5mm OPEN", 31);
    kit->open_std.delay_ps = 29.243;
    kit->open_std.z0_ohm = 50.0;
    kit->open_std.loss_db_per_sqrt_ghz = 2.2;
    kit->open_std.c0_ff = 49.433;
    kit->open_std.c1_ff_per_ghz = -310.13;
    kit->open_std.c2_ff_per_ghz2 = 23.176;
    kit->open_std.c3_ff_per_ghz3 = -0.1596;

    /* SHORT: 3.5mm female */
    kit->short_std.type = CAL_STD_SHORT;
    strncpy(kit->short_std.label, "3.5mm SHORT", 31);
    kit->short_std.delay_ps = 31.785;
    kit->short_std.z0_ohm = 50.0;
    kit->short_std.loss_db_per_sqrt_ghz = 2.36;
    kit->short_std.l0_ph = 2.0765;
    kit->short_std.l1_ph_per_ghz = -108.54;
    kit->short_std.l2_ph_per_ghz2 = 8.113;
    kit->short_std.l3_ph_per_ghz3 = -0.055;

    /* LOAD: 3.5mm broadband */
    kit->load_std.type = CAL_STD_LOAD;
    strncpy(kit->load_std.label, "3.5mm LOAD", 31);
    kit->load_std.delay_ps = 0.0;
    kit->load_std.z0_ohm = 50.0;
    kit->load_std.r_dc_ohm = 50.0;
    kit->load_std.r_rf_ohm = 50.1;

    /* THRU */
    kit->thru_std.type = CAL_STD_THRU;
    strncpy(kit->thru_std.label, "3.5mm THRU", 31);
    kit->thru_std.delay_ps = 0.0;
    kit->thru_std.z0_ohm = 50.0;
}

int main(void) {
    printf("============================================================\n");
    printf("  VNA SOLT Calibration and Error Correction\n");
    printf("============================================================\n\n");

    cal_kit_t kit;
    define_cal_kit(&kit);
    printf("Calibration Kit: %s\n", kit.kit_name);
    printf("Connector:       %s\n", kit.connector_type);
    printf("Frequency range: %.0f MHz - %.1f GHz\n\n",
           kit.min_freq_hz / 1e6, kit.max_freq_hz / 1e9);

    /* Simulate calibration at 2.45 GHz */
    double cal_freq = 2.45e9;
    printf("--- Calibration at %.2f GHz ---\n", cal_freq / 1e9);

    /* Ideal standard reflection coefficients */
    complex_t ga_open, ga_short, ga_load;
    compute_cal_standard_gamma(&kit.open_std, cal_freq, &ga_open);
    compute_cal_standard_gamma(&kit.short_std, cal_freq, &ga_short);
    compute_cal_standard_gamma(&kit.load_std, cal_freq, &ga_load);

    printf("Actual Gamma(OPEN):  %.4f + j%.4f\n", ga_open.re, ga_open.im);
    printf("Actual Gamma(SHORT): %.4f + j%.4f\n", ga_short.re, ga_short.im);
    printf("Actual Gamma(LOAD):  %.4f + j%.4f\n\n", ga_load.re, ga_load.im);

    /* Simulate raw measurements with some error */
    s_params_2port_t meas_open, meas_short, meas_load, meas_thru;
    memset(&meas_open, 0, sizeof(meas_open));
    memset(&meas_short, 0, sizeof(meas_short));
    memset(&meas_load, 0, sizeof(meas_load));
    memset(&meas_thru, 0, sizeof(meas_thru));

    /* Add small directivity error: S11 of load is not exactly 0 */
    meas_open.s11 = ga_open;
    meas_short.s11 = ga_short;
    meas_load.s11 = complex_make(0.003, -0.001); /* Small residual */
    meas_load.s22 = complex_make(0.002, 0.001);

    /* Thru with slight loss and reflection */
    meas_thru.s11 = complex_make(0.005, 0.002);
    meas_thru.s21 = complex_make(0.995, -0.005);
    meas_thru.s12 = complex_make(0.995, -0.005);
    meas_thru.s22 = complex_make(0.004, 0.001);

    /* Also set S22 for OSL */
    meas_open.s22 = ga_open;
    meas_short.s22 = ga_short;

    /* Perform SOLT calibration */
    error_box_12term_t errors;
    if (calibrate_solt_full(&meas_open, &meas_short, &meas_load, &meas_thru,
                            &kit, cal_freq, &errors) == 0) {
        printf("--- SOLT Calibration Results ---\n");
        printf("EDF (directivity):  %.6f + j%.6f\n", errors.edf.re, errors.edf.im);
        printf("ESF (source match): %.6f + j%.6f\n", errors.esf.re, errors.esf.im);
        printf("ERF (ref tracking): %.6f + j%.6f\n", errors.erf.re, errors.erf.im);
        printf("ELF (load match):   %.6f + j%.6f\n", errors.elf.re, errors.elf.im);
        printf("ETF (trans track):  %.6f + j%.6f\n", errors.etf.re, errors.etf.im);
        printf("EXF (crosstalk):    %.6f + j%.6f\n\n", errors.exf.re, errors.exf.im);

        /* Verify calibration: correct the same Thru measurement */
        s_params_2port_t corrected_thru;
        if (apply_12term_correction(&meas_thru, &errors, &corrected_thru) == 0) {
            printf("--- Calibration Verification ---\n");
            printf("Corrected Thru S21: %.4f + j%.4f (mag=%.4f)\n",
                   corrected_thru.s21.re, corrected_thru.s21.im,
                   complex_mag(&corrected_thru.s21));
            printf("Corrected Thru S11: %.4f + j%.4f (mag=%.4f)\n",
                   corrected_thru.s11.re, corrected_thru.s11.im,
                   complex_mag(&corrected_thru.s11));

            double score = calibration_quality_score(&corrected_thru);
            printf("Calibration Quality Score: %.1f / 100\n", score);

            double load_res = calibration_residual_load(&corrected_thru);
            printf("Load residual: %.1f dB\n", load_res);
        }
    } else {
        printf("Calibration FAILED (singular system)\n");
    }

    /* Demonstrate 12-term error correction with a simulated DUT sweep */
    printf("\n--- Applying Correction to Filter Sweep ---\n");

    int n_pts = 101;
    s_params_sweep_t raw_sweep, corr_sweep;
    raw_sweep.freq_start_hz = 2.0e9;
    raw_sweep.freq_stop_hz = 3.0e9;
    raw_sweep.num_points = n_pts;
    raw_sweep.z0 = 50.0;
    raw_sweep.freq_array_hz = (double*)malloc(n_pts * sizeof(double));
    raw_sweep.s_data = (s_params_2port_t*)malloc(n_pts * sizeof(s_params_2port_t));
    corr_sweep = raw_sweep;
    corr_sweep.s_data = (s_params_2port_t*)malloc(n_pts * sizeof(s_params_2port_t));

    if (!raw_sweep.freq_array_hz || !raw_sweep.s_data || !corr_sweep.s_data) {
        fprintf(stderr, "Memory error\n");
        return 1;
    }

    /* Simulate raw (uncorrected) sweep with ripple from mismatch */
    for (int i = 0; i < n_pts; i++) {
        double f = 2.0e9 + (double)i * 1e9 / (n_pts - 1);
        raw_sweep.freq_array_hz[i] = f;

        double w = (f / 2.45e9 - 2.45e9 / f) * 2.45e9 / 100e6;
        double mag_s21 = 1.0 / sqrt(1.0 + pow(w, 6.0));
        /* Add ripple from mismatch (simulated raw measurement) */
        double ripple = 1.0 + 0.03 * sin(2.0 * M_PI * (f - 2e9) / 0.2e9);
        mag_s21 *= ripple;

        raw_sweep.s_data[i].s21 = complex_make(mag_s21, 0.0);
        raw_sweep.s_data[i].s11 = complex_make(0.05 * ripple, 0.0);
        raw_sweep.s_data[i].s12 = complex_make(0.0, 0.0);
        raw_sweep.s_data[i].s22 = complex_make(0.03 * ripple, 0.0);
        corr_sweep.freq_array_hz[i] = f;
    }

    /* Apply correction (simplified: same errors at all frequencies) */
    error_box_12term_t errors_array[101];
    for (int i = 0; i < n_pts; i++) errors_array[i] = errors;

    if (apply_12term_correction_sweep(&raw_sweep, errors_array, &corr_sweep) == 0) {
        /* Compare raw vs corrected at center */
        int idx_center = find_freq_index(&raw_sweep, cal_freq);
        if (idx_center >= 0) {
            double raw_il = s21_to_il_db(&raw_sweep.s_data[idx_center].s21);
            double corr_il = s21_to_il_db(&corr_sweep.s_data[idx_center].s21);
            printf("Raw IL at %.3f GHz:    %.3f dB\n", cal_freq / 1e9, raw_il);
            printf("Corrected IL:           %.3f dB\n", corr_il);
            printf("Correction applied:     %.3f dB\n", corr_il - raw_il);
        }
    }

    /* Cleanup */
    free(raw_sweep.freq_array_hz);
    free(raw_sweep.s_data);
    free(corr_sweep.s_data);

    return 0;
}
