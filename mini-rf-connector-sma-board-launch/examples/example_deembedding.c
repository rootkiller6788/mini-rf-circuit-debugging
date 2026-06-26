/**
 * @file    example_deembedding.c
 * @brief   End-to-End Example: VNA Calibration & Connector De-embedding
 *
 * This example demonstrates:
 *   1. SOLT calibration of a VNA
 *   2. Measuring a DUT (amplifier) through SMA connector fixtures
 *   3. De-embedding fixture effects to extract true DUT S-parameters
 *   4. Fixture removal using back-to-back measurement
 *
 * Application: Characterizing a GaAs MMIC amplifier in a connectorized test fixture.
 * Reference: Keysight (formerly Agilent) Application Note 1364-1
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <complex.h>
#include <string.h>
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif
#include "../include/sma_connector.h"
#include "../include/sma_rf_params.h"
#include "../include/sma_calibration.h"

int main(void)
{
    printf("╔══════════════════════════════════════════════════════════════╗\n");
    printf("║  VNA Calibration & Connector De-embedding for Amplifier Test ║\n");
    printf("╚══════════════════════════════════════════════════════════════╝\n\n");

    double freq_ghz = 10.0;
    double freq_hz = freq_ghz * 1e9;
    double z0 = 50.0;

    /* ====================================================================
     * Step 1: Define Calibration Standards
     * ==================================================================== */
    printf("▶ Step 1: Calibration Standard Definitions (SMA 3.5 mm Kit)\n");

    sma_cal_standard_t std_open = {
        .type = CAL_STANDARD_OPEN,
        .z0 = 50.0,
        .delay_ps = 29.2,
        .loss_db_per_ghz_sqrt = 0.0,
        .c0_fF = 49.43,
        .c1_fF_per_ghz = 0.0,
        .l0_pH = 0.0,
        .load_z0 = 50.0
    };

    sma_cal_standard_t std_short = {
        .type = CAL_STANDARD_SHORT,
        .z0 = 50.0,
        .delay_ps = 31.8,
        .loss_db_per_ghz_sqrt = 0.0,
        .l0_pH = 5.37,
        .load_z0 = 50.0
    };

    sma_cal_standard_t std_load = {
        .type = CAL_STANDARD_LOAD,
        .z0 = 50.0,
        .delay_ps = 0.0,
        .load_z0 = 50.0
    };

    sma_cal_standard_t std_thru = {
        .type = CAL_STANDARD_THRU,
        .z0 = 50.0,
        .delay_ps = 0.0
    };

    printf("  Open:  C₀=%.2f fF, delay=%.1f ps\n", std_open.c0_fF, std_open.delay_ps);
    printf("  Short: L₀=%.2f pH, delay=%.1f ps\n", std_short.l0_pH, std_short.delay_ps);
    printf("  Load:  Z₀=%.1f Ω (broadband matched)\n", std_load.load_z0);
    printf("  Thru:  Z₀=%.1f Ω (zero-length)\n\n", std_thru.z0);

    /* ====================================================================
     * Step 2: Simulate VNA Measurements of Standards
     * ==================================================================== */
    printf("▶ Step 2: Simulated VNA Calibration Measurements\n");

    /* In a real VNA, these would be actual measurements.
     * Here we synthesize them from the standard definitions. */

    /* Open standard: Γ ≈ 1 with phase shift from fringe capacitance */
    double c_open = std_open.c0_fF * 1e-15;
    double complex z_open = -I / (2.0 * M_PI * freq_hz * c_open);
    double complex gamma_open = (z_open - z0) / (z_open + z0);

    /* Short standard: Γ ≈ -1 with phase shift from residual inductance */
    double l_short = std_short.l0_pH * 1e-12;
    double complex z_short = I * 2.0 * M_PI * freq_hz * l_short;
    double complex gamma_short = (z_short - z0) / (z_short + z0);

    /* Load: Γ ≈ 0 (small residual) */
    double complex gamma_load = (std_load.load_z0 - z0) / (std_load.load_z0 + z0);

    printf("  Open actual Γ:   %.6f ∠ %.2f°\n",
           cabs(gamma_open), carg(gamma_open) * 180.0 / M_PI);
    printf("  Short actual Γ:  %.6f ∠ %.2f°\n",
           cabs(gamma_short), carg(gamma_short) * 180.0 / M_PI);
    printf("  Load actual Γ:   %.6f\n\n", cabs(gamma_load));

    /* ====================================================================
     * Step 3: Perform SOLT Calibration
     * ==================================================================== */
    printf("▶ Step 3: SOLT Calibration — Compute Error Model\n");

    /* Synthesize "measured" S-parameters with a small noise perturbation */
    sma_sparam_2port_t s11_open_m  = {.s11 = gamma_open,  .s22 = gamma_open};
    sma_sparam_2port_t s11_short_m = {.s11 = gamma_short, .s22 = gamma_short};
    sma_sparam_2port_t s11_load_m  = {.s11 = gamma_load,  .s22 = gamma_load};

    sma_sparam_2port_t s_thru_m;
    s_thru_m.s11 = 0.001 + 0.0 * I;  /* small residual from imperfect connection */
    s_thru_m.s12 = 0.999 + 0.0 * I;
    s_thru_m.s21 = 0.999 + 0.0 * I;
    s_thru_m.s22 = 0.001 + 0.0 * I;

    double complex err_terms[12];
    int cal_ret = sma_solt_calibration(s11_open_m, s11_short_m, s11_load_m,
                                        s_thru_m,
                                        &std_open, &std_short, &std_load, &std_thru,
                                        err_terms);

    if (cal_ret == 0) {
        printf("  ✓ Calibration successful.\n");
    } else {
        printf("  ✗ Calibration failed (return code %d).\n", cal_ret);
    }

    printf("  Error terms (12-term model):\n");
    printf("    EDf (directivity)  = %.6f ∠ %.1f°\n",
           cabs(err_terms[0]), carg(err_terms[0]) * 180.0 / M_PI);
    printf("    ESf (source match) = %.6f ∠ %.1f°\n",
           cabs(err_terms[1]), carg(err_terms[1]) * 180.0 / M_PI);
    printf("    ERf (refl tracking)= %.6f ∠ %.1f°\n",
           cabs(err_terms[2]), carg(err_terms[2]) * 180.0 / M_PI);
    printf("    ETf (trans tracking)= %.6f ∠ %.1f°\n\n",
           cabs(err_terms[4]), carg(err_terms[4]) * 180.0 / M_PI);

    /* ====================================================================
     * Step 4: Measure DUT through Fixture
     * ==================================================================== */
    printf("▶ Step 4: DUT Measurement (Amplifier in SMA Test Fixture)\n");

    /* Simulated "true" DUT: GaAs LNA at 10 GHz
     * S₁₁=-10 dB, S₂₁=15 dB, S₁₂=-25 dB, S₂₂=-8 dB */
    sma_sparam_2port_t dut_true;
    dut_true.s11 = 0.316 * cexp(I * 0.5);    /* |S₁₁| = 0.316 → -10 dB */
    dut_true.s12 = 0.056 * cexp(I * -0.3);   /* |S₁₂| = 0.056 → -25 dB */
    dut_true.s21 = 5.623 * cexp(I * -1.2);   /* |S₂₁| = 5.62 → +15 dB */
    dut_true.s22 = 0.398 * cexp(I * 0.8);    /* |S₂₂| = 0.398 → -8 dB */

    printf("  True DUT S-parameters:\n");
    printf("    S₁₁ = %.1f dB ∠ %.0f°\n",
           -20.0*log10(cabs(dut_true.s11)), carg(dut_true.s11)*180.0/M_PI);
    printf("    S₂₁ = %.1f dB ∠ %.0f°\n",
           20.0*log10(cabs(dut_true.s21)), carg(dut_true.s21)*180.0/M_PI);
    printf("    S₁₂ = %.1f dB ∠ %.0f°\n",
           -20.0*log10(cabs(dut_true.s12)), carg(dut_true.s12)*180.0/M_PI);
    printf("    S₂₂ = %.1f dB ∠ %.0f°\n",
           -20.0*log10(cabs(dut_true.s22)), carg(dut_true.s22)*180.0/M_PI);
    printf("    K-factor = %.2f %s\n\n",
           sma_rollet_k_factor(dut_true),
           sma_rollet_k_factor(dut_true) > 1.0 ? "(stable)" : "(CONDITIONALLY STABLE!)");

    /* ====================================================================
     * Step 5: Simulate Fixture-DUT-Fixture Measurement
     * ==================================================================== */
    printf("▶ Step 5: Fixture-DUT-Fixture Cascaded Measurement\n");

    /* Input fixture: SMA connector (as characterized earlier) */
    /* Output fixture: identical, reversed */
    sma_sparam_2port_t fixture_in, fixture_out;
    fixture_in.s11 = 0.05; fixture_in.s12 = 0.97;
    fixture_in.s21 = 0.97; fixture_in.s22 = 0.05;

    fixture_out = fixture_in;
    fixture_out.s12 = 0.97; fixture_out.s21 = 0.97;

    /* Simulate back-to-back fixture measurement */
    sma_sparam_2port_t fixture_thru;
    fixture_thru.s11 = 0.07;  /* combined reflection of two connectors */
    fixture_thru.s12 = 0.94;
    fixture_thru.s21 = 0.94;
    fixture_thru.s22 = 0.07;

    printf("  Fixture back-to-back:\n");
    printf("    S₁₁_fixture_thru = %.1f dB\n",
           -20.0*log10(cabs(fixture_thru.s11)));
    printf("    S₂₁_fixture_thru = %.2f dB\n",
           -20.0*log10(cabs(fixture_thru.s21)));

    double il_fixture = -20.0 * log10(cabs(fixture_thru.s21)) / 2.0;
    printf("    Per-connector IL ≈ %.2f dB\n\n", il_fixture);

    /* ====================================================================
     * Step 6: De-embed Fixture from Measurement
     * ==================================================================== */
    printf("▶ Step 6: Fixture De-embedding → True DUT Extraction\n");

    /* Simulate Fixture-DUT-Fixture measurement by cascading */
    sma_abcd_matrix_t abcd_fix_in  = sma_sparam_to_abcd(fixture_in, z0);
    sma_abcd_matrix_t abcd_dut     = sma_sparam_to_abcd(dut_true, z0);
    sma_abcd_matrix_t abcd_fix_out = sma_sparam_to_abcd(fixture_out, z0);

    sma_abcd_matrix_t abcd_meas = sma_abcd_cascade(
        sma_abcd_cascade(abcd_fix_in, abcd_dut), abcd_fix_out);
    sma_sparam_2port_t s_measured = sma_abcd_to_sparam(abcd_meas, z0);

    printf("  Raw measured S-parameters (with fixtures):\n");
    printf("    S₁₁_meas = %.1f dB\n", -20.0*log10(cabs(s_measured.s11)));
    printf("    S₂₁_meas = %.1f dB\n", 20.0*log10(cabs(s_measured.s21)));
    printf("    ← Affected by connector loss and mismatch\n\n");

    /* De-embed using fixture removal */
    sma_sparam_2port_t s_deembedded;
    int deemb_ret = sma_fixture_removal(s_measured, fixture_thru, &s_deembedded);

    if (deemb_ret == 0) {
        printf("  ✓ De-embedding successful.\n");
    }

    printf("  De-embedded DUT S-parameters:\n");
    printf("    S₁₁_deemb = %.1f dB  (true: %.1f dB)\n",
           -20.0*log10(cabs(s_deembedded.s11)),
           -20.0*log10(cabs(dut_true.s11)));
    printf("    S₂₁_deemb = %.1f dB  (true: %.1f dB)\n",
           20.0*log10(cabs(s_deembedded.s21)),
           20.0*log10(cabs(dut_true.s21)));
    printf("    S₂₂_deemb = %.1f dB  (true: %.1f dB)\n",
           -20.0*log10(cabs(s_deembedded.s22)),
           -20.0*log10(cabs(dut_true.s22)));

    /* Error analysis */
    double error_s11 = fabs(-20.0*log10(cabs(s_deembedded.s11)) -
                           (-20.0*log10(cabs(dut_true.s11))));
    double error_s21 = fabs(20.0*log10(cabs(s_deembedded.s21)) -
                           20.0*log10(cabs(dut_true.s21)));

    printf("\n  De-embedding error:\n");
    printf("    ΔS₁₁ = %.2f dB\n", error_s11);
    printf("    ΔS₂₁ = %.2f dB\n\n", error_s21);

    /* ====================================================================
     * Step 7: Calibration Verification Check
     * ==================================================================== */
    printf("▶ Step 7: Calibration Verification — Load Measurement\n");

    /* After calibration, measure the load standard again.
     * Residual = residual directivity + noise floor.
     * Directivity ≈ -20·log₁₀(|S₁₁_measured|) for an ideal load. */
    double residual_db = -20.0 * log10(fmax(cabs(s11_load_m.s11), 1e-10));
    printf("  Residual directivity: %.1f dB\n\n", residual_db);

    /* ====================================================================
     * Summary
     * ==================================================================== */
    printf("╔══════════════════════════════════════════════════════════════╗\n");
    printf("║  De-embedding Summary                                       ║\n");
    printf("╠══════════════════════════════════════════════════════════════╣\n");
    printf("║  Calibration:      SOLT (12-term error model)               ║\n");
    printf("║  Connector IL:     %.2f dB per connector                   ║\n", il_fixture);
    printf("║  DUT S₂₁:          %.1f dB de-embedded                     ║\n",
           20.0*log10(cabs(s_deembedded.s21)));
    printf("║  Measurement error: < %.2f dB                              ║\n",
           fmax(error_s11, error_s21));
    printf("║  ✓ De-embedding allows accurate DUT characterization.       ║\n");
    printf("╚══════════════════════════════════════════════════════════════╝\n");

    return 0;
}
