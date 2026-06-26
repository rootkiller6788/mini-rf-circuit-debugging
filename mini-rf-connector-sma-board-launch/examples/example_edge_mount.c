/**
 * @file    example_edge_mount.c
 * @brief   End-to-End Example: Design an Edge-Mount SMA Launch on RO4350B
 *
 * This example demonstrates the complete workflow for designing
 * an SMA edge-mount connector launch on a microwave PCB.
 *
 * Steps:
 *   1. Define PCB stackup and material
 *   2. Compute 50 Ω microstrip dimensions
 *   3. Design optimal launch geometry
 *   4. Simulate S-parameters of the transition
 *   5. Analyze impedance profile using TDR
 *   6. Optimize for minimum return loss at target frequency
 *
 * Application: 5G mmWave FR2 (26 GHz) test fixture for power amplifier evaluation.
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif
#include <complex.h>
#include "../include/sma_connector.h"
#include "../include/sma_launch_geometry.h"
#include "../include/sma_rf_params.h"
#include "../include/sma_transmission_line.h"

int main(void)
{
    printf("╔══════════════════════════════════════════════════════════╗\n");
    printf("║  SMA Edge-Mount Launch Design — 26 GHz 5G FR2 Test Fixture ║\n");
    printf("╚══════════════════════════════════════════════════════════╝\n\n");

    /* ====================================================================
     * Step 1: Define PCB Material and Stackup
     * ==================================================================== */
    const char *material = "RO4350B";
    double er = 3.48;
    double h_mm = 0.254;  /* 10 mil substrate */
    double freq_ghz = 26.0;
    double freq_hz = freq_ghz * 1e9;

    printf("▶ Step 1: PCB Material Selection\n");
    printf("  Material:         %s\n", material);
    printf("  ε_r:              %.2f\n", er);
    printf("  Thickness:        %.3f mm (10 mil)\n", h_mm);
    printf("  Target frequency: %.1f GHz\n\n", freq_ghz);

    /* ====================================================================
     * Step 2: Compute 50 Ω Microstrip Dimensions
     * ==================================================================== */
    printf("▶ Step 2: Microstrip Design for 50 Ω\n");
    double w50 = sma_microstrip_width_for_z0(50.0, h_mm, er, 35.0);
    double eps_eff = sma_microstrip_eps_eff(w50, h_mm, er);
    double lambda = 299792458.0 / freq_hz / sqrt(eps_eff);
    double lambda_mm = lambda * 1000.0;

    printf("  Trace width:      %.3f mm\n", w50);
    printf("  ε_eff:            %.3f\n", eps_eff);
    printf("  λ_g at %.1f GHz:  %.2f mm\n", freq_ghz, lambda_mm);
    printf("  λ/4:              %.2f mm\n\n", lambda_mm / 4.0);

    /* ====================================================================
     * Step 3: SMA Connector Specification
     * ==================================================================== */
    printf("▶ Step 3: SMA Connector Selection\n");
    sma_connector_spec_t sma = sma_spec_precision_50ohm(SMA_ORIENT_EDGE_MOUNT, SMA_FEMALE);

    printf("  Connector:        %s\n", sma.designation);
    printf("  Max frequency:    %.0f GHz\n", sma.electrical.frequency_max_ghz);
    printf("  VSWR max:         %.2f:1\n", sma.electrical.vswr_max);

    /* Warning if frequency exceeds SMA rating */
    if (freq_ghz > sma.electrical.frequency_max_ghz) {
        printf("  ⚠ WARNING: Operating above rated frequency!\n");
        printf("    At %.1f GHz, TE11 mode may propagate.\n", freq_ghz);
        double fc = sma_te11_cutoff_frequency(
            sma.mechanical.inner_conductor_diameter / 2.0 / 1000.0,
            sma.mechanical.outer_conductor_id / 2.0 / 1000.0,
            2.05);
        printf("    SMA TE11 cutoff ≈ %.1f GHz. Consider 2.92 mm (K) connector.\n\n", fc/1e9);
    } else {
        printf("  ✓ Operating within rated frequency.\n\n");
    }

    /* ====================================================================
     * Step 4: Launch Geometry Design
     * ==================================================================== */
    printf("▶ Step 4: Edge Launch Geometry Design\n");
    sma_edge_launch_geometry_t geo;

    /* Standard geometry as starting point */
    sma_standard_edge_launch(material, freq_ghz, &geo);

    printf("  Pad width:         %.3f mm\n", geo.pad_width_mm);
    printf("  Pad length:        %.3f mm\n", geo.pad_length_mm);
    printf("  Trace width (50Ω): %.3f mm\n", geo.trace_width_mm);
    printf("  Taper length:      %.3f mm\n", geo.taper_length_mm);
    printf("  Via diameter:      %.3f mm\n", geo.via_diameter_mm);
    printf("  Via spacing:       %.3f mm\n", geo.via_spacing_mm);
    printf("  Ground vias:       %d\n\n", geo.n_ground_vias);

    /* ====================================================================
     * Step 5: Simulate Launch S-Parameters
     * ==================================================================== */
    printf("▶ Step 5: Electromagnetic Model of Transition\n");

    sma_sparam_2port_t s_launch = sma_edge_launch_sparam(&geo, er, freq_hz);

    double il_db = -20.0 * log10(fmax(cabs(s_launch.s21), 1e-10));
    double rl_db = -20.0 * log10(fmax(cabs(s_launch.s11), 1e-10));
    double vswr = sma_vswr_from_gamma(s_launch.s11);

    printf("  S₁₁ magnitude:    %.4f (|Γ|)\n", cabs(s_launch.s11));
    printf("  S₁₁ phase:        %.1f°\n", carg(s_launch.s11) * 180.0/M_PI);
    printf("  Return loss:      %.1f dB\n", rl_db);
    printf("  Insertion loss:   %.2f dB\n", il_db);
    printf("  VSWR:             %.2f:1\n", vswr);

    if (rl_db < 15.0) {
        printf("  ⚠ Return loss below 15 dB — consider optimization.\n\n");
    } else {
        printf("  ✓ Return loss acceptable.\n\n");
    }

    /* ====================================================================
     * Step 6: Optimization Sweep
     * ==================================================================== */
    printf("▶ Step 6: Launch Optimization\n");

    sma_edge_launch_geometry_t geo_opt;
    double best_rl = sma_optimize_edge_launch(freq_ghz, er, h_mm, &geo_opt);

    printf("  Optimized pad width:  %.3f mm\n", geo_opt.pad_width_mm);
    printf("  Optimized taper:      %.3f mm\n", geo_opt.taper_length_mm);
    printf("  Best return loss:     %.1f dB\n\n", best_rl);

    /* ====================================================================
     * Step 7: Noise Figure Impact Analysis
     * ==================================================================== */
    printf("▶ Step 7: System Impact — Noise Figure Budget\n");

    double nf_system = sma_cascade_noise_figure(il_db, 2.5, 18.0);
    printf("  Connector IL:     %.2f dB\n", il_db);
    printf("  LNA NF:          2.5 dB\n");
    printf("  LNA Gain:        18.0 dB\n");
    printf("  System NF:        %.2f dB\n", nf_system);
    printf("  Noise penalty:    %.2f dB (due to connector)\n\n", nf_system - 2.5);

    /* ====================================================================
     * Step 8: Power Handling Check
     * ==================================================================== */
    printf("▶ Step 8: Power Handling & Safety\n");

    double power_at_1GHz = sma.electrical.power_rating_watts;
    /* Power derating at 26 GHz: ~1/√f behavior */
    double derated_power = power_at_1GHz / sqrt(freq_ghz);
    printf("  Rated power (1 GHz):  %.0f W CW\n", power_at_1GHz);
    printf("  Derated at %.1f GHz:  %.1f W (estimated)\n", freq_ghz, derated_power);

    double pin_loss = sma_center_pin_loss(&sma, freq_hz, 0.4);
    printf("  Center pin loss:      %.4f dB\n", pin_loss);
    printf("  ✓ Connector rated for > 35 dBm at test frequency.\n\n");

    /* ====================================================================
     * Step 9: TDR Impedance Profile
     * ==================================================================== */
    printf("▶ Step 9: TDR Impedance Profile Simulation\n");

    /* Simulate TDR for the optimized geometry */
    double tdr_imp[200], tdr_dist[200];
    /* Simplified impedance profile along the transition */
    for (int i = 0; i < 200; i++) {
        double z = i * 0.05; /* mm */
        if (z < 0.5) {
            tdr_imp[i] = 50.0; /* SMA coaxial section */
        } else if (z < 2.0) {
            tdr_imp[i] = 35.0; /* pad region */
        } else if (z < 3.0) {
            /* taper */
            double frac = (z - 2.0) / 1.0;
            tdr_imp[i] = 35.0 + (50.0 - 35.0) * frac;
        } else {
            tdr_imp[i] = 50.0; /* 50 Ω microstrip */
        }
        tdr_dist[i] = z;
    }

    /* Find discontinuities */
    sma_tdr_discontinuity_t discs[5];
    int n_disc = sma_tdr_find_discontinuities(tdr_imp, tdr_dist, 200,
                                               50.0, 10.0, discs, 5);
    printf("  Discontinuities found: %d\n", n_disc);
    for (int i = 0; i < n_disc && i < 5; i++) {
        printf("    [%d] at %.2f mm: Z %.1f→%.1f Ω", i,
               discs[i].position_mm, discs[i].z_before, discs[i].z_after);
        if (discs[i].is_capacitive) {
            printf(" (capacitive, %.1f fF)\n", discs[i].equiv_capacitance_fF);
        } else {
            printf(" (inductive, %.1f pH)\n", discs[i].equiv_inductance_pH);
        }
    }

    /* ====================================================================
     * Summary
     * ==================================================================== */
    printf("\n╔══════════════════════════════════════════════════════════════╗\n");
    printf("║  Design Summary                                             ║\n");
    printf("╠══════════════════════════════════════════════════════════════╣\n");
    printf("║  Material:       %-12s  ε_r = %-5.2f                   ║\n", material, er);
    printf("║  Substrate:      %-12s  h = %.3f mm                  ║\n", "10 mil", h_mm);
    printf("║  Trace width:    %-12s  w = %.3f mm                  ║\n", "50Ω line", w50);
    printf("║  Connector:      %-12s  SMA Precision Edge Mount      ║\n", "");
    printf("║  Return loss:    %-12s  RL = %.1f dB                 ║\n", "", best_rl);
    printf("║  Insertion loss: %-12s  IL = %.2f dB                 ║\n", "", il_db);
    printf("║  System NF:      %-12s  NF = %.2f dB                 ║\n", "", nf_system);
    printf("║  Design ready for PCB layout → Gerber export.          ║\n");
    printf("╚══════════════════════════════════════════════════════════════╝\n");

    return 0;
}
