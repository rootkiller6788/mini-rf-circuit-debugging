/**
 * @file example_oscillator_characterization.c
 * @brief L6 Canonical Problem: Complete Oscillator Phase Noise Characterization
 *
 * Demonstrates end-to-end workflow:
 *   1. Measure phase noise spectrum of a 2.4 GHz LC VCO
 *   2. Fit Leeson power-law model
 *   3. Compute Allan deviation
 *   4. Calculate integrated jitter
 *   5. Estimate loaded Q
 *
 * This is a realistic workflow used in RF lab characterization.
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "phase_noise_defs.h"
#include "oscillator_model.h"
#include "allan_variance.h"
#include "jitter_analysis.h"

int main(void)
{
    printf("==============================================================\n");
    printf("  LC VCO Phase Noise Characterization @ 2.4 GHz\n");
    printf("  (Simulated Measurement Data)\n");
    printf("==============================================================\n\n");

    /* ---- Step 1: Construct measured phase noise spectrum ---- */
    phase_noise_spectrum_t pn;
    phase_noise_spectrum_init(&pn, 2.4e9, 3.0, 20);

    /* Simulate a realistic LC VCO phase noise profile:
     * -140 dBc/Hz at 10 kHz (flicker FM region)
     * -150 dBc/Hz at 100 kHz (white FM region)
     * -160 dBc/Hz at 1 MHz (white PM floor) */
    phase_noise_spectrum_add_point(&pn, 10.0,       -60.0);
    phase_noise_spectrum_add_point(&pn, 100.0,      -80.0);
    phase_noise_spectrum_add_point(&pn, 1e3,       -100.0);
    phase_noise_spectrum_add_point(&pn, 10e3,      -120.0);
    phase_noise_spectrum_add_point(&pn, 100e3,     -140.0);
    phase_noise_spectrum_add_point(&pn, 1e6,       -155.0);
    phase_noise_spectrum_add_point(&pn, 10e6,      -160.0);
    phase_noise_spectrum_add_point(&pn, 100e6,     -162.0);

    printf("Measured Phase Noise Spectrum (%zu points):\n", pn.count);
    printf("%12s  %15s\n", "Offset (Hz)", "L(f) [dBc/Hz]");
    printf("  ------------  ---------------\n");
    for (size_t i = 0; i < pn.count; i++) {
        printf("  %12.0f  %15.1f\n",
               pn.points[i].offset_hz, pn.points[i].ssb_dbc_hz);
    }

    /* ---- Step 2: Fit Leeson power-law model ---- */
    phase_noise_powerlaw_t coeffs;
    double residual = leeson_fit_powerlaw(&pn, &coeffs);
    printf("\nPower-law model coefficients (fit residual=%.1f):\n", residual);
    printf("  h_{-2} = %.2e (Random Walk FM)\n", coeffs.h_m2);
    printf("  h_{-1} = %.2e (Flicker FM)\n",     coeffs.h_m1);
    printf("  h_0   = %.2e (White FM)\n",         coeffs.h_0);
    printf("  h_1   = %.2e (Flicker PM)\n",       coeffs.h_p1);
    printf("  h_2   = %.2e (White PM)\n",         coeffs.h_p2);

    /* ---- Step 3: Leeson model parameters ---- */
    oscillator_params_t osc;
    osc.carrier_hz     = 2.4e9;
    osc.loaded_q       = 15.0;
    osc.corner_freq_hz = 800e3;
    osc.output_power_w = 5e-3;
    osc.noise_figure_db = 2.5;
    osc.flicker_const   = 1e-12;

    printf("\nLeeson model predictions vs measured:\n");
    printf("%12s  %15s  %15s\n", "Offset", "Measured", "Leeson Model");
    printf("  ------------  ---------------  ---------------\n");
    double offsets[] = {1e3, 10e3, 100e3, 1e6, 10e6};
    for (int i = 0; i < 5; i++) {
        double leeson_pn = leeson_phase_noise(&osc, offsets[i]);
        printf("  %12.0f  %15.1f  %15.1f\n",
               offsets[i], pn.points[i+2].ssb_dbc_hz, leeson_pn);
    }

    /* ---- Step 4: Estimate loaded Q from noise slope ---- */
    double est_q = leeson_estimate_q_from_noise(&pn, 2.4e9);
    printf("\nEstimated loaded Q from phase noise slope: %.1f\n", est_q);

    /* ---- Step 5: Integrated jitter ---- */
    double rms_phase = phase_noise_integrate_rms_phase(&pn, 1.0, 100e6);
    double rms_time  = phase_noise_phase_to_time_jitter(rms_phase, 2.4e9);
    double rms_deg   = rms_phase * PHASE_NOISE_RAD_TO_DEG;
    double rms_fs    = rms_time * 1e15;

    printf("\nIntegrated Phase Jitter [1 Hz .. 100 MHz]:\n");
    printf("  RMS Phase:   %.6f rad\n",  rms_phase);
    printf("  RMS Phase:   %.3f deg\n",  rms_deg);
    printf("  RMS Time:    %.3f fs\n",   rms_fs);
    printf("  RMS UI:      %.6f UI\n",   rms_time * 2.4e9);

    /* ---- Step 6: Jitter types ---- */
    printf("\nJitter Analysis:\n");
    jitter_result_t jper = jitter_from_phase_noise(&pn, 2.4e9,
                               1e3, 100e6, JITTER_PERIOD);
    printf("  Period Jitter (RMS):     %.3f fs\n",
           jper.rms_seconds * 1e15);

    jitter_result_t jc2c = jitter_from_phase_noise(&pn, 2.4e9,
                               1e3, 100e6, JITTER_CYCLE_TO_CYCLE);
    printf("  Cycle-to-Cycle Jitter:   %.3f fs\n",
           jc2c.rms_seconds * 1e15);

    jitter_result_t jtie = jitter_from_phase_noise(&pn, 2.4e9,
                               1e3, 100e6, JITTER_TIE);
    printf("  TIE (accumulated):       %.3f ps\n",
           jtie.rms_seconds * 1e12);

    /* ---- Step 7: Allan deviation estimate ---- */
    printf("\nEstimated Frequency Stability:\n");
    double carrier = 2.4e9;
    double tau_list[] = {1e-3, 1e-2, 1e-1, 1.0, 10.0};
    for (int i = 0; i < 5; i++) {
        double adev = phase_noise_to_allan_deviation(
                          pn.points[3].ssb_dbc_hz,
                          1.0/tau_list[i], carrier);
        printf("  Allan dev @ tau=%.3fs: %.2e\n", tau_list[i], adev);
    }

    phase_noise_spectrum_free(&pn);
    printf("\n=== Characterization Complete ===\n");
    return 0;
}
