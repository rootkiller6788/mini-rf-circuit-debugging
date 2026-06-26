/**
 * @file example_pll_noise_budget.c
 * @brief L6 Canonical Problem: PLL Phase Noise Budgeting for 5G NR LO
 *
 * Demonstrates:
 *   1. Complete PLL configuration for 28 GHz mmWave LO
 *   2. Phase noise synthesis from individual noise sources
 *   3. Noise budget breakdown (reference, PFD/CP, VCO, divider)
 *   4. Loop bandwidth optimization
 *   5. Reference spur estimation
 *
 * Application: 5G NR FR2 (28 GHz) local oscillator design
 * Reference: 3GPP TS 38.104 phase noise masks
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include "phase_noise_defs.h"
#include "oscillator_model.h"
#include "pll_noise.h"
#include "jitter_analysis.h"
#include "phase_noise_measure.h"

int main(void)
{
    printf("==============================================================\n");
    printf("  PLL Phase Noise Budget — 28 GHz 5G NR FR2 LO\n");
    printf("==============================================================\n\n");

    /* ---- Step 1: PLL Configuration ---- */
    pll_config_t cfg;
    /* Reference: 50 MHz OCXO, Comparison: 50 MHz, Divider N=560 for 28 GHz */
    pll_config_init(&cfg,
        50e6,      /* ref_freq_hz: 50 MHz OCXO */
        50e6,      /* comp_freq_hz: integer-N, 50 MHz PFD */
        560,       /* N = 28 GHz / 50 MHz */
        200e6,     /* K_vco: 200 MHz/V (wide tuning for mmWave) */
        500e3,     /* loop BW: 500 kHz */
        55.0);     /* phase margin: 55 deg */
    cfg.charge_pump_current_a = 2.5e-3; /* 2.5 mA CP for low noise */

    printf("PLL Configuration:\n");
    printf("  Output Frequency:    %.2f GHz\n",
           cfg.feedback_divider_n * cfg.comparison_freq_hz / 1e9);
    printf("  Reference:           %.0f MHz\n", cfg.ref_freq_hz / 1e6);
    printf("  PFD Frequency:       %.0f MHz\n", cfg.comparison_freq_hz / 1e6);
    printf("  Divider Ratio N:     %d\n", cfg.feedback_divider_n);
    printf("  VCO Gain K_vco:      %.0f MHz/V\n", cfg.kvco_hz_per_v / 1e6);
    printf("  Loop Bandwidth:      %.0f kHz\n", cfg.loop_bw_hz / 1e3);
    printf("  Phase Margin:        %.0f deg\n", cfg.phase_margin_deg);

    /* ---- Step 2: Define noise sources ---- */
    pll_noise_sources_t src;
    memset(&src, 0, sizeof(src));

    /* Reference oscillator (50 MHz OCXO)
     * L(1 kHz) ≈ -155 dBc/Hz (typical OCXO) */
    phase_noise_spectrum_t ref_pn;
    phase_noise_spectrum_init(&ref_pn, 50e6, 10.0, 10);
    phase_noise_spectrum_add_point(&ref_pn, 10.0,  -120.0);
    phase_noise_spectrum_add_point(&ref_pn, 100.0, -140.0);
    phase_noise_spectrum_add_point(&ref_pn, 1e3,  -155.0);
    phase_noise_spectrum_add_point(&ref_pn, 10e3, -165.0);
    phase_noise_spectrum_add_point(&ref_pn, 100e3,-170.0);
    phase_noise_spectrum_add_point(&ref_pn, 1e6,  -175.0);
    src.ref_noise = &ref_pn;

    /* PFD/CP noise floor: -215 dBc/Hz (referred to PFD input) */
    src.pfd_noise_floor_dbc_hz = -215.0;

    /* VCO parameters (28 GHz LC VCO) */
    src.vco_params.carrier_hz     = 28e9;
    src.vco_params.loaded_q       = 10.0;
    src.vco_params.corner_freq_hz = 1e6;
    src.vco_params.output_power_w = 3e-3;
    src.vco_params.noise_figure_db = 4.0;
    src.vco_params.flicker_const   = 5e-12;

    /* Divider noise floor: -162 dBc/Hz */
    src.divider_noise_floor_dbc_hz = -162.0;

    /* Loop filter resistor noise */
    src.loop_filter_r_noise_v_per_sqrt_hz = 100.0; /* ~1.5k resistor */

    /* ---- Step 3: Plot noise contributions vs offset ---- */
    printf("\nPhase Noise Budget (dBc/Hz):\n");
    printf("%12s  %10s  %10s  %10s  %10s  %10s\n",
           "Offset", "Reference", "PFD/CP", "VCO", "Divider", "TOTAL");
    printf("  ------------  ----------  ----------  ----------  ----------  ----------\n");

    double offsets[] = {100.0, 1e3, 10e3, 100e3, 1e6, 10e6};
    int n_offsets = 6;
    double ref_c[6], pfd_c[6], vco_c[6], div_c[6], total[6];

    pll_noise_budget_report(&cfg, &src, offsets, n_offsets,
                             ref_c, pfd_c, vco_c, div_c, total);

    for (int i = 0; i < n_offsets; i++) {
        double ref_pn  = pll_output_noise_at_offset(offsets[i], &cfg, &src,
                            PLL_NOISE_REFERENCE);
        double pfd_pn  = pll_output_noise_at_offset(offsets[i], &cfg, &src,
                            PLL_NOISE_PFD_CP);
        double vco_pn  = pll_output_noise_at_offset(offsets[i], &cfg, &src,
                            PLL_NOISE_VCO);
        double div_pn  = pll_output_noise_at_offset(offsets[i], &cfg, &src,
                            PLL_NOISE_DIVIDER);

        printf("  %12.0f  %10.1f  %10.1f  %10.1f  %10.1f  %10.1f\n",
               offsets[i], ref_pn, pfd_pn, vco_pn, div_pn, total[i]);
    }

    /* ---- Step 4: Contribution percentages ---- */
    printf("\nNoise Source Contribution Percentages:\n");
    printf("%12s  %10s  %10s  %10s  %10s\n",
           "Offset", "Ref %%", "PFD/CP %%", "VCO %%", "Div %%");
    printf("  ------------  ----------  ----------  ----------  ----------\n");
    for (int i = 0; i < n_offsets; i++) {
        printf("  %12.0f  %9.1f%%  %9.1f%%  %9.1f%%  %9.1f%%\n",
               offsets[i], ref_c[i], pfd_c[i], vco_c[i], div_c[i]);
    }

    /* ---- Step 5: Integrated jitter ---- */
    phase_noise_spectrum_t output_pn;
    pll_synthesize_output_noise(&cfg, &src, offsets, n_offsets, &output_pn);

    double rms_jitter = jitter_rms_time(&output_pn, 28e9, 100.0, 100e6);
    printf("\nIntegrated RMS Jitter [100 Hz .. 100 MHz]:\n");
    printf("  RMS Jitter:    %.3f fs\n", rms_jitter * 1e15);
    printf("  RMS UI:        %.6f UI\n", rms_jitter * 28e9);

    /* 5G NR FR2 phase noise mask check at 1 MHz offset */
    double pn_1mhz_total = pll_output_noise_at_offset(1e6, &cfg, &src,
                               PLL_NOISE_TOTAL);
    printf("\n5G NR FR2 Phase Noise Mask Check:\n");
    printf("  L(1 MHz) = %.1f dBc/Hz  (spec: < -103 dBc/Hz)\n",
           pn_1mhz_total);
    printf("  %s\n", (pn_1mhz_total < -103.0) ? "PASS" : "FAIL");

    /* ---- Step 6: Reference spur estimate ---- */
    double spur = pll_reference_spur_level(&cfg, 50e-9, 3.0);
    printf("\nReference Spur at 50 MHz offset: %.1f dBc\n", spur);

    /* ---- Step 7: Cross-correlation measurement simulation ---- */
    cross_corr_config_t xcorr;
    measure_crosscorr_configure(&xcorr, 10000, 10.0, 10.0, 1e7, 200);
    printf("\nCross-Correlation Measurement Setup:\n");
    printf("  Correlations:      %u\n", xcorr.correlations);
    printf("  Integration time:  %.1f s\n", xcorr.integration_s);
    printf("  Noise floor improvement: %.1f dB\n",
           xcorr.noise_floor_improvement_db);

    phase_noise_spectrum_free(&output_pn);
    phase_noise_spectrum_free(&ref_pn);

    printf("\n=== PLL Noise Budget Complete ===\n");
    return 0;
}
