/**
 * @file example_gps_oscillator_stability.c
 * @brief L7 Application: GPS Receiver Oscillator Stability Analysis
 *
 * Demonstrates real-world application:
 *   1. Allan variance computation from GPS OCXO frequency data
 *   2. Noise type identification across averaging times
 *   3. Phase noise estimation from Allan deviation
 *   4. GPS timing requirements verification
 *   5. Oscillator aging/drift characterization
 *
 * Real GPS receivers require OCXO with:
 *   - Allan deviation < 1e-11 at tau=1s
 *   - Allan deviation < 1e-12 at tau=100s
 *   - Very low phase noise at 10 Hz-1 kHz offsets
 *
 * Reference: GPS ICD, IS-GPS-200
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <time.h>
#include "phase_noise_defs.h"
#include "allan_variance.h"
#include "oscillator_model.h"

/* Generate synthetic OCXO frequency data with realistic noise */
static void generate_ocxo_data(double *y, size_t n,
                                double white_fm_level,
                                double flicker_fm_level,
                                double rw_fm_level,
                                double drift_rate)
{
    /* White FM: sigma_y ≈ sqrt(white_fm_level / (2*tau0)) */
    double white_std = sqrt(white_fm_level / 2.0);

    /* Flicker FM: use integrated random walk approach
     * (simplified: colored noise via running average) */
    double flicker_state = 0.0;
    double rw_state = 0.0;

    for (size_t i = 0; i < n; i++) {
        /* White frequency noise */
        double white  = white_std * ((double)rand() / RAND_MAX * 2.0 - 1.0);

        /* Flicker frequency noise (1/f, modeled as integrated white noise
         * with very long correlation time) */
        flicker_state += flicker_fm_level * 1e-6 *
                         ((double)rand() / RAND_MAX * 2.0 - 1.0);
        flicker_state *= 0.999; /* Leaky integrator for stationarity */

        /* Random walk FM */
        rw_state += rw_fm_level * 1e-12 *
                    ((double)rand() / RAND_MAX * 2.0 - 1.0);

        /* Linear drift (aging) */
        double drift = drift_rate * (double)i;

        y[i] = white + flicker_state + rw_state + drift;
    }
}

int main(void)
{
    srand((unsigned)time(NULL));

    printf("==============================================================\n");
    printf("  GPS Receiver OCXO Stability Analysis\n");
    printf("  NASA / JPL Deep Space Network Heritage\n");
    printf("==============================================================\n\n");

    /* ---- Step 1: Generate simulated OCXO frequency data ---- */
    size_t n = 10000;
    double *freq_data = (double *)malloc(n * sizeof(double));
    if (!freq_data) { printf("Memory error\n"); return 1; }

    /* Realistic OCXO parameters:
     * White FM: 1e-22 → sigma_y(1s) ≈ 2.2e-12
     * Flicker FM: 1e-24 → sigma_y floor ≈ 3e-13
     * RW FM: 1e-26 → sigma_y(100s) ≈ 5e-13
     * Drift: 5e-11/day → 5.8e-16/s */
    generate_ocxo_data(freq_data, n, 1e-22, 1e-24, 1e-26, 5.8e-16);

    /* ---- Step 2: Allan variance computation ---- */
    double tau_vals[] = {0.1, 0.2, 0.5, 1.0, 2.0, 5.0,
                         10.0, 20.0, 50.0, 100.0, 200.0, 500.0};
    size_t n_tau = 12;
    double sample_interval = 0.1; /* 100 ms samples */

    allan_variance_t av;
    if (allan_variance_init(&av, freq_data, n, sample_interval,
                             tau_vals, n_tau) != 0) {
        printf("Allan variance init failed\n");
        free(freq_data);
        return 1;
    }

    allan_compute_overlapping(&av);

    printf("Allan Deviation Analysis (OCXO, 10 MHz nominal):\n");
    printf("%12s  %18s  %18s  %18s\n",
           "Tau (s)", "Allan Dev", "Noise Type", "Conf (95%%)");
    printf("  ------------  ------------------  ------------------  ------------------\n");

    for (size_t i = 0; i < n_tau; i++) {
        allan_noise_type_t nt = allan_identify_noise_type(&av,
                                    av.tau_values[i]);
        double ci = allan_confidence_interval(&av, i, 0.95);
        const char *nt_str;
        switch (nt) {
        case ALLAN_NOISE_WHITE_FM:  nt_str = "White FM"; break;
        case ALLAN_NOISE_FLICKER_FM: nt_str = "Flicker FM"; break;
        case ALLAN_NOISE_RANDOM_WALK_FM: nt_str = "RW FM"; break;
        default: nt_str = "Mixed"; break;
        }
        printf("  %12.1f  %18.2e  %18s  %18.2e\n",
               av.tau_values[i], av.allan_dev[i], nt_str, ci);
    }

    /* ---- Step 3: GPS timing verification ---- */
    printf("\nGPS Timing Requirement Verification:\n");
    printf("  Requirement: sigma_y(1s) < 1e-10, sigma_y(100s) < 1e-11\n");
    double adev_1s   = av.allan_dev[3];  /* tau=1.0s */
    double adev_100s = av.allan_dev[9];  /* tau=100.0s */
    printf("  Measured:    sigma_y(1s) = %.2e  %s\n",
           adev_1s, (adev_1s < 1e-10) ? "PASS" : "FAIL");
    printf("  Measured:    sigma_y(100s) = %.2e  %s\n",
           adev_100s, (adev_100s < 1e-11) ? "PASS" : "FAIL");

    /* ---- Step 4: Phase noise estimation from Allan deviation ---- */
    printf("\nEstimated Phase Noise from Allan Deviation:\n");
    printf("  (Using conversion for White FM at each tau)\n");
    printf("%12s  %18s\n", "Offset (Hz)", "L(f) [dBc/Hz]");
    printf("  ------------  ------------------\n");

    for (size_t i = 0; i < 5; i++) {
        double f_offset = 1.0 / av.tau_values[i];
        double pn = allan_deviation_to_phase_noise(av.allan_dev[i],
                        av.tau_values[i], 10e6,
                        allan_identify_noise_type(&av, av.tau_values[i]));
        printf("  %12.1f  %18.1f\n", f_offset, pn);
    }

    /* ---- Step 5: Drift analysis ---- */
    double drift = allan_drift_rate_linear(freq_data, n, sample_interval);
    double drift_per_day = drift * 86400.0;
    printf("\nOscillator Aging Analysis:\n");
    printf("  Linear drift rate:  %.2e / s\n", drift);
    printf("  Drift per day:      %.2e\n", drift_per_day);
    printf("  Drift per year:     %.2e\n", drift_per_day * 365.0);

    /* ---- Step 6: Power-law conversion ---- */
    phase_noise_powerlaw_t coeffs;
    allan_to_powerlaw(&av, 10e6, &coeffs);
    printf("\nPower-Law Noise Model (OCXO):\n");
    printf("  h_{-2} (RW FM):  %.2e\n", coeffs.h_m2);
    printf("  h_{-1} (Flicker): %.2e\n", coeffs.h_m1);
    printf("  h_0   (White FM): %.2e\n", coeffs.h_0);
    printf("  h_1   (Flicker PM): %.2e\n", coeffs.h_p1);
    printf("  h_2   (White PM): %.2e\n", coeffs.h_p2);

    /* ---- Step 7: Phase noise integration for GPS receiver ---- */
    printf("\nGPS Receiver Phase Noise Impact:\n");
    double pn_at_10hz = allan_deviation_to_phase_noise(av.allan_dev[2],
                            0.5, 10e6,
                            allan_identify_noise_type(&av, 0.5));
    printf("  Estimated L(10 Hz) ≈ %.1f dBc/Hz\n", pn_at_10hz);
    printf("  (GPS requires L(10 Hz) < -110 dBc/Hz for P(Y) code tracking)\n");

    allan_variance_free(&av);
    free(freq_data);

    printf("\n=== GPS OCXO Analysis Complete ===\n");
    return 0;
}
