/**
 * @example vswr_measurement.c
 * @brief End-to-end antenna VSWR measurement simulation
 *
 * Simulates measuring the VSWR of a dipole antenna across a frequency range
 * and determining its impedance bandwidth (VSWR < 2.0).
 *
 * L6 Canonical Problem: Antenna impedance matching and bandwidth measurement
 */
#include "antenna_vswr.h"
#include "impedance.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

/* Simple resonant dipole antenna impedance model */
static complex_t dipole_impedance(double freq_hz, void *ctx) {
    double *params = (double *)ctx;
    double f_res = params[0];  /* resonant frequency */
    double R_res = params[1];  /* resistance at resonance */
    double Q = params[2];      /* quality factor */
    double delta = (freq_hz - f_res) / f_res;
    double R = R_res;
    double X = R_res * Q * 2.0 * delta;
    complex_t z = {R, X};
    return z;
}

int main(void) {
    printf("=== Antenna VSWR Measurement Simulation ===

");

    /* Define a half-wave dipole antenna at 2.45 GHz (WiFi) */
    double params[] = {2.45e9, 73.0, 8.0};  /* f_res=2.45GHz, R=73Ohm, Q=8 */
    printf("Antenna: Half-wave dipole
");
    printf("  Resonant frequency: %.2f GHz
", params[0]/1e9);
    printf("  Radiation resistance: %.1f Ohm
", params[1]);
    printf("  Q factor: %.1f

", params[2]);

    /* Setup frequency sweep from 2.0 to 3.0 GHz */
    size_t n_points = 201;
    vswr_sweep_t sweep;
    sweep.num_points = n_points;
    sweep.frequencies_hz = (double *)malloc(n_points * sizeof(double));
    sweep.vswr = (double *)malloc(n_points * sizeof(double));
    sweep.return_loss_db = (double *)malloc(n_points * sizeof(double));
    sweep.reflection_coeff = (double *)malloc(n_points * sizeof(double));

    double f_start = 2.0e9, f_stop = 3.0e9;
    for (size_t i = 0; i < n_points; i++) {
        sweep.frequencies_hz[i] = f_start + (f_stop - f_start) * i / (n_points - 1);
    }

    antenna_test_params_t test_params;
    test_params.characteristic_impedance = 50.0;
    test_params.frequency_hz = params[0];

    int ret = vswr_frequency_sweep(&test_params, &sweep, dipole_impedance, params);
    if (ret != 0) {
        printf("ERROR: Frequency sweep failed!
");
        return 1;
    }

    printf("Frequency Sweep Results:
");
    printf("  Best VSWR: %.3f at %.3f GHz
",
        sweep.min_vswr, sweep.center_frequency / 1e9);

    /* Find VSWR < 2.0 bandwidth */
    double f_low, f_high;
    ret = vswr_bandwidth_find(&sweep, 2.0, &f_low, &f_high);
    if (ret == 0) {
        printf("  VSWR < 2.0 bandwidth: %.3f - %.3f GHz (%.1f MHz)
",
            f_low / 1e9, f_high / 1e9, (f_high - f_low) / 1e6);
    } else {
        printf("  VSWR < 2.0 bandwidth: NOT ACHIEVED (target too tight)
");
    }

    /* Print VSWR at several key frequencies */
    printf("
Key frequency points:
");
    double check_freqs[] = {2.0e9, 2.4e9, 2.45e9, 2.5e9, 2.4835e9, 3.0e9};
    for (int i = 0; i < 6; i++) {
        complex_t z = dipole_impedance(check_freqs[i], params);
        vswr_result_t r = vswr_measure(z, 50.0);
        printf("  %.4f GHz: Z=%.1f+j%.1f Ohm, VSWR=%.2f, RL=%.1f dB
",
            check_freqs[i] / 1e9, z.real, z.imag,
            r.vswr, r.return_loss_db);
    }

    vswr_sweep_free(&sweep);
    printf("
Measurement simulation complete.
");
    return 0;
}
