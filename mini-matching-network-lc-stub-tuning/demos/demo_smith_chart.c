/**
 * demo_smith_chart.c -- Demo: Smith Chart Visualization Data Generator
 *
 * Generates CSV data for Smith chart visualization:
 *   - Constant VSWR circles
 *   - Admittance grid lines
 *   - Matching trajectory for single-stub tuning
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "match_defs.h"
#include "match_math.h"
#include "match_stub.h"

int main(void) {
    printf("Smith Chart Data Generator\n");
    printf("==========================\n\n");

    double z0 = 50.0;
    int n_pts = 360;
    double vswr_values[] = {1.2, 1.5, 2.0, 3.0, 5.0};
    int n_vswr = 5;

    printf("Generating constant VSWR circles...\n");
    for (int v = 0; v < n_vswr; v++) {
        double vswr = vswr_values[v];
        double gamma_radius = (vswr - 1.0) / (vswr + 1.0);
        printf("  VSWR=%.1f: |Gamma| = %.4f (Return Loss = %.1f dB)\n",
               vswr, gamma_radius, -20.0 * log10(gamma_radius));
    }

    printf("\nMatching trajectory example (100 Ohm load):\n");
    impedance_t zl = {100.0, 0.0};
    reflection_coeff_t gamma_load;
    reflection_coefficient_calc(&zl, z0, &gamma_load);
    printf("  Load Gamma = %.3f @ %.1f deg\n",
           gamma_load.mag, gamma_load.phase * 180.0 / M_PI);

    printf("\nRotating toward generator (stub matching):\n");
    printf("  Distance |    |Gamma|  |  Phase (deg)\n");
    printf("  ---------+-----------+-------------\n");
    for (int i = 0; i <= 36; i += 3) {
        double dist_lambda = i / 36.0 * 0.5;
        double beta_d = 2.0 * M_PI * dist_lambda;
        reflection_coeff_t gamma_rot;
        gamma_rotate_toward_generator(&gamma_load, beta_d, &gamma_rot);
        printf("  %.3f*lam |   %.4f   |  %7.1f\n",
               dist_lambda, gamma_rot.mag, gamma_rot.phase * 180.0 / M_PI);
    }

    printf("\nDemo completed.\n");
    return 0;
}