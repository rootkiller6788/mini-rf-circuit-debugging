/**
 * bench_match.c -- Performance Benchmarks for Matching Library
 *
 * Measures execution time of core matching operations.
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <math.h>
#include "match_defs.h"
#include "match_math.h"
#include "match_lumped.h"
#include "match_stub.h"
#include "match_analysis.h"

static double get_time_ms(void) {
    return (double)clock() / CLOCKS_PER_SEC * 1000.0;
}

int main(void) {
    printf("Matching Network Library Benchmarks\n");
    printf("====================================\n\n");

    impedance_t zl = {50.0, 0.0};
    reflection_coeff_t gamma;
    vswr_metrics_t vm;
    int n_iter = 1000000;
    double start, elapsed;

    /* Benchmark 1: reflection_coefficient_calc */
    start = get_time_ms();
    for (int i = 0; i < n_iter; i++) {
        reflection_coefficient_calc(&zl, 50.0, &gamma);
    }
    elapsed = get_time_ms() - start;
    printf("  reflection_coeff calc: %.2f ms (%d iters) = %.1f ns/op\n",
           elapsed, n_iter, elapsed * 1000.0 / n_iter);

    /* Benchmark 2: vswr_from_gamma_mag */
    start = get_time_ms();
    for (int i = 0; i < n_iter; i++) {
        vswr_from_gamma_mag(0.3, &vm);
    }
    elapsed = get_time_ms() - start;
    printf("  VSWR from Gamma:       %.2f ms (%d iters) = %.1f ns/op\n",
           elapsed, n_iter, elapsed * 1000.0 / n_iter);

    /* Benchmark 3: impedance_to_admittance */
    admittance_t yl;
    start = get_time_ms();
    for (int i = 0; i < n_iter; i++) {
        impedance_to_admittance(&zl, &yl);
    }
    elapsed = get_time_ms() - start;
    printf("  Z to Y conversion:     %.2f ms (%d iters) = %.1f ns/op\n",
           elapsed, n_iter, elapsed * 1000.0 / n_iter);

    /* Benchmark 4: tline_input_impedance */
    impedance_t zin;
    start = get_time_ms();
    for (int i = 0; i < n_iter; i++) {
        tline_input_impedance(&zl, 50.0, M_PI/4.0, &zin);
    }
    elapsed = get_time_ms() - start;
    printf("  T-line Z_in:           %.2f ms (%d iters) = %.1f ns/op\n",
           elapsed, n_iter, elapsed * 1000.0 / n_iter);

    /* Benchmark 5: L-match design */
    match_spec_t spec;
    memset(&spec, 0, sizeof(spec));
    spec.z0 = 50.0;
    spec.z_load.r = 25.0; spec.z_load.x = 0.0;
    spec.freq_hz = 2.4e9;
    spec.target_vswr = 2.0;
    match_result_t result;
    n_iter = 100000;

    start = get_time_ms();
    for (int i = 0; i < n_iter; i++) {
        l_match_design(&spec, &result);
    }
    elapsed = get_time_ms() - start;
    printf("  L-match design:        %.2f ms (%d iters) = %.1f us/op\n",
           elapsed, n_iter, elapsed * 1000.0 / n_iter);

    /* Benchmark 6: Frequency sweep */
    n_iter = 1000;
    start = get_time_ms();
    for (int i = 0; i < n_iter; i++) {
        match_frequency_sweep(&spec, &result, 2.0e9, 3.0e9, 201);
        match_result_free(&result);
    }
    elapsed = get_time_ms() - start;
    printf("  Freq sweep (201 pts):  %.2f ms (%d iters) = %.1f us/op\n",
           elapsed, n_iter, elapsed * 1000.0 / n_iter);

    printf("\nBenchmarks completed.\n");
    return 0;
}