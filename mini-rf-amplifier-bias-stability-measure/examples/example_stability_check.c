/**
 * @file example_stability_check.c
 * @brief L6: Stability analysis of an RF transistor at multiple frequencies
 *
 * Demonstrates frequency sweep stability analysis and identifies
 * potential oscillation frequencies.
 */
#include "bias_types.h"
#include "stability_factors.h"
#include <stdio.h>
#include <math.h>
#include <stdlib.h>

int main(void) {
    printf("=== RF Amplifier Stability Analysis ===

");
    int n_freqs = 5;
    double freqs[] = {0.5e9, 1.0e9, 2.0e9, 4.0e9, 8.0e9};

    SMatrix s_params[5];
    s_params[0] = (SMatrix){0.5e9, 0.8, 0.1, 0.9, 0.1, 0.02, 0.1, 0.01, 0.05, 3.0, 0.1, 0.6, 0.1};
    s_params[1] = (SMatrix){1.0e9, 0.7, 0.1, 0.8, 0.1, 0.02, 0.1, 0.01, 0.05, 3.5, 0.1, 0.5, 0.1};
    s_params[2] = (SMatrix){2.0e9, 0.5, 0.05, 0.6, 0.05, 0.01, 0.05, 0.01, 0.03, 4.0, 0.05, 0.4, 0.05};
    s_params[3] = (SMatrix){4.0e9, 0.4, -0.1, 0.5, -0.1, 0.02, 0.05, 0.02, 0.05, 3.0, 0.1, 0.5, -0.1};
    s_params[4] = (SMatrix){8.0e9, 0.6, -0.2, 0.7, -0.2, 0.05, 0.1, 0.05, 0.1, 2.0, 0.2, 0.7, -0.2};

    printf("%-12s %8s %8s %8s %8s %8s
",
           "Freq", "K", "|Delta|", "mu", "MSG(dB)", "Stable");
    printf("-------------------------------------------------------
");

    for (int i = 0; i < n_freqs; i++) {
        RollettStability r = compute_rollett_stability(&s_params[i]);
        SternStability st = compute_stern_stability(&s_params[i]);
        MaxGain mg = compute_max_gain(&s_params[i], &r);

        printf("%-12s %8.3f %8.3f %8.3f %8.1f %8s
",
               i==0?"500 MHz": i==1?"1.0 GHz": i==2?"2.0 GHz": i==3?"4.0 GHz":"8.0 GHz",
               r.K, r.delta_mag, st.mu, mg.msg_db,
               r.is_unconditionally_stable ? "YES" : "NO");
    }

    double freq_unstable, min_k;
    StabilitySweep *sweep = stability_sweep_alloc(n_freqs);
    for (int i = 0; i < n_freqs; i++) {
        sweep->freq_hz[i] = freqs[i];
        RollettStability r = compute_rollett_stability(&s_params[i]);
        sweep->K_factor[i] = r.K;
    }
    if (find_most_unstable_point(sweep, &freq_unstable, &min_k)) {
        printf("
WARNING: Potential instability at %.1f GHz (K=%.3f)
",
               freq_unstable/1e9, min_k);
    } else {
        printf("
Amplifier is stable across all frequencies.
");
    }
    stability_sweep_free(sweep);
    printf("
=== Analysis Complete ===
");
    return 0;
}
