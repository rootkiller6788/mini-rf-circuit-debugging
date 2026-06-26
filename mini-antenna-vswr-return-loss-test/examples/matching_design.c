/**
 * @example matching_design.c
 * @brief Design and analyze an L-network matching circuit for an antenna
 *
 * L6 Canonical Problem: Single-frequency impedance matching
 * Demonstrates: L-network synthesis, VSWR verification, Monte Carlo analysis
 */
#include "matching_network.h"
#include "impedance.h"
#include "antenna_vswr.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

int main(void) {
    printf("=== Antenna Matching Network Design ===

");

    /* Problem: Match a 25 Ohm antenna to 50 Ohm system at 2.4 GHz */
    impedance_t z_antenna = {25.0, 0.0};   /* Antenna input impedance */
    impedance_t z_system   = {50.0, 0.0};   /* System impedance (e.g., radio) */
    double freq = 2.4e9;

    printf("Design specifications:
");
    printf("  Frequency: %.2f GHz
", freq / 1e9);
    printf("  Antenna Z: %.1f + j%.1f Ohm
", z_antenna.resistance, z_antenna.reactance);
    printf("  System Z:  %.1f Ohm

", z_system.resistance);

    /* Design L-network (low-pass topology) */
    l_network_t ln = l_network_design(z_antenna, z_system, freq, 0);
    printf("L-Network Design (Low-Pass):
");
    printf("  Q = %.2f, Estimated BW = %.1f%%
", ln.q_network, ln.bw_percent);
    if (ln.series_element.is_inductor)
        printf("  Series L = %.3f nH
", ln.series_element.value * 1e9);
    else
        printf("  Series C = %.3f pF
", ln.series_element.value * 1e12);
    if (ln.shunt_element.is_inductor)
        printf("  Shunt L  = %.3f nH
", ln.shunt_element.value * 1e9);
    else
        printf("  Shunt C  = %.3f pF
", ln.shunt_element.value * 1e12);

    /* Verify VSWR at design frequency */
    impedance_t z_in = l_network_input_impedance(&ln, z_antenna);
    complex_t gamma = reflection_coefficient_from_impedance(
        (complex_t){z_in.resistance, z_in.reactance}, 50.0);
    double vswr_at_design = l_network_vswr_at_freq(&ln, z_antenna, freq);
    printf("
Verification at %.2f GHz:
", freq / 1e9);
    printf("  Input impedance: %.2f + j%.2f Ohm
", z_in.resistance, z_in.reactance);
    printf("  VSWR: %.3f
", vswr_at_design);

    /* Check VSWR across a frequency band */
    printf("
VSWR vs Frequency (%.1f - %.1f GHz):
", 2.0, 2.8);
    for (double f = 2.0e9; f <= 2.8e9; f += 0.1e9) {
        double v = l_network_vswr_at_freq(&ln, z_antenna, f);
        printf("  %.1f GHz: VSWR = %.3f%s
", f / 1e9, v, v <= 2.0 ? " (OK)" : "");
    }

    /* Bandwidth calculation */
    double bw = l_network_bandwidth(&ln, 2.0);
    printf("
VSWR < 2.0 bandwidth: %.1f%% = %.1f MHz
",
        bw, bw * freq / 100.0 / 1e6);

    /* Monte Carlo analysis with 5% component tolerance */
    double mean_vswr, worst_vswr, stddev_vswr;
    l_network_monte_carlo(&ln, z_antenna, freq, 5.0, 1000,
                           &mean_vswr, &worst_vswr, &stddev_vswr);
    printf("
Monte Carlo Analysis (1000 trials, +/-5%% tolerance):
");
    printf("  Mean VSWR:   %.3f
", mean_vswr);
    printf("  Worst VSWR:  %.3f
", worst_vswr);
    printf("  Std Dev:     %.4f
", stddev_vswr);

    /* Compare with Pi-network */
    pi_network_t pn = pi_network_design(z_antenna, z_system, freq, 3.0);
    printf("
Pi-Network Alternative (Q=3.0):
");
    printf("  C_input  = %.3f pF
", pn.shunt_input.value * 1e12);
    printf("  L_series = %.3f nH
", pn.series_middle.value * 1e9);
    printf("  C_output = %.3f pF
", pn.shunt_output.value * 1e12);

    double vswr_pi = pi_network_vswr_at_freq(&pn, z_antenna, freq);
    printf("  VSWR at %.2f GHz: %.3f
", freq / 1e9, vswr_pi);

    return 0;
}
