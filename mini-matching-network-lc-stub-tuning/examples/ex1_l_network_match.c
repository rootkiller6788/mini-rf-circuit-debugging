/**
 * ex1_l_network_match.c -- Example: L-Network Matching Design
 *
 * L6 Canonical Problem: Design a lumped-element LC matching network
 * to match a 25+j15 Ohm load to a 50 Ohm system at 2.4 GHz.
 *
 * Demonstrates:
 *   - Four L-network topologies
 *   - Auto-selection of best topology
 *   - Component value calculation
 *   - Bandwidth estimation
 *   - Frequency response sweep
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "match_defs.h"
#include "match_math.h"
#include "match_lumped.h"
#include "match_analysis.h"

#define M_PI 3.14159265358979323846

int main(void) {
    printf("==========================================================\n");
    printf("  Example 1: L-Network Matching Design\n");
    printf("  Design goal: Match 25+j15 Ohm to 50 Ohm at 2.4 GHz\n");
    printf("==========================================================\n\n");

    /* Define matching specification */
    match_spec_t spec;
    memset(&spec, 0, sizeof(spec));
    spec.z0 = 50.0;
    spec.z_load.r = 25.0;
    spec.z_load.x = 15.0;
    spec.z_source.r = 50.0;
    spec.z_source.x = 0.0;
    spec.freq_hz = 2.4e9;
    spec.target_vswr = 1.5;
    spec.target_bandwidth_hz = 200e6;
    spec.max_component_q = 100.0;
    spec.min_inductance_h = 0.1e-9;
    spec.max_inductance_h = 100e-9;
    spec.min_capacitance_f = 0.1e-12;
    spec.max_capacitance_f = 100e-12;

    printf("Specification:\n");
    printf("  Z0 = %.1f Ohm\n", spec.z0);
    printf("  Z_load = %.1f + j%.1f Ohm\n", spec.z_load.r, spec.z_load.x);
    printf("  Frequency = %.2f GHz\n", spec.freq_hz / 1e9);
    printf("  Target VSWR < %.1f\n", spec.target_vswr);
    printf("  Target BW = %.0f MHz\n\n", spec.target_bandwidth_hz / 1e6);

    /* Auto-select best L-network topology */
    match_result_t result;
    int status = l_match_auto_select(&spec, &result);

    if (status != MATCH_OK) {
        printf("ERROR: L-match design failed (code %d)\n", status);
        return 1;
    }

    printf("Auto-selected topology:\n");
    switch (result.l_topology) {
        case L_MATCH_SERIES_L_SHUNT_C:
            printf("  Series L + Shunt C (LP characteristic)\n"); break;
        case L_MATCH_SHUNT_C_SERIES_L:
            printf("  Shunt C + Series L (LP characteristic)\n"); break;
        case L_MATCH_SERIES_C_SHUNT_L:
            printf("  Series C + Shunt L (HP characteristic)\n"); break;
        case L_MATCH_SHUNT_L_SERIES_C:
            printf("  Shunt L + Series C (HP characteristic)\n"); break;
        default: printf("  Unknown\n");
    }

    printf("\nComponent values:\n");
    double l_val = result.lumped_components.series_element.value;
    double c_val = result.lumped_components.shunt_element.value;
    printf("  Series element: ");
    if (l_val > 1e-9) printf("%.2f nH\n", l_val * 1e9);
    else if (c_val > 1e-12) printf("%.2f pF\n", c_val * 1e12);
    printf("  Shunt element:  ");
    if (c_val > 1e-12) printf("%.2f pF\n", c_val * 1e12);
    else if (l_val > 1e-9) printf("%.2f nH\n", l_val * 1e9);

    printf("\nPerformance metrics:\n");
    double ql = l_match_loaded_q(&spec, &result);
    double bw = l_match_bandwidth_estimate(&spec, &result, spec.target_vswr);
    double il = l_match_insertion_loss(&spec, &result);
    printf("  Loaded Q = %.2f\n", ql);
    printf("  Estimated BW = %.1f MHz\n", bw / 1e6);
    printf("  Insertion loss = %.3f dB\n", il);

    /* Frequency sweep */
    printf("\nFrequency sweep (2.2-2.6 GHz):\n");
    status = match_frequency_sweep(&spec, &result, 2.2e9, 2.6e9, 51);
    if (status == MATCH_OK) {
        double f_low, f_high, measured_bw;
        match_find_bandwidth(&spec, &result, spec.target_vswr,
                              &f_low, &f_high, &measured_bw);
        printf("  VSWR < %.1f from %.3f GHz to %.3f GHz\n",
               spec.target_vswr, f_low/1e9, f_high/1e9);
        printf("  Measured bandwidth = %.1f MHz\n", measured_bw / 1e6);

        /* Show key frequency points */
        printf("\n  Frequency (GHz) | VSWR | S11 (dB)\n");
        printf("  ----------------+------+----------\n");
        for (int i = 0; i < 51; i += 10) {
            printf("  %14.3f | %4.2f | %8.2f\n",
                   result.freq_array[i] / 1e9,
                   result.vswr_array[i],
                   result.s11_db_array[i]);
        }
    }

    match_result_free(&result);
    printf("\nExample 1 completed successfully.\n");
    return 0;
}