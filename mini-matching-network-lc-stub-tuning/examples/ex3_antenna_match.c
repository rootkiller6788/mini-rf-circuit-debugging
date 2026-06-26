/**
 * ex3_antenna_match.c -- Example: Antenna Impedance Matching
 *
 * L7 Application: Match a GPS patch antenna (typically 50 Ohm but
 * can vary with ground plane size) to a 50 Ohm receiver input.
 *
 * Demonstrates:
 *   - Antenna matching context
 *   - Impedance matching for GPS L1 frequency (1.57542 GHz)
 *   - Efficiency analysis including mismatch and balun losses
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "match_defs.h"
#include "match_math.h"
#include "match_lumped.h"
#include "match_analysis.h"

int main(void) {
    printf("==========================================================\n");
    printf("  Example 3: GPS Antenna Impedance Matching\n");
    printf("  Design goal: Match GPS L1 antenna to 50 Ohm receiver\n");
    printf("==========================================================\n\n");

    /* GPS L1 antenna typical impedance (with ground plane effects) */
    antenna_match_context_t ant;
    memset(&ant, 0, sizeof(ant));
    ant.antenna_impedance.r = 42.0;
    ant.antenna_impedance.x = -8.0;
    ant.antenna_efficiency = 0.92;
    ant.requires_balun = 1;
    ant.balun_ratio = 1.0;
    ant.ground_plane_size_m = 0.07;
    ant.antenna_height_m = 0.004;

    printf("Antenna parameters:\n");
    printf("  Feed impedance: %.1f + j%.1f Ohm\n",
           ant.antenna_impedance.r, ant.antenna_impedance.x);
    printf("  Radiation efficiency: %.1f%%\n", ant.antenna_efficiency * 100.0);
    printf("  Ground plane: %.0f x %.0f mm\n",
           ant.ground_plane_size_m * 1e3, ant.ground_plane_size_m * 1e3);
    printf("  Balun required: %s\n\n", ant.requires_balun ? "Yes" : "No");

    /* Design matching network */
    match_spec_t spec;
    memset(&spec, 0, sizeof(spec));
    spec.z0 = 50.0;
    spec.z_load = ant.antenna_impedance;
    spec.z_source.r = 50.0; spec.z_source.x = 0.0;
    spec.freq_hz = 1.57542e9;
    spec.target_vswr = 1.5;
    spec.max_component_q = 60.0;
    spec.min_inductance_h = 0.5e-9;
    spec.max_inductance_h = 50e-9;
    spec.min_capacitance_f = 0.2e-12;
    spec.max_capacitance_f = 20e-12;

    printf("Designing L-network at %.3f GHz...\n", spec.freq_hz / 1e9);

    match_result_t result;
    int status = l_match_auto_select(&spec, &result);

    if (status != MATCH_OK) {
        printf("ERROR: Matching failed (code %d)\n", status);
        printf("Trying alternative: single-stub matching...\n");
        spec.velocity_factor = 0.66;
        status = single_stub_auto_design(&spec, &result);
    }

    if (status != MATCH_OK) {
        printf("All matching methods failed.\n");
        return 1;
    }

    printf("Match succeeded with topology: ");
    switch (result.network_type) {
        case MATCH_TYPE_L: printf("L-network\n"); break;
        case MATCH_TYPE_STUB_SINGLE: printf("Single stub\n"); break;
        default: printf("Other\n");
    }

    /* Analyze total system efficiency */
    double total_eff;
    antenna_match_analysis(&ant, &result, &total_eff);

    printf("\nSystem performance:\n");
    printf("  Antenna radiation efficiency: %.1f%%\n", ant.antenna_efficiency * 100.0);
    printf("  Mismatch efficiency (after matching): %.1f%%\n",
           100.0 * mismatch_efficiency(gamma_mag_from_vswr(result.achieved_vswr)));
    printf("  Total system efficiency: %.1f%% (%.2f dB loss)\n",
           total_eff * 100.0, -10.0 * log10(total_eff));
    printf("  Achieved VSWR at %.3f GHz: %.2f\n",
           spec.freq_hz / 1e9, result.achieved_vswr);
    printf("  Estimated bandwidth (VSWR<2.0): %.1f MHz\n",
           result.bandwidth_hz / 1e6);

    /* GPS L1 bandwidth is 2.046 MHz (C/A code) — check if we cover it */
    if (result.bandwidth_hz > 2.046e6) {
        printf("  [OK] Bandwidth covers GPS C/A code (2.046 MHz)\n");
    } else {
        printf("  [WARNING] Bandwidth may be insufficient for GPS C/A code\n");
    }

    match_result_free(&result);
    printf("\nExample 3 completed successfully.\n");
    return 0;
}