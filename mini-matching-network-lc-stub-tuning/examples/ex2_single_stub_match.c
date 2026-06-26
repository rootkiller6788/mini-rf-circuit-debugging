/**
 * ex2_single_stub_match.c -- Example: Single-Stub Matching Design
 *
 * L6 Canonical Problem: Design a single shunt-stub matching network
 * to match a 100+j0 Ohm load to 50 Ohm at 3.0 GHz using microstrip.
 *
 * Demonstrates:
 *   - Two single-stub solutions
 *   - Physical stub dimensions on Rogers 4350B substrate
 *   - Stub frequency response
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "match_defs.h"
#include "match_math.h"
#include "match_stub.h"
#define M_PI 3.14159265358979323846


int main(void) {
    printf("==========================================================\n");
    printf("  Example 2: Single-Stub Matching Network Design\n");
    printf("  Design goal: Match 100 Ohm to 50 Ohm at 3.0 GHz\n");
    printf("==========================================================\n\n");

    match_spec_t spec;
    memset(&spec, 0, sizeof(spec));
    spec.z0 = 50.0;
    spec.z_load.r = 100.0;
    spec.z_load.x = 0.0;
    spec.freq_hz = 3.0e9;
    spec.target_vswr = 2.0;
    spec.velocity_factor = 0.66;
    spec.er_eff = 3.48;
    spec.substrate = SUBSTRATE_ROGERS_4350;
    spec.substrate_height_m = 0.000508;

    printf("Specification:\n");
    printf("  Z0 = %.1f Ohm\n", spec.z0);
    printf("  Z_load = %.1f + j%.1f Ohm\n", spec.z_load.r, spec.z_load.x);
    printf("  Frequency = %.1f GHz\n", spec.freq_hz / 1e9);
    printf("  Substrate = Rogers 4350B, h = %.3f mm\n", spec.substrate_height_m * 1e3);
    printf("\n");

    match_result_t result;
    int status = single_stub_shunt_design(&spec, &result);

    if (status != MATCH_OK) {
        printf("ERROR: Single-stub design failed (code %d)\n", status);
        return 1;
    }

    printf("Found %d solution(s):\n\n", result.single_stub_num_solutions);

    for (int s = 0; s < result.single_stub_num_solutions; s++) {
        single_stub_solution_t *sol = &result.single_stub_sol[s];
        printf("Solution %d:\n", s + 1);
        printf("  Distance from load to stub: %.2f mm (%.3f lambda)\n",
               sol->stub.dist_from_load_m * 1e3,
               sol->stub.dist_from_load_m /
               (299792458.0 * spec.velocity_factor / spec.freq_hz));
        printf("  Stub type: %s\n",
               sol->stub.type == STUB_SHUNT_SHORT ? "Shunt Short" :
               sol->stub.type == STUB_SHUNT_OPEN  ? "Shunt Open"  : "Other");
        printf("  Stub electrical length: %.1f degrees\n",
               sol->stub.electrical_length_rad * 180.0 / M_PI);
        printf("  Stub physical length: %.2f mm\n",
               sol->stub.physical_length_m * 1e3);
        printf("  Stub Z0: %.1f Ohm\n", sol->stub.z0_stub);
        printf("\n");
    }

    /* Calculate microstrip width for 50 Ohm line on this substrate */
    double width_50;
    microstrip_line_width(50.0, 3.48, 0.000508, &width_50);
    printf("Microstrip dimensions for 50-Ohm line:\n");
    printf("  Width = %.2f mm (W/h = %.2f)\n",
           width_50 * 1e3, width_50 / 0.000508);
    double er_eff = microstrip_effective_er(3.48, width_50, 0.000508);
    printf("  Effective Er = %.3f\n", er_eff);
    printf("  Lambda/4 at 3 GHz = %.2f mm\n",
           299792458.0 * 0.66 / 3.0e9 / 4.0 * 1e3);

    printf("\nExample 2 completed successfully.\n");
    return 0;
}