/**
 * ex4_broadband_match.c -- Example: Broadband Matching Network
 *
 * L8 Advanced: Design a broadband matching network comparing
 * L-network vs tapered-line approaches.
 *
 * Demonstrates:
 *   - Bode-Fano bandwidth limit analysis
 *   - Tapered impedance transformer design
 *   - Trade-off between bandwidth and complexity
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "match_defs.h"
#include "match_math.h"
#include "match_lumped.h"
#include "match_stub.h"
#include "match_analysis.h"
#define M_PI 3.14159265358979323846


int main(void) {
    printf("==========================================================\n");
    printf("  Example 4: Broadband Matching Network Comparison\n");
    printf("  Compare L-network vs Tapered-line for 50->100 Ohm\n");
    printf("==========================================================\n\n");

    match_spec_t spec;
    memset(&spec, 0, sizeof(spec));
    spec.z0 = 50.0;
    spec.z_load.r = 100.0;
    spec.z_load.x = 0.0;
    spec.freq_hz = 10.0e9;
    spec.target_vswr = 1.5;
    spec.velocity_factor = 0.66;
    spec.max_component_q = 100.0;
    spec.min_inductance_h = 1e-12;
    spec.max_inductance_h = 1e-6;
    spec.min_capacitance_f = 1e-15;
    spec.max_capacitance_f = 1e-9;

    printf("Specification: %.0f Ohm to %.0f Ohm at %.0f GHz\n\n",
           spec.z0, spec.z_load.r, spec.freq_hz / 1e9);

    /* --- Part 1: Bode-Fano Limit --- */
    printf("--- Bode-Fano Theoretical Limit ---\n");
    bode_fano_limit_t bf;
    match_result_t dummy;
    memset(&dummy, 0, sizeof(dummy));
    bode_fano_limit(&spec, &dummy, &bf);
    printf("  Integral limit: %.4e\n", bf.integral_limit);
    printf("  For VSWR < %.1f: |Gamma| < %.3f\n",
           spec.target_vswr, gamma_mag_from_vswr(spec.target_vswr));
    printf("  Achievable bandwidth: %.1f GHz (%.1f%%)\n\n",
           bf.achievable_bw_hz / 1e9,
           bf.achievable_bw_hz / spec.freq_hz * 100.0);

    /* --- Part 2: L-Network --- */
    printf("--- L-Network (Narrow-band) ---\n");
    match_result_t result_l;
    int status = l_match_design(&spec, &result_l);
    if (status == MATCH_OK) {
        double ql = l_match_loaded_q(&spec, &result_l);
        double bw = l_match_bandwidth_estimate(&spec, &result_l, spec.target_vswr);
        printf("  Loaded Q: %.2f\n", ql);
        printf("  Estimated BW (VSWR<%.1f): %.1f MHz (%.1f%%)\n",
               spec.target_vswr, bw / 1e6, bw / spec.freq_hz * 100.0);
        printf("  Components: ");
        if (result_l.lumped_components.series_element.value > 1e-9)
            printf("L=%.2f nH, ", result_l.lumped_components.series_element.value * 1e9);
        if (result_l.lumped_components.shunt_element.value > 1e-12)
            printf("C=%.2f pF\n", result_l.lumped_components.shunt_element.value * 1e12);
        else
            printf("L=%.2f nH\n", result_l.lumped_components.shunt_element.value * 1e9);
    } else {
        printf("  L-network design failed.\n");
    }

    /* --- Part 3: Tapered Line --- */
    printf("\n--- Tapered Line (Broadband) ---\n");
    tapered_line_t taper;
    memset(&taper, 0, sizeof(taper));
    taper.num_sections = 20;
    taper.length_m = 0.015;
    status = tapered_line_exponential(&spec, &taper);
    if (status == MATCH_OK) {
        printf("  Exponential taper, %d sections, length = %.1f mm\n",
               taper.num_sections, taper.length_m * 1e3);
        printf("  Section impedances (first/last): %.1f / %.1f Ohm\n",
               taper.section_impedances[0],
               taper.section_impedances[taper.num_sections - 1]);
        printf("  Max reflection in passband: %.4f (%.1f dB return loss)\n",
               taper.max_reflection,
               -20.0 * log10(taper.max_reflection > 1e-15 ? taper.max_reflection : 1e-15));
    }

    /* --- Part 4: Triangular Taper --- */
    printf("\n--- Triangular Taper (Lower Side-lobes) ---\n");
    tapered_line_t taper_tri;
    memset(&taper_tri, 0, sizeof(taper_tri));
    taper_tri.num_sections = 20;
    taper_tri.length_m = 0.020;
    status = tapered_line_triangular(&spec, &taper_tri);
    if (status == MATCH_OK) {
        printf("  Triangular taper, %d sections, length = %.1f mm\n",
               taper_tri.num_sections, taper_tri.length_m * 1e3);
        printf("  Longer taper reduces low-frequency reflection at cost of size.\n");
    }

    /* --- Part 5: Comparison --- */
    printf("\n--- Comparison Summary ---\n");
    printf("  L-network:    ~%.0f MHz BW, 2 components, minimal size\n",
           l_match_bandwidth_estimate(&spec, &result_l, spec.target_vswr) / 1e6);
    printf("  Tapered line: ~%.0f GHz BW, N sections, larger size\n",
           spec.freq_hz * 0.5 / 1e9);
    printf("  Trade-off: BW <-> complexity <-> size\n");

    free(taper.section_lengths);
    free(taper.section_impedances);
    free(taper_tri.section_lengths);
    free(taper_tri.section_impedances);
    match_result_free(&result_l);

    printf("\nExample 4 completed successfully.\n");
    return 0;
}