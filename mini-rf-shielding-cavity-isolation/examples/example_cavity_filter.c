/**
 * @example example_cavity_filter.c
 * @brief Cavity resonator filter design example (L6)
 *
 * Designs a 3-pole Chebyshev bandpass cavity filter at 10 GHz
 * with 100 MHz bandwidth. Computes cavity dimensions,
 * inter-resonator couplings, and expected performance.
 */

#include <stdio.h>
#include <math.h>
#include <string.h>
#include "rf_shielding.h"
#include "cavity_resonator.h"
#include "rf_cavity_modes.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

int main(void)
{
    printf("=== Cavity Resonator Filter Design ===\n");
    printf("Spec: 10 GHz, 100 MHz BW, 3-pole Chebyshev (0.1 dB ripple)\n\n");

    double f0 = 10.0e9;
    double bw = 100.0e6;
    double fbw = bw / f0;

    /* Step 1: Cavity dimensions */
    printf("Step 1 - Cavity Dimensioning (TE101 mode):\n");
    cavity_mode_indices_t mode = {1, 0, 1, CAVITY_MODE_TE};
    rect_cavity_dims_t dims;
    memset(&dims, 0, sizeof(dims));

    cavity_design_for_frequency(f0, CAVITY_RECTANGULAR, &mode, 1.0, &dims);
    printf("  Cavity dimensions: a=%.2f, b=%.2f, d=%.2f mm\n",
           dims.a_m * 1000.0, dims.b_m * 1000.0, dims.d_m * 1000.0);

    double f0_check = rect_cavity_resonant_freq(&dims, &mode, 1.0, 1.0);
    printf("  Resonant frequency: %.3f GHz\n", f0_check / 1e9);
    printf("\n");

    /* Step 2: Quality factor */
    printf("Step 2 - Quality Factor Analysis:\n");
    double q0 = rect_cavity_quality_factor(&dims, f0, 5.80e7, 1.0);
    printf("  Unloaded Q0 (copper): %.0f\n", q0);

    /* For comparison: silver-plated */
    double q0_ag = rect_cavity_quality_factor(&dims, f0, 6.20e7, 1.0);
    printf("  Unloaded Q0 (silver-plated): %.0f\n", q0_ag);
    printf("  Silver plating improves Q by: %.1f%%\n",
           (q0_ag - q0) / q0 * 100.0);

    /* Estimate: Q with surface roughness */
    /* Hansen roughness model: Q_rough ≈ Q_smooth/(1+2·Rq/δ) */
    double rq = 0.4e-6;  /* 0.4 um RMS roughness */
    skin_effect_params_t skin;
    skin_depth_compute(5.80e7, 1.0, f0, &skin);
    double roughness_factor = 1.0 + 2.0 * rq / skin.skin_depth_m;
    double q0_rough = q0 / roughness_factor;
    printf("  Q0 with 0.4um roughness: %.0f\n", q0_rough);
    printf("\n");

    /* Step 3: Filter synthesis */
    printf("Step 3 - Coupled-Resonator Filter Synthesis:\n");

    double coupling_k[2];
    double qe_in, qe_out;

    cavity_spec_t spec;
    memset(&spec, 0, sizeof(spec));
    spec.geometry = CAVITY_RECTANGULAR;
    spec.dims.rect = dims;
    spec.material.fill_epsilon_r = 1.0;
    spec.material.fill_mu_r = 1.0;
    spec.material.wall_conductivity = 5.80e7;

    /* Compute using our cavity_coupling functions indirectly */
    printf("  Fractional bandwidth: %.1f%%\n", fbw * 100.0);

    /* Typicle Chebyshev 0.1dB ripple, N=3: g=[1.0316, 1.1474, 1.0316, 1.0] */
    double g[] = {1.0, 1.0316, 1.1474, 1.0316, 1.0};

    qe_in  = g[0] * g[1] / fbw;
    qe_out = g[3] * g[4] / fbw;

    coupling_k[0] = fbw / sqrt(g[1] * g[2]);
    coupling_k[1] = fbw / sqrt(g[2] * g[3]);

    printf("  Input external Qe: %.1f\n", qe_in);
    printf("  Output external Qe: %.1f\n", qe_out);
    printf("  k12 coupling: %.5f\n", coupling_k[0]);
    printf("  k23 coupling: %.5f\n", coupling_k[1]);

    /* Compute loaded Q for each resonator */
    double beta_in = q0 / qe_in;
    double ql_r1 = cavity_loaded_q(q0, beta_in);
    double ql_r3 = cavity_loaded_q(q0, beta_in);  /* Symmetric */
    printf("\n  Resonator 1: QL = %.0f (beta_in = %.2f)\n", ql_r1, beta_in);
    printf("  Resonator 3: QL = %.0f (beta_out = %.2f)\n", ql_r3, beta_in);
    printf("\n");

    /* Step 4: Spurious mode analysis */
    printf("Step 4 - Spurious Mode Analysis:\n");

    cavity_mode_spectrum_t spectrum;
    memset(&spectrum, 0, sizeof(spectrum));
    cavity_mode_spectrum_generate(&spec, f0 * 0.5, f0 * 3.0, &spectrum);

    printf("  Modes between %.1f-%.1f GHz: %d\n",
           f0 * 0.5 / 1e9, f0 * 3.0 / 1e9, spectrum.num_modes);

    /* Check for nearby spurious modes */
    cavity_mode_indices_t desired = {1, 0, 1, CAVITY_MODE_TE};
    cavity_mode_indices_t spurious[10];
    int num_spurious = 0;
    spurious_mode_identify(&spectrum, &desired, f0, bw * 3.0,
                            spurious, 10, &num_spurious);
    printf("  Spurious modes near TE101 (±3x BW): %d\n", num_spurious);

    /* Mode density */
    mode_density_t md = mode_density_compute(&spectrum, f0, bw * 10.0);
    printf("  Mode density at 10 GHz: %.1f modes/GHz\n",
           md.mode_density_per_ghz);

    cavity_mode_spectrum_free(&spectrum);
    printf("\n");

    /* Step 5: Temperature stability */
    printf("Step 5 - Temperature Stability:\n");
    double tau_f = cavity_temp_coefficient(16.5, -1.0);
    printf("  Copper cavity: tau_f = %.1f ppm/degC\n", tau_f);
    printf("  Frequency drift over -40 to +85C: %.1f kHz\n",
           fabs(tau_f) * f0 * 125.0 / 1e9);
    printf("\n");

    /* Summary */
    printf("=== Filter Summary ===\n");
    printf("  Type: 3-pole Chebyshev, 0.1 dB ripple\n");
    printf("  Center: 10.000 GHz, BW: 100 MHz\n");
    printf("  Cavity: %.2f x %.2f x %.2f mm (copper)\n",
           dims.a_m * 1000.0, dims.b_m * 1000.0, dims.d_m * 1000.0);
    printf("  Midband IL: ~%.2f dB (estimated)\n", 4.343 * 3.5 / (q0_rough * fbw));
    printf("  Spurious-free window: ~%.1f GHz\n",
           f0 * 0.5 / 1e9);  /* ~TE102 */

    return 0;
}
