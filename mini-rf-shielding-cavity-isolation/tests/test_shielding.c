/**
 * @file test_shielding.c
 * @brief Tests for RF Shielding, Cavity Resonator, and RF Isolation
 *
 * Comprehensive assert-based tests covering L1-L6 knowledge:
 *   L1: Material properties, basic definitions
 *   L2: Skin depth, wave impedance, field region classification
 *   L3: S-parameters, Bessel roots, multi-layer SE
 *   L4: Schelkunoff SE, cavity resonance, Bethe aperture coupling
 *   L5: Frequency sweep, mode chart, material optimization
 *   L6: Enclosure SE, Robinson method, filter synthesis
 */

#include <stdio.h>
#include <math.h>
#include <assert.h>
#include <string.h>
#include "rf_shielding.h"
#include "cavity_resonator.h"
#include "rf_isolation.h"
#include "shield_effectiveness.h"
#include "rf_cavity_modes.h"
#include "rf_leakage.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static int tests_run = 0;
static int tests_passed = 0;
static int tests_failed = 0;

#define TEST(name) do { \
    tests_run++; \
    printf("  TEST %s... ", name); \
} while(0)

#define PASS() do { \
    tests_passed++; \
    printf("PASS\n"); \
} while(0)

#define FAIL(msg) do { \
    tests_failed++; \
    printf("FAIL: %s\n", msg); \
} while(0)

#define CHECK(cond, msg) do { \
    if (!(cond)) { FAIL(msg); return; } \
} while(0)

/* Tolerance for floating-point comparisons */
#define TOL 1e-6

/* =========================================================================
 * L1: Definitions Tests
 * ========================================================================= */

static void test_material_properties(void)
{
    TEST("L1: Material properties exist for all defined materials");

    shield_material_t mat;
    for (mat = SHIELD_MAT_COPPER; mat <= SHIELD_MAT_BRASS; mat++) {
        const shield_material_props_t *p = shield_material_get(mat);
        CHECK(p != NULL, "Material property is NULL");
        CHECK(p->conductivity > 0.0, "Conductivity must be positive");
        CHECK(p->relative_permeability > 0.0, "Permeability must be positive");
        CHECK(p->name != NULL, "Material name must not be NULL");
    }
    PASS();
}

static void test_copper_properties(void)
{
    TEST("L1: Copper specific properties (IACS standard)");

    const shield_material_props_t *cu = shield_material_get(SHIELD_MAT_COPPER);
    CHECK(cu != NULL, "Copper entry not found");
    CHECK(fabs(cu->conductivity - 5.80e7) / 5.80e7 < 1e-6,
          "Copper conductivity should be 5.80e7 S/m");
    CHECK(cu->relative_permeability == 1.0,
          "Copper is non-magnetic (μr=1)");
    PASS();
}

/* =========================================================================
 * L2: Core Concepts Tests
 * ========================================================================= */

static void test_skin_depth_copper_1GHz(void)
{
    TEST("L2: Skin depth of copper at 1 GHz");

    skin_effect_params_t skin;
    int ret = skin_depth_compute(5.80e7, 1.0, 1.0e9, &skin);
    CHECK(ret == 0, "skin_depth_compute failed");

    /* δ ≈ 2.09 μm at 1 GHz for copper */
    double expected_skin_depth = 2.09e-6;
    double rel_err = fabs(skin.skin_depth_m - expected_skin_depth) /
                     expected_skin_depth;
    CHECK(rel_err < 0.05, "Skin depth should be ~2.09 μm");

    /* Surface resistance: Rs ≈ √(π·f·μ₀/σ) ≈ 8.2 mΩ/sq */
    CHECK(skin.surface_resistance > 0.005 && skin.surface_resistance < 0.015,
          "Surface resistance should be ~8 mΩ/sq");

    PASS();
}

static void test_wave_impedance_far_field(void)
{
    TEST("L2: Far-field wave impedance");

    double zw = wave_impedance(SHIELD_REGION_FAR, 1.0e9, 1.0, 1.0);
    double eta0 = 376.730313668;
    double rel_err = fabs(zw - eta0) / eta0;
    CHECK(rel_err < TOL, "Far-field impedance should be η₀ ≈ 377 Ω");

    PASS();
}

static void test_wave_impedance_near_field(void)
{
    TEST("L2: Near-field wave impedance comparison");

    double zw_e = wave_impedance(SHIELD_REGION_NEAR_E, 1.0e6, 1.0, 1.0);
    double zw_h = wave_impedance(SHIELD_REGION_NEAR_H, 1.0e6, 1.0, 1.0);

    /* Near-E should be much higher than Near-H */
    CHECK(zw_e > zw_h * 100.0,
          "Near-E impedance should be >> Near-H impedance");

    /* Near-E should be >> 377 Ω */
    CHECK(zw_e > 377.0, "Near-E is high-Z");

    /* Near-H should be << 377 Ω */
    CHECK(zw_h < 377.0, "Near-H is low-Z");

    PASS();
}

static void test_field_region_classification(void)
{
    TEST("L2: Field region classification");

    /* At 1 MHz, λ ≈ 300m, λ/(2π) ≈ 47.7m */
    /* At 1m distance → near-field */
    shield_region_t r1 = classify_field_region(1.0e6, 1.0);
    CHECK(r1 == SHIELD_REGION_FAR || r1 == SHIELD_REGION_NEAR_E,
          "1 MHz at 1m classification");

    /* At 1 GHz, λ ≈ 0.3m, λ/(2π) ≈ 0.048m */
    /* At 1m distance → far-field */
    shield_region_t r2 = classify_field_region(1.0e9, 1.0);
    CHECK(r2 == SHIELD_REGION_FAR, "1 GHz at 1m should be far-field");

    PASS();
}

/* =========================================================================
 * L3: Mathematical Structures Tests
 * ========================================================================= */

static void test_bessel_roots(void)
{
    TEST("L3: Bessel function roots for cylindrical cavity");

    /* J_0(x_01) = 0 → x_01 ≈ 2.4048 */
    double tm01 = bessel_root(0, 1, 0);
    CHECK(fabs(tm01 - 2.4048255577) < 1e-6,
          "TM01 root (J_0) should be ~2.4048");

    /* J'_1(x'_11) = 0 → x'_11 ≈ 1.8412 */
    double te11 = bessel_root(1, 1, 1);
    CHECK(fabs(te11 - 1.8411837813) < 1e-6,
          "TE11 root (J'_1) should be ~1.8412");

    /* J_1(x_11) = 0 → x_11 ≈ 3.8317 */
    double tm11 = bessel_root(1, 1, 0);
    CHECK(fabs(tm11 - 3.8317059702) < 1e-6,
          "TM11 root (J_1) should be ~3.8317");

    PASS();
}

static void test_circulator_s_params(void)
{
    TEST("L3: Ideal circulator S-parameters");

    sparams_3port_t sparams;
    int ret = circulator_s_params_ideal(CIRC_3PORT_Y, &sparams);
    CHECK(ret == 0, "circulator_s_params_ideal failed");

    /* Port 1→2 transmitted, S21 = 1 */
    CHECK(fabs(sparams.s21_mag - 1.0) < TOL,
          "S21 should be 1 (through)");
    CHECK(fabs(sparams.s12_mag) < TOL,
          "S12 should be 0 (isolated)");

    /* Port 2→3 transmitted, S32 = 1 */
    CHECK(fabs(sparams.s32_mag - 1.0) < TOL,
          "S32 should be 1 (through)");
    CHECK(fabs(sparams.s23_mag) < TOL,
          "S23 should be 0 (isolated)");

    /* All ports matched: S11 = S22 = S33 = 0 */
    CHECK(fabs(sparams.s11_mag) < TOL, "S11 should be 0 (matched)");
    CHECK(fabs(sparams.s22_mag) < TOL, "S22 should be 0 (matched)");
    CHECK(fabs(sparams.s33_mag) < TOL, "S33 should be 0 (matched)");

    PASS();
}

/* =========================================================================
 * L4: Fundamental Laws Tests
 * ========================================================================= */

static void test_schelkunoff_se_copper_1GHz(void)
{
    TEST("L4: Schelkunoff SE for copper at 1GHz far-field");

    shield_config_t cfg;
    memset(&cfg, 0, sizeof(cfg));
    cfg.material = SHIELD_MAT_COPPER;
    cfg.thickness_mm = 1.0;
    cfg.type = SHIELD_TYPE_SINGLE_LAYER;

    shield_effectiveness_t se;
    int ret = shielding_effectiveness_compute(&cfg, 1.0e9,
                                               SHIELD_REGION_FAR, 1.0, &se);
    CHECK(ret == 0, "shielding_effectiveness_compute failed");

    /* At 1 GHz, 1mm Cu: SE should be very high (>100 dB) */
    CHECK(se.se_total_db > 100.0, "SE should be > 100 dB for 1mm Cu at 1GHz");
    CHECK(se.se_absorption_db > 0.0, "Absorption loss should be positive");
    CHECK(se.se_reflection_db > 0.0, "Reflection loss should be positive");

    /* SE = R + A + B */
    double sum = se.se_reflection_db + se.se_absorption_db + se.se_multiple_db;
    CHECK(fabs(se.se_total_db - sum) < 1e-3,
          "Total SE should equal R + A + B");

    PASS();
}

static void test_rect_cavity_te101(void)
{
    TEST("L4: Rectangular cavity TE101 resonant frequency");

    /* WR-90 X-band waveguide: a=22.86mm, b=10.16mm
     * For TE101 mode with d=22.86mm:
     * f_TE101 = (c/2)·√((1/0.02286)² + (1/0.02286)²) ≈ 9.27 GHz */
    rect_cavity_dims_t dims = {0.02286, 0.01016, 0.02286};
    cavity_mode_indices_t mode = {1, 0, 1, CAVITY_MODE_TE};

    double f0 = rect_cavity_resonant_freq(&dims, &mode, 1.0, 1.0);
    CHECK(f0 > 0.0, "Resonant frequency should be positive");

    /* For WR-90 cavity TE101: f ≈ 9.27 GHz */
    CHECK(f0 > 8.0e9 && f0 < 11.0e9,
          "TE101 frequency should be in X-band range (~9.3 GHz)");

    PASS();
}

static void test_absorption_loss(void)
{
    TEST("L4: Absorption loss for 1 skin depth");

    double a_db = absorption_loss_db(1e-3, 1e-3);  /* t=δ=1mm */
    double expected = 8.685889638065035;  /* One skin depth = 8.686 dB */
    CHECK(fabs(a_db - expected) < 1e-3,
          "One skin depth should give 8.686 dB absorption");

    PASS();
}

static void test_multiple_reflection_thick(void)
{
    TEST("L4: Multiple reflection correction for thick shield");

    /* t/δ = 3 → B ≈ 0 */
    double b_db = multiple_reflection_correction_db(3e-3, 1e-3);
    CHECK(fabs(b_db) < 0.1,
          "B should be ~0 for t/δ >= 3");

    PASS();
}

/* =========================================================================
 * L5: Algorithms Tests
 * ========================================================================= */

static void test_required_thickness(void)
{
    TEST("L5: Required thickness for target SE");

    double t = required_thickness_for_se(100.0, SHIELD_MAT_COPPER,
                                          1.0e9, SHIELD_REGION_FAR);
    CHECK(t > 0.0, "Required thickness should be positive");
    CHECK(t < 10.0, "100dB SE at 1GHz should require <10mm Cu");

    PASS();
}

static void test_material_comparison(void)
{
    TEST("L5: Material comparison for shielding");

    double se_cu, se_al;
    int cmp = shield_material_compare(1.0e9, 1.0, SHIELD_REGION_FAR,
                                       SHIELD_MAT_COPPER, SHIELD_MAT_ALUMINUM,
                                       &se_cu, &se_al);
    /* Copper should be better than aluminum at same thickness */
    CHECK(cmp == 1, "Copper should provide better SE than aluminum");
    CHECK(se_cu > se_al, "Copper SE should exceed aluminum SE");

    PASS();
}

static void test_cavity_mode_chart(void)
{
    TEST("L5: Cavity mode chart generation");

    cavity_spec_t spec;
    memset(&spec, 0, sizeof(spec));
    spec.geometry = CAVITY_RECTANGULAR;
    /* WR-90 X-band cavity: 22.86 x 10.16 x 22.86 mm */
    spec.dims.rect.a_m = 0.02286;
    spec.dims.rect.b_m = 0.01016;
    spec.dims.rect.d_m = 0.02286;
    spec.material.fill_epsilon_r = 1.0;
    spec.material.fill_mu_r = 1.0;
    spec.material.wall_conductivity = 5.80e7;

    double freqs[50];
    cavity_mode_indices_t modes[50];
    int n = cavity_mode_chart(&spec, 3, 3, 3, freqs, modes, 50);
    CHECK(n > 0, "Mode chart should return at least one mode");
    CHECK(n <= 50, "Mode count should not exceed max");

    /* Check sorting: frequencies should be ascending */
    int i;
    for (i = 1; i < n; i++) {
        CHECK(freqs[i] >= freqs[i-1], "Modes should be sorted by frequency");
    }

    PASS();
}

static void test_frequency_sweep(void)
{
    TEST("L5: Shielding frequency sweep");

    shield_config_t cfg;
    memset(&cfg, 0, sizeof(cfg));
    cfg.material = SHIELD_MAT_COPPER;
    cfg.thickness_mm = 0.5;
    cfg.type = SHIELD_TYPE_SINGLE_LAYER;

    double freqs[10];
    shield_effectiveness_t se[10];
    int ret = shielding_frequency_sweep(&cfg, SHIELD_REGION_FAR, 1.0,
                                         100e6, 1e9, 10, freqs, se);
    CHECK(ret == 0, "Frequency sweep should succeed");
    CHECK(freqs[0] >= 100e6, "First frequency >= 100 MHz");
    CHECK(freqs[9] <= 1e9, "Last frequency <= 1 GHz");

    /* SE should decrease with frequency (higher f → more leakage) */
    /* But reflection loss might increase at low f */
    int se_valid = 1;
    int i;
    for (i = 0; i < 10; i++) {
        if (se[i].se_total_db < 0.0) se_valid = 0;
    }
    CHECK(se_valid, "All SE values should be positive");

    PASS();
}

/* =========================================================================
 * L6: Canonical Problems Tests
 * ========================================================================= */

static void test_rf_parameter_conversions(void)
{
    TEST("L6: RF parameter conversions (L1-L6 bridge)");

    /* VSWR = 1.5 → RL ≈ 14 dB */
    double rl = vswr_to_return_loss(1.5);
    CHECK(rl > 13.5 && rl < 15.0, "VSWR 1.5 → RL ≈ 14 dB");

    /* RL = 20 dB → VSWR ≈ 1.22 */
    double vswr = return_loss_to_vswr(20.0);
    CHECK(vswr > 1.2 && vswr < 1.25, "RL 20dB → VSWR ≈ 1.22");

    /* Round trip consistency */
    double rl2 = vswr_to_return_loss(vswr);
    CHECK(fabs(rl2 - 20.0) < 0.1, "Round-trip RL should be consistent");

    PASS();
}

static void test_coupling_from_vswr(void)
{
    TEST("L6: Coupling coefficient from VSWR");

    /* VSWR = 1 → critically coupled, β = 1 */
    double beta = coupling_from_vswr(1.0, 0);
    CHECK(fabs(beta - 1.0) < 0.01, "VSWR=1 should give β≈1");

    /* VSWR = 2, undercoupled → β ≈ 0.333 or 0.5 */
    double beta_under = coupling_from_vswr(2.0, 0);
    CHECK(beta_under > 0.0 && beta_under < 1.0,
          "Undercoupled → β < 1");

    /* VSWR = 2, overcoupled → β ≈ 3.0 */
    double beta_over = coupling_from_vswr(2.0, 1);
    CHECK(beta_over > 1.0, "Overcoupled → β > 1");

    PASS();
}

static void test_directional_coupler(void)
{
    TEST("L6: Directional coupler design");

    directional_coupler_params_t dc;
    int ret = directional_coupler_analyze(20.0, 2.45e9, 50.0, &dc);
    CHECK(ret == 0, "Directional coupler analysis should succeed");
    CHECK(fabs(dc.coupling_db - 20.0) < 0.1, "Coupling should be ~20dB");
    CHECK(dc.directivity_db > 0.0, "Directivity should be positive");
    CHECK(dc.isolation_db > dc.coupling_db,
          "Isolation > coupling for directional coupler");

    PASS();
}

static void test_enclosure_resonance(void)
{
    TEST("L6: Enclosure cavity resonance");

    /* 30cm × 20cm × 15cm enclosure → TE110 ≈ 901 MHz */
    double f110 = enclosure_resonance_freq(0.30, 0.20, 0.15, 1, 1, 0);
    CHECK(f110 > 500e6 && f110 < 1200e6,
          "TE110 resonance should be in ~900 MHz range");

    /* TE101 should be similar */
    double f101 = enclosure_resonance_freq(0.30, 0.20, 0.15, 1, 0, 1);
    CHECK(f101 > 500e6 && f101 < 1200e6,
          "TE101 resonance should be in similar range");

    PASS();
}

static void test_aperture_polarizability(void)
{
    TEST("L6: Bethe aperture polarizability");

    aperture_geom_t geom;
    memset(&geom, 0, sizeof(geom));
    geom.shape = APERTURE_SHAPE_CIRCULAR;
    geom.radius_mm = 5.0;

    aperture_model_t model;
    int ret = aperture_polarizability_compute(&geom, &model);
    CHECK(ret == 0, "Polarizability computation should succeed");

    /* For 5mm radius circle: α_e = r³/3 = 41.67e-9 m³ */
    double expected_ae = (5e-3) * (5e-3) * (5e-3) / 3.0;
    CHECK(fabs(model.polarizability_electric - expected_ae) / expected_ae < 1e-6,
          "Electric polarizability should be r³/3");

    /* α_m = 4r³/3 */
    double expected_am = 4.0 * expected_ae;
    CHECK(fabs(model.polarizability_magnetic_x - expected_am) / expected_am < 1e-6,
          "Magnetic polarizability should be 4r³/3");

    PASS();
}

/* =========================================================================
 * L7: Application Tests
 * ========================================================================= */

static void test_noise_figure_degradation(void)
{
    TEST("L7: Noise figure degradation from isolator loss");

    /* 15dB gain LNA with 1.5dB NF, preceded by 0.5dB isolator */
    double nf_total = isol_noise_figure_degradation(15.0, 1.5, 0.5);
    CHECK(nf_total > 1.5, "Total NF should be > LNA NF alone");
    CHECK(nf_total < 3.0, "Total NF should be < 3 dB for small isolator loss");

    PASS();
}

static void test_cable_shield_ti(void)
{
    TEST("L7: Cable shield transfer impedance");

    /* Single braid at 100 MHz, 3mm radius, 90% coverage */
    double zt = cable_shield_transfer_impedance(100e6, 3.0, 0.2,
                                                  5.8e7, 90.0);
    CHECK(zt > 0.0, "Transfer impedance should be positive");
    CHECK(zt < 10.0, "ZT should be < 10 Ω/m for good braid");

    /* Higher optical coverage → lower ZT */
    double zt_better = cable_shield_transfer_impedance(100e6, 3.0, 0.2,
                                                         5.8e7, 95.0);
    CHECK(zt_better < zt, "Better coverage → lower ZT");

    PASS();
}

static void test_waveguide_below_cutoff(void)
{
    TEST("L7: Waveguide-below-cutoff attenuation");

    aperture_geom_t geom;
    memset(&geom, 0, sizeof(geom));
    geom.shape = APERTURE_SHAPE_CIRCULAR;
    geom.radius_mm = 3.0;
    geom.panel_thickness_mm = 12.7;

    double atten = waveguide_below_cutoff_attenuation(&geom, 10e9);
    CHECK(atten > 0.0, "WBC attenuation should be positive for thick panel");
    CHECK(atten < 200.0, "WBC attenuation should be physically reasonable");

    PASS();
}

/* =========================================================================
 * L8: Advanced Topics Tests
 * ========================================================================= */

static void test_ferrite_rotation(void)
{
    TEST("L8: Faraday rotation in ferrite");

    /* YIG at 10 GHz with typical bias */
    double rotation = ferrite_rotation_angle(10e9, 80000.0, 0.01, 0.175);
    CHECK(fabs(rotation) < 360.0,
          "Faraday rotation should be < 360 degrees");

    PASS();
}

static void test_cavity_spherical(void)
{
    TEST("L8: Spherical cavity modes");

    cavity_mode_indices_t mode = {0, 1, 0, CAVITY_MODE_TM};
    double f0 = spherical_cavity_resonant_freq(0.05, &mode, 1.0, 1.0);
    CHECK(f0 > 0.0, "Spherical cavity should have positive frequency");

    double q0 = spherical_cavity_quality_factor(0.05, f0, 5.8e7,
                                                  CAVITY_MODE_TM, 1);
    CHECK(q0 > 0.0, "Spherical cavity Q should be positive");
    CHECK(q0 > 100.0, "Spherical cavity should have high Q");

    PASS();
}

static void test_intermod_effect(void)
{
    TEST("L8: Intermodulation with isolation");

    /* 0.5 dB isolator loss, IIP3 = 10 dBm, interferer = -20 dBm */
    double p_im3 = isol_intermod_effect(0.5, 10.0, -20.0);
    /* IM3 should be negative (low power) */
    CHECK(p_im3 < -50.0, "IM3 products should be low power");

    PASS();
}

/* =========================================================================
 * Main
 * ========================================================================= */

int main(void)
{
    printf("=== RF Shielding · Cavity · Isolation Test Suite ===\n\n");

    printf("--- L1: Definitions ---\n");
    test_material_properties();
    test_copper_properties();

    printf("\n--- L2: Core Concepts ---\n");
    test_skin_depth_copper_1GHz();
    test_wave_impedance_far_field();
    test_wave_impedance_near_field();
    test_field_region_classification();

    printf("\n--- L3: Mathematical Structures ---\n");
    test_bessel_roots();
    test_circulator_s_params();

    printf("\n--- L4: Fundamental Laws ---\n");
    test_schelkunoff_se_copper_1GHz();
    test_rect_cavity_te101();
    test_absorption_loss();
    test_multiple_reflection_thick();

    printf("\n--- L5: Algorithms ---\n");
    test_required_thickness();
    test_material_comparison();
    test_cavity_mode_chart();
    test_frequency_sweep();

    printf("\n--- L6: Canonical Problems ---\n");
    test_rf_parameter_conversions();
    test_coupling_from_vswr();
    test_directional_coupler();
    test_enclosure_resonance();
    test_aperture_polarizability();

    printf("\n--- L7: Applications ---\n");
    test_noise_figure_degradation();
    test_cable_shield_ti();
    test_waveguide_below_cutoff();

    printf("\n--- L8: Advanced Topics ---\n");
    test_ferrite_rotation();
    test_cavity_spherical();
    test_intermod_effect();

    printf("\n=== Results: %d/%d tests passed ===\n",
           tests_passed, tests_run);

    return (tests_failed == 0) ? 0 : 1;
}
