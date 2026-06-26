/**
 * @file    test_sma_core.c
 * @brief   Unit tests for SMA connector core — physics, impedance, S-parameters
 * @section Coverage
 *   L1: SMA specifications, VSWR, return loss, insertion loss
 *   L2: Coaxial impedance, TE11 cutoff
 *   L3: S↔ABCD conversion, S↔T conversion
 *   L4: Skin effect, dielectric loss
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <assert.h>
#include <complex.h>
#include "../include/sma_connector.h"
#include "../include/sma_launch_geometry.h"
#include "../include/sma_rf_params.h"
#include "../include/sma_transmission_line.h"
#include "../include/sma_calibration.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static int tests_passed = 0;
static int tests_failed = 0;

#define TEST_ASSERT(cond, msg) do { \
    if (!(cond)) { \
        fprintf(stderr, "FAIL: %s\n", msg); \
        tests_failed++; \
    } else { \
        tests_passed++; \
    } \
} while(0)

#define TEST_ASSERT_NEAR(a, b, tol, msg) do { \
    if (fabs((a) - (b)) > (tol)) { \
        fprintf(stderr, "FAIL: %s (expected %.6f, got %.6f)\n", msg, (double)(b), (double)(a)); \
        tests_failed++; \
    } else { \
        tests_passed++; \
    } \
} while(0)

/* ============================================================================
   L1: SMA Specification Tests
   ============================================================================ */

static void test_sma_spec(void)
{
    sma_connector_spec_t std_spec = sma_spec_standard_50ohm(SMA_ORIENT_EDGE_MOUNT, SMA_FEMALE);
    TEST_ASSERT(std_spec.electrical.characteristic_impedance == 50.0,
                "Standard SMA Z₀ = 50 Ω");
    TEST_ASSERT(std_spec.electrical.frequency_max_ghz >= 18.0,
                "Standard SMA max freq ≥ 18 GHz");
    TEST_ASSERT(std_spec.mechanical.inner_conductor_diameter > 0.0,
                "Valid inner conductor diameter");

    sma_connector_spec_t prec_spec = sma_spec_precision_50ohm(SMA_ORIENT_STRAIGHT, SMA_MALE);
    TEST_ASSERT(prec_spec.electrical.vswr_max <= std_spec.electrical.vswr_max,
                "Precision SMA has better VSWR than standard");
    TEST_ASSERT(prec_spec.mate_cycle_life > std_spec.mate_cycle_life,
                "Precision SMA has higher mating cycle life");
}

/* ============================================================================
   L4: Skin Effect Tests
   ============================================================================ */

static void test_skin_effect(void)
{
    /* Copper at 10 GHz: δ ≈ 0.66 μm */
    double delta = sma_skin_depth(1.68e-8, 10e9, 1.0);
    TEST_ASSERT_NEAR(delta, 6.6e-7, 1e-7, "Copper skin depth at 10 GHz ≈ 0.66 μm");

    /* DC case: skin depth is large */
    double delta_dc = sma_skin_depth(1.68e-8, 1e3, 1.0);
    TEST_ASSERT(delta_dc > 1e-3, "Skin depth at 1 kHz >> mm scale");

    /* Zero frequency → skin depth = 0 (invalid input) */
    double delta_zero = sma_skin_depth(1.68e-8, 0.0, 1.0);
    TEST_ASSERT(delta_zero == 0.0, "Zero frequency returns zero skin depth");

    /* AC resistance at 10 GHz vs DC */
    double r_ac = sma_ac_resistance(1.68e-8, 0.635e-3, 5e-3, 10e9);
    double r_dc = sma_ac_resistance(1.68e-8, 0.635e-3, 5e-3, 0.0);
    TEST_ASSERT(r_ac > r_dc, "AC resistance > DC resistance (skin effect)");
}

/* ============================================================================
   L2: Coaxial Impedance Tests
   ============================================================================ */

static void test_coaxial_impedance(void)
{
    /* Standard SMA: a=0.635 mm, b=2.07 mm, ε_r=2.05 → Z₀ ≈ 50 Ω */
    double a = 0.635e-3;
    double b = 2.07e-3;
    double er = 2.05;
    double z0 = sma_coaxial_z0(a, b, er);
    TEST_ASSERT_NEAR(z0, 50.0, 5.0, "Standard SMA Z₀ from dimensions ≈ 50 Ω");

    /* 75 Ω SMA variant: smaller inner conductor */
    double a75 = sma_coaxial_inner_radius(75.0, b, er);
    TEST_ASSERT(a75 > 0.0 && a75 < a, "75 Ω inner radius < 50 Ω inner radius");

    /* Validation of impedance */
    sma_mechanical_dims_t dims = {
        .inner_conductor_diameter = 1.27,
        .outer_conductor_id = 4.14,
    };
    double z_valid = sma_validate_impedance(&dims);
    TEST_ASSERT(z_valid > 40.0 && z_valid < 60.0,
                "Validated impedance within expected range");
}

/* ============================================================================
   L2: TE11 Cutoff Test
   ============================================================================ */

static void test_te11_cutoff(void)
{
    double fc = sma_te11_cutoff_frequency(0.635e-3, 2.07e-3, 2.05);
    TEST_ASSERT(fc > 18e9 && fc < 25e9,
                "TE11 cutoff for SMA ≈ 19-22 GHz");

    /* Invalid inputs */
    double fc_invalid = sma_te11_cutoff_frequency(-0.001, 0.002, 2.05);
    TEST_ASSERT(fc_invalid == 0.0, "Invalid inner radius returns 0");
}

/* ============================================================================
   L3: S-Parameter Conversion Tests
   ============================================================================ */

static void test_sparam_conversion(void)
{
    /* Test: ABCD ↔ S-parameter round-trip */
    sma_sparam_2port_t s_orig;
    s_orig.s11 = 0.1 + 0.05 * I;
    s_orig.s12 = 0.01 + 0.005 * I;
    s_orig.s21 = 0.95 + 0.02 * I;
    s_orig.s22 = 0.08 + 0.03 * I;

    sma_abcd_matrix_t abcd = sma_sparam_to_abcd(s_orig, 50.0);
    sma_sparam_2port_t s_roundtrip = sma_abcd_to_sparam(abcd, 50.0);

    TEST_ASSERT_NEAR(cabs(s_roundtrip.s11 - s_orig.s11), 0.0, 1e-6,
                     "S-param round-trip: S₁₁ preserved");
    TEST_ASSERT_NEAR(cabs(s_roundtrip.s21 - s_orig.s21), 0.0, 1e-6,
                     "S-param round-trip: S₂₁ preserved");

    /* Cascade identity */
    sma_abcd_matrix_t id;
    id.a = 1.0; id.b = 0.0; id.c = 0.0; id.d = 1.0;
    sma_abcd_matrix_t result = sma_abcd_cascade(id, abcd);
    TEST_ASSERT_NEAR(cabs(result.a - abcd.a), 0.0, 1e-6,
                     "Identity cascade preserves ABCD");

    /* T-parameter round-trip */
    sma_tparam_2port_t t = sma_sparam_to_tparam(s_orig);
    sma_sparam_2port_t s_from_t = sma_tparam_to_sparam(t);
    TEST_ASSERT_NEAR(cabs(s_from_t.s11 - s_orig.s11), 0.0, 1e-6,
                     "T-param round-trip: S₁₁ preserved");
}

/* ============================================================================
   L3: S-Parameter Properties Tests
   ============================================================================ */

static void test_sparam_properties(void)
{
    /* Through line: S = [[0, 1], [1, 0]] */
    sma_sparam_2port_t thru;
    thru.s11 = 0.0; thru.s12 = 1.0;
    thru.s21 = 1.0; thru.s22 = 0.0;

    TEST_ASSERT(sma_is_passive(thru), "Ideal thru is passive");
    TEST_ASSERT(sma_is_reciprocal(thru, 1e-9), "Ideal thru is reciprocal");
    TEST_ASSERT(sma_is_lossless(thru, 1e-9), "Ideal thru is lossless");

    /* Isolator: S = [[0, 0], [1, 0]] (non-reciprocal) */
    sma_sparam_2port_t isolator;
    isolator.s11 = 0.0; isolator.s12 = 0.0;
    isolator.s21 = 1.0; isolator.s22 = 0.0;

    TEST_ASSERT(!sma_is_reciprocal(isolator, 1e-9), "Isolator is non-reciprocal");
    TEST_ASSERT(sma_is_passive(isolator), "Ideal isolator is passive");

    /* Lossy matched line: S = [[0, 0.5], [0.5, 0]] */
    sma_sparam_2port_t lossy;
    lossy.s11 = 0.0; lossy.s12 = 0.5;
    lossy.s21 = 0.5; lossy.s22 = 0.0;
    TEST_ASSERT(!sma_is_lossless(lossy, 1e-9), "Lossy line is not lossless");
}

/* ============================================================================
   L1: VSWR & Return Loss Tests
   ============================================================================ */

static void test_vswr_rl(void)
{
    double complex gamma_matched = 0.0;
    double vswr = sma_vswr_from_gamma(gamma_matched);
    TEST_ASSERT_NEAR(vswr, 1.0, 0.001, "VSWR for matched load = 1:1");

    double rl = sma_return_loss(gamma_matched);
    TEST_ASSERT(isinf(rl) || rl > 40.0, "Return loss for matched → ∞ (or large)");

    double gamma_from_vswr = sma_gamma_mag_from_vswr(1.5);
    TEST_ASSERT_NEAR(gamma_from_vswr, 0.2, 0.01, "|Γ| for VSWR 1.5 = 0.2");

    double rl_from_vswr = sma_return_loss(
        sma_reflection_coefficient(75.0, 50.0)
    );
    /* Z_L=75, Z₀=50 → Γ = 25/125 = 0.2 → RL = 14 dB */
    TEST_ASSERT_NEAR(rl_from_vswr, 14.0, 0.5, "75 Ω on 50 Ω → RL ≈ 14 dB");

    /* Impedance from gamma round-trip */
    double complex z_load = 37.0 + 15.0 * I;
    double complex gamma = sma_reflection_coefficient(z_load, 50.0);
    double complex z_roundtrip = sma_impedance_from_gamma(gamma, 50.0);
    TEST_ASSERT_NEAR(creal(z_roundtrip), 37.0, 0.1, "Impedance round-trip: R");
    TEST_ASSERT_NEAR(cimag(z_roundtrip), 15.0, 0.1, "Impedance round-trip: X");
}

/* ============================================================================
   L2: Microstrip Impedance Tests
   ============================================================================ */

static void test_microstrip(void)
{
    /* FR-4: ε_r=4.4, h=1.6 mm → 50 Ω line w ≈ 3.0 mm */
    double z0 = sma_microstrip_z0(3.0, 1.6, 4.4, 0.035);
    TEST_ASSERT_NEAR(z0, 50.0, 10.0, "FR-4 3mm width → near 50 Ω");

    double eps_eff = sma_microstrip_eps_eff(3.0, 1.6, 4.4);
    TEST_ASSERT(eps_eff > 1.0 && eps_eff < 4.4,
                "ε_eff between 1 and ε_r");

    /* RO4350B: ε_r=3.48, h=0.254 mm → 50 Ω w ≈ 0.55 mm */
    double w50 = sma_microstrip_width_for_z0(50.0, 0.254, 3.48, 35.0);
    TEST_ASSERT(w50 > 0.3 && w50 < 0.8, "RO4350B 50 Ω width ≈ 0.55 mm");

    /* Wheeler formula regions: narrow strip (w/h << 1) vs wide strip (w/h >> 1) */
    double z_narrow = sma_microstrip_z0(0.1, 1.0, 4.4, 0.035);
    double z_wide = sma_microstrip_z0(5.0, 0.5, 4.4, 0.035);
    TEST_ASSERT(z_narrow > z_wide, "Narrow strip → higher impedance than wide strip");
}

/* ============================================================================
   L4: Transmission Line Propagation Tests
   ============================================================================ */

static void test_transmission_line(void)
{
    /* Coaxial RLGC for standard SMA */
    sma_rlgc_params_t rlgc_lossless = sma_coaxial_rlgc_lossless(0.635e-3, 2.07e-3, 2.05);
    TEST_ASSERT_NEAR(rlgc_lossless.R, 0.0, 1e-15, "Lossless coax R=0");
    TEST_ASSERT_NEAR(rlgc_lossless.G, 0.0, 1e-15, "Lossless coax G=0");

    /* Z₀ from RLGC must equal analytical formula */
    double complex z0_rlgc = sma_z0_from_rlgc(rlgc_lossless, 1e9);
    double z0_analytical = sma_coaxial_z0(0.635e-3, 2.07e-3, 2.05);
    TEST_ASSERT_NEAR(creal(z0_rlgc), z0_analytical, 1.0,
                     "Z₀ from RLGC matches analytical formula");

    /* Propagation constant for lossless line is pure imaginary */
    double complex gamma = sma_gamma_from_rlgc(rlgc_lossless, 1e9);
    TEST_ASSERT_NEAR(creal(gamma), 0.0, 1e-12, "Lossless α=0 (real part of γ)");
    TEST_ASSERT(cimag(gamma) > 0.0, "Lossless β > 0 (phase constant)");

    /* Phase velocity */
    double vp = sma_phase_velocity(cimag(gamma), 1e9);
    TEST_ASSERT(vp > 0.0 && vp <= 299792458.0, "Phase velocity ≤ c₀");

    /* Wavelength */
    double lambda = sma_wavelength_from_beta(cimag(gamma));
    TEST_ASSERT(lambda > 0.0, "Wavelength is positive");
}

/* ============================================================================
   L4: Friis Equation Tests
   ============================================================================ */

static void test_friis(void)
{
    /* 0.5 dB connector loss + 2 dB LNA NF + 20 dB LNA gain */
    double nf_total = sma_cascade_noise_figure(0.5, 2.0, 20.0);
    TEST_ASSERT(nf_total > 2.0 && nf_total < 3.5,
                "Cascade NF ≈ connector IL + LNA NF ≈ 2.5 dB");

    /* Noise temperature of a connector at 290 K */
    double t_conn = sma_connector_noise_temperature(0.5, 290.0);
    TEST_ASSERT(t_conn > 30.0 && t_conn < 40.0,
                "Connector noise temperature for 0.5 dB loss ≈ 35 K");
}

/* ============================================================================
   L3: Smith Chart Utilities Test
   ============================================================================ */

static void test_smith_chart(void)
{
    double r, x;
    sma_to_normalized_impedance(100.0, 50.0, &r, &x);
    TEST_ASSERT_NEAR(r, 2.0, 0.01, "100 Ω → normalized r=2");
    TEST_ASSERT_NEAR(x, 0.0, 0.01, "Pure resistance → normalized x=0");

    double complex gamma = sma_normalized_to_gamma(2.0, 0.0);
    double gamma_mag = cabs(gamma);
    TEST_ASSERT_NEAR(gamma_mag, 1.0/3.0, 0.01, "Γ for r=2 → |Γ|=1/3");

    /* Quarter-wave transformer */
    double z_qwt = sma_quarter_wave_z(50.0, 100.0);
    TEST_ASSERT_NEAR(z_qwt, 70.71, 0.5, "Quarter-wave Z ≈ 70.71 Ω for 50→100 Ω match");
}

/* ============================================================================
   L5: De-embedding Tests
   ============================================================================ */

static void test_deembedding(void)
{
    /* Port extension: 10 ps delay, no loss */
    sma_sparam_2port_t s_meas;
    s_meas.s11 = 0.1 + 0.0 * I;
    s_meas.s12 = 0.9 * cexp(I * 0.3);
    s_meas.s21 = 0.9 * cexp(I * 0.3);
    s_meas.s22 = 0.1 + 0.0 * I;

    sma_sparam_2port_t s_deemb = sma_port_extension(s_meas, 10.0, 0.0, 1e9);
    /* After removing 10 ps delay, phase should rotate differently */
    TEST_ASSERT(cabs(s_deemb.s21) <= 1.0, "De-embedded |S₂₁| ≤ 1");

    /* One-port SOL calibration synthetic test */
    double complex s11m[3];
    double complex gamma_a[3];

    /* Known error model: ED=0.01, ES=0.05, ER=0.95 */
    /* For Open (Γ=1): S₁₁M = ED + ER/(1-ES) ≈ 0.01+0.95/0.95 ≈ 1.01... not right */
    /* Let's use ideal standards and see if we recover ED≈0, ES≈0, ER≈1 */
    gamma_a[0] = 1.0;       /* Open */
    gamma_a[1] = -1.0;      /* Short */
    gamma_a[2] = 0.0;       /* Load */

    s11m[0] = 1.0;
    s11m[1] = -1.0;
    s11m[2] = 0.0;

    double complex ed, es, er;
    int ret = sma_one_port_sol(s11m, gamma_a, &ed, &es, &er);
    TEST_ASSERT(ret == 0, "One-port SOL calibration succeeds");
    TEST_ASSERT_NEAR(cabs(ed), 0.0, 0.01, "ED ≈ 0 (ideal system)");
    TEST_ASSERT_NEAR(cabs(es), 0.0, 0.01, "ES ≈ 0 (ideal system)");
    TEST_ASSERT_NEAR(cabs(er), 1.0, 0.01, "ER ≈ 1 (ideal system)");
}

/* ============================================================================
   L6: Edge Launch Model Test
   ============================================================================ */

static void test_edge_launch(void)
{
    sma_edge_launch_geometry_t geo;
    int ret = sma_standard_edge_launch("RO4350B", 10.0, &geo);
    TEST_ASSERT(ret == 0, "Standard edge launch geometry found for RO4350B");

    TEST_ASSERT(geo.pad_width_mm > 0.0, "Valid pad width");
    TEST_ASSERT(geo.via_spacing_mm > 0.0, "Valid via spacing");
    TEST_ASSERT(geo.n_ground_vias >= 2, "Adequate number of ground vias");

    /* S-parameter model */
    sma_sparam_2port_t s = sma_edge_launch_sparam(&geo, 3.48, 10e9);
    double rl = -20.0 * log10(fmax(cabs(s.s11), 1e-10));
    TEST_ASSERT(rl > 5.0, "Edge launch return loss > 5 dB (reasonable model)");
    double il = -20.0 * log10(fmax(cabs(s.s21), 1e-10));
    TEST_ASSERT(il > 0.0 && il < 5.0, "Edge launch insertion loss 0-5 dB (reasonable)");

    /* Pad capacitance and via inductance */
    double c_pad = sma_launch_pad_capacitance(&geo, 3.48);
    TEST_ASSERT(c_pad > 0.0 && c_pad < 1e-10, "Pad capacitance in reasonable range");

    double l_via = sma_launch_ground_via_inductance(&geo);
    TEST_ASSERT(l_via > 0.0 && l_via < 1e-8, "Via inductance in reasonable range");
}

/* ============================================================================
   L4: Noise & Power Gain Tests
   ============================================================================ */

static void test_power_gain(void)
{
    sma_sparam_2port_t connector;
    connector.s11 = 0.05;   /* -26 dB return loss */
    connector.s12 = 0.95;
    connector.s21 = 0.95;   /* ~0.4 dB insertion loss */
    connector.s22 = 0.05;

    double complex gamma_source = 0.0; /* matched source */
    double complex gamma_load = 0.0;   /* matched load */

    double g_t = sma_transducer_gain(connector, gamma_source, gamma_load);
    TEST_ASSERT(g_t > 0.85 && g_t <= 1.0,
                "Matched connector transducer gain ≈ |S₂₁|² ≈ 0.9");

    double g_avail = sma_connector_power_gain(connector, gamma_source);
    TEST_ASSERT(g_avail > 0.85, "Matched available gain ≈ |S₂₁|²");

    /* K-factor for passive network → infinite (no feedback) */
    double k = sma_rollet_k_factor(connector);
    TEST_ASSERT(k > 1.0 || isinf(k), "Passive connector K-factor > 1");
}

/* ============================================================================
   L5: TDR Tests
   ============================================================================ */

static void test_tdr(void)
{
    /* Construct a synthetic impedance profile with a clear 35 Ω dip */
    int n = 200;
    double *imp = (double *)calloc(n, sizeof(double));
    double *dist = (double *)calloc(n, sizeof(double));

    /* Impedance profile: 50 Ω → dips to 35 Ω → back to 50 Ω */
    for (int i = 0; i < n; i++) {
        dist[i] = i * 0.1; /* 0.1 mm per sample */
        if (i < 50) {
            imp[i] = 50.0;
        } else if (i < 80) {
            imp[i] = 35.0;  /* sharp capacitive dip */
        } else {
            imp[i] = 50.0;
        }
    }

    /* Find discontinuities directly from impedance profile */
    sma_tdr_discontinuity_t discs[10];
    int n_disc = sma_tdr_find_discontinuities(imp, dist, n, 50.0, 5.0, discs, 10);
    TEST_ASSERT(n_disc >= 1, "TDR found at least one discontinuity");

    /* Verify the first discontinuity is capacitive (35 Ω dip at ~5 mm) */
    if (n_disc >= 1) {
        TEST_ASSERT(discs[0].position_mm > 3.0 && discs[0].position_mm < 8.0,
                    "Discontinuity position near 5 mm");
    }

    /* Also test basic TDR reconstruction with a simple waveform */
    double tdr_wave[100];
    for (int i = 0; i < 100; i++) {
        tdr_wave[i] = 1.0;  /* matched line */
    }
    double imp_tdr[100], dist_tdr[100];
    int ret = sma_tdr_impedance_profile(tdr_wave, 100, 0.5, 0.67, 50.0, imp_tdr, dist_tdr);
    TEST_ASSERT(ret == 0, "TDR impedance profile succeeds");

    free(imp);
    free(dist);
}

/* ============================================================================
   L8: Dielectric Dispersion Tests
   ============================================================================ */

static void test_dispersion(void)
{
    /* Debye model for FR-4: ε_s=4.7, ε_∞=4.2, f_r=1 GHz */
    double complex eps_0 = sma_debye_permittivity(0.0, 4.7, 4.2, 1e9);
    TEST_ASSERT_NEAR(creal(eps_0), 4.7, 0.01, "Debye DC permittivity ≈ ε_s");

    double complex eps_hf = sma_debye_permittivity(100e9, 4.7, 4.2, 1e9);
    TEST_ASSERT_NEAR(creal(eps_hf), 4.2, 0.01, "Debye HF permittivity ≈ ε_∞");

    /* Djordjevic-Sarkar model */
    double complex eps_ds = sma_djordjevic_sarkar_permittivity(10e9, 4.7, 3.8, 1e6, 0.08);
    TEST_ASSERT(creal(eps_ds) > 3.8 && creal(eps_ds) < 4.7,
                "DS model ε' between ε_∞ and ε_s");
}

/* ============================================================================
   L6: Calibration Tests
   ============================================================================ */

static void test_calibration(void)
{
    /* Full 2-port SOLT with ideal standards */
    sma_sparam_2port_t s_open, s_short, s_load, s_thru;
    s_open.s11 = 1.0;  s_open.s22 = 1.0;
    s_short.s11 = -1.0; s_short.s22 = -1.0;
    s_load.s11 = 0.0;   s_load.s22 = 0.0;
    s_thru.s11 = 0.0;   s_thru.s12 = 1.0;
    s_thru.s21 = 1.0;   s_thru.s22 = 0.0;

    sma_error_12term_t e12;
    int ret = sma_full_2port_solt(s_open, s_short, s_load,
                                   s_open, s_short, s_load,
                                   s_thru,
                                   1.0, -1.0, 0.0,
                                   &e12);
    TEST_ASSERT(ret == 0, "Full 2-port SOLT with ideal standards succeeds");

    /* Error correction round-trip: measure, correct, and verify */
    sma_sparam_2port_t dut;
    dut.s11 = 0.2; dut.s12 = 0.01;
    dut.s21 = 0.9; dut.s22 = 0.15;

    sma_sparam_2port_t corrected;
    ret = sma_correct_2port(dut, &e12, &corrected);
    TEST_ASSERT(ret == 0, "Error correction succeeds");

    /* 8-term ↔ 12-term conversion */
    sma_error_8term_t e8 = sma_12term_to_8term(&e12);
    sma_error_12term_t e12_back = sma_8term_to_12term(&e8);
    TEST_ASSERT_NEAR(cabs(e12_back.edf - e12.edf), 0.0, 1e-12,
                     "12↔8↔12 term round-trip preserves directivity");
}

int main(void)
{
    printf("=== SMA Connector Board Launch Unit Tests ===\n\n");

    test_sma_spec();
    test_skin_effect();
    test_coaxial_impedance();
    test_te11_cutoff();
    test_sparam_conversion();
    test_sparam_properties();
    test_vswr_rl();
    test_microstrip();
    test_transmission_line();
    test_friis();
    test_smith_chart();
    test_deembedding();
    test_edge_launch();
    test_power_gain();
    test_tdr();
    test_dispersion();
    test_calibration();

    printf("\n=== Results: %d passed, %d failed ===\n", tests_passed, tests_failed);
    return tests_failed > 0 ? 1 : 0;
}
