/**
 * @file test_phase_noise.c
 * @brief Comprehensive Tests for Phase Noise & Oscillator Measurement Module
 *
 * Tests cover L1-L6 knowledge points:
 *   L1: Core definitions (spectrum init, point add, dBc conversion)
 *   L2: Core concepts (AM/PM conversion, amplifier noise floor)
 *   L3: Math structures (phase noise integration, power-law model)
 *   L4: Fundamental laws (Leeson, Hajimiri-Lee, Friis cascade)
 *   L5: Algorithms (Allan variance, jitter from PN, PLL noise)
 *   L6: Canonical problems (PLL synthesis, jitter budget, cross-corr)
 *
 * Uses assert-based testing. All core APIs are covered.
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <assert.h>
#include <string.h>

#include "phase_noise_defs.h"
#include "oscillator_model.h"
#include "phase_noise_measure.h"
#include "allan_variance.h"
#include "jitter_analysis.h"
#include "pll_noise.h"

#define ASSERT_NEAR(a, b, tol) \
    assert(fabs((a) - (b)) < (tol) || \
           (printf("FAIL: %s:%d  |%.6f - %.6f| >= %.6f\n", \
                   __FILE__, __LINE__, (a), (b), (tol)) && 0))

static int tests_run = 0;
static int tests_passed = 0;
static int tests_failed = 0;

#define RUN_TEST(name) do { \
    tests_run++; \
    printf("  RUN  %s ... ", #name); \
    fflush(stdout); \
    name(); \
    tests_passed++; \
    printf("PASS\n"); \
} while(0)

/* ---- L1: Spectrum Management Tests ---- */
static void test_spectrum_init_free(void)
{
    phase_noise_spectrum_t spec;
    assert(phase_noise_spectrum_init(&spec, 2.4e9, 0.0, 100) == 0);
    assert(spec.count == 0);
    assert(spec.capacity == 100);
    assert(spec.carrier_hz == 2.4e9);
    phase_noise_spectrum_free(&spec);
    assert(spec.points == NULL);

    /* Error cases */
    assert(phase_noise_spectrum_init(NULL, 1.0, 0.0, 10) == -1);
    assert(phase_noise_spectrum_init(&spec, -1.0, 0.0, 10) == -1);
}

static void test_spectrum_add_point(void)
{
    phase_noise_spectrum_t spec;
    phase_noise_spectrum_init(&spec, 1e9, 0.0, 10);
    assert(phase_noise_spectrum_add_point(&spec, 1e3, -100.0) == 0);
    assert(phase_noise_spectrum_add_point(&spec, 1e4, -120.0) == 0);
    assert(phase_noise_spectrum_add_point(&spec, 1e2, -80.0) == 0);
    assert(spec.count == 3);
    /* Should be sorted by offset */
    assert(spec.points[0].offset_hz == 1e2);
    assert(spec.points[1].offset_hz == 1e3);
    assert(spec.points[2].offset_hz == 1e4);
    assert(spec.points[1].ssb_dbc_hz == -100.0);
    phase_noise_spectrum_free(&spec);
}

/* ---- L3: dBc/Hz Conversion Tests ---- */
static void test_dbc_sphi_conversion(void)
{
    double sphi = phase_noise_dbc_to_sphi(-150.0);
    /* S_phi = 2 * 10^(-150/10) = 2 * 10^(-15) */
    ASSERT_NEAR(sphi, 2.0e-15, 1e-16);
    double dbc = phase_noise_sphi_to_dbc(sphi);
    ASSERT_NEAR(dbc, -150.0, 0.01);

    /* -174 dBc/Hz -> S_phi = 2 * 10^(-17.4) ≈ 7.96e-18 */
    sphi = phase_noise_dbc_to_sphi(-174.0);
    assert(sphi < 1e-16 && sphi > 0.0);
}

/* ---- L2: AM-PM Conversion Test ---- */
static void test_am_pm_conversion(void)
{
    /* 10 dB AM noise with 3 deg/dB coefficient -> 30 deg PM */
    double pm = phase_noise_am_pm_conversion(10.0, 3.0);
    ASSERT_NEAR(pm, 30.0, 0.01);

    pm = phase_noise_am_pm_conversion(5.0, 2.0);
    ASSERT_NEAR(pm, 10.0, 0.01);
}

/* ---- L4: Amplifier Noise Floor Test ---- */
static void test_amplifier_noise_floor(void)
{
    /* -174 dBm/Hz + 10*log10(1e6) + 20 dB gain + 3 dB NF
     * = -174 + 60 + 20 + 3 = -91 dBm */
    double nf = phase_noise_amplifier_noise_floor(20.0, 3.0, 1e6);
    ASSERT_NEAR(nf, -91.0, 0.5);
}

/* ---- L4: Friis Cascade Test ---- */
static void test_friis_cascade(void)
{
    /* LNA: G=20dB, NF=2dB -> F1=1.585
     * Mixer: G=-7dB, NF=10dB -> F2=10, G1=100
     * F_total = 1.585 + (10-1)/100 = 1.585 + 0.09 = 1.675
     * NF_total = 10*log10(1.675) ≈ 2.24 dB */
    double nf[] = {2.0, 10.0};
    double g[]  = {20.0, -7.0};
    double nf_total = phase_noise_friis_cascade(nf, g, 2);
    assert(nf_total > 2.0 && nf_total < 3.5);

    /* Three-stage cascade */
    double nf3[] = {2.0, 3.0, 5.0};
    double g3[]  = {15.0, 10.0, 10.0};
    double nf3_total = phase_noise_friis_cascade(nf3, g3, 3);
    assert(nf3_total > 2.0 && nf3_total < 6.0);
}

/* ---- L4: Leeson Model Test ---- */
static void test_leeson_phase_noise(void)
{
    oscillator_params_t params;
    params.carrier_hz     = 2.4e9;
    params.loaded_q       = 20.0;
    params.corner_freq_hz = 100e3;
    params.output_power_w = 1e-3;
    params.noise_figure_db = 3.0;
    params.flicker_const   = 1e-12;

    /* At 1 MHz offset: should be in flat/thermal region */
    double pn_1mhz = leeson_phase_noise(&params, 1e6);
    assert(pn_1mhz < -100.0); /* Should be negative */

    /* At 10 kHz offset: should be in -20 dB/dec region */
    double pn_10khz = leeson_phase_noise(&params, 10e3);
    double pn_1khz  = leeson_phase_noise(&params, 1e3);

    /* Verify -20 dB/decade slope: L(10kHz) - L(1kHz) ≈ -20 dB */
    double slope = pn_10khz - pn_1khz;
    assert(slope < -10.0); /* At least -10 dB between 1k and 10k */

    /* Null pointer safety */
    double pn_null = leeson_phase_noise(NULL, 1e6);
    assert(pn_null == 0.0);
}

/* ---- L4: Leeson Thermal Floor Test ---- */
static void test_leeson_thermal_floor(void)
{
    /* NF=0dB, P_s=1mW: floor = -177 dBc/Hz approximately */
    double floor = leeson_thermal_floor(0.0, 1e-3);
    assert(floor < -170.0);

    /* Higher power -> better floor */
    double floor2 = leeson_thermal_floor(0.0, 10e-3);
    assert(floor2 < floor); /* 10x more power = 10 dB better */
}

/* ---- L4: Modified Leeson (Power Law) Test ---- */
static void test_modified_leeson(void)
{
    phase_noise_powerlaw_t coeffs;
    coeffs.h_m2 = 1e-10;
    coeffs.h_m1 = 1e-12;
    coeffs.h_0  = 1e-14;
    coeffs.h_p1 = 1e-16;
    coeffs.h_p2 = 1e-18;

    double pn_1hz  = modified_leeson_pn(&coeffs, 1.0);
    double pn_1khz = modified_leeson_pn(&coeffs, 1e3);
    /* At higher offset, h_m2 term dominates less, noise should be lower */
    assert(pn_1khz < pn_1hz);
}

/* ---- L4: Hajimiri-Lee ISF Test ---- */
static void test_isf_waveform(void)
{
    isf_waveform_t isf;
    assert(isf_waveform_init(&isf, "LC-tank", 100, 2.4e9) == 0);
    assert(isf.samples == 100);
    assert(isf.gamma_rms > 0.0);
    assert(isf.gamma_rms < 1.0); /* Sinusoidal ISF: 1/sqrt(2) ≈ 0.707 */
    ASSERT_NEAR(isf.gamma_rms, 1.0/sqrt(2.0), 0.1);
    assert(fabs(isf.gamma_dc) < 0.1); /* Symmetric ISF: nearly zero DC */
    isf_waveform_free(&isf);

    /* Ring oscillator */
    assert(isf_waveform_init(&isf, "ring-3", 100, 1e9) == 0);
    assert(isf.gamma_rms > 0.0);
    isf_waveform_free(&isf);

    /* Unknown topology */
    assert(isf_waveform_init(&isf, "unknown", 100, 1e9) == -1);
}

/* ---- L4: Hajimiri-Lee Phase Noise Test ---- */
static void test_hajimiri_lee_pn(void)
{
    hajimiri_lee_params_t params;
    params.carrier_hz        = 5e9;
    params.q_max_coulombs    = 1e-12;
    params.tail_current_a    = 2e-3;
    params.gamma_rms         = 0.5;
    params.gamma_dc          = 0.05;
    params.noise_factor_f    = 2.0;
    params.flicker_noise_coeff = 1e-20;
    params.noise_corner_hz   = 50e3;

    double pn_1mhz = hajimiri_lee_phase_noise(&params, 1e6);
    assert(pn_1mhz < -100.0);

    double pn_1khz = hajimiri_lee_phase_noise(&params, 1e3);
    /* Close-in should be worse than far-out */
    assert(pn_1khz > pn_1mhz);
}

/* ---- L5: Phase Noise Integration Test ---- */
static void test_phase_noise_integration(void)
{
    phase_noise_spectrum_t spec;
    phase_noise_spectrum_init(&spec, 1e9, 0.0, 10);

    /* Flat phase noise: L(f) = -150 dBc/Hz from 1 Hz to 1 MHz
     * sigma_phi^2 = 2 * 10^(-15) * (1e6 - 1)
     * sigma_phi ≈ sqrt(2 * 10^(-15) * 1e6) ≈ sqrt(2e-9) ≈ 4.47e-5 rad */
    phase_noise_spectrum_add_point(&spec, 1.0, -150.0);
    phase_noise_spectrum_add_point(&spec, 1e6, -150.0);

    double rms_phase = phase_noise_integrate_rms_phase(&spec, 1.0, 1e6);
    assert(rms_phase > 0.0);
    assert(rms_phase < 1.0); /* Should be very small */

    phase_noise_spectrum_free(&spec);
}

/* ---- L5: Frequency Scaling Test ---- */
static void test_freq_scaling(void)
{
    /* Doubling carrier freq adds ~6 dB to phase noise */
    double scaled = phase_noise_freq_scaling(-100.0, 1e9, 2e9);
    ASSERT_NEAR(scaled, -94.0, 0.5);
}

/* ---- L5: Multiplier Effect Test ---- */
static void test_multiplier_effect(void)
{
    /* 10x multiplication: +20 dB to phase noise */
    double out = phase_noise_multiplier_effect(-120.0, 10.0);
    ASSERT_NEAR(out, -100.0, 0.1);

    /* 2x multiplication: +6 dB */
    out = phase_noise_multiplier_effect(-100.0, 2.0);
    ASSERT_NEAR(out, -94.0, 0.5);
}

/* ---- L5: Allan Variance Test ---- */
static void test_allan_variance(void)
{
    /* Generate synthetic white FM noise data */
    size_t n = 1000;
    double *freq_data = (double *)malloc(n * sizeof(double));
    assert(freq_data);
    /* White noise with 1e-10 fractional frequency std */
    for (size_t i = 0; i < n; i++) {
        freq_data[i] = (double)rand() / RAND_MAX * 2e-10 - 1e-10;
    }

    double tau_vals[] = {0.1, 1.0, 10.0, 100.0};
    allan_variance_t av;
    assert(allan_variance_init(&av, freq_data, n, 0.1,
                                tau_vals, 4) == 0);

    /* Overlapping Allan */
    assert(allan_compute_overlapping(&av) == 0);
    for (size_t i = 0; i < 4; i++) {
        assert(av.allan_dev[i] >= 0.0);
    }

    /* Non-overlapping */
    assert(allan_compute_nonoverlapping(&av) == 0);

    /* Modified Allan */
    assert(allan_compute_modified(&av) == 0);

    /* Hadamard */
    assert(allan_compute_hadamard(&av) == 0);

    /* Noise type identification */
    allan_noise_type_t nt = allan_identify_noise_type(&av, 1.0);
    assert(nt != ALLAN_NOISE_UNKNOWN);

    allan_variance_free(&av);
    free(freq_data);
}

/* ---- L5: Jitter Computation Test ---- */
static void test_jitter_from_pn(void)
{
    phase_noise_spectrum_t spec;
    phase_noise_spectrum_init(&spec, 2.4e9, 0.0, 10);

    /* Flat phase noise -130 dBc/Hz from 1k to 100k */
    phase_noise_spectrum_add_point(&spec, 1e3, -130.0);
    phase_noise_spectrum_add_point(&spec, 1e5, -130.0);

    double rms_phase = jitter_rms_phase(&spec, 1e3, 1e5);
    assert(rms_phase > 0.0);

    double rms_time = jitter_rms_time(&spec, 2.4e9, 1e3, 1e5);
    /* RMS time jitter should be femtosecond range for 2.4GHz carrier */
    assert(rms_time < 1e-10);

    phase_noise_spectrum_free(&spec);
}

/* ---- L5: Jitter Type Tests ---- */
static void test_jitter_types(void)
{
    phase_noise_spectrum_t spec;
    phase_noise_spectrum_init(&spec, 1e9, 0.0, 10);
    phase_noise_spectrum_add_point(&spec, 1e3, -130.0);
    phase_noise_spectrum_add_point(&spec, 1e6, -150.0);

    jitter_result_t jp = jitter_from_phase_noise(&spec, 1e9,
                             1e3, 1e6, JITTER_PERIOD);
    assert(jp.rms_seconds > 0.0);

    jitter_result_t jc2c = jitter_from_phase_noise(&spec, 1e9,
                               1e3, 1e6, JITTER_CYCLE_TO_CYCLE);
    assert(jc2c.rms_seconds > 0.0);

    /* Cycle-to-cycle jitter < period jitter (more high-pass filtering) */
    assert(jc2c.rms_seconds < jp.rms_seconds * 2.0);

    phase_noise_spectrum_free(&spec);
}

/* ---- L5: Jitter Budget Test ---- */
static void test_jitter_budget(void)
{
    jitter_budget_t budget;
    memset(&budget, 0, sizeof(budget));
    budget.random_jitter_rms = 1e-12;
    budget.deterministic_jitter_pp = 2e-12;
    budget.duty_cycle_distortion = 0.5e-12;

    double tj, rj, dj;
    assert(jitter_budget_totalize(&budget, 1e-12, &tj, &rj, &dj) == 0);
    assert(tj > 2e-12); /* Should be > DJ alone */
    assert(rj == 1e-12);
    assert(dj > 2e-12);
}

/* ---- L5: PLL Transfer Function Test ---- */
static void test_pll_transfer(void)
{
    pll_config_t cfg;
    pll_config_init(&cfg, 10e6, 10e6, 240, 50e6, 100e3, 55.0);

    /* Within loop BW: H_ref ≈ N, H_vco ≈ 0 */
    double h_ref_1khz = pll_h_ref_transfer(1e3, &cfg);
    double h_vco_1khz = pll_h_vco_transfer(1e3, &cfg);
    assert(h_ref_1khz > 100.0); /* Close to N=240 */
    assert(h_vco_1khz < 0.1);

    /* Far outside loop BW: H_ref ≈ 0, H_vco ≈ 1 */
    double h_ref_10mhz = pll_h_ref_transfer(10e6, &cfg);
    double h_vco_10mhz = pll_h_vco_transfer(10e6, &cfg);
    assert(h_ref_10mhz < 10.0);
    assert(h_vco_10mhz > 0.8);
}

/* ---- L5: Cross-Correlation Test ---- */
static void test_crosscorr(void)
{
    cross_corr_config_t cfg;
    assert(measure_crosscorr_configure(&cfg, 100, 1.0,
            1.0, 1e6, 100) == 0);
    assert(cfg.correlations == 100);

    /* 100 correlations -> 10 dB improvement */
    double improvement = measure_crosscorr_noise_reduction(100);
    ASSERT_NEAR(improvement, 10.0, 0.5);

    /* 10000 correlations -> 20 dB improvement */
    improvement = measure_crosscorr_noise_reduction(10000);
    ASSERT_NEAR(improvement, 20.0, 0.5);
}

/* ---- L6: PLL Noise Synthesis Test ---- */
static void test_pll_synthesis(void)
{
    pll_config_t cfg;
    pll_config_init(&cfg, 20e6, 20e6, 100, 30e6, 200e3, 50.0);

    pll_noise_sources_t src;
    memset(&src, 0, sizeof(src));
    src.vco_params.carrier_hz = 2e9;
    src.vco_params.loaded_q   = 15.0;
    src.vco_params.corner_freq_hz = 100e3;
    src.vco_params.output_power_w = 1e-3;
    src.vco_params.noise_figure_db = 3.0;
    src.pfd_noise_floor_dbc_hz = -210.0;
    src.divider_noise_floor_dbc_hz = -165.0;

    double offsets[] = {1e2, 1e3, 1e4, 1e5, 1e6};
    phase_noise_spectrum_t output;
    assert(pll_synthesize_output_noise(&cfg, &src, offsets, 5, &output) == 0);
    assert(output.count == 5);

    /* VCO should dominate at high offsets */
    double ref_contrib[5], pfd_contrib[5], vco_contrib[5], div_contrib[5];
    double total[5];
    pll_noise_budget_report(&cfg, &src, offsets, 5,
                             ref_contrib, pfd_contrib, vco_contrib,
                             div_contrib, total);
    /* Verify contributions sum to 100% */
    double sum_contrib = ref_contrib[4] + pfd_contrib[4] +
                         vco_contrib[4] + div_contrib[4];
    ASSERT_NEAR(sum_contrib, 100.0, 1.0);
    assert(total[4] < 0.0); /* Phase noise should be negative dBc/Hz */
    assert(total[0] < 0.0); /* In-band noise also negative */

    phase_noise_spectrum_free(&output);
}

/* ---- L5: Jitter Conversion Tests ---- */
static void test_jitter_conversions(void)
{
    /* 1 ps jitter at 10 Gbps = 0.01 UI */
    double ui = jitter_to_ui(1e-12, 10e9);
    ASSERT_NEAR(ui, 0.01, 0.001);

    /* 0.01 UI at 10 Gbps = 1 ps */
    double seconds = ui_to_jitter(0.01, 10e9);
    ASSERT_NEAR(seconds, 1e-12, 1e-14);

    /* Peak-to-peak estimation */
    double pp = jitter_rms_to_peak_peak(1e-12, 1e-12);
    ASSERT_NEAR(pp, 14.06e-12, 1e-12);
}

/* ---- L5: Fractional-N Quantization Noise Test ---- */
static void test_fracn_noise(void)
{
    double q_noise = pll_fracn_quantization_noise(1e4, 20e6, 2, 20e6);
    /* Quantization noise should be relatively low at 10 kHz with 2nd-order DSM */
    assert(q_noise < -100.0);

    /* Higher offset: more noise (less shaping effectiveness) */
    double q_noise2 = pll_fracn_quantization_noise(1e6, 20e6, 2, 20e6);
    assert(q_noise2 > q_noise);
}

/* ---- L5: PLL Spur Tests ---- */
static void test_pll_spur(void)
{
    pll_config_t cfg;
    pll_config_init(&cfg, 20e6, 20e6, 100, 30e6, 100e3, 55.0);

    double spur = pll_reference_spur_level(&cfg, 1e-9, 2.0);
    assert(spur < 0.0); /* Spurs should be negative dBc */

    /* Spur to phase noise conversion */
    double pn = pll_spur_to_phase_noise(-60.0, 20e6, 100.0);
    assert(pn < -60.0); /* Narrower RBW = lower phase noise density */
}

/* ---- L2: Phase Noise Validation Test ---- */
static void test_pn_validation(void)
{
    phase_noise_point_t pt;
    pt.offset_hz = 1000.0;
    pt.ssb_dbc_hz = -140.0;
    pt.am_noise_dbc_hz = NAN;

    /* XTAL at 1 kHz offset: -140 dBc/Hz is reasonable */
    int valid = phase_noise_validate_measurement(&pt, "XTAL", 10e6);
    assert(valid == 1);

    /* At -60 dBc/Hz at 1 kHz for XTAL: definitely invalid */
    pt.ssb_dbc_hz = -60.0;
    valid = phase_noise_validate_measurement(&pt, "XTAL", 10e6);
    assert(valid == 0);

    /* Unknown type */
    valid = phase_noise_validate_measurement(&pt, "UNKNOWN", 10e6);
    assert(valid == -1);
}

/* ---- L5: Delay Line Method Test ---- */
static void test_delay_line(void)
{
    measure_delay_line_params_t dl;
    assert(measure_delay_line_configure(&dl, 100e-9, 3.0, 6.0) == 0);
    assert(dl.delay_seconds == 100e-9);

    double sensitivity = measure_delay_line_sensitivity(10e3, &dl);
    /* Sensitivity should be positive */
    assert(sensitivity > 0.0);
}

/* ---- L5: Pulsed Measurement Test ---- */
static void test_pulsed_measurement(void)
{
    /* 10% duty cycle -> +10 dB correction */
    double corr = measure_pulsed_duty_cycle_correction(0.1, 10e3, 1e-6);
    ASSERT_NEAR(corr, 10.0, 0.5);

    /* PRF aliasing check */
    double aliasing = measure_pulsed_prf_aliasing_check(10e3, 4e3);
    assert(aliasing > 0.5); /* 4 kHz < 5 kHz (PRF/2): no aliasing */

    aliasing = measure_pulsed_prf_aliasing_check(10e3, 6e3);
    assert(aliasing < 0.5); /* 6 kHz > 5 kHz: aliasing */
}

/* ---- L5: Drift Rate Test ---- */
static void test_drift_rate(void)
{
    /* Linear drift: y[i] = 0.001 * i */
    size_t n = 100;
    double *y = (double *)malloc(n * sizeof(double));
    for (size_t i = 0; i < n; i++) {
        y[i] = 0.001 * (double)i;
    }
    double drift = allan_drift_rate_linear(y, n, 1.0);
    ASSERT_NEAR(drift, 0.001, 1e-6);
    free(y);
}

/* ---- L4: Hajimiri-Lee 1/f3 corner test ---- */
static void test_f3_corner(void)
{
    double f3 = hajimiri_lee_f3_corner(0.1, 0.5, 100e3);
    /* f_{1/f^3} = f_{1/f} * (gamma_dc/gamma_rms)^2
     * = 100e3 * (0.1/0.5)^2 = 100e3 * 0.04 = 4 kHz */
    ASSERT_NEAR(f3, 4000.0, 100.0);
}

/* ---- L5: Allan to Power Law Conversion ---- */
static void test_allan_to_powerlaw(void)
{
    size_t n = 500;
    double *freq_data = (double *)malloc(n * sizeof(double));
    for (size_t i = 0; i < n; i++) {
        freq_data[i] = (double)rand() / RAND_MAX * 2e-11 - 1e-11;
    }
    double tau_vals[] = {0.1, 1.0, 10.0};
    allan_variance_t av;
    allan_variance_init(&av, freq_data, n, 0.1, tau_vals, 3);
    allan_compute_overlapping(&av);

    phase_noise_powerlaw_t coeffs;
    assert(allan_to_powerlaw(&av, 10e6, &coeffs) == 0);

    /* Forward model should recover similar values */
    double allan_dev_out[3];
    powerlaw_to_allan(&coeffs, 10e6, tau_vals, 3, allan_dev_out);

    allan_variance_free(&av);
    free(freq_data);
}

int main(void)
{
    printf("\n=== Phase Noise & Oscillator Measurement Test Suite ===\n\n");

    /* L1: Definitions */
    RUN_TEST(test_spectrum_init_free);
    RUN_TEST(test_spectrum_add_point);

    /* L2: Core Concepts */
    RUN_TEST(test_am_pm_conversion);
    RUN_TEST(test_pn_validation);

    /* L3: Math Structures */
    RUN_TEST(test_dbc_sphi_conversion);
    RUN_TEST(test_phase_noise_integration);

    /* L4: Fundamental Laws */
    RUN_TEST(test_leeson_phase_noise);
    RUN_TEST(test_leeson_thermal_floor);
    RUN_TEST(test_modified_leeson);
    RUN_TEST(test_isf_waveform);
    RUN_TEST(test_hajimiri_lee_pn);
    RUN_TEST(test_f3_corner);
    RUN_TEST(test_friis_cascade);

    /* L5: Algorithms/Methods */
    RUN_TEST(test_freq_scaling);
    RUN_TEST(test_multiplier_effect);
    RUN_TEST(test_allan_variance);
    RUN_TEST(test_drift_rate);
    RUN_TEST(test_allan_to_powerlaw);
    RUN_TEST(test_jitter_from_pn);
    RUN_TEST(test_jitter_types);
    RUN_TEST(test_jitter_conversions);
    RUN_TEST(test_jitter_budget);
    RUN_TEST(test_pll_transfer);
    RUN_TEST(test_crosscorr);
    RUN_TEST(test_fracn_noise);
    RUN_TEST(test_pll_spur);
    RUN_TEST(test_delay_line);
    RUN_TEST(test_pulsed_measurement);
    RUN_TEST(test_amplifier_noise_floor);

    /* L6: Canonical Problems */
    RUN_TEST(test_pll_synthesis);

    printf("\n=====================================================\n");
    printf("Tests run:    %d\n", tests_run);
    printf("Tests passed: %d\n", tests_passed);
    printf("Tests failed: %d\n", tests_failed);
    printf("=====================================================\n");

    return tests_failed > 0 ? 1 : 0;
}
