/**
 * @file test_filter_il.c
 * @brief Comprehensive test suite for filter insertion loss measurement library.
 *
 * Tests cover: complex math, dB conversions, S/ABCD/T conversions,
 * filter transfer functions, calibration algorithms, measurement pipeline,
 * uncertainty analysis, de-embedding.
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <assert.h>
#include "../include/filter_il_defs.h"
#include "../include/filter_il_theory.h"
#include "../include/filter_il_measure.h"
#include "../include/filter_il_calibrate.h"

/* Forward declarations for functions in filter_il_uncertainty.c */
int type_a_mean(const double *samples, int n, double *mean);
int type_a_stddev(const double *samples, int n, double mean, double *stddev);
int type_a_uncertainty(const double *samples, int n, double *u_a);
double type_b_rectangular(double half_width);
double uncertainty_linear_to_db(double s21_mag_linear, double u_linear);
int build_filter_il_uncertainty_budget(double freq_hz,
    const measurement_setup_t *setup, const s_params_2port_t *dut,
    double cal_residual_db, uncertainty_budget_t *budget);
int uncertainty_budget_report(const uncertainty_budget_t *budget,
    char *buffer, size_t buf_size);

/* Forward declarations for functions in filter_il_deembed.c */
int abcd_deembed(const s_params_2port_t *s_meas,
    const s_params_2port_t *s_left, const s_params_2port_t *s_right,
    double z0, s_params_2port_t *s_dut);
int t_deembed(const s_params_2port_t *s_meas,
    const s_params_2port_t *s_left, const s_params_2port_t *s_right,
    s_params_2port_t *s_dut);
int afr_estimate_fixture_from_2x_thru(const s_params_2port_t *s_2x,
    s_params_2port_t *s_half);

static int tests_passed = 0;
static int tests_failed = 0;

#define TEST(name) do { printf("  TEST: %s ... ", name); } while(0)
#define PASS() do { printf("PASS\n"); tests_passed++; } while(0)
#define FAIL(msg) do { printf("FAIL: %s\n", msg); tests_failed++; } while(0)
#define CHECK(cond, msg) do { if (cond) PASS(); else FAIL(msg); } while(0)
#define CHECK_CLOSE(a, b, tol, msg) \
    do { if (fabs((a)-(b)) <= (tol)) PASS(); else { \
        printf("FAIL: %s (%.6f vs %.6f)\n", msg, a, b); tests_failed++; \
    } } while(0)

/* ========================================================================
 * Complex Math Tests - L3
 * ======================================================================== */

static void test_complex_math(void) {
    printf("\n--- Complex Math Tests ---\n");

    TEST("complex_make");
    complex_t z = complex_make(3.0, 4.0);
    CHECK(z.re == 3.0 && z.im == 4.0, "make");

    TEST("complex_mag");
    CHECK_CLOSE(complex_mag(&z), 5.0, 1e-10, "mag 3+4j");

    TEST("complex_phase_rad");
    CHECK_CLOSE(complex_phase_rad(&z), atan2(4.0, 3.0), 1e-10, "phase 3+4j");

    TEST("complex_add");
    complex_t a = complex_make(1.0, 2.0);
    complex_t b = complex_make(3.0, 4.0);
    complex_t sum = complex_add(&a, &b);
    CHECK(sum.re == 4.0 && sum.im == 6.0, "add");

    TEST("complex_mul");
    complex_t prod = complex_mul(&a, &b);
    CHECK_CLOSE(prod.re, -5.0, 1e-10, "mul re");
    CHECK_CLOSE(prod.im, 10.0, 1e-10, "mul im");

    TEST("complex_div");
    complex_t quot = complex_div(&a, &b);
    double mag_quot = complex_mag(&quot);
    CHECK(mag_quot < 2.0, "div finite");

    TEST("complex_conj");
    complex_t conj = complex_conj(&z);
    CHECK(conj.re == 3.0 && conj.im == -4.0, "conj");

    TEST("complex_sqrt");
    complex_t sq = complex_make(0.0, 1.0);
    complex_t sqr = complex_sqrt(&sq);
    CHECK_CLOSE(complex_mag(&sqr), 1.0, 1e-10, "sqrt(i) mag=1");

    TEST("complex_mag zero");
    complex_t zero = complex_make(0.0, 0.0);
    CHECK_CLOSE(complex_mag(&zero), 0.0, 1e-10, "mag zero");
}

/* ========================================================================
 * dB Conversion Tests - L1
 * ======================================================================== */

static void test_db_conversions(void) {
    printf("\n--- dB Conversion Tests ---\n");

    TEST("db20_to_linear 0dB");
    CHECK_CLOSE(db20_to_linear(0.0), 1.0, 1e-10, "0dB = 1.0");

    TEST("db20_to_linear -20dB");
    CHECK_CLOSE(db20_to_linear(-20.0), 0.1, 1e-10, "-20dB = 0.1");

    TEST("linear_to_db20 1.0");
    CHECK_CLOSE(linear_to_db20(1.0), 0.0, 1e-10, "1.0 -> 0dB");

    TEST("linear_to_db20 0.1");
    CHECK_CLOSE(linear_to_db20(0.1), -20.0, 1e-6, "0.1 -> -20dB");

    TEST("db10_to_linear 0dB");
    CHECK_CLOSE(db10_to_linear(0.0), 1.0, 1e-10, "10*log power");

    TEST("linear_to_db10 0.5");
    CHECK_CLOSE(linear_to_db10(0.5), -3.0102999, 0.01, "0.5 -> -3dB");

    TEST("gamma_to_vswr 0");
    CHECK_CLOSE(gamma_to_vswr(0.0), 1.0, 1e-10, "Gamma=0 -> VSWR=1");

    TEST("gamma_to_vswr 0.333");
    CHECK_CLOSE(gamma_to_vswr(0.333333), 2.0, 0.01, "Gamma=1/3 -> VSWR=2");

    TEST("vswr_to_gamma 2.0");
    CHECK_CLOSE(vswr_to_gamma(2.0), 0.333333, 0.01, "VSWR=2 -> Gamma=1/3");
}

/* ========================================================================
 * S/ABCD/T Conversion Tests - L3
 * ======================================================================== */

static void test_parameter_conversions(void) {
    printf("\n--- Parameter Conversion Tests ---\n");

    /* Identity (matched thru) S-matrix */
    s_params_2port_t s_id;
    s_id.s11 = complex_make(0.0, 0.0);
    s_id.s12 = complex_make(1.0, 0.0);
    s_id.s21 = complex_make(1.0, 0.0);
    s_id.s22 = complex_make(0.0, 0.0);

    TEST("S->ABCD identity");
    abcd_params_t abcd;
    CHECK(s_to_abcd(&s_id, 50.0, &abcd) == 0, "S->ABCD ok");

    TEST("ABCD->S roundtrip");
    s_params_2port_t s_back;
    CHECK(abcd_to_s(&abcd, 50.0, &s_back) == 0, "ABCD->S ok");
    CHECK_CLOSE(complex_mag(&s_back.s21), 1.0, 1e-6, "roundtrip |S21|=1");

    TEST("S->T conversion");
    t_params_t t;
    CHECK(s_to_t(&s_id, &t) == 0, "S->T ok");

    TEST("T->S roundtrip");
    s_params_2port_t s_from_t;
    CHECK(t_to_s(&t, &s_from_t) == 0, "T->S ok");
    CHECK_CLOSE(complex_mag(&s_from_t.s21), 1.0, 1e-6, "T roundtrip |S21|=1");

    /* Attenuator: S21 = S12 = 0.5, S11 = S22 = 0 */
    s_params_2port_t s_attn;
    s_attn.s11 = complex_make(0.0, 0.0);
    s_attn.s12 = complex_make(0.5, 0.0);
    s_attn.s21 = complex_make(0.5, 0.0);
    s_attn.s22 = complex_make(0.0, 0.0);

    TEST("cascade two attenuators");
    s_params_2port_t casc;
    CHECK(cascade_s_params(&s_attn, &s_attn, &casc) == 0, "cascade ok");
    CHECK_CLOSE(complex_mag(&casc.s21), 0.25, 1e-10, "cascade |S21|=0.25");
}

/* ========================================================================
 * Filter Transfer Function Tests - L4
 * ======================================================================== */

static void test_filter_transfer_functions(void) {
    printf("\n--- Filter Transfer Function Tests ---\n");

    TEST("Butterworth LPF mag at DC");
    CHECK_CLOSE(butterworth_lpf_mag(0.0, 1e9, 3), 1.0, 1e-10, "N=3, f=0 -> 1");

    TEST("Butterworth LPF mag at fc");
    CHECK_CLOSE(butterworth_lpf_mag(1e9, 1e9, 3), 0.70710678, 0.01, "N=3, f=fc -> 1/sqrt(2)");

    TEST("Butterworth LPF IL at fc");
    CHECK_CLOSE(butterworth_lpf_il_db(1e9, 1e9, 3), 3.0103, 0.05, "IL at fc = 3dB");

    TEST("Chebyshev polynomial T0");
    CHECK_CLOSE(chebyshev_polynomial(0, 2.0), 1.0, 1e-10, "T0=1");

    TEST("Chebyshev polynomial T1");
    CHECK_CLOSE(chebyshev_polynomial(1, 2.0), 2.0, 1e-10, "T1=x");

    TEST("Chebyshev polynomial T2");
    CHECK_CLOSE(chebyshev_polynomial(2, 0.5), -0.5, 1e-10, "T2=2x^2-1");

    TEST("Chebyshev LPF mag at DC");
    CHECK_CLOSE(chebyshev1_lpf_mag(0.0, 1e9, 3, 0.5), 1.0, 0.05, "N=3 ripple=0.5 f=0");

    TEST("Bessel group delay at DC");
    CHECK_CLOSE(bessel_lpf_group_delay_norm(0.0, 1e9, 4), 1.0, 1e-10, "Bessel tau(0)=1");
}

/* ========================================================================
 * Passivity / Reciprocity Tests - L4
 * ======================================================================== */

static void test_passivity_reciprocity(void) {
    printf("\n--- Passivity / Reciprocity Tests ---\n");

    /* Passive matched attenuator (6dB) */
    s_params_2port_t s_passive;
    s_passive.s11 = complex_make(0.0, 0.0);
    s_passive.s12 = complex_make(0.5, 0.0);
    s_passive.s21 = complex_make(0.5, 0.0);
    s_passive.s22 = complex_make(0.0, 0.0);

    TEST("check_passivity passive");
    CHECK(check_passivity(&s_passive, 1e-9) == 1, "passive attenuator");

    TEST("check_reciprocity symmetric");
    CHECK(check_reciprocity(&s_passive, 1e-9) == 1, "reciprocal");

    /* Non-reciprocal: S21 != S12 */
    s_params_2port_t s_nonrecip;
    s_nonrecip.s11 = complex_make(0.3, 0.0);
    s_nonrecip.s21 = complex_make(0.8, 0.0);
    s_nonrecip.s12 = complex_make(0.1, 0.0);
    s_nonrecip.s22 = complex_make(0.2, 0.0);

    TEST("check_reciprocity nonreciprocal");
    CHECK(check_reciprocity(&s_nonrecip, 0.01) == 0, "not reciprocal");

    /* Lossless: |S11|^2 + |S21|^2 = 1 */
    s_params_2port_t s_lossless;
    s_lossless.s11 = complex_make(0.0, 0.0);
    s_lossless.s21 = complex_make(1.0, 0.0);
    s_lossless.s12 = complex_make(1.0, 0.0);
    s_lossless.s22 = complex_make(0.0, 0.0);

    TEST("check_losslessness ideal thru");
    CHECK(check_losslessness(&s_lossless, 1e-9) == 1, "ideal thru lossless");
}

/* ========================================================================
 * Rollett Stability and Friis Tests - L4
 * ======================================================================== */

static void test_stability_and_friis(void) {
    printf("\n--- Stability and Friis Tests ---\n");

    s_params_2port_t s_stable;
    s_stable.s11 = complex_make(0.2, 0.1);
    s_stable.s21 = complex_make(3.0, 0.0);
    s_stable.s12 = complex_make(0.05, 0.0);
    s_stable.s22 = complex_make(0.3, 0.1);

    TEST("rollett_stability_k > 1");
    double k = rollett_stability_k(&s_stable);
    CHECK(k > 1.0, "K > 1 (unconditionally stable)");

    /* Friis cascaded noise factor */
    double gain[2] = {10.0, 10.0};
    double nf[2] = {2.0, 3.0};

    TEST("friis_cascaded_noise_factor 2 stages");
    double f_total = friis_cascaded_noise_factor(2, gain, nf);
    double expected = 2.0 + (3.0 - 1.0) / 10.0;
    CHECK_CLOSE(f_total, expected, 1e-10, "Friis formula 2-stage");
}

/* ========================================================================
 * Calibration Tests - L5
 * ======================================================================== */

static void test_calibration(void) {
    printf("\n--- Calibration Tests ---\n");

    /* Test one-port calibration with ideal standards */
    complex_t gm_open = complex_make(1.0, 0.0);
    complex_t gm_short = complex_make(-1.0, 0.0);
    complex_t gm_load = complex_make(0.0, 0.0);
    complex_t ga_open = complex_make(1.0, 0.0);
    complex_t ga_short = complex_make(-1.0, 0.0);
    complex_t ga_load = complex_make(0.0, 0.0);

    complex_t ed, es, er;
    TEST("calibrate_one_port ideal");
    int ret = calibrate_one_port(&gm_open, &gm_short, &gm_load,
                                  &ga_open, &ga_short, &ga_load,
                                  &ed, &es, &er);
    CHECK(ret == 0, "one-port cal returns 0");

    TEST("correct_one_port with ideal load");
    complex_t corrected = correct_one_port(&gm_load, &ed, &es, &er);
    CHECK_CLOSE(complex_mag(&corrected), 0.0, 0.01, "corrected load ~0");

    /* Test calibration quality score */
    s_params_2port_t thru_ideal;
    thru_ideal.s11 = complex_make(0.0, 0.0);
    thru_ideal.s21 = complex_make(1.0, 0.0);
    thru_ideal.s12 = complex_make(1.0, 0.0);
    thru_ideal.s22 = complex_make(0.0, 0.0);

    TEST("calibration_quality_score ideal");
    double score = calibration_quality_score(&thru_ideal);
    CHECK_CLOSE(score, 100.0, 1.0, "quality score ~100");
}

/* ========================================================================
 * Measurement Pipeline Tests - L5
 * ======================================================================== */

static void test_measurement_pipeline(void) {
    printf("\n--- Measurement Pipeline Tests ---\n");

    /* Build a simple bandpass filter S21 response */
    /* Butterworth BPF at 1 GHz, 100 MHz bandwidth */
    int n_pts = 201;
    double f_start = 0.5e9, f_stop = 1.5e9;

    s_params_sweep_t sweep;
    sweep.freq_start_hz = f_start;
    sweep.freq_stop_hz = f_stop;
    sweep.num_points = n_pts;
    sweep.z0 = 50.0;
    sweep.freq_array_hz = (double*)malloc(n_pts * sizeof(double));
    sweep.s_data = (s_params_2port_t*)malloc(n_pts * sizeof(s_params_2port_t));
    assert(sweep.freq_array_hz && sweep.s_data);

    double f_center = 1.0e9;
    double bw = 100e6;

    for (int i = 0; i < n_pts; i++) {
        double f = f_start + (f_stop - f_start) * i / (n_pts - 1);
        sweep.freq_array_hz[i] = f;

        /* |S21| from Butterworth BPF model (3rd order) */
        double w_norm = (f / f_center - f_center / f) * f_center / bw;
        double mag_s21 = 1.0 / sqrt(1.0 + pow(w_norm, 6.0));  /* N=3 */
        sweep.s_data[i].s21 = complex_make(mag_s21, 0.0);
        sweep.s_data[i].s12 = sweep.s_data[i].s21;
        sweep.s_data[i].s11 = complex_make(0.0, 0.0);
        sweep.s_data[i].s22 = complex_make(0.0, 0.0);
    }

    TEST("s_params_sweep_validate");
    CHECK(s_params_sweep_validate(&sweep) == 1, "valid sweep");

    /* Measurement */
    filter_spec_t spec;
    memset(&spec, 0, sizeof(spec));
    spec.type = FILTER_TYPE_BUTTERWORTH;
    spec.f_center_hz = f_center;
    spec.f_cutoff_low_hz = f_center - bw/2;
    spec.f_cutoff_high_hz = f_center + bw/2;
    spec.z_in_ohm = 50.0;
    spec.z_out_ohm = 50.0;

    measurement_result_t result;
    TEST("measure_filter_full");
    CHECK(measure_filter_full(&sweep, &spec, &result) == 0, "full measurement ok");

    TEST("insertion_loss at center");
    CHECK(result.insertion_loss_db < 1.0 && result.insertion_loss_db >= -0.5,
          "IL near 0 dB");

    TEST("bandwidth detected");
    CHECK(result.bw_3db_hz > 0.0, "3dB BW found");

    TEST("quality factor positive");
    CHECK(result.quality_factor > 0.0, "Q > 0");

    free(sweep.freq_array_hz);
    free(sweep.s_data);
}

/* ========================================================================
 * Uncertainty Tests - L5
 * ======================================================================== */

static void test_uncertainty(void) {
    printf("\n--- Uncertainty Tests ---\n");

    TEST("type_a_mean");
    double samples[5] = {0.5, 0.6, 0.55, 0.58, 0.52};
    double mean;
    CHECK(type_a_mean(samples, 5, &mean) == 0, "mean computed");
    CHECK_CLOSE(mean, 0.55, 0.01, "mean correct");

    TEST("type_a_stddev");
    double stddev;
    CHECK(type_a_stddev(samples, 5, mean, &stddev) == 0, "stddev computed");
    CHECK(stddev > 0.0, "stddev positive");

    TEST("type_a_uncertainty");
    double ua;
    CHECK(type_a_uncertainty(samples, 5, &ua) == 0, "u_A computed");
    CHECK(ua > 0.0 && ua < stddev, "u_A < s");

    TEST("type_b_rectangular");
    double ub = type_b_rectangular(0.1);
    CHECK_CLOSE(ub, 0.1/sqrt(3.0), 1e-10, "u_B=hw/sqrt(3)");

    TEST("uncertainty_linear_to_db");
    double u_ldb = uncertainty_linear_to_db(1.0, 0.01);
    CHECK(u_ldb > 0.0, "linear->dB positive");

    TEST("uncertainty budget build");
    s_params_2port_t dut;
    dut.s11 = complex_make(0.1, 0.0);
    dut.s21 = complex_make(0.9, 0.0);
    dut.s12 = complex_make(0.9, 0.0);
    dut.s22 = complex_make(0.1, 0.0);

    measurement_setup_t setup;
    memset(&setup, 0, sizeof(setup));
    setup.if_bandwidth_hz = 10000.0;
    setup.num_averages = 10;
    setup.freq_start_hz = 1e9;
    setup.freq_stop_hz = 2e9;
    setup.num_points = 101;

    uncertainty_budget_t budget;
    CHECK(build_filter_il_uncertainty_budget(1.5e9, &setup, &dut, 0.05, &budget) == 0,
          "budget built");
    CHECK(budget.num_contributions == 6, "6 contributions");
    CHECK(budget.combined_std_uncertainty_db > 0.0, "u_c > 0");
    CHECK(budget.expanded_uncertainty_db > 0.0, "U > 0");

    TEST("uncertainty budget report");
    char buf[2048];
    CHECK(uncertainty_budget_report(&budget, buf, sizeof(buf)) > 0, "report generated");
}

/* ========================================================================
 * De-embedding Tests - L5
 * ======================================================================== */

static void test_deembedding(void) {
    printf("\n--- De-embedding Tests ---\n");

    /* Thru DUT with lossy fixtures on both sides */
    /* Fixture halves: 0.5 dB loss each */
    s_params_2port_t fixture_half;
    fixture_half.s11 = complex_make(0.0, 0.0);
    fixture_half.s22 = complex_make(0.0, 0.0);
    fixture_half.s21 = complex_make(db20_to_linear(-0.5), 0.0);
    fixture_half.s12 = complex_make(db20_to_linear(-0.5), 0.0);

    s_params_2port_t dut_ideal;
    dut_ideal.s11 = complex_make(0.0, 0.0);
    dut_ideal.s22 = complex_make(0.0, 0.0);
    dut_ideal.s21 = complex_make(db20_to_linear(-2.0), 0.0);
    dut_ideal.s12 = complex_make(db20_to_linear(-2.0), 0.0);

    /* Measured: fix_left + dut + fix_right */
    s_params_2port_t measured;
    s_params_2port_t temp;
    cascade_s_params(&fixture_half, &dut_ideal, &temp);
    cascade_s_params(&temp, &fixture_half, &measured);

    TEST("abcd_deembed roundtrip");
    s_params_2port_t recovered;
    int ret = abcd_deembed(&measured, &fixture_half, &fixture_half,
                           50.0, &recovered);
    CHECK(ret == 0, "deembed ok");
    double orig_il = s21_to_il_db(&dut_ideal.s21);
    double rec_il = s21_to_il_db(&recovered.s21);
    CHECK_CLOSE(rec_il, orig_il, 0.1, "IL recovered");

    TEST("t_deembed roundtrip");
    s_params_2port_t recovered_t;
    ret = t_deembed(&measured, &fixture_half, &fixture_half,
                    &recovered_t);
    CHECK(ret == 0, "T-deembed ok");
    double rec_il_t = s21_to_il_db(&recovered_t.s21);
    CHECK_CLOSE(rec_il_t, orig_il, 0.1, "T-IL recovered");

    /* AFR from 2x-Thru */
    s_params_2port_t twothru;
    cascade_s_params(&fixture_half, &fixture_half, &twothru);

    TEST("afr_estimate_fixture_from_2x_thru");
    s_params_2port_t estimated_half;
    CHECK(afr_estimate_fixture_from_2x_thru(&twothru, &estimated_half) == 0,
          "AFR estimation ok");
}

/* ========================================================================
 * Input Validation Tests
 * ======================================================================== */

static void test_input_validation(void) {
    printf("\n--- Input Validation Tests ---\n");

    TEST("s_params_sweep_validate NULL");
    CHECK(s_params_sweep_validate(NULL) == 0, "NULL rejected");

    TEST("s_params_check_passive NULL");
    CHECK(s_params_check_passive(NULL) == -1, "NULL returns -1");

    TEST("filter_spec_validate NULL");
    CHECK(filter_spec_validate(NULL) == 0, "NULL spec invalid");

    TEST("filter_spec_validate bad order");
    filter_spec_t bad;
    memset(&bad, 0, sizeof(bad));
    bad.order = 999;
    bad.z_in_ohm = 50.0;
    bad.z_out_ohm = 50.0;
    CHECK(filter_spec_validate(&bad) == 0, "bad order rejected");

    TEST("measurement_setup_validate bad freq");
    measurement_setup_t bs;
    memset(&bs, 0, sizeof(bs));
    bs.freq_start_hz = 2e9;
    bs.freq_stop_hz = 1e9;
    bs.num_points = 101;
    bs.if_bandwidth_hz = 10000.0;
    bs.num_averages = 1;
    CHECK(measurement_setup_validate(&bs) == 0, "bad freq range rejected");
}

/* ========================================================================
 * Main
 * ======================================================================== */

int main(void) {
    printf("========================================\n");
    printf("Filter IL Measurement - Test Suite\n");
    printf("========================================\n");

    test_complex_math();
    test_db_conversions();
    test_parameter_conversions();
    test_filter_transfer_functions();
    test_passivity_reciprocity();
    test_stability_and_friis();
    test_calibration();
    test_measurement_pipeline();
    test_uncertainty();
    test_deembedding();
    test_input_validation();

    printf("\n========================================\n");
    printf("Summary: %d passed, %d failed\n", tests_passed, tests_failed);
    printf("========================================\n");

    return (tests_failed == 0) ? 0 : 1;
}
