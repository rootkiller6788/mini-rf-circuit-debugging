/**
 * test_matching.c -- Test Suite for Matching Network Library
 *
 * L1-L6: Comprehensive tests covering all core API functions.
 * Uses standard assert() for verification.
 *
 * Build: make test
 * Run:   ./build/test_matching
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <assert.h>
#include <string.h>
#include "match_defs.h"
#include "match_math.h"
#include "match_lumped.h"
#include "match_stub.h"
#include "match_analysis.h"

#define M_PI 3.14159265358979323846
#define TEST_EPS 1e-9

static int tests_run = 0;
static int tests_passed = 0;
static int tests_failed = 0;

#define TEST(name) do { tests_run++; printf("  TEST %3d: %-55s", tests_run, name); } while(0)
#define PASS() do { printf("PASS\n"); tests_passed++; } while(0)
#define FAIL(msg) do { printf("FAIL: %s\n", msg); tests_failed++; } while(0)
#define CHECK(cond, msg) do { if (cond) PASS(); else FAIL(msg); } while(0)
#define CHECK_CLOSE(a, b, tol, msg) \
    do { if (fabs((a)-(b)) < (tol)) PASS(); else { printf("FAIL: %s (%.6f vs %.6f)\n", msg, a, b); tests_failed++; } } while(0)

/* ==================================================================
 * L1 Tests: Type Definitions and Error Codes
 * ================================================================== */
static void test_l1_definitions(void) {
    printf("\n--- L1: Definitions ---\n");

    TEST("impedance_t exists and accessible");
    impedance_t z = {50.0, 10.0};
    CHECK(z.r == 50.0 && z.x == 10.0, "impedance_t fields");

    TEST("admittance_t exists");
    admittance_t y = {0.02, -0.01};
    CHECK(y.g == 0.02 && y.b == -0.01, "admittance_t fields");

    TEST("reflection_coeff_t exists");
    reflection_coeff_t g = {0.3, 0.5};
    CHECK(g.mag == 0.3 && g.phase == 0.5, "reflection_coeff_t fields");

    TEST("vswr_metrics_t exists");
    vswr_metrics_t vm;
    vm.vswr = 1.5;
    CHECK(vm.vswr == 1.5, "vswr_metrics_t fields");

    TEST("match_spec_t exists");
    match_spec_t spec;
    memset(&spec, 0, sizeof(spec));
    spec.z0 = 50.0;
    spec.freq_hz = 2.4e9;
    CHECK(spec.z0 == 50.0 && spec.freq_hz == 2.4e9, "match_spec_t fields");

    TEST("match_result_t exists");
    match_result_t res;
    memset(&res, 0, sizeof(res));
    CHECK(res.converged == 0, "match_result_t initial state");

    TEST("error codes defined");
    CHECK(MATCH_OK == 0 && MATCH_ERR_INVALID_SPEC == -1, "error code values");
}

/* ==================================================================
 * L2 Tests: Reflection Coefficient and VSWR
 * ================================================================== */
static void test_l2_reflection_vswr(void) {
    printf("\n--- L2: Reflection Coefficient and VSWR ---\n");

    TEST("Gamma = 0 for matched load (50 Ohm to 50 Ohm)");
    impedance_t zl = {50.0, 0.0};
    reflection_coeff_t gamma;
    reflection_coefficient_calc(&zl, 50.0, &gamma);
    CHECK(gamma.mag < TEST_EPS, "perfect match gives Gamma=0");

    TEST("Gamma = -1 for short circuit");
    impedance_t zs = {0.001, 0.0};
    reflection_coefficient_calc(&zs, 50.0, &gamma);
    CHECK(gamma.mag > 0.99, "short gives |Gamma| ~ 1");

    TEST("Gamma = +1 for open circuit");
    impedance_t zo = {1e6, 0.0};
    reflection_coefficient_calc(&zo, 50.0, &gamma);
    CHECK(gamma.mag > 0.99, "open gives |Gamma| ~ 1");

    TEST("VSWR = 1 for perfect match");
    vswr_metrics_t vm;
    vswr_from_gamma_mag(0.0, &vm);
    CHECK_CLOSE(vm.vswr, 1.0, 1e-6, "VSWR=1 when Gamma=0");

    TEST("VSWR = 3 for |Gamma| = 0.5");
    vswr_from_gamma_mag(0.5, &vm);
    CHECK_CLOSE(vm.vswr, 3.0, 1e-6, "VSWR=(1+0.5)/(1-0.5)=3");

    TEST("Gamma magnitude from VSWR");
    double gm = gamma_mag_from_vswr(3.0);
    CHECK_CLOSE(gm, 0.5, 1e-6, "|Gamma|=(3-1)/(3+1)=0.5");

    TEST("Return loss for |Gamma|=0.1 (~20dB)");
    vswr_from_gamma_mag(0.1, &vm);
    CHECK_CLOSE(vm.return_loss_db, 20.0, 0.1, "RL=-20*log10(0.1)=20dB");

    TEST("Mismatch loss for |Gamma|=0.1");
    CHECK_CLOSE(vm.mismatch_loss_db, 0.0436, 0.01, "ML~0.044dB");

    TEST("Mismatch efficiency for |Gamma|=0.1");
    double eff = mismatch_efficiency(0.1);
    CHECK_CLOSE(eff, 0.99, 1e-3, "eta=1-0.01=0.99");

    TEST("Mismatch loss for |Gamma|=0.316 (VSWR=2)");
    double ml = mismatch_loss_db(0.316);
    CHECK(ml > 0.4 && ml < 0.6, "ML ~0.5dB for VSWR=2");
}

/* ==================================================================
 * L3 Tests: Complex Algebra and Transmission Lines
 * ================================================================== */
static void test_l3_complex_algebra(void) {
    printf("\n--- L3: Complex Algebra and TL ---\n");

    TEST("Impedance to admittance conversion");
    impedance_t z = {50.0, 0.0};
    admittance_t y;
    impedance_to_admittance(&z, &y);
    CHECK_CLOSE(y.g, 0.02, 1e-6, "G=1/50=0.02 S");

    TEST("Admittance to impedance (round-trip)");
    impedance_t z2;
    admittance_to_impedance(&y, &z2);
    CHECK_CLOSE(z2.r, 50.0, 1e-6, "round-trip R=50");

    TEST("Normalize impedance to 50 Ohm");
    impedance_t zn;
    normalize_impedance(&z, 50.0, &zn);
    CHECK_CLOSE(zn.r, 1.0, 1e-6, "normalized r=1");

    TEST("Denormalize impedance");
    impedance_t zd;
    denormalize_impedance(&zn, 50.0, &zd);
    CHECK_CLOSE(zd.r, 50.0, 1e-6, "denormalized R=50");

    TEST("Series impedance addition");
    impedance_t z1 = {10.0, 5.0}, z2_i = {20.0, -3.0}, zs;
    series_impedance_add(&z1, &z2_i, &zs);
    CHECK_CLOSE(zs.r, 30.0, 1e-6, "series R=10+20=30");
    CHECK_CLOSE(zs.x, 2.0, 1e-6, "series X=5-3=2");

    TEST("Parallel impedance combination");
    impedance_t z3 = {100.0, 0.0}, z4 = {100.0, 0.0}, zp;
    parallel_impedance_combine(&z3, &z4, &zp);
    CHECK_CLOSE(zp.r, 50.0, 1e-6, "100||100 = 50");

    TEST("Complex conjugate");
    impedance_t zc;
    impedance_conjugate(&z1, &zc);
    CHECK(zc.r == 10.0 && zc.x == -5.0, "conjugate: 10-j5");

    TEST("Impedance magnitude");
    double mag = impedance_magnitude(&z1);
    CHECK_CLOSE(mag, sqrt(125.0), 1e-6, "|10+j5|=sqrt(125)");

    TEST("Series-parallel conversion (Q=1)");
    impedance_t zs2 = {50.0, 50.0}, zp2;
    series_to_parallel(&zs2, &zp2);
    CHECK_CLOSE(zp2.r, 100.0, 1e-3, "R_p = 50*(1+1)=100");

    TEST("Parallel-series conversion");
    impedance_t zs3;
    parallel_to_series(&zp2, &zs3);
    CHECK_CLOSE(zs3.r, 50.0, 1e-3, "round-trip R_s=50");

    TEST("Quality factor series");
    double qs = q_factor_series(&zs2);
    CHECK_CLOSE(qs, 1.0, 1e-6, "Q_series=50/50=1");

    TEST("T-line input impedance (lambda/4, Z0=50, ZL=100)");
    impedance_t zl2 = {100.0, 0.0};
    impedance_t zin;
    tline_input_impedance(&zl2, 50.0, M_PI/2.0, &zin);
    CHECK_CLOSE(zin.r, 25.0, 1e-3, "quarter-wave: 50^2/100=25 Ohm");

    TEST("T-line input impedance (lambda/2, repeats load)");
    tline_input_impedance(&zl2, 50.0, M_PI, &zin);
    CHECK_CLOSE(zin.r, 100.0, 1e-3, "half-wave: repeats ZL=100");

    TEST("Electrical length calculation");
    double el = electrical_length(2.4e9, 0.01, 0.66);
    CHECK(el > 0.0 && el < M_PI, "beta*l in valid range");

    TEST("Wavelength in medium");
    double lam = wavelength_in_medium(2.4e9, 0.66);
    CHECK_CLOSE(lam, 0.0825, 0.001, "lambda at 2.4GHz on FR4");

    TEST("Gamma rotation (180 degrees toward generator)");
    reflection_coeff_t g_in = {0.5, 0.0}, g_out;
    gamma_rotate_toward_generator(&g_in, M_PI/2.0, &g_out);
    CHECK_CLOSE(g_out.mag, 0.5, 1e-6, "magnitude preserved");
    CHECK_CLOSE(g_out.phase, -M_PI, 1e-6, "phase rotated by -180deg");
}

/* ==================================================================
 * L4 Tests: Conjugate Match and L-Network Design
 * ================================================================== */
static void test_l4_conjugate_match(void) {
    printf("\n--- L4: Conjugate Match and L-Network ---\n");

    TEST("Conjugate match detection");
    impedance_t zs = {50.0, 10.0}, zl = {50.0, -10.0};
    int matched = is_conjugate_matched(&zs, &zl, 0.001);
    CHECK(matched == 1, "50+j10 and 50-j10 are conjugate matched");

    TEST("Non-conjugate match detection");
    impedance_t zl2 = {50.0, 10.0};
    matched = is_conjugate_matched(&zs, &zl2, 0.001);
    CHECK(matched == 0, "50+j10 and 50+j10 are NOT matched");

    TEST("Optimal load for max power");
    impedance_t z_opt;
    optimal_load_for_max_power(&zs, &z_opt);
    CHECK(z_opt.r == 50.0 && z_opt.x == -10.0, "Z_opt = 50-j10");

    TEST("L-network design: 25 Ohm to 50 Ohm");
    match_spec_t spec;
    memset(&spec, 0, sizeof(spec));
    spec.z0 = 50.0;
    spec.z_load.r = 25.0; spec.z_load.x = 0.0;
    spec.freq_hz = 1.0e9;
    spec.target_vswr = 1.5;
    spec.max_component_q = 100.0;
    spec.min_inductance_h = 1e-9;
    spec.max_inductance_h = 1e-3;
    spec.min_capacitance_f = 1e-12;
    spec.max_capacitance_f = 1e-6;
    match_result_t result;
    int status = l_match_design(&spec, &result);
    CHECK(status == MATCH_OK && result.converged == 1, "25->50 Ohm L-match succeeds");

    TEST("L-network components are positive");
    CHECK(result.lumped_components.series_element.value > 0.0
       && result.lumped_components.shunt_element.value > 0.0,
       "components have positive values");

    TEST("L-network auto-select returns valid result");
    match_result_t result2;
    status = l_match_auto_select(&spec, &result2);
    CHECK(status == MATCH_OK && result2.converged == 1, "auto-select succeeds");

    TEST("L-network loaded Q");
    double ql = l_match_loaded_q(&spec, &result);
    CHECK_CLOSE(ql, 1.0, 1e-3, "Q_L for 25:50 = sqrt(2-1)=1");

    TEST("Minimum Q for transformation");
    double qmin = min_q_for_transformation(25.0, 50.0);
    CHECK_CLOSE(qmin, 1.0, 1e-3, "Q_min=1 for 25:50 ratio");
}

/* ==================================================================
 * L5 Tests: Stub and Advanced Matching
 * ================================================================== */
static void test_l5_stub_matching(void) {
    printf("\n--- L5: Stub Matching ---\n");

    TEST("Stub input impedance (short, lambda/8)");
    impedance_t zin;
    stub_input_impedance_short(50.0, M_PI/4.0, &zin);
    CHECK(zin.r == 0.0, "short stub has zero resistance");
    CHECK_CLOSE(zin.x, 50.0, 1e-3, "tan(45deg)*50 = 50 Ohm");

    TEST("Stub input impedance (open, lambda/4)");
    stub_input_impedance_open(50.0, M_PI/2.0, &zin);
    CHECK(zin.r == 0.0, "open stub has zero resistance");
    CHECK(fabs(zin.x) < 1e-6, "cot(90deg)=0, Z_in=0");

    TEST("Stub length for reactance (short)");
    double elec_len;
    int status = stub_length_for_reactance(50.0, 50.0, 0, &elec_len);
    CHECK(status == MATCH_OK, "stub length calc succeeds");
    CHECK_CLOSE(elec_len, M_PI/4.0, 1e-6, "arctan(1)=pi/4");

    TEST("Electrical to physical length conversion");
    double phys = electrical_to_physical_length(M_PI/4.0, 2.4e9, 0.66);
    CHECK(phys > 0.0 && phys < 0.05, "physical length in valid range");

    TEST("Microstrip line width computation");
    double width;
    status = microstrip_line_width(50.0, 4.4, 0.0016, &width);
    CHECK(status == MATCH_OK && width > 0.0, "microstrip width computed");

    TEST("Microstrip effective er");
    double er_eff = microstrip_effective_er(4.4, 0.003, 0.0016);
    CHECK(er_eff > 1.0 && er_eff < 4.4, "1 < er_eff < er");

    TEST("Stripline width computation");
    status = stripline_width(50.0, 4.4, 0.0032, &width);
    CHECK(status == MATCH_OK && width > 0.0, "stripline width computed");

    TEST("Single-stub shunt design");
    match_spec_t spec;
    memset(&spec, 0, sizeof(spec));
    spec.z0 = 50.0;
    spec.z_load.r = 100.0; spec.z_load.x = 0.0;
    spec.freq_hz = 2.4e9;
    spec.velocity_factor = 0.66;
    spec.target_vswr = 2.0;
    match_result_t res;
    status = single_stub_shunt_design(&spec, &res);
    CHECK(status == MATCH_OK, "single-stub design succeeds");

    TEST("Single-stub has 2 solutions");
    CHECK(res.single_stub_num_solutions == 2, "two solutions found");

    TEST("Quarter-wave transformer design");
    status = quarter_wave_transformer_design(&spec, &res);
    CHECK(status == MATCH_OK, "QWT design succeeds");
    CHECK_CLOSE(res.qwt_z0, sqrt(50.0*100.0), 1e-3, "Z0_qwt=sqrt(5000)");

    TEST("QWT bandwidth computation");
    double bw = qwt_bandwidth(&spec, &res, 2.0);
    CHECK(bw > 0.0, "QWT bandwidth is positive");
}

/* ==================================================================
 * L6 Tests: Frequency Response and Sensitivity
 * ================================================================== */
static void test_l6_analysis(void) {
    printf("\n--- L6: Analysis and Sensitivity ---\n");

    TEST("Frequency sweep computation");
    match_spec_t spec;
    memset(&spec, 0, sizeof(spec));
    spec.z0 = 50.0;
    spec.z_load.r = 100.0; spec.z_load.x = 0.0;
    spec.freq_hz = 2.4e9;
    spec.target_vswr = 2.0;
    spec.velocity_factor = 0.66;
    match_result_t result;
    int status = l_match_design(&spec, &result);
    CHECK(status == MATCH_OK, "L-match for sweep");

    status = match_frequency_sweep(&spec, &result, 2.3e9, 2.5e9, 101);
    CHECK(status == MATCH_OK, "frequency sweep succeeds");
    CHECK(result.num_freq_points == 101, "101 sweep points");

    TEST("Bandwidth finding");
    double f_low, f_high, bw;
    status = match_find_bandwidth(&spec, &result, 2.0, &f_low, &f_high, &bw);
    CHECK(status == MATCH_OK, "bandwidth found");
    CHECK(bw > 0.0, "bandwidth is positive");

    TEST("Best frequency finding");
    double f_best, vswr_best;
    status = match_find_best_frequency(&result, &f_best, &vswr_best);
    CHECK(status == MATCH_OK, "best frequency found");

    TEST("Sensitivity analysis");
    double sens_l, sens_c;
    status = match_sensitivity_analysis(&spec, &result, &sens_l, &sens_c);
    CHECK(status == MATCH_OK, "sensitivity analysis succeeds");

    TEST("Worst-case analysis");
    double worst_vswr;
    status = match_worst_case_analysis(&spec, &result, &worst_vswr);
    CHECK(status == MATCH_OK, "worst-case analysis succeeds");

    match_result_free(&result);
}

/* ==================================================================
 * L7 Tests: Application Analysis
 * ================================================================== */
static void test_l7_applications(void) {
    printf("\n--- L7: Applications ---\n");

    TEST("Antenna matching efficiency");
    antenna_match_context_t ant;
    memset(&ant, 0, sizeof(ant));
    ant.antenna_efficiency = 0.95;
    ant.requires_balun = 0;
    match_result_t res;
    memset(&res, 0, sizeof(res));
    res.efficiency = 0.99;
    double total_eff;
    int status = antenna_match_analysis(&ant, &res, &total_eff);
    CHECK(status == MATCH_OK, "antenna analysis succeeds");
    CHECK_CLOSE(total_eff, 0.95*0.99, 1e-6, "total eff = 0.95*0.99");

    TEST("Stability factor computation (unconditional)");
    sparameter_t s11, s12, s21, s22;
    s11.mag_lin = 0.3; s11.phase_deg = -120.0;
    s12.mag_lin = 0.02; s12.phase_deg = 60.0;
    s21.mag_lin = 4.0;  s21.phase_deg = 80.0;
    s22.mag_lin = 0.2; s22.phase_deg = -40.0;
    stability_parameters_t stab;
    status = compute_stability_factors(&s11, &s12, &s21, &s22, &stab);
    CHECK(status == MATCH_OK, "stability computation succeeds");
    CHECK(stab.k_factor > 0.0, "K factor is positive");

    TEST("Bode-Fano limit computation");
    match_spec_t spec;
    memset(&spec, 0, sizeof(spec));
    spec.z0 = 50.0;
    spec.z_load.r = 50.0; spec.z_load.x = -30.0;
    spec.freq_hz = 2.4e9;
    spec.target_vswr = 2.0;
    match_result_t res2;
    memset(&res2, 0, sizeof(res2));
    bode_fano_limit_t bf;
    status = bode_fano_limit(&spec, &res2, &bf);
    CHECK(status == MATCH_OK, "Bode-Fano succeeds");
    CHECK(bf.integral_limit > 0.0, "integral limit is positive");
}

/* ==================================================================
 * L8 Tests: Monte Carlo and Advanced Topics
 * ================================================================== */
static void test_l8_advanced(void) {
    printf("\n--- L8: Advanced Topics ---\n");

    TEST("Monte Carlo yield analysis");
    match_spec_t spec;
    memset(&spec, 0, sizeof(spec));
    spec.z0 = 50.0;
    spec.z_load.r = 25.0; spec.z_load.x = 0.0;
    spec.freq_hz = 1.0e9;
    spec.target_vswr = 2.0;
    match_result_t result;
    int status = l_match_design(&spec, &result);
    CHECK(status == MATCH_OK, "L-match for MC");

    double yield, mean_vswr, std_vswr;
    status = match_monte_carlo_yield(&spec, &result, 1000, &yield, &mean_vswr, &std_vswr);
    CHECK(status == MATCH_OK, "MC analysis succeeds");
    CHECK(yield >= 0.0 && yield <= 1.0, "yield in [0,1]");
    CHECK(mean_vswr > 1.0, "mean VSWR > 1");

    match_result_free(&result);

    TEST("Tapered line exponential design");
    tapered_line_t taper;
    memset(&taper, 0, sizeof(taper));
    taper.num_sections = 20;
    taper.length_m = 0.02;
    match_spec_t spec_t;
    memset(&spec_t, 0, sizeof(spec_t));
    spec_t.z0 = 50.0;
    spec_t.z_load.r = 100.0;
    spec_t.freq_hz = 2.4e9;
    spec_t.velocity_factor = 0.66;
    status = tapered_line_exponential(&spec_t, &taper);
    CHECK(status == MATCH_OK, "exponential taper succeeds");
    CHECK(taper.section_impedances[0] > 0.0, "section impedances valid");

    free(taper.section_lengths);
    free(taper.section_impedances);

    TEST("Tapered line triangular design");
    memset(&taper, 0, sizeof(taper));
    taper.num_sections = 20;
    taper.length_m = 0.02;
    status = tapered_line_triangular(&spec_t, &taper);
    CHECK(status == MATCH_OK, "triangular taper succeeds");

    free(taper.section_lengths);
    free(taper.section_impedances);
}

/* ==================================================================
 * Main
 * ================================================================== */
int main(void) {
    printf("========================================\n");
    printf("  Matching Network Library Test Suite\n");
    printf("========================================\n");

    test_l1_definitions();
    test_l2_reflection_vswr();
    test_l3_complex_algebra();
    test_l4_conjugate_match();
    test_l5_stub_matching();
    test_l6_analysis();
    test_l7_applications();
    test_l8_advanced();

    printf("\n========================================\n");
    printf("  Results: %d/%d passed", tests_passed, tests_run);
    if (tests_failed > 0) printf(", %d FAILED", tests_failed);
    printf("\n========================================\n");

    return tests_failed > 0 ? 1 : 0;
}