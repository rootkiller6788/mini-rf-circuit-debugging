/**
 * @file test_bias_core.c
 * @brief Tests for bias core computation functions
 *
 * L4: Mathematical assertions verifying correct bias point calculations.
 */
#include "bias_types.h"
#include <stdio.h>
#include <math.h>
#include <assert.h>
#include <stdlib.h>

static int tests_run = 0;
static int tests_passed = 0;
#define TEST(name) printf("  TEST: %s... ", name); tests_run++
#define PASS() printf("PASS
"); tests_passed++
#define CHECK(cond) do { if (!(cond)) { printf("FAIL at %s:%d
", __FILE__, __LINE__); return; } } while(0)

void test_bias_point_init(void) {
    TEST("bias_point_init_default");
    BiasingPoint bp = bias_point_init_default(12.0, 0.01, DEVICE_BJT_NPN);
    CHECK(fabs(bp.vcc - 12.0) < 0.01);
    CHECK(fabs(bp.vce - 6.0) < 0.01);
    CHECK(fabs(bp.ic - 0.01) < 0.001);
    CHECK(bp.device == DEVICE_BJT_NPN);
    PASS();
}

void test_bjt_model_defaults(void) {
    TEST("bjt_model_init_default_small_signal");
    BJTModelParams m = bjt_model_init_default_small_signal();
    CHECK(m.beta_f > 50.0);
    CHECK(m.beta_f < 500.0);
    CHECK(m.vbe_on > 0.5);
    CHECK(m.vbe_on < 0.9);
    CHECK(m.eg_bandgap > 1.0);
    PASS();
}

void test_bjt_model_rf_power(void) {
    TEST("bjt_model_init_rf_power");
    BJTModelParams m = bjt_model_init_rf_power();
    CHECK(m.beta_f > 10.0);
    CHECK(m.beta_f < 100.0);
    CHECK(m.is_saturation > 1e-14);
    PASS();
}

void test_fet_model_defaults(void) {
    TEST("fet_model_init_default for MOSFET");
    FETModelParams m = fet_model_init_default(DEVICE_MOS_NCH);
    CHECK(m.vth > 0.3);
    CHECK(m.vth < 2.0);
    CHECK(m.kp > 0.0);
    PASS();
}

void test_conduction_angle_class_a(void) {
    TEST("conduction angle for Class A");
    BJTModelParams bjt = bjt_model_init_default_small_signal();
    BiasingPoint bp = bias_point_init_default(12.0, 0.01, DEVICE_BJT_NPN);
    bp.vbe = 0.8;
    ConductionAngle ca = compute_conduction_angle_bjt(&bp, 0.05, &bjt);
    CHECK(ca.amp_class == BIAS_CLASS_A);
    CHECK(ca.conduction_angle_deg > 350.0);
    PASS();
}

void test_conduction_angle_class_b(void) {
    TEST("conduction angle for Class B");
    BJTModelParams bjt = bjt_model_init_default_small_signal();
    BiasingPoint bp = bias_point_init_default(12.0, 0.01, DEVICE_BJT_NPN);
    bp.vbe = 0.701;
    ConductionAngle ca = compute_conduction_angle_bjt(&bp, 0.001, &bjt);
    CHECK(ca.conduction_angle_deg < 200.0);
    CHECK(ca.conduction_angle_deg > 160.0);
    PASS();
}

void test_theoretical_efficiency(void) {
    TEST("theoretical efficiency values");
    double eta_a = theoretical_max_efficiency(BIAS_CLASS_A);
    CHECK(fabs(eta_a - 0.50) < 0.01);
    double eta_b = theoretical_max_efficiency(BIAS_CLASS_B);
    CHECK(fabs(eta_b - 0.785) < 0.01);
    double eta_d = theoretical_max_efficiency(BIAS_CLASS_D);
    CHECK(fabs(eta_d - 1.0) < 0.01);
    PASS();
}

int main(void) {
    printf("=== Bias Core Tests ===
");
    test_bias_point_init();
    test_bjt_model_defaults();
    test_bjt_model_rf_power();
    test_fet_model_defaults();
    test_conduction_angle_class_a();
    test_conduction_angle_class_b();
    test_theoretical_efficiency();
    printf("
=== Results: %d/%d passed ===
", tests_passed, tests_run);
    return (tests_passed == tests_run) ? 0 : 1;
}
