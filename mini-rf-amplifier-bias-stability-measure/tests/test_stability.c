/**
 * @file test_stability.c
 * @brief Tests for stability factor computation
 *
 * L4: Verifies Rollett, Stern, and Edwards-Sinsky stability criteria.
 */
#include "stability_factors.h"
#include <stdio.h>
#include <math.h>
#include <assert.h>

static int tests_run = 0, tests_passed = 0;
#define TEST(n) printf("  TEST: %s... ", n); tests_run++
#define PASS() printf("PASS
"); tests_passed++
#define CHECK(c) do { if (!(c)) { printf("FAIL
"); return; } } while(0)

void test_rollett_unilateral_stable(void) {
    TEST("Rollett K for unilateral device");
    SMatrix s; memset(&s, 0, sizeof(s));
    s.s11_re = 0.5; s.s22_re = 0.3;
    s.s21_re = 5.0; s.s12_re = 0.0;
    RollettStability r = compute_rollett_stability(&s);
    CHECK(r.K > 100.0);
    CHECK(r.is_unconditionally_stable == true);
    PASS();
}

void test_stern_stability(void) {
    TEST("Stern mu-factor");
    SMatrix s; memset(&s, 0, sizeof(s));
    s.s11_re = 0.6; s.s22_re = 0.5;
    s.s21_re = 4.0; s.s12_re = 0.05;
    SternStability st = compute_stern_stability(&s);
    CHECK(st.mu > 0.5);
    PASS();
}

void test_edwards_sinsky(void) {
    TEST("Edwards-Sinsky mu_es");
    SMatrix s; memset(&s, 0, sizeof(s));
    s.s11_re = 0.3; s.s22_re = 0.2;
    s.s21_re = 6.0; s.s12_re = 0.01;
    EdwardsSinskyStability es = compute_edwards_sinsky_stability(&s);
    CHECK(es.mu_es > 1.0);
    CHECK(es.classification == STABILITY_ABSOLUTELY_STABLE);
    PASS();
}

void test_stability_circles(void) {
    TEST("Stability circles computation");
    SMatrix s; memset(&s, 0, sizeof(s));
    s.s11_re = 0.7; s.s22_re = 0.6;
    s.s21_re = 3.0; s.s12_re = 0.1;
    StabilityCircles sc = compute_stability_circles(&s);
    CHECK(sc.r_in >= 0.0);
    CHECK(sc.r_out >= 0.0);
    CHECK(sc.source_stable_outside == true);
    PASS();
}

void test_max_gain(void) {
    TEST("MAG/MSG computation");
    SMatrix s; memset(&s, 0, sizeof(s));
    s.s11_re = 0.5; s.s22_re = 0.4;
    s.s21_re = 5.0; s.s12_re = 0.02;
    RollettStability r = compute_rollett_stability(&s);
    MaxGain mg = compute_max_gain(&s, &r);
    CHECK(mg.msg_db > 0.0);
    PASS();
}

int main(void) {
    printf("=== Stability Tests ===
");
    test_rollett_unilateral_stable();
    test_stern_stability();
    test_edwards_sinsky();
    test_stability_circles();
    test_max_gain();
    printf("
=== Results: %d/%d passed ===
", tests_passed, tests_run);
    return (tests_passed == tests_run) ? 0 : 1;
}
