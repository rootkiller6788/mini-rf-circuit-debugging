#include "s_parameters.h"
#include "antenna_vswr.h"
#include <math.h>
#include <stdlib.h>
#include <stdio.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static complex_t cscalar(complex_t a, double s) {
    complex_t r = {a.real * s, a.imag * s};
    return r;
}

complex_t s11_to_impedance(complex_t s11, double z0) {
    /* Z_in = Z0 * (1 + S11) / (1 - S11)
     * This is the fundamental VNA-to-impedance conversion.
     * Every antenna measurement starts here: VNA measures S11,
     * this function converts it to the physical impedance.
     */
    complex_t one = {1.0, 0.0};
    complex_t num = complex_add(one, s11);
    complex_t den = complex_subtract(one, s11);
    complex_t ratio = complex_divide(num, den);
    ratio.real *= z0;
    ratio.imag *= z0;
    return ratio;
}

complex_t impedance_to_s11(complex_t z_in, double z0) {
    /* S11 = (Z_in - Z0) / (Z_in + Z0)
     * The forward conversion used to predict what a VNA will measure
     * for a known impedance. This is used in simulation and modeling.
     */
    complex_t z0c = {z0, 0.0};
    complex_t num = complex_subtract(z_in, z0c);
    complex_t den = complex_add(z_in, z0c);
    return complex_divide(num, den);
}

double s11_to_db(complex_t s11) {
    /* S11 magnitude in dB: 20*log10(|S11|)
     * This equals negative Return Loss:
     *   S11_dB = -RL_dB
     * Example: S11 = -10 dB -> |S11| = 0.316 -> RL = 10 dB -> VSWR = 1.92
     */
    double mag = complex_magnitude(s11);
    if (mag <= 1e-15) return -300.0;
    return 20.0 * log10(mag);
}

double s21_to_db(complex_t s21) {
    /* Forward gain in dB: 20*log10(|S21|)
     * For a passive antenna, |S21| <= 1, so S21_dB <= 0.
     * For an amplifier, |S21| > 1 gives positive gain.
     */
    double mag = complex_magnitude(s21);
    if (mag <= 1e-15) return -300.0;
    return 20.0 * log10(mag);
}

z_params_2port_t s_to_z_params(const s_params_2port_t *s, double z0) {
    /* S-to-Z conversion (Pozar, Eq. 4.66-4.69)
     * Z11 = Z0*((1+S11)(1-S22)+S12*S21) / ((1-S11)(1-S22)-S12*S21)
     * Z12 = Z0*2*S12 / delta
     * Z21 = Z0*2*S21 / delta
     * Z22 = Z0*((1-S11)(1+S22)+S12*S21) / delta
     * where delta = (1-S11)(1-S22) - S12*S21
     */
    z_params_2port_t z;
    complex_t one = {1.0, 0.0}, two = {2.0, 0.0};
    complex_t a = complex_subtract(one, s->s11);
    complex_t b = complex_subtract(one, s->s22);
    complex_t c = complex_multiply(s->s12, s->s21);
    complex_t delta = complex_subtract(complex_multiply(a, b), c);
    complex_t a1 = complex_add(one, s->s11);
    complex_t b1 = complex_add(one, s->s22);
    z.z11 = cscalar(complex_divide(
        complex_add(complex_multiply(a1, b), c), delta), z0);
    z.z12 = cscalar(complex_divide(
        complex_multiply(two, s->s12), delta), z0);
    z.z21 = cscalar(complex_divide(
        complex_multiply(two, s->s21), delta), z0);
    z.z22 = cscalar(complex_divide(
        complex_add(complex_multiply(a, b1), c), delta), z0);
    return z;
}


/* Additional S-parameter utility functions */

complex_t s_params_extract_s11(const s_params_2port_t *s) { return s->s11; }
complex_t s_params_extract_s21(const s_params_2port_t *s) { return s->s21; }
complex_t s_params_extract_s12(const s_params_2port_t *s) { return s->s12; }
complex_t s_params_extract_s22(const s_params_2port_t *s) { return s->s22; }

double s_params_vswr_from_s11(complex_t s11) {
    double mag = complex_magnitude(s11);
    if (mag >= 1.0) return 1e300;
    return (1.0 + mag) / (1.0 - mag);
}

double s_params_return_loss_from_s11(complex_t s11) {
    double mag = complex_magnitude(s11);
    if (mag <= 1e-10) return 200.0;
    return -20.0 * log10(mag);
}

int s_params_is_passive(const s_params_2port_t *s) {
    double s11m = complex_magnitude(s->s11);
    double s21m = complex_magnitude(s->s21);
    double s12m = complex_magnitude(s->s12);
    double s22m = complex_magnitude(s->s22);
    double p11 = s11m * s11m + s21m * s21m;
    double p22 = s12m * s12m + s22m * s22m;
    return (p11 <= 1.0 && p22 <= 1.0) ? 1 : 0;
}

int s_params_is_lossless(const s_params_2port_t *s) {
    double s11m = complex_magnitude(s->s11);
    double s21m = complex_magnitude(s->s21);
    double s12m = complex_magnitude(s->s12);
    double s22m = complex_magnitude(s->s22);
    double p1 = s11m * s11m + s21m * s21m;
    double p2 = s12m * s12m + s22m * s22m;
    double cross = s11m * s12m + s21m * s22m;
    return (fabs(p1 - 1.0) < 1e-6 && fabs(p2 - 1.0) < 1e-6 && cross < 1e-6) ? 1 : 0;
}

int s_params_is_reciprocal(const s_params_2port_t *s) {
    complex_t diff = complex_subtract(s->s12, s->s21);
    return complex_magnitude(diff) < 1e-10 ? 1 : 0;
}

double s_params_group_delay_s21(const s_param_sweep_t *sweep, size_t idx) {
    if (!sweep || idx >= sweep->num_points - 1) return 0.0;
    double f1 = sweep->points[idx].frequency_hz;
    double f2 = sweep->points[idx + 1].frequency_hz;
    double p1 = complex_phase_rad(sweep->points[idx].s_params.s21);
    double p2 = complex_phase_rad(sweep->points[idx + 1].s_params.s21);
    double dp = p2 - p1;
    while (dp > M_PI) dp -= 2.0 * M_PI;
    while (dp < -M_PI) dp += 2.0 * M_PI;
    return -dp / (2.0 * M_PI * (f2 - f1));
}

double s_params_insertion_loss_db(const s_params_2port_t *s) {
    return -20.0 * log10(complex_magnitude(s->s21) + 1e-300);
}

double s_params_isolation_db(const s_params_2port_t *s) {
    return -20.0 * log10(complex_magnitude(s->s12) + 1e-300);
}

void s_params_print_summary(const s_params_2port_t *s, double freq_hz) {
    printf("S-parameters at %.3f MHz:\n", freq_hz / 1e6);
    printf("  S11: %.3f dB (VSWR=%.2f, RL=%.1f dB)\n",
        s11_to_db(s->s11),
        s_params_vswr_from_s11(s->s11),
        s_params_return_loss_from_s11(s->s11));
    printf("  S21: %.3f dB (Gain)\n", s21_to_db(s->s21));
    printf("  S12: %.3f dB (Isolation)\n", s_params_isolation_db(s));
    printf("  S22: %.3f dB (VSWR=%.2f)\n",
        s11_to_db(s->s22),
        s_params_vswr_from_s11(s->s22));
    stability_result_t stab = stability_analyze(s);
    printf("  Stability: K=%.3f, |Delta|=%.3f, %s\n",
        stab.k_factor, stab.delta_mag,
        stab.is_unconditionally_stable ? "Unconditionally Stable" : "Potentially Unstable");
}

s_params_nport_t *s_params_nport_alloc(size_t n) {
    if (n == 0) return NULL;
    s_params_nport_t *sp = (s_params_nport_t *)calloc(1, sizeof(s_params_nport_t));
    if (!sp) return NULL;
    sp->num_ports = n;
    sp->data = (complex_t *)calloc(n * n, sizeof(complex_t));
    if (!sp->data) { free(sp); return NULL; }
    return sp;
}

int s_params_nport_set(s_params_nport_t *sp, size_t i, size_t j, complex_t val) {
    if (!sp || i >= sp->num_ports || j >= sp->num_ports) return -1;
    sp->data[i * sp->num_ports + j] = val;
    return 0;
}

complex_t s_params_nport_get(const s_params_nport_t *sp, size_t i, size_t j) {
    if (!sp || i >= sp->num_ports || j >= sp->num_ports) {
        complex_t zero = {0.0, 0.0};
        return zero;
    }
    return sp->data[i * sp->num_ports + j];
}

double s_params_minimum_noise_figure_db(const s_params_2port_t *s) {
    double rn = complex_magnitude(s->s11);
    double gn = 1.0 - rn * rn;
    if (gn <= 0.0) return 0.0;
    return 0.0;
}
