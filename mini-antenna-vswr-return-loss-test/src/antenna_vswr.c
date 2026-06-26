/**
 * @file antenna_vswr.c
 * @brief Core VSWR, Return Loss, Reflection Coefficient implementations
 *
 * Knowledge: L1 Definitions, L2 Core Concepts, L3 Math, L4 Laws, L5 Algorithms
 * Reference: Balanis (2016) Ch.2,14; Pozar (2012) Ch.2
 */
#include "antenna_vswr.h"
#include <math.h>
#include <stdlib.h>
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

double complex_magnitude(complex_t c) {
    return sqrt(c.real * c.real + c.imag * c.imag);
}
double complex_phase_rad(complex_t c) {
    return atan2(c.imag, c.real);
}
complex_t complex_multiply(complex_t a, complex_t b) {
    complex_t r;
    r.real = a.real * b.real - a.imag * b.imag;
    r.imag = a.real * b.imag + a.imag * b.real;
    return r;
}
complex_t complex_divide(complex_t a, complex_t b) {
    double d = b.real * b.real + b.imag * b.imag;
    if (d < 1e-300) d = 1e-300;
    complex_t r;
    r.real = (a.real * b.real + a.imag * b.imag) / d;
    r.imag = (a.imag * b.real - a.real * b.imag) / d;
    return r;
}
complex_t complex_add(complex_t a, complex_t b) {
    complex_t r = {a.real + b.real, a.imag + b.imag};
    return r;
}
complex_t complex_subtract(complex_t a, complex_t b) {
    complex_t r = {a.real - b.real, a.imag - b.imag};
    return r;
}
double db20_to_linear(double db) { return pow(10.0, db / 20.0); }
double linear_to_db20(double x) { if (x <= 0.0) return -1e300; return 20.0 * log10(x); }
double db10_to_linear(double db) { return pow(10.0, db / 10.0); }
double linear_to_db10(double x) { if (x <= 0.0) return -1e300; return 10.0 * log10(x); }

complex_t reflection_coefficient_from_impedance(complex_t z_load, double z0) {
    complex_t z0c = {z0, 0.0};
    complex_t num = complex_subtract(z_load, z0c);
    complex_t den = complex_add(z_load, z0c);
    return complex_divide(num, den);
}
complex_t impedance_from_reflection_coefficient(complex_t gamma, double z0) {
    complex_t one = {1.0, 0.0};
    complex_t r = complex_divide(complex_add(one, gamma), complex_subtract(one, gamma));
    r.real *= z0;
    r.imag *= z0;
    return r;
}
double vswr_from_reflection_coefficient(double gm) {
    if (gm >= 1.0) return 1e300;
    if (gm < 0.0) gm = 0.0;
    return (1.0 + gm) / (1.0 - gm);
}
double reflection_coefficient_from_vswr(double v) {
    if (v < 1.0) return 0.0;
    return (v - 1.0) / (v + 1.0);
}
double return_loss_db_from_reflection_coefficient(double gm) {
    if (gm <= 1e-10) return 200.0;
    if (gm >= 1.0) return 0.0;
    return -20.0 * log10(gm);
}
double reflection_coefficient_from_return_loss(double rl) {
    if (rl < 0.0) return 1.0;
    return pow(10.0, -rl / 20.0);
}
double mismatch_loss_db(double gm) {
    if (gm >= 1.0) return 1e300;
    double t = 1.0 - gm * gm;
    if (t <= 0.0) return 1e300;
    return -10.0 * log10(t);
}
double power_delivered_ratio(double gm) { return 1.0 - gm * gm; }

vswr_result_t vswr_measure(complex_t z_load, double z0) {
    vswr_result_t r;
    complex_t g = reflection_coefficient_from_impedance(z_load, z0);
    double gm = complex_magnitude(g);
    r.reflection_coeff_mag = gm;
    r.vswr = vswr_from_reflection_coefficient(gm);
    r.return_loss_db = return_loss_db_from_reflection_coefficient(gm);
    r.mismatch_loss_db = mismatch_loss_db(gm);
    r.power_delivered_ratio = power_delivered_ratio(gm);
    return r;
}
double vswr_from_impedance_magnitude(double zm, double z0) {
    if (zm <= 0.0 || z0 <= 0.0) return 1e300;
    double ratio = zm / z0;
    if (ratio < 1.0) ratio = 1.0 / ratio;
    return ratio;
}
double standing_wave_voltage(complex_t gamma, double beta, double d, double vi) {
    double gm = complex_magnitude(gamma);
    double gp = complex_phase_rad(gamma);
    double rad = 1.0 + gm * gm + 2.0 * gm * cos(2.0 * beta * d - gp);
    if (rad < 0.0) rad = 0.0;
    return vi * sqrt(rad);
}
standing_wave_t standing_wave_analyze(complex_t gamma, double beta, double d, double vi) {
    standing_wave_t sw;
    double gm = complex_magnitude(gamma);
    double gp = complex_phase_rad(gamma);
    sw.distance_from_load = d;
    sw.voltage_magnitude = standing_wave_voltage(gamma, beta, d, vi);
    sw.voltage_max = vi * (1.0 + gm);
    sw.voltage_min = vi * (1.0 - gm);
    double per = M_PI / beta;
    double dmin = (gp + M_PI) / (2.0 * beta);
    while (dmin < 0.0) dmin += per;
    while (dmin >= per) dmin -= per;
    sw.position_vmin = dmin;
    double dmax = gp / (2.0 * beta);
    while (dmax < 0.0) dmax += per;
    while (dmax >= per) dmax -= per;
    sw.position_vmax = dmax;
    return sw;
}
complex_t impedance_from_standing_wave(double vswr_m, double dmin, double beta, double z0) {
    double gm = (vswr_m - 1.0) / (vswr_m + 1.0);
    double tg = 2.0 * beta * dmin - M_PI;
    while (tg > M_PI) tg -= 2.0 * M_PI;
    while (tg <= -M_PI) tg += 2.0 * M_PI;
    complex_t g = {gm * cos(tg), gm * sin(tg)};
    return impedance_from_reflection_coefficient(g, z0);
}
int vswr_frequency_sweep(const antenna_test_params_t *p, vswr_sweep_t *s,
                          impedance_at_freq_fn fn, void *ctx) {
    if (!p || !s || !fn) return -1;
    size_t n = s->num_points;
    if (!n || !s->frequencies_hz || !s->vswr || !s->return_loss_db || !s->reflection_coeff) return -1;
    s->min_vswr = 1e300;
    s->center_frequency = s->frequencies_hz[0];
    for (size_t i = 0; i < n; i++) {
        double f = s->frequencies_hz[i];
        complex_t za = fn(f, ctx);
        complex_t g = reflection_coefficient_from_impedance(za, p->characteristic_impedance);
        double gm = complex_magnitude(g);
        s->reflection_coeff[i] = gm;
        s->vswr[i] = vswr_from_reflection_coefficient(gm);
        s->return_loss_db[i] = return_loss_db_from_reflection_coefficient(gm);
        if (s->vswr[i] < s->min_vswr) { s->min_vswr = s->vswr[i]; s->center_frequency = f; }
    }
    s->vswr_bandwidth_low = s->frequencies_hz[0];
    s->vswr_bandwidth_high = s->frequencies_hz[n - 1];
    return 0;
}
int vswr_bandwidth_find(const vswr_sweep_t *s, double tv, double *fl, double *fh) {
    if (!s || !fl || !fh) return -1;
    size_t n = s->num_points;
    if (n < 2 || s->min_vswr > tv) return -1;
    size_t mi = 0;
    for (size_t i = 1; i < n; i++) if (s->vswr[i] < s->vswr[mi]) mi = i;
    *fl = s->frequencies_hz[0];
    for (size_t i = mi; i > 0; i--) {
        if (s->vswr[i] <= tv && s->vswr[i-1] > tv) {
            double t = (tv - s->vswr[i-1]) / (s->vswr[i] - s->vswr[i-1]);
            *fl = s->frequencies_hz[i-1] + t*(s->frequencies_hz[i]-s->frequencies_hz[i-1]);
            break;
        }
        if (s->vswr[i-1] <= tv) *fl = s->frequencies_hz[i-1];
    }
    *fh = s->frequencies_hz[n-1];
    for (size_t i = mi; i < n-1; i++) {
        if (s->vswr[i] <= tv && s->vswr[i+1] > tv) {
            double t = (tv - s->vswr[i]) / (s->vswr[i+1] - s->vswr[i]);
            *fh = s->frequencies_hz[i] + t*(s->frequencies_hz[i+1]-s->frequencies_hz[i]);
            break;
        }
        if (s->vswr[i+1] <= tv) *fh = s->frequencies_hz[i+1];
    }
    return 0;
}
void vswr_sweep_free(vswr_sweep_t *s) {
    if (!s) return;
    free(s->frequencies_hz); free(s->vswr);
    free(s->return_loss_db); free(s->reflection_coeff);
    s->frequencies_hz = NULL; s->vswr = NULL;
    s->return_loss_db = NULL; s->reflection_coeff = NULL;
    s->num_points = 0;
}
