#include "impedance.h"
#include "antenna_vswr.h"
#include <math.h>
#include <stdlib.h>
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

impedance_t impedance_make(double r, double x) {
    impedance_t z = {r, x};
    return z;
}

admittance_t admittance_make(double g, double b) {
    admittance_t y = {g, b};
    return y;
}

admittance_t impedance_to_admittance(impedance_t z) {
    double den = z.resistance * z.resistance + z.reactance * z.reactance;
    if (den < 1e-300) { admittance_t y = {1e150, 1e150}; return y; }
    admittance_t y;
    y.conductance = z.resistance / den;
    y.susceptance = -z.reactance / den;
    return y;
}

impedance_t admittance_to_impedance(admittance_t y) {
    double den = y.conductance * y.conductance + y.susceptance * y.susceptance;
    if (den < 1e-300) { impedance_t z = {1e-150, 0}; return z; }
    impedance_t z;
    z.resistance = y.conductance / den;
    z.reactance = -y.susceptance / den;
    return z;
}

impedance_t impedance_series(impedance_t z1, impedance_t z2) {
    impedance_t z = {z1.resistance + z2.resistance, z1.reactance + z2.reactance};
    return z;
}

impedance_t impedance_parallel(impedance_t z1, impedance_t z2) {
    double a_r = z1.resistance, a_i = z1.reactance;
    double b_r = z2.resistance, b_i = z2.reactance;
    double prod_r = a_r * b_r - a_i * b_i;
    double prod_i = a_r * b_i + a_i * b_r;
    double sum_r = a_r + b_r;
    double sum_i = a_i + b_i;
    double den = sum_r * sum_r + sum_i * sum_i;
    if (den < 1e-300) { impedance_t z = {0, 0}; return z; }
    impedance_t z;
    z.resistance = (prod_r * sum_r + prod_i * sum_i) / den;
    z.reactance = (prod_i * sum_r - prod_r * sum_i) / den;
    return z;
}

admittance_t admittance_parallel(admittance_t y1, admittance_t y2) {
    admittance_t y = {y1.conductance + y2.conductance, y1.susceptance + y2.susceptance};
    return y;
}

admittance_t admittance_series(admittance_t y1, admittance_t y2) {
    impedance_t z1 = admittance_to_impedance(y1);
    impedance_t z2 = admittance_to_impedance(y2);
    impedance_t zs = impedance_series(z1, z2);
    return impedance_to_admittance(zs);
}

double impedance_magnitude(impedance_t z) {
    return sqrt(z.resistance * z.resistance + z.reactance * z.reactance);
}

double impedance_phase_rad(impedance_t z) {
    return atan2(z.reactance, z.resistance);
}

impedance_t impedance_series_to_parallel(impedance_t zs) {
    double r = zs.resistance;
    double x = zs.reactance;
    if (r < 1e-300) { impedance_t zp = {1e150, 1e150}; return zp; }
    double q = fabs(x) / r;
    impedance_t zp;
    zp.resistance = r * (1.0 + q * q);
    zp.reactance = (fabs(x) > 1e-300) ? x * (1.0 + 1.0 / (q * q)) : 1e150;
    return zp;
}

impedance_t impedance_parallel_to_series(impedance_t zp) {
    double rp = zp.resistance;
    double xp = zp.reactance;
    if (rp < 1e-300) { impedance_t zs = {0, 0}; return zs; }
    if (fabs(xp) < 1e-300) { impedance_t zs = {rp, 0}; return zs; }
    double q = rp / fabs(xp);
    impedance_t zs;
    zs.resistance = rp / (1.0 + q * q);
    zs.reactance = xp * q * q / (1.0 + q * q);
    return zs;
}

impedance_t impedance_normalize(impedance_t z, double z0) {
    impedance_t zn = {z.resistance / z0, z.reactance / z0};
    return zn;
}

impedance_t impedance_denormalize(impedance_t zn, double z0) {
    impedance_t z = {zn.resistance * z0, zn.reactance * z0};
    return z;
}

double impedance_q_series(impedance_t z) {
    if (z.resistance < 1e-300) return 1e150;
    return fabs(z.reactance) / z.resistance;
}

double impedance_q_parallel(impedance_t z) {
    if (fabs(z.reactance) < 1e-300) return 1e150;
    return z.resistance / fabs(z.reactance);
}

double reactance_inductive(double freq_hz, double inductance_h) {
    return 2.0 * M_PI * freq_hz * inductance_h;
}

double reactance_capacitive(double freq_hz, double capacitance_f) {
    return -1.0 / (2.0 * M_PI * freq_hz * capacitance_f);
}

double inductance_from_reactance(double freq_hz, double x) {
    return x / (2.0 * M_PI * freq_hz);
}

double capacitance_from_reactance(double freq_hz, double x) {
    if (fabs(x) < 1e-300) return 1e150;
    return -1.0 / (2.0 * M_PI * freq_hz * x);
}

int impedance_is_conjugate_matched(impedance_t zl, impedance_t zs, double tol) {
    double dr = fabs(zl.resistance - zs.resistance);
    double dx = fabs(zl.reactance + zs.reactance);
    double z0 = impedance_magnitude(zs);
    if (z0 < 1e-300) z0 = 50.0;
    return (dr / z0 < tol && dx / z0 < tol) ? 1 : 0;
}

double mismatch_efficiency(impedance_t zs, impedance_t zl) {
    double rs = zs.resistance, xs = zs.reactance;
    double rl = zl.resistance, xl = zl.reactance;
    double num = 4.0 * rs * rl;
    double dr = rs + rl, dx = xs + xl;
    double den = dr * dr + dx * dx;
    if (den < 1e-300) return 0.0;
    return num / den;
}

complex_t reflection_coefficient_general(impedance_t zl, impedance_t zs) {
    double a_r = zl.resistance - zs.resistance;
    double a_i = zl.reactance + zs.reactance;
    double b_r = zl.resistance + zs.resistance;
    double b_i = zl.reactance + zs.reactance;
    double den = b_r * b_r + b_i * b_i;
    complex_t g;
    g.real = (a_r * b_r + a_i * b_i) / den;
    g.imag = (a_i * b_r - a_r * b_i) / den;
    return g;
}

void impedance_sweep_free(impedance_sweep_t *s) {
    if (!s) return;
    free(s->frequencies_hz);
    free(s->impedances);
    s->frequencies_hz = NULL;
    s->impedances = NULL;
    s->num_points = 0;
}


/* Extended impedance analysis utilities */

double impedance_real_part(impedance_t z) { return z.resistance; }

double impedance_imag_part(impedance_t z) { return z.reactance; }

int impedance_is_purely_resistive(impedance_t z) {
    return (fabs(z.reactance) < 1e-10) ? 1 : 0;
}

int impedance_is_inductive(impedance_t z) {
    return (z.reactance > 1e-10) ? 1 : 0;
}

int impedance_is_capacitive(impedance_t z) {
    return (z.reactance < -1e-10) ? 1 : 0;
}

double impedance_vswr_to_z0(impedance_t z, double z0) {
    complex_t zc = {z.resistance, z.reactance};
    complex_t gamma = reflection_coefficient_from_impedance(zc, z0);
    return vswr_from_reflection_coefficient(complex_magnitude(gamma));
}

impedance_t impedance_flip_reactance(impedance_t z) {
    impedance_t flipped = {z.resistance, -z.reactance};
    return flipped;
}

int impedance_validate(impedance_t z) {
    if (z.resistance < -1e-10) return 0;
    return 1;
}

admittance_t admittance_from_rc_parallel(double r, double c, double freq_hz) {
    double w = 2.0 * M_PI * freq_hz;
    admittance_t y;
    y.conductance = 1.0 / r;
    y.susceptance = w * c;
    return y;
}

impedance_t impedance_from_rlc_series(double r, double l, double c, double freq_hz) {
    double w = 2.0 * M_PI * freq_hz;
    impedance_t z;
    z.resistance = r;
    z.reactance = w * l - 1.0 / (w * c);
    return z;
}

double impedance_to_vswr_direct(impedance_t z, double z0) {
    double r = z.resistance, x = z.reactance;
    double num = sqrt((r - z0) * (r - z0) + x * x);
    double den = sqrt((r + z0) * (r + z0) + x * x);
    double gm = num / den;
    return (1.0 + gm) / (1.0 - gm);
}
