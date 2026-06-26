/**
 * match_core.c -- Core Impedance and Reflection Calculations
 *
 * L1: impedance_t, admittance_t, reflection_coeff_t, vswr_metrics_t ops
 * L2: VSWR, return loss, mismatch loss, efficiency
 * L3: Complex algebra, series/parallel combinations, normalization
 * L4: Conjugate match verification, optimal load computation
 *
 * Reference: Pozar (2012) Ch. 2, Gonzalez (1997) Ch. 1
 */

#include "match_defs.h"
#include "match_math.h"
#include <stdlib.h>
#include <stdio.h>
#include <string.h>

/* Speed of light [m/s] */
#define C0 299792458.0
#define M_PI 3.14159265358979323846

/* ==================================================================
 * L2: Reflection Coefficient Calculations
 * ================================================================== */

/**
 * reflection_coefficient_calc — Compute Gamma from load impedance and Z0.
 *
 * L2: Gamma = (Z_L - Z0) / (Z_L + Z0)
 * This bilinear transform maps:
 *   Z_L = Z0   → Gamma = 0   (perfect match)
 *   Z_L = 0    → Gamma = -1  (short circuit)
 *   Z_L = inf  → Gamma = 1   (open circuit)
 *   Z_L = jX   → |Gamma| = 1 (pure reactive, total reflection)
 *
 * Complexity: O(1)
 */
void reflection_coefficient_calc(const impedance_t *z_load, double z0,
                                  reflection_coeff_t *gamma)
{
    if (!z_load || !gamma || z0 <= 0.0) return;

    /* Gamma = (Z_L - Z0) / (Z_L + Z0)
     *      = (R_L - Z0 + j*X_L) / (R_L + Z0 + j*X_L)
     */
    double denom_r = z_load->r + z0;
    double denom_i = z_load->x;
    double num_r   = z_load->r - z0;
    double num_i   = z_load->x;

    double denom_mag2 = denom_r * denom_r + denom_i * denom_i;
    if (denom_mag2 < 1e-30) {
        /* Purely imaginary with R_L = -Z0 (active device, |Gamma| > 1) */
        gamma->mag   = 1e9;
        gamma->phase = 0.0;
        return;
    }

    double gamma_real = (num_r * denom_r + num_i * denom_i) / denom_mag2;
    double gamma_imag = (num_i * denom_r - num_r * denom_i) / denom_mag2;

    gamma->mag   = sqrt(gamma_real * gamma_real + gamma_imag * gamma_imag);
    gamma->phase = atan2(gamma_imag, gamma_real);
}

/**
 * vswr_from_gamma_mag — Compute VSWR and related metrics from |Gamma|.
 *
 * L2: VSWR = (1 + |Gamma|) / (1 - |Gamma|)
 *      Return Loss = -20 * log10(|Gamma|)
 *      Mismatch Loss = -10 * log10(1 - |Gamma|^2)
 *
 * VSWR ranges from 1 (perfect match, Gamma=0) to infinity (total reflection).
 * Typical specifications: VSWR < 1.5 (return loss > 14 dB)
 *                         VSWR < 2.0 (return loss > 9.5 dB)
 *
 * Complexity: O(1)
 */
void vswr_from_gamma_mag(double gamma_mag, vswr_metrics_t *metrics)
{
    if (!metrics) return;
    if (gamma_mag < 0.0) gamma_mag = 0.0;

    /* Clamp to prevent division by zero for |Gamma| >= 1 */
    if (gamma_mag >= 1.0) {
        gamma_mag = 0.999999;
    }

    metrics->vswr             = (1.0 + gamma_mag) / (1.0 - gamma_mag);
    metrics->return_loss_db   = -20.0 * log10(gamma_mag > 1e-30 ? gamma_mag : 1e-30);
    metrics->mismatch_loss_db = -10.0 * log10(1.0 - gamma_mag * gamma_mag);
}

/**
 * gamma_mag_from_vswr — Inverse: |Gamma| from VSWR.
 *
 * L2: |Gamma| = (VSWR - 1) / (VSWR + 1)
 * Complexity: O(1)
 */
double gamma_mag_from_vswr(double vswr)
{
    if (vswr < 1.0) return -1.0;
    return (vswr - 1.0) / (vswr + 1.0);
}

/**
 * mismatch_loss_db — Mismatch power loss in dB.
 *
 * L2: ML = -10 * log10(1 - |Gamma|^2)
 * This is the fraction of available source power not delivered to the load
 * due to impedance mismatch. Does NOT include resistive/ohmic losses.
 *
 * Example: |Gamma| = 0.1 → ML ≈ 0.044 dB (nearly perfect)
 *          |Gamma| = 0.316 (VSWR=2) → ML ≈ 0.51 dB
 *          |Gamma| = 0.5 → ML ≈ 1.25 dB
 *
 * Complexity: O(1)
 */
double mismatch_loss_db(double gamma_mag)
{
    if (gamma_mag < 0.0) gamma_mag = 0.0;
    if (gamma_mag >= 1.0) gamma_mag = 0.999999;
    double ml = 1.0 - gamma_mag * gamma_mag;
    if (ml <= 0.0) return 100.0;
    return -10.0 * log10(ml);
}

/**
 * mismatch_efficiency — Power transfer efficiency due to mismatch.
 *
 * L2: eta = 1 - |Gamma|^2
 * For perfectly matched case: eta = 1.0 (100%)
 * For VSWR=2 (|Gamma|=1/3): eta ≈ 0.889 (88.9%)
 *
 * Complexity: O(1)
 */
double mismatch_efficiency(double gamma_mag)
{
    if (gamma_mag < 0.0) gamma_mag = 0.0;
    if (gamma_mag > 1.0) gamma_mag = 1.0;
    return 1.0 - gamma_mag * gamma_mag;
}

/* ==================================================================
 * L3: Complex Impedance Algebra
 * ================================================================== */

/**
 * impedance_to_admittance — Y = 1/Z.
 *
 * L3: G = R / (R^2 + X^2)
 *      B = -X / (R^2 + X^2)
 *
 * Handles edge cases:
 *   Z = 0 (short): Y → infinity (clamped)
 *   Z = inf (open): Y = 0
 *
 * Complexity: O(1)
 */
void impedance_to_admittance(const impedance_t *z, admittance_t *y)
{
    if (!z || !y) return;
    double mag2 = z->r * z->r + z->x * z->x;
    if (mag2 < 1e-30) {
        /* Short circuit — admittance is very large */
        y->g = 1e12;
        y->b = 0.0;
        return;
    }
    y->g =  z->r / mag2;
    y->b = -z->x / mag2;
}

/**
 * admittance_to_impedance — Z = 1/Y.
 *
 * L3: R = G / (G^2 + B^2)
 *      X = -B / (G^2 + B^2)
 *
 * Complexity: O(1)
 */
void admittance_to_impedance(const admittance_t *y, impedance_t *z)
{
    if (!y || !z) return;
    double mag2 = y->g * y->g + y->b * y->b;
    if (mag2 < 1e-30) {
        z->r = 1e12;
        z->x = 0.0;
        return;
    }
    z->r =  y->g / mag2;
    z->x = -y->b / mag2;
}

/**
 * normalize_impedance — z_norm = Z / Z0.
 *
 * L2: Normalized coordinates for Smith chart.
 * r = R/Z0, x = X/Z0.
 *
 * Complexity: O(1)
 */
void normalize_impedance(const impedance_t *z, double z0, impedance_t *zn)
{
    if (!z || !zn || z0 <= 0.0) return;
    zn->r = z->r / z0;
    zn->x = z->x / z0;
}

/**
 * denormalize_impedance — Z = z_norm * Z0.
 *
 * Complexity: O(1)
 */
void denormalize_impedance(const impedance_t *zn, double z0, impedance_t *z)
{
    if (!zn || !z || z0 <= 0.0) return;
    z->r = zn->r * z0;
    z->x = zn->x * z0;
}

/**
 * series_impedance_add — Z_total = Z1 + Z2.
 *
 * L3: R = R1 + R2, X = X1 + X2.
 * Series combination of impedances.
 *
 * Complexity: O(1)
 */
void series_impedance_add(const impedance_t *z1, const impedance_t *z2,
                           impedance_t *z_result)
{
    if (!z1 || !z2 || !z_result) return;
    z_result->r = z1->r + z2->r;
    z_result->x = z1->x + z2->x;
}

/**
 * parallel_impedance_combine — Z_parallel = Z1 || Z2 = Z1*Z2/(Z1+Z2).
 *
 * L3: Uses the product-over-sum formula:
 *   R_p = (R1*(R2*(R1+R2) + X1^2 + X2^2) + ...) / ((R1+R2)^2 + (X1+X2)^2)
 *
 * Full formula via complex algebra to avoid intermediate complex numbers.
 *
 * Complexity: O(1)
 */
void parallel_impedance_combine(const impedance_t *z1, const impedance_t *z2,
                                 impedance_t *z_result)
{
    if (!z1 || !z2 || !z_result) return;

    /* Z_parallel = Z1 * Z2 / (Z1 + Z2)
     * Numerator: (R1+jX1)*(R2+jX2) = (R1*R2 - X1*X2) + j*(R1*X2 + R2*X1)
     * Denominator: (R1+R2) + j*(X1+X2)
     */
    double num_r = z1->r * z2->r - z1->x * z2->x;
    double num_i = z1->r * z2->x + z2->r * z1->x;
    double den_r = z1->r + z2->r;
    double den_i = z1->x + z2->x;
    double den_mag2 = den_r * den_r + den_i * den_i;

    if (den_mag2 < 1e-30) {
        z_result->r = 1e12;
        z_result->x = 0.0;
        return;
    }

    z_result->r = (num_r * den_r + num_i * den_i) / den_mag2;
    z_result->x = (num_i * den_r - num_r * den_i) / den_mag2;
}

/**
 * impedance_conjugate — Z* = R - jX.
 *
 * L2: Used for conjugate matching condition.
 * Maximum power transfer when Z_load = Z_source*.
 *
 * Complexity: O(1)
 */
void impedance_conjugate(const impedance_t *z, impedance_t *z_conj)
{
    if (!z || !z_conj) return;
    z_conj->r =  z->r;
    z_conj->x = -z->x;
}

/**
 * impedance_magnitude — |Z| = sqrt(R^2 + X^2).
 *
 * Complexity: O(1)
 */
double impedance_magnitude(const impedance_t *z)
{
    if (!z) return 0.0;
    return sqrt(z->r * z->r + z->x * z->x);
}

/**
 * impedance_phase — arg(Z) = atan2(X, R) [rad].
 *
 * Complexity: O(1)
 */
double impedance_phase(const impedance_t *z)
{
    if (!z) return 0.0;
    return atan2(z->x, z->r);
}

/* ==================================================================
 * L3: Series-Parallel Conversion
 * ================================================================== */

/**
 * series_to_parallel — Convert series impedance to equivalent parallel.
 *
 * L3: For series Z_s = R_s + j*X_s:
 *   Q = |X_s| / R_s
 *   R_p = R_s * (1 + Q^2)
 *   X_p = X_s * (1 + 1/Q^2)
 *
 * Used extensively in matching network design to transform between
 * series and shunt component representations.
 *
 * Edge case: R_s = 0 → Q → infinity, R_p → infinity (clamped)
 *
 * Complexity: O(1)
 */
void series_to_parallel(const impedance_t *z_series, impedance_t *z_parallel)
{
    if (!z_series || !z_parallel) return;

    double r_s = z_series->r;
    double x_s = z_series->x;

    if (fabs(r_s) < 1e-30) {
        /* Purely reactive in series → infinite parallel resistance */
        z_parallel->r = 1e12;
        z_parallel->x = x_s;
        return;
    }

    double q = fabs(x_s / r_s);
    double q2 = q * q;

    z_parallel->r = r_s * (1.0 + q2);
    /* X_p maintains the same sign as X_s but increases */
    if (q > 1e-6) {
        z_parallel->x = x_s * (1.0 + 1.0 / q2);
    } else {
        /* Q ≈ 0 → nearly pure resistance, X_p ≈ X_s */
        z_parallel->x = x_s;
    }
}

/**
 * parallel_to_series — Convert parallel impedance to equivalent series.
 *
 * L3: For parallel Z_p = R_p || j*X_p:
 *   Q = R_p / |X_p|
 *   R_s = R_p / (1 + Q^2)
 *   X_s = X_p / (1 + 1/Q^2)
 *
 * Complexity: O(1)
 */
void parallel_to_series(const impedance_t *z_parallel, impedance_t *z_series)
{
    if (!z_parallel || !z_series) return;

    double r_p = z_parallel->r;
    double x_p = z_parallel->x;

    if (fabs(x_p) < 1e-30) {
        z_series->r = r_p;
        z_series->x = x_p;
        return;
    }

    double q = r_p / fabs(x_p);
    double q2 = q * q;

    z_series->r = r_p / (1.0 + q2);
    if (q > 1e-6) {
        z_series->x = x_p / (1.0 + 1.0 / q2);
    } else {
        z_series->x = x_p;
    }
}

/**
 * q_factor_series — Q of series network.
 *
 * L2: Q = |X| / R
 * For series inductor: Q = omega*L / R
 * For series capacitor: Q = 1 / (omega*C*R) but X is negative so Q uses |X|
 *
 * Complexity: O(1)
 */
double q_factor_series(const impedance_t *z)
{
    if (!z || z->r <= 0.0) return 0.0;
    return fabs(z->x) / z->r;
}

/**
 * q_factor_parallel — Q of parallel network.
 *
 * L2: Q = R / |X|
 * For parallel capacitor: Q = omega*C*R
 * For parallel inductor: Q = R / (omega*L) but X is negative so Q uses |X|
 *
 * Complexity: O(1)
 */
double q_factor_parallel(const impedance_t *z)
{
    if (!z || fabs(z->x) < 1e-30) return 1e12;
    return z->r / fabs(z->x);
}

/* ==================================================================
 * L4: Conjugate Match Verification
 * ================================================================== */

/**
 * is_conjugate_matched — Check conjugate match condition.
 *
 * L4: Maximum Power Transfer Theorem (Jacobi's Law):
 *   Maximum power is delivered to the load when Z_load = Z_source*
 *   i.e., R_L = R_S and X_L = -X_S
 *
 * Uses relative tolerance for resistance and absolute tolerance for reactance.
 *
 * Complexity: O(1)
 */
int is_conjugate_matched(const impedance_t *z_source, const impedance_t *z_load,
                          double tolerance)
{
    if (!z_source || !z_load) return 0;
    if (tolerance <= 0.0) tolerance = 0.01;

    /* Check resistance match */
    double r_avg = (z_source->r + z_load->r) * 0.5;
    double r_diff = fabs(z_source->r - z_load->r);
    if (r_avg > 1e-30 && r_diff / r_avg > tolerance) return 0;

    /* Check reactance conjugate condition */
    double x_sum = z_source->x + z_load->x;
    double x_mag = fabs(z_source->x) + fabs(z_load->x) + 1e-30;
    if (fabs(x_sum) / (x_mag * 0.5) > tolerance) return 0;

    return 1;
}

/**
 * optimal_load_for_max_power — Z_L_opt = Z_S*
 *
 * L4: Direct consequence of Maximum Power Transfer Theorem.
 *
 * Complexity: O(1)
 */
void optimal_load_for_max_power(const impedance_t *z_source,
                                 impedance_t *z_optimal)
{
    if (!z_source || !z_optimal) return;
    z_optimal->r =  z_source->r;
    z_optimal->x = -z_source->x;
}

/* ==================================================================
 * L3: Transmission Line Impedance Transformation
 * ================================================================== */

/**
 * tline_input_impedance — Z_in of a lossless transmission line.
 *
 * L3/L4: Z_in = Z0 * (Z_L + j*Z0*tan(beta*l)) / (Z0 + j*Z_L*tan(beta*l))
 *
 * This is the fundamental equation for all transmission line matching.
 * Special cases:
 *   beta*l = 0:         Z_in = Z_L (no transformation)
 *   beta*l = pi/2:      Z_in = Z0^2 / Z_L (quarter-wave transformer)
 *   beta*l = pi:        Z_in = Z_L (half-wave, repeats)
 *   Z_L = Z0:           Z_in = Z0 (matched, no transformation)
 *   Z_L = 0 (short):    Z_in = j*Z0*tan(beta*l)
 *   Z_L = inf (open):   Z_in = -j*Z0*cot(beta*l)
 *
 * Complexity: O(1)
 */
void tline_input_impedance(const impedance_t *z_load, double z0,
                            double beta_l, impedance_t *z_in)
{
    if (!z_load || !z_in || z0 <= 0.0) return;

    double t = tan(beta_l);
    double rl = z_load->r;
    double xl = z_load->x;

    /* Numerator: Z_L + j*Z0*tan(beta*l) = (R_L) + j*(X_L + Z0*tan(beta*l)) */
    double num_r = rl;
    double num_i = xl + z0 * t;

    /* Denominator: Z0 + j*Z_L*tan(beta*l) = Z0 - X_L*tan(beta*l) + j*R_L*tan(beta*l) */
    double den_r = z0 - xl * t;
    double den_i = rl * t;

    double den_mag2 = den_r * den_r + den_i * den_i;
    if (den_mag2 < 1e-30) {
        z_in->r = 1e12;
        z_in->x = 0.0;
        return;
    }

    /* Z_in = Z0 * num / den */
    double zr = (num_r * den_r + num_i * den_i) / den_mag2;
    double zi = (num_i * den_r - num_r * den_i) / den_mag2;
    z_in->r = z0 * zr;
    z_in->x = z0 * zi;
}

/**
 * tline_input_admittance — Y_in of a lossless transmission line.
 *
 * L3: Y_in = Y0 * (Y_L + j*Y0*tan(beta*l)) / (Y0 + j*Y_L*tan(beta*l))
 * Dual of tline_input_impedance.
 *
 * Complexity: O(1)
 */
void tline_input_admittance(const admittance_t *y_load, double y0,
                             double beta_l, admittance_t *y_in)
{
    if (!y_load || !y_in || y0 <= 0.0) return;

    /* Convert to equivalent impedance problem and back */
    impedance_t z_load;
    admittance_to_impedance(y_load, &z_load);

    double z0 = 1.0 / y0;
    impedance_t z_in;
    tline_input_impedance(&z_load, z0, beta_l, &z_in);

    impedance_to_admittance(&z_in, y_in);
}

/**
 * electrical_length — beta*l = 2*pi*f*l/(c*vf) [rad].
 *
 * L3: Phase constant beta = 2*pi/lambda = 2*pi*f/v
 * where v = c * velocity_factor.
 * Electrical length theta = beta * l = 2*pi*f*l / (c*vf).
 *
 * Complexity: O(1)
 */
double electrical_length(double freq_hz, double physical_length_m,
                          double velocity_factor)
{
    if (freq_hz <= 0.0 || physical_length_m < 0.0) return -1.0;
    if (velocity_factor <= 0.0 || velocity_factor > 1.0) return -1.0;
    return 2.0 * M_PI * freq_hz * physical_length_m / (C0 * velocity_factor);
}

/**
 * wavelength_in_medium — lambda = c*vf / f [m].
 *
 * L3: Free-space wavelength: lambda_0 = c/f
 * Wavelength in medium: lambda = lambda_0 * vf
 *
 * Complexity: O(1)
 */
double wavelength_in_medium(double freq_hz, double velocity_factor)
{
    if (freq_hz <= 0.0) return -1.0;
    if (velocity_factor <= 0.0 || velocity_factor > 1.0) return -1.0;
    return C0 * velocity_factor / freq_hz;
}

/**
 * gamma_rotate_toward_generator — Rotate Gamma clockwise on Smith chart.
 *
 * L3: Gamma(d) = Gamma(0) * exp(-j*2*beta*d)
 * Moving toward the generator (away from load) rotates Gamma
 * CLOCKWISE on Smith chart by 2*beta*d radians.
 *
 * This is the key operation for stub matching: we rotate the load
 * reflection coefficient to find positions where the impedance has
 * convenient values for matching.
 *
 * Complexity: O(1)
 */
void gamma_rotate_toward_generator(const reflection_coeff_t *gamma_in,
                                    double beta_d,
                                    reflection_coeff_t *gamma_out)
{
    if (!gamma_in || !gamma_out) return;

    gamma_out->mag   = gamma_in->mag;
    gamma_out->phase = gamma_in->phase - 2.0 * beta_d;

    /* Normalize phase to [-pi, pi] */
    while (gamma_out->phase >  M_PI) gamma_out->phase -= 2.0 * M_PI;
    while (gamma_out->phase < -M_PI) gamma_out->phase += 2.0 * M_PI;
}

/**
 * gamma_rotate_toward_load — Rotate Gamma counter-clockwise.
 *
 * L3: Gamma(d) = Gamma(0) * exp(+j*2*beta*d)
 * Moving toward the load rotates Gamma COUNTER-CLOCKWISE.
 *
 * Complexity: O(1)
 */
void gamma_rotate_toward_load(const reflection_coeff_t *gamma_in,
                               double beta_d,
                               reflection_coeff_t *gamma_out)
{
    if (!gamma_in || !gamma_out) return;

    gamma_out->mag   = gamma_in->mag;
    gamma_out->phase = gamma_in->phase + 2.0 * beta_d;

    while (gamma_out->phase >  M_PI) gamma_out->phase -= 2.0 * M_PI;
    while (gamma_out->phase < -M_PI) gamma_out->phase += 2.0 * M_PI;
}

/* ==================================================================
 * L3: Smith Chart Coordinate Conversions
 * ================================================================== */

/**
 * impedance_to_gamma — Normalized impedance to reflection coefficient.
 *
 * L3: Gamma = (z - 1) / (z + 1) where z = r + jx
 *
 * This bilinear transform maps:
 *   z = 0 (short) → Gamma = -1
 *   z = 1 (match) → Gamma = 0
 *   z = inf (open) → Gamma = 1
 *   Re{z} >= 0 (passive) → |Gamma| <= 1
 *
 * Complexity: O(1)
 */
void impedance_to_gamma(const impedance_t *z_norm, reflection_coeff_t *gamma)
{
    if (!z_norm || !gamma) return;

    /* Gamma = (z-1) / (z+1) = (r-1+jx) / (r+1+jx) */
    double num_r = z_norm->r - 1.0;
    double num_i = z_norm->x;
    double den_r = z_norm->r + 1.0;
    double den_i = z_norm->x;
    double den_mag2 = den_r * den_r + den_i * den_i;

    if (den_mag2 < 1e-30) {
        gamma->mag   = 1e9;
        gamma->phase = 0.0;
        return;
    }

    double gr = (num_r * den_r + num_i * den_i) / den_mag2;
    double gi = (num_i * den_r - num_r * den_i) / den_mag2;
    gamma->mag   = sqrt(gr * gr + gi * gi);
    gamma->phase = atan2(gi, gr);
}

/**
 * gamma_to_impedance — Reflection coefficient to normalized impedance.
 *
 * L3: z = (1 + Gamma) / (1 - Gamma)
 * Inverse bilinear transform.
 *
 * Complexity: O(1)
 */
void gamma_to_impedance(const reflection_coeff_t *gamma, impedance_t *z_norm)
{
    if (!gamma || !z_norm) return;

    double gr = gamma->mag * cos(gamma->phase);
    double gi = gamma->mag * sin(gamma->phase);

    /* z = (1+Gamma)/(1-Gamma) */
    double num_r = 1.0 + gr;
    double num_i = gi;
    double den_r = 1.0 - gr;
    double den_i = -gi;
    double den_mag2 = den_r * den_r + den_i * den_i;

    if (den_mag2 < 1e-30) {
        z_norm->r = 1e12;
        z_norm->x = 0.0;
        return;
    }

    z_norm->r = (num_r * den_r + num_i * den_i) / den_mag2;
    z_norm->x = (num_i * den_r - num_r * den_i) / den_mag2;
}

/**
 * admittance_to_gamma — Normalized admittance to reflection coefficient.
 *
 * L3: Gamma = (1 - y) / (1 + y) where y = g + jb
 * Equivalent to 180-degree rotation of the impedance Smith chart.
 *
 * Complexity: O(1)
 */
void admittance_to_gamma(const admittance_t *y_norm, reflection_coeff_t *gamma)
{
    if (!y_norm || !gamma) return;

    double num_r = 1.0 - y_norm->g;
    double num_i = -y_norm->b;
    double den_r = 1.0 + y_norm->g;
    double den_i = y_norm->b;
    double den_mag2 = den_r * den_r + den_i * den_i;

    if (den_mag2 < 1e-30) {
        gamma->mag   = 1e9;
        gamma->phase = 0.0;
        return;
    }

    double gr = (num_r * den_r + num_i * den_i) / den_mag2;
    double gi = (num_i * den_r - num_r * den_i) / den_mag2;
    gamma->mag   = sqrt(gr * gr + gi * gi);
    gamma->phase = atan2(gi, gr);
}

/**
 * gamma_to_admittance — Reflection coefficient to normalized admittance.
 *
 * L3: y = (1 - Gamma) / (1 + Gamma)
 *
 * Complexity: O(1)
 */
void gamma_to_admittance(const reflection_coeff_t *gamma, admittance_t *y_norm)
{
    if (!gamma || !y_norm) return;

    double gr = gamma->mag * cos(gamma->phase);
    double gi = gamma->mag * sin(gamma->phase);

    double num_r = 1.0 - gr;
    double num_i = -gi;
    double den_r = 1.0 + gr;
    double den_i = gi;
    double den_mag2 = den_r * den_r + den_i * den_i;

    if (den_mag2 < 1e-30) {
        y_norm->g = 1e12;
        y_norm->b = 0.0;
        return;
    }

    y_norm->g = (num_r * den_r + num_i * den_i) / den_mag2;
    y_norm->b = (num_i * den_r - num_r * den_i) / den_mag2;
}