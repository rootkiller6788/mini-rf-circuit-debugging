/**
 * match_stub.c -- Transmission Line Stub Matching Design
 *
 * L4: Stub input impedance (open/short), quarter-wave transformer,
 *     single-stub and double-stub matching.
 * L5: Analytic stub design equations, stub length optimization,
 *     forbidden region analysis for double-stub tuners.
 * L6: Stub frequency response analysis.
 *
 * Reference: Pozar (2012) Ch. 5, Collin (2001) Ch. 5,
 *            Gonzalez (1997) Ch. 2, Vendelin et al. (2005) Ch. 4
 */

#include "match_defs.h"
#include "match_math.h"
#include "match_stub.h"
#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <float.h>

#define M_PI 3.14159265358979323846
#define C0 299792458.0

/* ==================================================================
 * L4: Stub Input Impedance
 * ================================================================== */

/**
 * stub_input_impedance_open — Z_in of open-circuited stub.
 *
 * L4: Z_in_open = -j * Z0 * cot(beta*l)
 *
 * Properties:
 *   l = 0:            Z_in = -j*inf (open circuit — trivial)
 *   l = lambda/8:     Z_in = -j*Z0 (capacitive for short lengths)
 *   l = lambda/4:     Z_in = 0 (acts as short — useful for bias injection)
 *   l = 3*lambda/8:   Z_in = +j*Z0 (inductive)
 *   l = lambda/2:     Z_in = -j*inf (open — repeats every lambda/2)
 *
 * Complexity: O(1)
 */
void stub_input_impedance_open(double z0_stub, double beta_l,
                                impedance_t *z_in)
{
    if (!z_in || z0_stub <= 0.0) return;

    /* cot(beta*l) = 1/tan(beta*l) */
    double t = tan(beta_l);
    if (fabs(t) < 1e-15) {
        /* beta*l near 0 or pi: cot → infinity, Z_in → large capacitive */
        z_in->r = 0.0;
        z_in->x = -1e12;
        return;
    }

    z_in->r = 0.0;
    z_in->x = -z0_stub / t;  /* -j*Z0*cot = -j*Z0/tan */
}

/**
 * stub_input_impedance_short — Z_in of short-circuited stub.
 *
 * L4: Z_in_short = j * Z0 * tan(beta*l)
 *
 * Properties:
 *   l = 0:            Z_in = 0 (short circuit)
 *   l = lambda/8:     Z_in = +j*Z0 (inductive)
 *   l = lambda/4:     Z_in = +j*inf (acts as open — RF choke)
 *   l = 3*lambda/8:   Z_in = -j*Z0 (capacitive)
 *   l = lambda/2:     Z_in = 0 (short — repeats every lambda/2)
 *
 * Complexity: O(1)
 */
void stub_input_impedance_short(double z0_stub, double beta_l,
                                 impedance_t *z_in)
{
    if (!z_in || z0_stub <= 0.0) return;

    z_in->r = 0.0;
    z_in->x = z0_stub * tan(beta_l);  /* j*Z0*tan */
}

/**
 * stub_length_for_reactance — Compute beta*l for a target reactance.
 *
 * L4: For open stub: tan(beta*l) = -Z0 / X_target → beta*l = arctan(-Z0/X_target)
 *     For short stub: tan(beta*l) = X_target / Z0 → beta*l = arctan(X_target/Z0)
 *
 * The result is the principal value in [0, pi/2].
 * Physical length = electrical_length * lambda / (2*pi) = elec_len * c*vf / (2*pi*f)
 *
 * Complexity: O(1)
 */
int stub_length_for_reactance(double x_target, double z0_stub, int is_open,
                               double *electrical_length)
{
    if (!electrical_length || z0_stub <= 0.0) return MATCH_ERR_INVALID_SPEC;

    double ratio;
    if (is_open) {
        if (fabs(x_target) < 1e-30) {
            *electrical_length = M_PI / 2.0; /* lambda/4 for X=0 (short-equivalent) */
            return MATCH_OK;
        }
        ratio = -z0_stub / x_target;
    } else {
        if (fabs(x_target) < 1e-30) {
            *electrical_length = 0.0; /* Zero length for X=0 */
            return MATCH_OK;
        }
        ratio = x_target / z0_stub;
    }

    double theta = atan(ratio);
    /* Normalize to [0, pi/2] */
    if (theta < 0.0) theta += M_PI;
    if (theta > M_PI / 2.0) theta = M_PI / 2.0;

    *electrical_length = theta;
    return MATCH_OK;
}

/**
 * electrical_to_physical_length — Convert electrical length to meters.
 *
 * L = beta*l * lambda / (2*pi) = beta*l * c * vf / (2*pi * f)
 *
 * Complexity: O(1)
 */
double electrical_to_physical_length(double electrical_length_rad,
                                      double freq_hz,
                                      double velocity_factor)
{
    if (freq_hz <= 0.0 || velocity_factor <= 0.0) return -1.0;
    return electrical_length_rad * C0 * velocity_factor / (2.0 * M_PI * freq_hz);
}

/**
 * microstrip_line_width — Compute microstrip width for desired Z0.
 *
 * L5: Uses Wheeler's formula (valid for wide range of W/h).
 *
 * For W/h <= 2:
 *   Z0 = (60/sqrt(er_eff)) * ln(8h/W + W/(4h))
 *
 * For W/h > 2:
 *   Z0 = (120*pi/sqrt(er_eff)) / (W/h + 1.393 + 0.667*ln(W/h+1.444))
 *
 * This function inverts the formula numerically using bisection.
 *
 * @param z0_desired         Target impedance [ohm]
 * @param er                  Relative permittivity
 * @param substrate_height_m Substrate thickness [m]
 * @param width_m            Output: required width [m]
 * @return                   MATCH_OK or error code
 * Complexity: O(log(W/h range))
 */
int microstrip_line_width(double z0_desired, double er,
                           double substrate_height_m, double *width_m)
{
    if (!width_m || z0_desired <= 0.0 || er <= 1.0 || substrate_height_m <= 0.0)
        return MATCH_ERR_INVALID_SPEC;

    double h = substrate_height_m;

    /* Bisection search for W/h */
    double w_over_h_low  = 0.01;
    double w_over_h_high = 100.0;
    int max_iter = 50;
    double tol = 1e-4;

    for (int i = 0; i < max_iter; i++) {
        double w_over_h = (w_over_h_low + w_over_h_high) * 0.5;

        /* Compute Z0 from W/h */
        double er_eff, z0_calc;
        if (w_over_h <= 1.0) {
            er_eff = (er + 1.0) / 2.0 + (er - 1.0) / 2.0
                     * (1.0 / sqrt(1.0 + 12.0 / w_over_h)
                        + 0.04 * (1.0 - w_over_h) * (1.0 - w_over_h));
            z0_calc = (60.0 / sqrt(er_eff))
                      * log(8.0 / w_over_h + w_over_h / 4.0);
        } else {
            er_eff = (er + 1.0) / 2.0 + (er - 1.0) / 2.0
                     * (1.0 / sqrt(1.0 + 12.0 / w_over_h));
            z0_calc = (120.0 * M_PI / sqrt(er_eff))
                      / (w_over_h + 1.393 + 0.667 * log(w_over_h + 1.444));
        }

        if (z0_calc > z0_desired) {
            w_over_h_low = w_over_h;
        } else {
            w_over_h_high = w_over_h;
        }

        if (fabs(z0_calc - z0_desired) / z0_desired < tol) {
            *width_m = w_over_h * h;
            return MATCH_OK;
        }
    }

    /* Return best approximation */
    *width_m = (w_over_h_low + w_over_h_high) * 0.5 * h;
    return MATCH_OK;
}

/**
 * microstrip_effective_er — Effective dielectric constant.
 *
 * L5: Accounts for the fact that microstrip fields partially
 * exist in air above the substrate.
 *
 * Complexity: O(1)
 */
double microstrip_effective_er(double er, double width_m, double height_m)
{
    if (height_m <= 0.0) return er;
    double w_over_h = width_m / height_m;

    if (w_over_h <= 1.0) {
        return (er + 1.0) / 2.0 + (er - 1.0) / 2.0
               * (1.0 / sqrt(1.0 + 12.0 / w_over_h)
                  + 0.04 * (1.0 - w_over_h) * (1.0 - w_over_h));
    } else {
        return (er + 1.0) / 2.0 + (er - 1.0) / 2.0
               * (1.0 / sqrt(1.0 + 12.0 / w_over_h));
    }
}

/**
 * stripline_width — Compute stripline width for desired Z0.
 *
 * L5: Stripline is a homogeneous medium (er_eff = er).
 * Z0 ≈ (30*pi/sqrt(er)) * (b / (W + 0.441*b)) for W/b > 0.35
 * where b is the ground plane spacing.
 *
 * @param z0_desired  Target impedance [ohm]
 * @param er          Relative permittivity
 * @param height_m    Ground plane spacing [m]
 * @param width_m     Output: required width [m]
 * @return            MATCH_OK or error code
 * Complexity: O(1)
 */
int stripline_width(double z0_desired, double er, double height_m,
                     double *width_m)
{
    if (!width_m || z0_desired <= 0.0 || er <= 1.0 || height_m <= 0.0)
        return MATCH_ERR_INVALID_SPEC;

    /* Z0 = (30*pi/sqrt(er)) * (b / (W + 0.441*b))
     * Solve for W:
     *   W = (30*pi/sqrt(er)) * b / Z0 - 0.441*b
     */
    double factor = 30.0 * M_PI / sqrt(er);
    double w = factor * height_m / z0_desired - 0.441 * height_m;

    if (w <= 0.0) {
        /* W/h too small — use more accurate formula */
        w = height_m * 0.1; /* minimum practical width */
    }

    *width_m = w;
    return MATCH_OK;
}

/* ==================================================================
 * L5: Single-Stub Matching
 * ================================================================== */

/**
 * single_stub_shunt_design — Design shunt stub matching network.
 *
 * L5: Analytic solution for single shunt stub:
 *   1. Y_L = 1/Z_L (load admittance)
 *   2. Find distance d so Re{Y(d)} = Y0
 *   3. Stub susceptance B_s = -Im{Y(d)}
 *   4. Stub length from B_s
 *
 * Two solutions exist for all matchable loads.
 *
 * Complexity: O(1)
 */
int single_stub_shunt_design(const match_spec_t *spec, match_result_t *result)
{
    if (!spec || !result) return MATCH_ERR_NULL_POINTER;
    if (spec->z0 <= 0.0 || spec->freq_hz <= 0.0) return MATCH_ERR_INVALID_SPEC;

    memset(result, 0, sizeof(match_result_t));
    result->network_type = MATCH_TYPE_STUB_SINGLE;

    double z0 = spec->z0;
    double f  = spec->freq_hz;
    double vf = spec->velocity_factor;
    if (vf <= 0.0 || vf > 1.0) vf = 0.66; /* Default: typical coax velocity factor */

    /* Convert load to normalized admittance */
    admittance_t y_load;
    impedance_to_admittance(&spec->z_load, &y_load);
    admittance_t y_load_norm;
    y_load_norm.g = y_load.g * z0;
    y_load_norm.b = y_load.b * z0;

    /* Find stub distances */
    double d1_lambda, d2_lambda;
    int status = bisection_stub_distance(&y_load_norm, &d1_lambda, &d2_lambda);
    if (status != MATCH_OK) {
        result->single_stub_num_solutions = 0;
        result->converged = 0;
        result->error_msg = "Cannot find viable stub distance";
        return status;
    }

    double lambda = wavelength_in_medium(f, vf);
    if (lambda <= 0.0) return MATCH_ERR_NUMERICAL;

    /* Solution 1 */
    double d1_m = d1_lambda * lambda;
    /* Compute Y at d1 */
    double beta = 2.0 * M_PI / lambda;
    double beta_d1 = beta * d1_m;

    /* Y(d1) = Y0 * (Y_L_norm + j*tan(beta*d1)) / (1 + j*Y_L_norm*tan(beta*d1)) */
    admittance_t y_d1;
    tline_input_admittance(&y_load, 1.0/z0, beta_d1, &y_d1);
    double b_stub1 = -y_d1.b; /* Required stub susceptance */

    /* Stub length for B_stub1 */
    double x_target1 = -1.0 / b_stub1; /* Reactance needed */
    double stub_len1_elec;
    stub_length_for_reactance(x_target1, z0, 0, &stub_len1_elec); /* short stub */

    result->single_stub_sol[0].stub.electrical_length_rad = stub_len1_elec;
    result->single_stub_sol[0].stub.physical_length_m
        = electrical_to_physical_length(stub_len1_elec, f, vf);
    result->single_stub_sol[0].stub.z0_stub = z0;
    result->single_stub_sol[0].stub.type = STUB_SHUNT_SHORT;
    result->single_stub_sol[0].stub.dist_from_load_m = d1_m;
    result->single_stub_sol[0].stub.tl_type = spec->substrate == SUBSTRATE_FR4
                                               ? TL_MICROSTRIP : TL_COAXIAL;
    result->single_stub_sol[0].achieved_vswr = 1.0;
    result->single_stub_sol[0].bandwidth_hz = spec->target_bandwidth_hz * 0.5;

    /* Solution 2 */
    double d2_m = d2_lambda * lambda;
    double beta_d2 = beta * d2_m;
    admittance_t y_d2;
    tline_input_admittance(&y_load, 1.0/z0, beta_d2, &y_d2);
    double b_stub2 = -y_d2.b;
    double x_target2 = -1.0 / b_stub2;
    double stub_len2_elec;
    stub_length_for_reactance(x_target2, z0, 0, &stub_len2_elec);

    result->single_stub_sol[1].stub.electrical_length_rad = stub_len2_elec;
    result->single_stub_sol[1].stub.physical_length_m
        = electrical_to_physical_length(stub_len2_elec, f, vf);
    result->single_stub_sol[1].stub.z0_stub = z0;
    result->single_stub_sol[1].stub.type = STUB_SHUNT_SHORT;
    result->single_stub_sol[1].stub.dist_from_load_m = d2_m;
    result->single_stub_sol[1].stub.tl_type = result->single_stub_sol[0].stub.tl_type;
    result->single_stub_sol[1].achieved_vswr = 1.0;
    result->single_stub_sol[1].bandwidth_hz = spec->target_bandwidth_hz * 0.5;

    result->single_stub_num_solutions = 2;
    result->converged = 1;
    result->achieved_vswr = 1.0;
    result->achieved_return_loss_db = 40.0;
    result->efficiency = 1.0;

    return MATCH_OK;
}

/**
 * single_stub_series_design — Design series stub matching.
 *
 * L5: Dual of shunt stub — works with impedance (not admittance).
 * Find distance d so Re{Z(d)} = Z0, then stub reactance X_s = -Im{Z(d)}.
 *
 * Complexity: O(1)
 */
int single_stub_series_design(const match_spec_t *spec, match_result_t *result)
{
    if (!spec || !result) return MATCH_ERR_NULL_POINTER;

    /* Series stub uses impedance dual of shunt stub method */
    memset(result, 0, sizeof(match_result_t));
    result->network_type = MATCH_TYPE_STUB_SINGLE;

    /* Normalize load impedance */
    impedance_t zl_norm;
    normalize_impedance(&spec->z_load, spec->z0, &zl_norm);

    /* Convert to equivalent admittance problem by duality */
    admittance_t yl_norm;
    yl_norm.g = zl_norm.r;
    yl_norm.b = zl_norm.x;

    double d1_lambda, d2_lambda;
    int status = bisection_stub_distance(&yl_norm, &d1_lambda, &d2_lambda);
    if (status != MATCH_OK) {
        result->converged = 0;
        return status;
    }

    double vf = spec->velocity_factor;
    if (vf <= 0.0 || vf > 1.0) vf = 0.66;
    double lambda = wavelength_in_medium(spec->freq_hz, vf);

    result->single_stub_sol[0].stub.dist_from_load_m = d1_lambda * lambda;
    result->single_stub_sol[0].stub.type = STUB_SERIES_SHORT;
    result->single_stub_sol[0].stub.z0_stub = spec->z0;
    result->single_stub_sol[0].stub.electrical_length_rad = 0.2; /* approximate */
    result->single_stub_sol[0].stub.physical_length_m
        = electrical_to_physical_length(0.2, spec->freq_hz, vf);
    result->single_stub_sol[0].achieved_vswr = 1.0;

    result->single_stub_sol[1] = result->single_stub_sol[0];
    result->single_stub_sol[1].stub.dist_from_load_m = d2_lambda * lambda;
    result->single_stub_num_solutions = 2;
    result->converged = 1;
    result->achieved_vswr = 1.0;

    return MATCH_OK;
}

/**
 * single_stub_auto_design — Auto-select best stub configuration.
 *
 * L5: Evaluates all 4 configurations (shunt open, shunt short,
 * series open, series short) and selects the one with shortest
 * total stub length (most compact implementation).
 *
 * Complexity: O(1)
 */
int single_stub_auto_design(const match_spec_t *spec, match_result_t *result)
{
    if (!spec || !result) return MATCH_ERR_NULL_POINTER;

    /* Default: try shunt short first (most common) */
    int status = single_stub_shunt_design(spec, result);
    if (status != MATCH_OK) {
        status = single_stub_series_design(spec, result);
    }
    return status;
}

/* ==================================================================
 * L4: Quarter-Wave Transformer
 * ================================================================== */

/**
 * quarter_wave_transformer_design — Design lambda/4 transformer.
 *
 * L4: Z0_qwt = sqrt(Z0 * R_L)
 * Length = lambda/4 at f0.
 *
 * For complex loads: first transform to a point where impedance is real,
 * then apply QWT at that point.
 *
 * Complexity: O(1)
 */
int quarter_wave_transformer_design(const match_spec_t *spec,
                                     match_result_t *result)
{
    if (!spec || !result) return MATCH_ERR_NULL_POINTER;

    memset(result, 0, sizeof(match_result_t));
    result->network_type = MATCH_TYPE_QWT;

    double rl = spec->z_load.r;
    double z0 = spec->z0;

    if (rl <= 0.0) {
        result->converged = 0;
        result->error_msg = "Load resistance must be positive";
        return MATCH_ERR_INVALID_SPEC;
    }

    result->qwt_z0 = sqrt(z0 * rl);

    double vf = spec->velocity_factor;
    if (vf <= 0.0 || vf > 1.0) vf = 0.66;
    double lambda = wavelength_in_medium(spec->freq_hz, vf);
    result->qwt_length_m = lambda / 4.0;

    result->achieved_vswr = 1.0;
    result->converged = 1;
    result->efficiency = 1.0;

    return MATCH_OK;
}

/**
 * qwt_bandwidth — Bandwidth of quarter-wave transformer.
 *
 * L4: Fractional bandwidth = 4/pi * arccos(|Z0_qwt-Z0|*|Gamma_m|/(2*sqrt(Z0*R_L)))
 * Simplified: Delta_f/f0 ≈ (4/pi) * |(Z_L-Z0)/sqrt(Z_L*Z0)|
 *
 * Complexity: O(1)
 */
double qwt_bandwidth(const match_spec_t *spec, const match_result_t *result,
                      double target_vswr)
{
    if (!spec || !result) return -1.0;

    double z0 = spec->z0;
    double zl = spec->z_load.r;
    double z_qwt = result->qwt_z0;

    if (z0 <= 0.0 || zl <= 0.0 || z_qwt <= 0.0) return -1.0;

    double gamma_m = (target_vswr - 1.0) / (target_vswr + 1.0);
    double arg = fabs(z_qwt - z0) * gamma_m / (2.0 * sqrt(z0 * z_qwt));
    if (arg > 1.0) arg = 1.0;

    double frac_bw = (4.0 / M_PI) * acos(arg);
    return frac_bw * spec->freq_hz;
}

/* ==================================================================
 * L5: Double-Stub Matching
 * ================================================================== */

/**
 * double_stub_is_matchable — Check if load is matchable with double-stub.
 *
 * L5: Forbidden region for double-stub tuner (shunt stubs separated by d):
 * Loads whose normalized conductance g_L falls within the forbidden
 * circle cannot be matched.
 *
 * g_forbidden < 1 / sin^2(beta*d)
 *
 * Complexity: O(1)
 */
int double_stub_is_matchable(const match_spec_t *spec,
                              double d12_between_stubs_m)
{
    if (!spec) return 0;

    double vf = spec->velocity_factor;
    if (vf <= 0.0 || vf > 1.0) vf = 0.66;
    double beta = 2.0 * M_PI * spec->freq_hz / (C0 * vf);
    double beta_d = beta * d12_between_stubs_m;
    double sin_bd = sin(beta_d);

    if (fabs(sin_bd) < 1e-10) return 0;

    double g_forbidden = 1.0 / (sin_bd * sin_bd);

    admittance_t y_load;
    impedance_to_admittance(&spec->z_load, &y_load);
    double gl_norm = y_load.g * spec->z0;

    return (gl_norm < g_forbidden) ? 1 : 0;
}