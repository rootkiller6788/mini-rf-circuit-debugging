/**
 * match_analysis.c -- Matching Network Analysis and Optimization
 *
 * L6: Frequency response sweep, bandwidth calculation,
 *     VSWR optimization, sensitivity analysis.
 * L7: Antenna matching efficiency, amplifier stability analysis.
 * L8: Bode-Fano limit, Monte Carlo yield, stability circles.
 *
 * Reference: Pozar (2012) Ch. 5, 12, Gonzalez (1997) Ch. 2-3,
 *            Bode (1945), Fano (1950)
 */

#include "match_defs.h"
#include "match_math.h"
#include "match_lumped.h"
#include "match_stub.h"
#include "match_analysis.h"
#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <float.h>

#define M_PI 3.14159265358979323846
#define C0 299792458.0

/* Simple pseudo-random generator for Monte Carlo (no lib dependency) */
static unsigned int _mc_seed = 12345;
static double _mc_rand(void) {
    _mc_seed = _mc_seed * 1103515245 + 12345;
    return (double)(_mc_seed & 0x7FFFFFFF) / 2147483648.0;
}
static double _mc_randn(void) {
    /* Box-Muller transform */
    double u1 = _mc_rand();
    double u2 = _mc_rand();
    if (u1 < 1e-15) u1 = 1e-15;
    return sqrt(-2.0 * log(u1)) * cos(2.0 * M_PI * u2);
}
void match_set_random_seed(unsigned int seed) { _mc_seed = seed; }

/* ==================================================================
 * L6: Frequency Response Analysis
 * ================================================================== */

/**
 * match_frequency_sweep — Compute VSWR vs frequency.
 *
 * L6: Evaluates the matching network performance over a frequency range.
 * This is essential for verifying bandwidth and identifying frequency
 * shift due to component parasitics.
 *
 * For L-networks: computes the impedance transformation at each frequency
 * considering frequency-dependent reactances (X_L ∝ f, X_C ∝ 1/f).
 *
 * Complexity: O(N_points)
 */
int match_frequency_sweep(const match_spec_t *spec, match_result_t *result,
                           double f_start, double f_stop, int n_points)
{
    if (!spec || !result || n_points <= 0) return MATCH_ERR_NULL_POINTER;

    /* Allocate arrays */
    result->num_freq_points = n_points;
    result->freq_array    = (double*)calloc(n_points, sizeof(double));
    result->vswr_array    = (double*)calloc(n_points, sizeof(double));
    result->s11_db_array  = (double*)calloc(n_points, sizeof(double));

    if (!result->freq_array || !result->vswr_array || !result->s11_db_array) {
        match_result_free(result);
        return MATCH_ERR_ALLOCATION;
    }

    double z0 = spec->z0;
    double f0 = spec->freq_hz;

    for (int i = 0; i < n_points; i++) {
        double f = f_start + (f_stop - f_start) * i / (n_points - 1.0);
        result->freq_array[i] = f;

        /* Compute impedance at this frequency */
        /* Simplified model: treat L-network components at frequency f */
        double l_series = result->lumped_components.series_element.value;
        double c_shunt  = result->lumped_components.shunt_element.value;
        double omega = 2.0 * M_PI * f;

        /* Series reactance at this frequency */
        double x_s;
        if (result->l_topology == L_MATCH_SERIES_L_SHUNT_C ||
            result->l_topology == L_MATCH_SHUNT_C_SERIES_L) {
            x_s = omega * l_series; /* Inductive series */
        } else {
            if (c_shunt > 1e-30)
                x_s = -1.0 / (omega * c_shunt); /* Capacitive series */
            else
                x_s = 0.0;
        }

        /* Shunt susceptance at this frequency */
        double b_sh;
        if (result->l_topology == L_MATCH_SERIES_L_SHUNT_C ||
            result->l_topology == L_MATCH_SHUNT_C_SERIES_L) {
            if (c_shunt > 1e-30)
                b_sh = omega * c_shunt; /* Capacitive shunt */
            else
                b_sh = 0.0;
        } else {
            if (l_series > 1e-30)
                b_sh = -1.0 / (omega * l_series); /* Inductive shunt */
            else
                b_sh = 0.0;
        }

        /* Build impedance with matching network and compute Gamma */
        impedance_t z_with_match;
        if (result->l_topology == L_MATCH_SERIES_L_SHUNT_C) {
            /* Series L first, then shunt C to ground */
            impedance_t z_after_series;
            z_after_series.r = spec->z_load.r;
            z_after_series.x = spec->z_load.x + x_s;
            admittance_t y_after_series;
            impedance_to_admittance(&z_after_series, &y_after_series);
            y_after_series.b += b_sh;
            admittance_to_impedance(&y_after_series, &z_with_match);
        } else if (result->l_topology == L_MATCH_SHUNT_C_SERIES_L) {
            /* Shunt C first, then series L */
            admittance_t y_load;
            impedance_to_admittance(&spec->z_load, &y_load);
            y_load.b += b_sh;
            impedance_t z_after_shunt;
            admittance_to_impedance(&y_load, &z_after_shunt);
            z_with_match.r = z_after_shunt.r;
            z_with_match.x = z_after_shunt.x + x_s;
        } else {
            /* Fallback: use load directly */
            z_with_match = spec->z_load;
        }

        /* Compute Gamma and VSWR */
        reflection_coeff_t gamma;
        reflection_coefficient_calc(&z_with_match, z0, &gamma);
        vswr_metrics_t vm;
        vswr_from_gamma_mag(gamma.mag, &vm);

        result->vswr_array[i]   = vm.vswr;
        result->s11_db_array[i] = -vm.return_loss_db; /* S11 is negative return loss */
    }

    /* Find bandwidth */
    double f_low, f_high, bw;
    match_find_bandwidth(spec, result, spec->target_vswr, &f_low, &f_high, &bw);
    result->bandwidth_hz = bw;

    return MATCH_OK;
}

/**
 * match_find_bandwidth — Find VSWR < threshold bandwidth.
 *
 * L6: Sweeps through frequency data to find the contiguous band
 * around f0 where VSWR stays below the threshold.
 *
 * Complexity: O(N_points)
 */
int match_find_bandwidth(const match_spec_t *spec, match_result_t *result,
                          double vswr_thresh, double *f_low, double *f_high,
                          double *bandwidth)
{
    if (!spec || !result || !result->freq_array || !result->vswr_array)
        return MATCH_ERR_NULL_POINTER;

    int n = result->num_freq_points;
    if (n < 2) return MATCH_ERR_DIMENSION;

    double f0 = spec->freq_hz;

    /* Find closest index to f0 */
    int idx0 = 0;
    double min_dist = 1e30;
    for (int i = 0; i < n; i++) {
        double dist = fabs(result->freq_array[i] - f0);
        if (dist < min_dist) { min_dist = dist; idx0 = i; }
    }

    /* Search downward for lower edge */
    int i_low = idx0;
    while (i_low > 0 && result->vswr_array[i_low] < vswr_thresh) i_low--;
    if (result->vswr_array[i_low] >= vswr_thresh && i_low < idx0) i_low++;

    /* Search upward for upper edge */
    int i_high = idx0;
    while (i_high < n - 1 && result->vswr_array[i_high] < vswr_thresh) i_high++;
    if (result->vswr_array[i_high] >= vswr_thresh && i_high > idx0) i_high--;

    if (f_low)  *f_low  = result->freq_array[i_low];
    if (f_high) *f_high = result->freq_array[i_high];
    if (bandwidth) *bandwidth = result->freq_array[i_high] - result->freq_array[i_low];

    return MATCH_OK;
}

/**
 * match_find_best_frequency — Find frequency of minimum VSWR.
 *
 * L6: Important for verifying the design center frequency
 * aligns with the actual best match point.
 *
 * Complexity: O(N_points)
 */
int match_find_best_frequency(const match_result_t *result,
                               double *f_best, double *vswr_best)
{
    if (!result || !result->freq_array || !result->vswr_array)
        return MATCH_ERR_NULL_POINTER;

    int n = result->num_freq_points;
    if (n <= 0) return MATCH_ERR_DIMENSION;

    int best_idx = 0;
    double best_vswr = result->vswr_array[0];
    for (int i = 1; i < n; i++) {
        if (result->vswr_array[i] < best_vswr) {
            best_vswr = result->vswr_array[i];
            best_idx = i;
        }
    }

    if (f_best)    *f_best    = result->freq_array[best_idx];
    if (vswr_best) *vswr_best = best_vswr;

    return MATCH_OK;
}

/* ==================================================================
 * L6: Sensitivity Analysis
 * ================================================================== */

/**
 * match_sensitivity_analysis — d(VSWR)/dC and d(VSWR)/dL.
 *
 * L6: Uses central finite difference to estimate first-order
 * sensitivity of VSWR to component variations.
 *
 * dV/dP ≈ (V(P+delta) - V(P-delta)) / (2*delta)
 *
 * This is critical for:
 *   - Component tolerance specification
 *   - Temperature drift analysis
 *   - Manufacturing yield estimation
 *
 * Complexity: O(1)
 */
int match_sensitivity_analysis(const match_spec_t *spec,
                                const match_result_t *result,
                                double *sens_l_series,
                                double *sens_c_shunt)
{
    if (!spec || !result) return MATCH_ERR_NULL_POINTER;

    double l_nom = result->lumped_components.series_element.value;
    double c_nom = result->lumped_components.shunt_element.value;
    double delta = 0.01; /* 1% perturbation */

    /* Compute nominal VSWR */
    reflection_coeff_t gamma_nom;
    reflection_coefficient_calc(&spec->z_load, spec->z0, &gamma_nom);
    vswr_metrics_t vm_nom;
    vswr_from_gamma_mag(gamma_nom.mag, &vm_nom);

    /* Sensitivity to L */
    if (sens_l_series && l_nom > 1e-15) {
        match_spec_t spec_hi = *spec;
        impedance_t zl_hi = spec->z_load;
        zl_hi.x += 2.0 * M_PI * spec->freq_hz * l_nom * delta;
        spec_hi.z_load = zl_hi;
        reflection_coeff_t g_hi;
        reflection_coefficient_calc(&spec_hi.z_load, spec_hi.z0, &g_hi);
        vswr_metrics_t vm_hi;
        vswr_from_gamma_mag(g_hi.mag, &vm_hi);

        match_spec_t spec_lo = *spec;
        impedance_t zl_lo = spec->z_load;
        zl_lo.x -= 2.0 * M_PI * spec->freq_hz * l_nom * delta;
        spec_lo.z_load = zl_lo;
        reflection_coeff_t g_lo;
        reflection_coefficient_calc(&spec_lo.z_load, spec_lo.z0, &g_lo);
        vswr_metrics_t vm_lo;
        vswr_from_gamma_mag(g_lo.mag, &vm_lo);

        *sens_l_series = (vm_hi.vswr - vm_lo.vswr) / (2.0 * delta * l_nom);
    }

    /* Sensitivity to C */
    if (sens_c_shunt && c_nom > 1e-15) {
        double omega = 2.0 * M_PI * spec->freq_hz;
        match_spec_t spec_hi = *spec;
        impedance_t zl_hi = spec->z_load;
        zl_hi.x -= 1.0 / (omega * c_nom * (1.0 + delta));
        zl_hi.x += 1.0 / (omega * c_nom);
        spec_hi.z_load = zl_hi;

        reflection_coeff_t g_hi;
        reflection_coefficient_calc(&spec_hi.z_load, spec_hi.z0, &g_hi);
        vswr_metrics_t vm_hi;
        vswr_from_gamma_mag(g_hi.mag, &vm_hi);

        *sens_c_shunt = (vm_hi.vswr - vm_nom.vswr) / (delta * c_nom);
    }

    return MATCH_OK;
}

/**
 * match_worst_case_analysis — Worst-case VSWR given component tolerances.
 *
 * L6: Worst-case VSWR = nominal + sum(|sensitivity_i| * tolerance_i)
 * Conservative estimate assuming all tolerances add constructively.
 *
 * Complexity: O(1)
 */
int match_worst_case_analysis(const match_spec_t *spec,
                               const match_result_t *result,
                               double *worst_vswr)
{
    if (!spec || !result || !worst_vswr) return MATCH_ERR_NULL_POINTER;

    double sens_l = 0.0, sens_c = 0.0;
    match_sensitivity_analysis(spec, result, &sens_l, &sens_c);

    reflection_coeff_t gamma;
    reflection_coefficient_calc(&spec->z_load, spec->z0, &gamma);
    vswr_metrics_t vm;
    vswr_from_gamma_mag(gamma.mag, &vm);

    double tol_l = result->lumped_components.series_element.tolerance;
    double tol_c = result->lumped_components.shunt_element.tolerance;

    double l_nom = result->lumped_components.series_element.value;
    double c_nom = result->lumped_components.shunt_element.value;

    *worst_vswr = vm.vswr
                + fabs(sens_l) * tol_l * l_nom
                + fabs(sens_c) * tol_c * c_nom;

    return MATCH_OK;
}

/* ==================================================================
 * L8: Monte Carlo Yield Analysis
 * ================================================================== */

/**
 * match_monte_carlo_yield — Monte Carlo analysis for matching network.
 *
 * L8: Randomly varies component values with Gaussian distribution
 * (truncated at +/-3 sigma to match tolerance spec) and computes
 * the fraction meeting VSWR specification.
 *
 * sigma = tolerance * nominal / 3 (3-sigma to tolerance bound)
 *
 * Complexity: O(N_trials)
 */
int match_monte_carlo_yield(const match_spec_t *spec,
                             const match_result_t *result,
                             int n_trials, double *yield,
                             double *mean_vswr, double *std_vswr)
{
    if (!spec || !result || !yield || !mean_vswr || !std_vswr)
        return MATCH_ERR_NULL_POINTER;
    if (n_trials < 10) return MATCH_ERR_INVALID_SPEC;

    double l_nom = result->lumped_components.series_element.value;
    double c_nom = result->lumped_components.shunt_element.value;
    double tol_l = result->lumped_components.series_element.tolerance;
    double tol_c = result->lumped_components.shunt_element.tolerance;
    if (tol_l <= 0.0) tol_l = 0.05;
    if (tol_c <= 0.0) tol_c = 0.05;

    double sigma_l = tol_l * l_nom / 3.0;
    double sigma_c = tol_c * c_nom / 3.0;

    double vswr_sum = 0.0, vswr_sum2 = 0.0;
    int pass_count = 0;
    double target_vswr = spec->target_vswr;

    for (int i = 0; i < n_trials; i++) {
        /* Generate perturbed component values */
        double l_pert = l_nom + _mc_randn() * sigma_l;
        double c_pert = c_nom + _mc_randn() * sigma_c;

        /* Clamp to 3-sigma */
        if (l_pert < l_nom - 3.0*sigma_l) l_pert = l_nom - 3.0*sigma_l;
        if (l_pert > l_nom + 3.0*sigma_l) l_pert = l_nom + 3.0*sigma_l;
        if (c_pert < c_nom - 3.0*sigma_c) c_pert = c_nom - 3.0*sigma_c;
        if (c_pert > c_nom + 3.0*sigma_c) c_pert = c_nom + 3.0*sigma_c;
        if (l_pert < 0.0) l_pert = 1e-12;
        if (c_pert < 0.0) c_pert = 1e-12;

        /* Compute VSWR with perturbed values */
        double omega = 2.0 * M_PI * spec->freq_hz;
        impedance_t z_pert = spec->z_load;
        z_pert.x += omega * (l_pert - l_nom);
        z_pert.x -= (1.0/(omega*c_pert) - 1.0/(omega*c_nom));

        reflection_coeff_t gamma;
        reflection_coefficient_calc(&z_pert, spec->z0, &gamma);
        vswr_metrics_t vm;
        vswr_from_gamma_mag(gamma.mag, &vm);

        vswr_sum  += vm.vswr;
        vswr_sum2 += vm.vswr * vm.vswr;

        if (vm.vswr < target_vswr) pass_count++;
    }

    *yield       = (double)pass_count / n_trials;
    *mean_vswr   = vswr_sum / n_trials;
    double var   = vswr_sum2 / n_trials - (*mean_vswr) * (*mean_vswr);
    *std_vswr    = sqrt(var > 0.0 ? var : 0.0);

    return MATCH_OK;
}

/* ==================================================================
 * L8: Bode-Fano Limit
 * ================================================================== */

/**
 * bode_fano_limit — Compute theoretical bandwidth limit.
 *
 * L8: Bode-Fano criterion places a fundamental upper bound on
 * the bandwidth over which a given load can be matched.
 *
 * For parallel RC (most common in practice):
 *   integral_0^inf ln(1/|Gamma(omega)|) domega <= pi/(R*C)
 *
 * For constant |Gamma| within band:
 *   Delta_omega * ln(1/|Gamma|) <= pi/(R*C)
 *   → Delta_f <= 1/(2*R*C*ln(1/|Gamma|))
 *
 * Reference: Bode (1945), Fano (1950), Pozar (2012) Sec. 12.4
 *
 * Complexity: O(1)
 */
int bode_fano_limit(const match_spec_t *spec, const match_result_t *result,
                     bode_fano_limit_t *bf_limit)
{
    if (!spec || !bf_limit) return MATCH_ERR_NULL_POINTER;

    /* Assume parallel RC load model:
     * R = spec->z_load.r
     * C = estimated from load reactance at f0 */
    double r = spec->z_load.r;
    double x = spec->z_load.x;
    double f0 = spec->freq_hz;
    double omega0 = 2.0 * M_PI * f0;

    /* Estimate effective parallel capacitance from negative reactance */
    double c_eff = 0.0;
    if (x < -0.01) {
        c_eff = -1.0 / (omega0 * x); /* Capacitive reactance */
    } else if (fabs(x) < 0.01) {
        c_eff = 0.0;
    } else {
        /* Inductive — use series RL model */
        double l_eff = x / omega0;
        bf_limit->integral_limit = M_PI * r / l_eff;
        double gamma_target = (spec->target_vswr - 1.0) / (spec->target_vswr + 1.0);
        double ln_inv = -log(gamma_target > 1e-15 ? gamma_target : 1e-15);
        bf_limit->achievable_bw_hz = bf_limit->integral_limit / (2.0 * M_PI * ln_inv);
        bf_limit->optimal_center_freq_hz = f0;
        bf_limit->min_possible_vswr = 1.0;
        return MATCH_OK;
    }

    bf_limit->integral_limit = M_PI / (r * c_eff);
    double gamma_target = (spec->target_vswr - 1.0) / (spec->target_vswr + 1.0);
    double ln_inv = -log(gamma_target > 1e-15 ? gamma_target : 1e-15);
    bf_limit->achievable_bw_hz = bf_limit->integral_limit / (2.0 * M_PI * ln_inv);
    bf_limit->optimal_center_freq_hz = f0;
    bf_limit->min_possible_vswr = 1.0;

    return MATCH_OK;
}

/**
 * achievable_bandwidth_estimate — Estimate achievable BW.
 *
 * L8: Uses Bode-Fano to give a theoretical upper bound.
 *
 * Complexity: O(1)
 */
int achievable_bandwidth_estimate(const match_spec_t *spec,
                                   double vswr_target,
                                   double *achievable_bw)
{
    if (!spec || !achievable_bw) return MATCH_ERR_NULL_POINTER;

    bode_fano_limit_t bf;
    match_result_t dummy;
    memset(&dummy, 0, sizeof(dummy));
    int status = bode_fano_limit(spec, &dummy, &bf);
    *achievable_bw = bf.achievable_bw_hz;
    return status;
}

/**
 * match_result_free — Free dynamically allocated memory in result.
 *
 * Complexity: O(1)
 */
void match_result_free(match_result_t *result)
{
    if (!result) return;
    free(result->freq_array);
    free(result->vswr_array);
    free(result->s11_db_array);
    result->freq_array   = NULL;
    result->vswr_array   = NULL;
    result->s11_db_array = NULL;
    result->num_freq_points = 0;
}