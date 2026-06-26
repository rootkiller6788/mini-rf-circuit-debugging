/**
 * @file filter_il_uncertainty.c
 * @brief Measurement Uncertainty Analysis - L5, L7 Knowledge Layer
 *
 * Implements GUM (JCGM 100:2008) uncertainty analysis for filter
 * insertion loss measurements. Covers:
 *   L5: Type A / Type B uncertainty computation, sensitivity coefficients,
 *       combined standard uncertainty, expanded uncertainty, Welch-Satterthwaite
 *       effective degrees of freedom, uncertainty budget construction
 *   L7: Application to VNA measurements - systematic errors from calibration,
 *       random errors from noise, mismatch uncertainty, connector repeatability
 *
 * References:
 *   - JCGM 100:2008 (GUM): Guide to the Expression of Uncertainty
 *   - NIST TN 1297: Guidelines for Evaluating and Expressing Uncertainty
 *   - Keysight AN 1287-3: VNA Uncertainty Calculator basis
 *   - ETSI TR 100 028: Uncertainty in mobile radio measurements
 */

#include "filter_il_defs.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ========================================================================
 * Type A Uncertainty (Statistical) - L5
 *
 * Evaluated from repeated observations. Standard uncertainty
 * u_A = s / sqrt(n) where s is the sample standard deviation.
 * ======================================================================== */

/**
 * Compute sample mean of an array of double values.
 * mean = (1/n) * sum(x_i)
 * Returns 0 on success, -1 on invalid input.
 */
int type_a_mean(const double *samples, int n, double *mean) {
    if (!samples || !mean || n < 2) return -1;
    double sum = 0.0;
    for (int i = 0; i < n; i++) sum += samples[i];
    *mean = sum / (double)n;
    return 0;
}

/**
 * Compute sample standard deviation (unbiased estimator).
 * s = sqrt( sum((x_i - mean)^2) / (n-1) )
 */
int type_a_stddev(const double *samples, int n, double mean, double *stddev) {
    if (!samples || !stddev || n < 2) return -1;
    double sum_sq = 0.0;
    for (int i = 0; i < n; i++) {
        double diff = samples[i] - mean;
        sum_sq += diff * diff;
    }
    *stddev = sqrt(sum_sq / (double)(n - 1));
    return 0;
}

/**
 * Type A standard uncertainty: u_A = s / sqrt(n).
 * This is the standard deviation of the mean.
 */
int type_a_uncertainty(const double *samples, int n, double *u_a) {
    if (!samples || !u_a || n < 2) return -1;
    double mean, stddev;
    if (type_a_mean(samples, n, &mean) != 0) return -1;
    if (type_a_stddev(samples, n, mean, &stddev) != 0) return -1;
    *u_a = stddev / sqrt((double)n);
    return 0;
}

/**
 * Type A uncertainty from pre-computed statistics.
 * Degrees of freedom = n - 1.
 */
double type_a_uncertainty_from_stats(double stddev, int n) {
    if (n < 2) return -1.0;
    return stddev / sqrt((double)n);
}

/* ========================================================================
 * Type B Uncertainty (Non-Statistical) - L5
 *
 * Evaluated from scientific judgment, specifications, calibration
 * certificates, or assumed probability distributions.
 * ======================================================================== */

/**
 * Type B uncertainty from a rectangular (uniform) distribution.
 * Input range: value +/- half_width.
 * u_B = half_width / sqrt(3)  (for uniform distribution)
 * Infinite degrees of freedom (exact knowledge).
 * Used for: digitization error, manufacturer tolerance limits.
 */
double type_b_rectangular(double half_width) {
    if (half_width < 0.0) return 0.0;
    return half_width / sqrt(3.0);
}

/**
 * Type B uncertainty from a triangular distribution.
 * u_B = half_width / sqrt(6)
 * Used when values near the center are more likely.
 */
double type_b_triangular(double half_width) {
    if (half_width < 0.0) return 0.0;
    return half_width / sqrt(6.0);
}

/**
 * Type B uncertainty from a U-shaped (arcsine) distribution.
 * u_B = half_width / sqrt(2)
 * Used for: mismatch uncertainty where phase is unknown.
 */
double type_b_u_shaped(double half_width) {
    if (half_width < 0.0) return 0.0;
    return half_width / sqrt(2.0);
}

/**
 * Type B uncertainty from a Gaussian (normal) distribution
 * with specified confidence level.
 * u_B = expanded_uncertainty / coverage_factor
 * Common: 95% -> k=1.96, 99% -> k=2.576
 */
double type_b_gaussian(double expanded_uncertainty, double coverage_factor) {
    if (coverage_factor <= 0.0) return -1.0;
    return expanded_uncertainty / coverage_factor;
}

/* ========================================================================
 * Uncertainty Contribution Modeling - L5
 * ======================================================================== */

/**
 * Add an uncertainty contribution to the budget.
 * Returns the new number of contributions.
 */
int uncertainty_budget_add(uncertainty_budget_t *budget,
                           const char *source_name,
                           uncertainty_type_t u_type,
                           double standard_uncertainty,
                           double sensitivity_coeff,
                           double degrees_of_freedom,
                           double distribution_divisor) {
    if (!budget || !source_name) return -1;
    if (budget->num_contributions >= 63) return -1;

    int n = budget->num_contributions;
    strncpy(budget->contribs[n].source_name, source_name, 63);
    budget->contribs[n].source_name[63] = '\0';
    budget->contribs[n].u_type = u_type;
    budget->contribs[n].standard_uncertainty = standard_uncertainty;
    budget->contribs[n].sensitivity_coeff = sensitivity_coeff;
    budget->contribs[n].degrees_of_freedom = degrees_of_freedom;
    budget->contribs[n].distribution_divisor = distribution_divisor;
    budget->num_contributions = n + 1;
    return budget->num_contributions;
}

/* ========================================================================
 * Combined Standard Uncertainty - L5
 *
 * u_c = sqrt( sum( c_i^2 * u_i^2 ) )
 * where c_i = sensitivity coefficient, u_i = standard uncertainty.
 * Assumes uncorrelated input quantities.
 * ======================================================================== */

/**
 * Compute combined standard uncertainty for uncorrelated inputs.
 * Also computes effective degrees of freedom using
 * Welch-Satterthwaite formula:
 *   nu_eff = u_c^4 / sum( c_i^4 * u_i^4 / nu_i )
 */
int compute_combined_uncertainty(uncertainty_budget_t *budget) {
    if (!budget || budget->num_contributions < 1) return -1;

    double sum_var = 0.0;    /* sum(c_i^2 * u_i^2) */
    double sum_ws = 0.0;     /* Welch-Satterthwaite denominator */

    for (int i = 0; i < budget->num_contributions; i++) {
        double c = budget->contribs[i].sensitivity_coeff;
        double u = budget->contribs[i].standard_uncertainty;
        double ci2_ui2 = c * c * u * u;
        sum_var += ci2_ui2;

        /* Effective degrees of freedom contribution */
        double nu = budget->contribs[i].degrees_of_freedom;
        if (nu > FILTER_IL_EPSILON && c != 0.0) {
            sum_ws += (ci2_ui2 * ci2_ui2) / nu;
        }
    }

    budget->combined_std_uncertainty_db = sqrt(sum_var);

    /* Welch-Satterthwaite effective degrees of freedom */
    double uc4 = sum_var * sum_var;
    if (sum_ws > FILTER_IL_EPSILON) {
        budget->effective_dof = uc4 / sum_ws;
    } else {
        budget->effective_dof = 1e6; /* Large = effectively infinite */
    }
    return 0;
}

/* ========================================================================
 * Expanded Uncertainty - L5
 *
 * U = k * u_c where k is the coverage factor.
 * k = t-distribution critical value for given confidence level and nu_eff.
 * Common: k=2 for approx 95% confidence (nu_eff large).
 * ======================================================================== */

/**
 * Student's t-distribution critical value approximation.
 * For nu_eff degrees of freedom and confidence level p (0-1).
 * Uses the Abramowitz & Stegun approximation.
 * Returns coverage factor k.
 */
double t_distribution_coverage(double nu, double confidence) {
    if (nu <= 0.0) return 2.0;
    if (nu > 100.0) {
        /* Large degrees of freedom: use normal approximation */
        if (confidence >= 0.99) return 2.576;
        if (confidence >= 0.95) return 1.96;
        if (confidence >= 0.90) return 1.645;
        return 1.0;
    }
    /* Approximation for moderate nu */
    /* k ≈ z_p * (1 + (z_p^2 + 1)/(4*nu)) where z_p is normal quantile */
    double zp;
    if (confidence >= 0.99) zp = 2.576;
    else if (confidence >= 0.95) zp = 1.96;
    else if (confidence >= 0.90) zp = 1.645;
    else zp = 1.0;
    double correction = 1.0 + (zp * zp + 1.0) / (4.0 * nu);
    return zp * correction;
}

/**
 * Compute expanded uncertainty.
 * U = k * u_c for a given confidence level.
 */
int compute_expanded_uncertainty(uncertainty_budget_t *budget,
                                 double confidence_level) {
    if (!budget) return -1;
    if (budget->combined_std_uncertainty_db < 0.0) {
        /* Run combined uncertainty first if not done */
        if (compute_combined_uncertainty(budget) != 0) return -1;
    }

    budget->coverage_factor =
        t_distribution_coverage(budget->effective_dof, confidence_level);
    budget->expanded_uncertainty_db =
        budget->coverage_factor * budget->combined_std_uncertainty_db;
    return 0;
}

/* ========================================================================
 * VNA-Specific Uncertainty Sources - L7 Application
 * ======================================================================== */

/**
 * Compute mismatch uncertainty for a transmission measurement.
 * When both source and load are not perfectly matched,
 * the measured S21 has a systematic uncertainty.
 *
 * u_mismatch (dB) = (1 / (20*ln(10))) *
 *   sqrt( (|S11_dut|*|Gamma_S|)^2 + (|S22_dut|*|Gamma_L|)^2 +
 *         (|S21_dut|*|S12_dut|*|Gamma_S|*|Gamma_L|)^2 )
 *
 * Ref: Keysight AN 1449-3, Appendix B.
 */
double uncertainty_mismatch_db(const s_params_2port_t *dut,
                               double gamma_source_mag,
                               double gamma_load_mag) {
    if (!dut) return -1.0;
    double s11m = complex_mag(&dut->s11);
    double s21m = complex_mag(&dut->s21);
    double s12m = complex_mag(&dut->s12);
    double s22m = complex_mag(&dut->s22);
    double gs = gamma_source_mag;
    double gl = gamma_load_mag;

    double term1 = s11m * gs;
    term1 *= term1;
    double term2 = s22m * gl;
    term2 *= term2;
    double term3 = s21m * s12m * gs * gl;
    term3 *= term3;

    double sum_sq = term1 + term2 + term3;
    /* Convert linear uncertainty to dB: 1/(20*log10(e)) ≈ 0.115129... */
    double factor = 1.0 / (20.0 * log10(exp(1.0)));
    return factor * sqrt(sum_sq);
}

/**
 * Noise floor uncertainty from IF bandwidth and averaging.
 * Assumes thermal noise limited: u_noise ∝ 1/sqrt(IFBW * N_avg).
 * Reference noise floor at 1 kHz IFBW: ~0.01 dB RMS.
 */
double uncertainty_noise_db(double if_bandwidth_hz, int num_averages,
                            double ref_noise_db_at_1khz) {
    if (if_bandwidth_hz <= 0.0 || num_averages < 1) return -1.0;
    /* Noise scales as 1/sqrt(IFBW * N_avg) */
    double bw_ratio = if_bandwidth_hz / 1000.0;
    return ref_noise_db_at_1khz / sqrt(bw_ratio * (double)num_averages);
}

/**
 * Cable stability uncertainty (phase and amplitude drift).
 * Model: drift proportional to sqrt(time) and temperature.
 * Simplified as a fixed bound per measurement duration.
 */
double uncertainty_cable_drift_db(double time_since_cal_s,
                                  double temp_delta_c,
                                  double cable_sensitivity_db_per_deg_c) {
    /* Typical: ~0.02 dB/deg C for high-quality cables */
    double thermal = fabs(temp_delta_c) * cable_sensitivity_db_per_deg_c;
    /* Time drift: ~0.005 dB/sqrt(hour) */
    double time_drift = 0.005 * sqrt(time_since_cal_s / 3600.0);
    return sqrt(thermal * thermal + time_drift * time_drift);
}

/**
 * Connector repeatability uncertainty.
 * Each connection/disconnection cycle introduces small variations.
 * u_connector = u_single * sqrt(n_connections)
 * Typical u_single ≈ 0.01 dB for precision connectors (3.5mm, 2.92mm).
 */
double uncertainty_connector_repeatability_db(int num_connections,
                                              double single_conn_db) {
    if (num_connections < 0) return -1.0;
    return single_conn_db * sqrt((double)num_connections);
}

/* ========================================================================
 * Full Uncertainty Budget for Filter IL Measurement - L7 Application
 * ======================================================================== */

/**
 * Build a complete uncertainty budget for a filter insertion loss
 * measurement using a VNA with SOLT calibration.
 *
 * Contributions:
 *   1. Calibration residual (Type B)
 *   2. Noise floor (Type A/B from IFBW)
 *   3. Mismatch (Type B, U-shaped)
 *   4. Cable drift (Type B)
 *   5. Connector repeatability (Type A)
 *   6. Cal kit uncertainty (Type B, from certificate)
 *
 * Returns 0 on success.
 */
int build_filter_il_uncertainty_budget(double freq_hz,
                                       const measurement_setup_t *setup,
                                       const s_params_2port_t *dut,
                                       double cal_residual_db,
                                       uncertainty_budget_t *budget) {
    (void)freq_hz;
    if (!setup || !dut || !budget) return -1;

    memset(budget, 0, sizeof(uncertainty_budget_t));
    budget->num_contributions = 0;

    /* 1. Calibration residual (typical SOLT residual: 0.02-0.1 dB) */
    uncertainty_budget_add(budget, "Calibration residual",
                           UNCERT_TYPE_B, cal_residual_db, 1.0, 1e6, sqrt(3.0));

    /* 2. Noise floor */
    double u_noise = uncertainty_noise_db(setup->if_bandwidth_hz,
                                          setup->num_averages, 0.01);
    uncertainty_budget_add(budget, "Noise floor",
                           UNCERT_TYPE_A, u_noise, 1.0,
                           (double)(setup->num_averages - 1), 1.0);

    /* 3. Mismatch (assume 0.05 source and load match) */
    double u_mismatch = uncertainty_mismatch_db(dut, 0.05, 0.05);
    uncertainty_budget_add(budget, "Source/load mismatch",
                           UNCERT_TYPE_B, u_mismatch, 1.0, 1e6, sqrt(2.0));

    /* 4. Cable drift */
    double u_cable = uncertainty_cable_drift_db(300.0, 1.0, 0.02);
    uncertainty_budget_add(budget, "Cable drift",
                           UNCERT_TYPE_B, u_cable, 1.0, 1e6, sqrt(3.0));

    /* 5. Connector repeatability (2 connections: DUT in/out) */
    double u_conn = uncertainty_connector_repeatability_db(2, 0.01);
    uncertainty_budget_add(budget, "Connector repeatability",
                           UNCERT_TYPE_A, u_conn, 1.0, 1.0, 1.0);

    /* 6. Cal kit uncertainty */
    uncertainty_budget_add(budget, "Cal kit specification",
                           UNCERT_TYPE_B, 0.03, 1.0, 1e6, sqrt(3.0));

    /* Compute combined and expanded */
    compute_combined_uncertainty(budget);
    compute_expanded_uncertainty(budget, 0.95);

    return 0;
}

/* ========================================================================
 * Uncertainty Propagation Through dB Conversion - L5
 *
 * When converting from linear S21 to dB, the uncertainty propagates
 * as: u_IL_dB = (20/ln(10)) * (u_|S21| / |S21|)
 * For small signals, this amplifies uncertainty.
 * ======================================================================== */

/**
 * Propagate linear magnitude uncertainty to dB uncertainty.
 * u_dB = (20/ln(10)) * (u_linear / S21_magnitude)
 * This is derived from the derivative of 20*log10(x).
 */
double uncertainty_linear_to_db(double s21_mag_linear,
                                double u_linear) {
    if (s21_mag_linear <= FILTER_IL_EPSILON) return 999.0;
    double factor = 20.0 / log(10.0);
    return factor * u_linear / s21_mag_linear;
}

/**
 * Propagate dB uncertainty to linear magnitude uncertainty.
 * u_linear = (ln(10)/20) * 10^(dB/20) * u_dB
 */
double uncertainty_db_to_linear(double s21_db, double u_db) {
    double linear = db20_to_linear(s21_db);
    double factor = log(10.0) / 20.0;
    return factor * linear * u_db;
}

/* ========================================================================
 * Monte Carlo Uncertainty Propagation - L8 Advanced Topic
 *
 * Propagates uncertainty distributions through nonlinear models
 * by random sampling. More accurate than GUM linear propagation
 * for strongly nonlinear models.
 * ======================================================================== */

/**
 * Generate a Gaussian random number using Box-Muller transform.
 * Uses a simple LCG for pseudo-random numbers.
 */
static uint32_t mc_state = 123456789;

static double mc_uniform(void) {
    /* Simple LCG: X_{n+1} = (a*X_n + c) mod m */
    mc_state = (1103515245UL * mc_state + 12345UL) & 0x7fffffffUL;
    return (double)mc_state / (double)0x80000000UL;
}

static double mc_gaussian(double mean, double stddev) {
    /* Box-Muller transform */
    double u1 = mc_uniform();
    double u2 = mc_uniform();
    /* Avoid log(0) */
    if (u1 < 1e-10) u1 = 1e-10;
    double z = sqrt(-2.0 * log(u1)) * cos(2.0 * M_PI * u2);
    return mean + stddev * z;
}

/**
 * Monte Carlo simulation of insertion loss measurement uncertainty.
 *
 * For each trial, sample each uncertainty source from its distribution,
 * compute the combined IL, and collect statistics over N trials.
 *
 * Returns 0 on success, fills mean_il_db and std_il_db.
 */
int monte_carlo_il_uncertainty(const uncertainty_budget_t *budget,
                               double nominal_il_db,
                               int num_trials,
                               double *mean_il_db,
                               double *std_il_db) {
    if (!budget || !mean_il_db || !std_il_db || num_trials < 100)
        return -1;

    double sum = 0.0, sum_sq = 0.0;

    for (int trial = 0; trial < num_trials; trial++) {
        double il_sample = nominal_il_db;

        for (int i = 0; i < budget->num_contributions; i++) {
            double u = budget->contribs[i].standard_uncertainty;
            double c = budget->contribs[i].sensitivity_coeff;
            double div = budget->contribs[i].distribution_divisor;

            double perturbation;
            if (fabs(div - sqrt(3.0)) < 0.01) {
                /* Uniform distribution */
                perturbation = (2.0 * mc_uniform() - 1.0) * u * sqrt(3.0);
            } else if (fabs(div - sqrt(2.0)) < 0.01) {
                /* U-shaped */
                perturbation = sin(2.0 * M_PI * mc_uniform()) * u * sqrt(2.0);
            } else {
                /* Gaussian */
                perturbation = mc_gaussian(0.0, u);
            }
            il_sample += c * perturbation;
        }

        sum += il_sample;
        sum_sq += il_sample * il_sample;
    }

    *mean_il_db = sum / (double)num_trials;
    double variance = sum_sq / (double)num_trials - (*mean_il_db) * (*mean_il_db);
    if (variance < 0.0) variance = 0.0;
    *std_il_db = sqrt(variance);

    return 0;
}

/**
 * Set the Monte Carlo random seed for reproducibility.
 */
void mc_set_seed(uint32_t seed) {
    mc_state = seed;
}

/* ========================================================================
 * Uncertainty Reporting - L7 Application
 * ======================================================================== */

/**
 * Format an uncertainty budget as a human-readable string.
 * Example output:
 *   Source              | u_i (dB) | c_i  | Type | Distribution
 *   Calibration residual|  0.050   | 1.00 | B    | rectangular
 *   ...
 *   Combined std u_c = 0.087 dB
 *   Expanded U (k=2.00) = 0.174 dB
 */
int uncertainty_budget_report(const uncertainty_budget_t *budget,
                              char *buffer, size_t buf_size) {
    if (!budget || !buffer || buf_size < 256) return -1;

    int pos = 0;
    pos += snprintf(buffer + pos, buf_size - pos,
                    "%-30s | %-8s | %-5s | %-4s\n",
                    "Uncertainty Source", "u(dB)", "c_i", "Type");
    pos += snprintf(buffer + pos, buf_size - pos,
                    "%-30s-+-%-8s-+-%-5s-+-%-4s\n",
                    "------------------------------", "--------", "-----", "----");

    for (int i = 0; i < budget->num_contributions; i++) {
        double c = budget->contribs[i].sensitivity_coeff;
        double u = budget->contribs[i].standard_uncertainty;
        const char *tstr = (budget->contribs[i].u_type == UNCERT_TYPE_A)
                           ? "A" : "B";
        pos += snprintf(buffer + pos, buf_size - pos,
                        "%-30s | %8.4f | %5.2f | %-4s\n",
                        budget->contribs[i].source_name, u, c, tstr);
    }

    pos += snprintf(buffer + pos, buf_size - pos,
                    "\nCombined standard uncertainty u_c = %.4f dB\n",
                    budget->combined_std_uncertainty_db);
    pos += snprintf(buffer + pos, buf_size - pos,
                    "Effective degrees of freedom nu_eff = %.0f\n",
                    budget->effective_dof);
    pos += snprintf(buffer + pos, buf_size - pos,
                    "Coverage factor k = %.2f (95%% confidence)\n",
                    budget->coverage_factor);
    pos += snprintf(buffer + pos, buf_size - pos,
                    "Expanded uncertainty U = %.4f dB\n",
                    budget->expanded_uncertainty_db);

    return pos;
}
