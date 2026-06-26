/**
 * @file allan_variance.c
 * @brief Allan Variance and Frequency Stability Analysis
 *
 * Implements L5 (Algorithms/Methods):
 *   - Overlapping Allan variance (most efficient estimator)
 *   - Non-overlapping Allan variance (original)
 *   - Modified Allan variance (distinguishes White PM from Flicker PM)
 *   - Hadamard variance (rejects linear frequency drift)
 *   - Total variance (better confidence at large tau)
 *   - Noise type identification from Allan deviation slopes
 *   - Conversion between Allan deviation and phase noise
 *
 * Five Noise Types (IEEE Std 1139-2008):
 *   Type 0: White PM       — sigma_y(tau) ∝ tau^(-1)   → -1 slope
 *   Type 1: Flicker PM     — sigma_y(tau) ∝ tau^(-1)   → -1 slope (same as 0)
 *   Type 2: White FM       — sigma_y(tau) ∝ tau^(-1/2) → -1/2 slope
 *   Type 3: Flicker FM     — sigma_y(tau) ∝ tau^(0)    → 0 slope (floor)
 *   Type 4: Random Walk FM — sigma_y(tau) ∝ tau^(1/2)  → +1/2 slope
 *
 * References:
 *   - Allan, D.W., Proc. IEEE, Vol. 54, No. 2, pp. 221-230, 1966
 *   - IEEE Std 1139-2008
 *   - Riley, W.J., "Handbook of Frequency Stability Analysis", NIST SP 1065
 */

#include "allan_variance.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

/* ======================================================================
 * L1/L5: Allan Variance Initialization
 * ====================================================================== */

int allan_variance_init(allan_variance_t *av,
                         const double *freq_data, size_t data_count,
                         double sample_interval,
                         const double *tau_vals, size_t tau_count)
{
    if (!av || !freq_data || !tau_vals) return -1;
    if (data_count < 4 || tau_count < 1) return -1;
    if (sample_interval <= 0.0) return -1;

    av->frequency_data = (double *)malloc(data_count * sizeof(double));
    if (!av->frequency_data) return -1;
    memcpy(av->frequency_data, freq_data, data_count * sizeof(double));

    av->data_count     = data_count;
    av->sample_interval = sample_interval;

    av->tau_values = (double *)malloc(tau_count * sizeof(double));
    av->allan_var  = (double *)calloc(tau_count, sizeof(double));
    av->allan_dev  = (double *)calloc(tau_count, sizeof(double));
    av->allan_var_err = (double *)calloc(tau_count, sizeof(double));

    if (!av->tau_values || !av->allan_var ||
        !av->allan_dev || !av->allan_var_err) {
        allan_variance_free(av);
        return -1;
    }

    memcpy(av->tau_values, tau_vals, tau_count * sizeof(double));
    av->tau_count = tau_count;
    return 0;
}

void allan_variance_free(allan_variance_t *av)
{
    if (av) {
        free(av->frequency_data);
        free(av->tau_values);
        free(av->allan_var);
        free(av->allan_dev);
        free(av->allan_var_err);
        av->frequency_data = NULL;
        av->tau_values = NULL;
        av->allan_var  = NULL;
        av->allan_dev  = NULL;
        av->allan_var_err = NULL;
        av->data_count = 0;
        av->tau_count  = 0;
    }
}

/* ======================================================================
 * L5: Overlapping Allan Variance
 *
 * For averaging factor m (tau = m * tau0):
 *
 * sigma_y^2(tau) = 1 / [2*(N-2*m+1)] *
 *   Σ_{i=0}^{N-2*m} (ybar_{i+m} - ybar_i)^2
 *
 * where ybar_i is the average fractional frequency over tau.
 *
 * The overlapping estimator uses ALL available data overlaps,
 * providing sqrt(N/(2*m)) more estimates than non-overlapping.
 * ====================================================================== */

int allan_compute_overlapping(allan_variance_t *av)
{
    if (!av || !av->frequency_data || !av->tau_values ||
        !av->allan_var || !av->allan_dev || !av->allan_var_err)
        return -1;

    size_t n = av->data_count;
    double tau0 = av->sample_interval;

    for (size_t k = 0; k < av->tau_count; k++) {
        double tau = av->tau_values[k];
        int m = (int)(tau / tau0 + 0.5);
        if (m < 1) m = 1;
        if (m > (int)n / 2) m = (int)n / 2;

        double sum_sq = 0.0;
        size_t pairs = 0;

        /* Overlapping: slide window by 1 sample each time */
        for (size_t i = 0; i <= n - 2 * (size_t)m; i++) {
            /* Average over m samples starting at i */
            double y1 = 0.0;
            for (int j = 0; j < m; j++) {
                y1 += av->frequency_data[i + j];
            }
            y1 /= (double)m;

            /* Average over m samples starting at i+m */
            double y2 = 0.0;
            for (int j = 0; j < m; j++) {
                y2 += av->frequency_data[i + m + j];
            }
            y2 /= (double)m;

            double diff = y2 - y1;
            sum_sq += diff * diff;
            pairs++;
        }

        if (pairs > 0) {
            av->allan_var[k] = sum_sq / (2.0 * (double)pairs);
            av->allan_dev[k] = sqrt(av->allan_var[k]);

            /* Confidence interval: sigma_A / sqrt(pairs - 1) */
            if (pairs > 1) {
                av->allan_var_err[k] = av->allan_dev[k] /
                                       sqrt((double)(pairs - 1));
            }
        }
    }
    return 0;
}

/* ======================================================================
 * L5: Non-Overlapping (Original) Allan Variance
 *
 * sigma_y^2(tau) = 1 / [2*(M-1)] * Σ_{j=0}^{M-2} (ybar_{j+1} - ybar_j)^2
 *
 * where M = floor(N/m) non-overlapping blocks.
 *
 * Less efficient but simpler and historically the first definition.
 * ====================================================================== */

int allan_compute_nonoverlapping(allan_variance_t *av)
{
    if (!av || !av->frequency_data) return -1;

    size_t n = av->data_count;
    double tau0 = av->sample_interval;

    for (size_t k = 0; k < av->tau_count; k++) {
        double tau = av->tau_values[k];
        int m = (int)(tau / tau0 + 0.5);
        if (m < 1) m = 1;

        size_t M = n / m;
        if (M < 2) { av->allan_var[k] = 0.0; av->allan_dev[k] = 0.0; continue; }

        /* Compute block averages */
        double *block_avg = (double *)malloc(M * sizeof(double));
        if (!block_avg) continue;

        for (size_t j = 0; j < M; j++) {
            double sum = 0.0;
            for (int i = 0; i < m; i++) {
                sum += av->frequency_data[j * m + i];
            }
            block_avg[j] = sum / m;
        }

        /* Compute variance of differences */
        double sum_sq = 0.0;
        for (size_t j = 0; j < M - 1; j++) {
            double diff = block_avg[j + 1] - block_avg[j];
            sum_sq += diff * diff;
        }

        av->allan_var[k] = sum_sq / (2.0 * (double)(M - 1));
        av->allan_dev[k] = sqrt(av->allan_var[k]);

        if (M > 2) {
            av->allan_var_err[k] = av->allan_dev[k] /
                                   sqrt((double)(M - 2));
        }

        free(block_avg);
    }
    return 0;
}

/* ======================================================================
 * L5: Single-Tau Allan Variance
 *
 * Compute Allan variance for a specific averaging time tau.
 * Used in real-time monitoring systems (e.g., GPS OCXO health).
 * ====================================================================== */

double allan_variance_single_tau(const double *freq_data, size_t n,
                                  double tau0, double tau)
{
    if (!freq_data || n < 4 || tau0 <= 0.0 || tau <= 0.0) return -1.0;

    int m = (int)(tau / tau0 + 0.5);
    if (m < 1) m = 1;
    if (m > (int)n / 2) return -1.0;

    double sum_sq = 0.0;
    size_t pairs = 0;

    for (size_t i = 0; i <= n - 2 * (size_t)m; i++) {
        double y1 = 0.0, y2 = 0.0;
        for (int j = 0; j < m; j++) y1 += freq_data[i + j];
        for (int j = 0; j < m; j++) y2 += freq_data[i + m + j];
        double diff = y2 / m - y1 / m;
        sum_sq += diff * diff;
        pairs++;
    }

    return (pairs > 0) ? sum_sq / (2.0 * (double)pairs) : -1.0;
}

/* ======================================================================
 * L5: Modified Allan Variance
 *
 * mod sigma_y^2(tau) = 1 / [2*m^2*(N-3*m+2)] *
 *   Σ_{j=0}^{N-3*m+1} [ Σ_{i=j}^{j+m-1} (y_{i+m} - y_i) ]^2
 *
 * Advantage: can distinguish White PM (slope -3/2) from
 * Flicker PM (slope -1), which look identical in standard Allan.
 * ====================================================================== */

int allan_compute_modified(allan_variance_t *av)
{
    if (!av || !av->frequency_data) return -1;

    size_t n = av->data_count;
    double tau0 = av->sample_interval;

    for (size_t k = 0; k < av->tau_count; k++) {
        double tau = av->tau_values[k];
        int m = (int)(tau / tau0 + 0.5);
        if (m < 1) m = 1;
        if (m > (int)n / 3) { av->allan_var[k] = 0.0; av->allan_dev[k] = 0.0; continue; }

        double sum_sq = 0.0;
        size_t outer_count = 0;

        for (size_t j = 0; j <= n - 3 * (size_t)m; j++) {
            double inner_sum = 0.0;
            for (int i = 0; i < m; i++) {
                double diff = av->frequency_data[j + i + m] -
                              av->frequency_data[j + i];
                inner_sum += diff;
            }
            sum_sq += inner_sum * inner_sum;
            outer_count++;
        }

        if (outer_count > 0) {
            av->allan_var[k] = sum_sq /
                (2.0 * (double)m * (double)m * (double)outer_count);
            av->allan_dev[k] = sqrt(av->allan_var[k]);
        }
    }
    return 0;
}

/* ======================================================================
 * L5: Hadamard Variance (Rejects Linear Frequency Drift)
 *
 * H_sigma_y^2(tau) = 1 / [6*(M-2)] *
 *   Σ_{j=0}^{M-3} (ybar_{j+2} - 2*ybar_{j+1} + ybar_j)^2
 *
 * Uses second difference, so linear drift cancels.
 * Essential for long-term measurements of quartz oscillators
 * which exhibit significant aging/drift.
 *
 * Reference: Baugh & Cutler, Proc. IEEE, 1970
 * ====================================================================== */

int allan_compute_hadamard(allan_variance_t *av)
{
    if (!av || !av->frequency_data) return -1;

    size_t n = av->data_count;
    double tau0 = av->sample_interval;

    for (size_t k = 0; k < av->tau_count; k++) {
        double tau = av->tau_values[k];
        int m = (int)(tau / tau0 + 0.5);
        if (m < 1) m = 1;

        size_t M = n / m;
        if (M < 3) { av->allan_var[k] = 0.0; av->allan_dev[k] = 0.0; continue; }

        double *block_avg = (double *)malloc(M * sizeof(double));
        if (!block_avg) continue;

        for (size_t j = 0; j < M; j++) {
            double sum = 0.0;
            for (int i = 0; i < m; i++) sum += av->frequency_data[j * m + i];
            block_avg[j] = sum / m;
        }

        double sum_sq = 0.0;
        for (size_t j = 0; j < M - 2; j++) {
            double diff2 = block_avg[j + 2] - 2.0 * block_avg[j + 1] +
                           block_avg[j];
            sum_sq += diff2 * diff2;
        }

        av->allan_var[k] = sum_sq / (6.0 * (double)(M - 2));
        av->allan_dev[k] = sqrt(av->allan_var[k]);

        free(block_avg);
    }
    return 0;
}

/* ======================================================================
 * L5: Total Variance Estimation
 *
 * Extends data by reflection at boundaries to improve confidence
 * at large tau values (where standard Allan has few pairs).
 *
 * Total variance provides ~2x better confidence at large tau.
 *
 * Reference: Howe & Greenhall, IEEE Trans. UFFC, 1999
 * ====================================================================== */

int allan_compute_total_variance(allan_variance_t *av)
{
    if (!av || !av->frequency_data) return -1;

    size_t n = av->data_count;
    size_t n_ext = n * 2; /* Reflect and double the data */
    double *ext_data = (double *)malloc(n_ext * sizeof(double));
    if (!ext_data) return -1;

    /* Original data */
    memcpy(ext_data, av->frequency_data, n * sizeof(double));
    /* Reflected extension: y_reflect[k] = y[0] - (y[k] - y[0]) */
    double y0 = av->frequency_data[0];
    for (size_t i = 0; i < n; i++) {
        ext_data[n + i] = y0 - (av->frequency_data[i] - y0);
    }

    /* Compute overlapping Allan on extended data */
    double tau0 = av->sample_interval;
    for (size_t k = 0; k < av->tau_count; k++) {
        double tau = av->tau_values[k];
        int m = (int)(tau / tau0 + 0.5);
        if (m < 1) m = 1;
        if (m > (int)n_ext / 2) m = (int)n_ext / 2;

        double sum_sq = 0.0;
        size_t pairs = 0;

        for (size_t i = 0; i <= n_ext - 2 * (size_t)m; i++) {
            double y1 = 0.0;
            for (int j = 0; j < m; j++) y1 += ext_data[i + j];
            y1 /= m;
            double y2 = 0.0;
            for (int j = 0; j < m; j++) y2 += ext_data[i + m + j];
            y2 /= m;
            double diff = y2 - y1;
            sum_sq += diff * diff;
            pairs++;
        }

        if (pairs > 0) {
            av->allan_var[k] = sum_sq / (2.0 * (double)pairs);
            av->allan_dev[k] = sqrt(av->allan_var[k]);
        }
    }

    free(ext_data);
    return 0;
}

/* ======================================================================
 * L2: Noise Type Identification from Allan Deviation Slope
 *
 * In log-log space, sigma_y(tau) ~ tau^(mu/2):
 *   mu = -2: White PM     → slope = -1
 *   mu = -1: Flicker PM   → slope = -1 (use Mod Allan to distinguish)
 *   mu =  0: White FM     → slope = -1/2
 *   mu =  1: Flicker FM   → slope =  0 (floor)
 *   mu =  2: Random Walk FM → slope = +1/2
 *
 * Using Modified Allan:
 *   mod sigma_y(tau) ~ tau^(mu'/2):
 *   mu' = -3: White PM    → slope = -3/2
 *   mu' = -2: Flicker PM  → slope = -1
 * ====================================================================== */

allan_noise_type_t allan_identify_noise_type(const allan_variance_t *av,
                                              double tau)
{
    if (!av || av->tau_count < 3) return ALLAN_NOISE_UNKNOWN;

    /* Find tau index or interpolate */
    size_t idx = 0;
    while (idx < av->tau_count && av->tau_values[idx] < tau) idx++;
    if (idx >= av->tau_count - 1) return ALLAN_NOISE_UNKNOWN;

    /* Estimate local slope in log-log space */
    double log_tau1 = log10(av->tau_values[idx]);
    double log_tau2 = log10(av->tau_values[idx + 1]);
    double log_sig1 = log10(fmax(av->allan_dev[idx], 1e-15));
    double log_sig2 = log10(fmax(av->allan_dev[idx + 1], 1e-15));

    double slope = (log_sig2 - log_sig1) / (log_tau2 - log_tau1);

    /* Classify based on slope range */
    if (slope < -0.85)       return ALLAN_NOISE_WHITE_PM;
    if (slope < -0.25)       return ALLAN_NOISE_WHITE_FM;
    if (slope < 0.15)        return ALLAN_NOISE_FLICKER_FM;
    if (slope < 0.75)        return ALLAN_NOISE_RANDOM_WALK_FM;
    return ALLAN_NOISE_UNKNOWN;
}

int allan_noise_type_report(const allan_variance_t *av,
                             allan_noise_type_t *types,
                             size_t tau_count)
{
    if (!av || !types || tau_count != av->tau_count) return -1;

    for (size_t i = 0; i < tau_count; i++) {
        types[i] = allan_identify_noise_type(av, av->tau_values[i]);
    }
    return 0;
}

/* ======================================================================
 * L5: Allan Variance Confidence Interval
 *
 * For overlapping Allan variance:
 *   sigma(sigma_y) ≈ sigma_y / sqrt(N - 2*m + 1)
 *
 * For confidence level alpha (e.g., 0.95):
 *   CI = z_{alpha} * sigma(sigma_y)
 * where z_{0.95} ≈ 1.96 (normal approximation)
 * ====================================================================== */

double allan_confidence_interval(const allan_variance_t *av,
                                  size_t tau_index,
                                  double confidence_level)
{
    if (!av || tau_index >= av->tau_count) return 0.0;

    /* z-score for confidence level using normal approximation */
    double z_score;
    if (confidence_level >= 0.99)      z_score = 2.576;
    else if (confidence_level >= 0.95)  z_score = 1.96;
    else if (confidence_level >= 0.90)  z_score = 1.645;
    else if (confidence_level >= 0.68)  z_score = 1.0;
    else                                z_score = 0.675;

    return z_score * av->allan_var_err[tau_index];
}

/* ======================================================================
 * L5: Allan Deviation to Phase Noise Conversion
 *
 * For a given noise type, the relationship between Allan deviation
 * and SSB phase noise is known analytically.
 *
 * White FM (mu=0): sigma_y(tau) = sqrt( h_0 / (2*tau) )
 *   → h_0 = 2 * tau * sigma_y^2(tau)
 *
 * Flicker FM (mu=1): sigma_y(tau) = sqrt( 2*ln(2) * h_{-1} )
 *   → h_{-1} = sigma_y^2(tau) / (2*ln(2))
 *
 * L(f) = 10*log10( h_0 / (2*f^2) ) for White FM at offset f
 * ====================================================================== */

double allan_deviation_to_phase_noise(double allan_dev,
                                       double tau,
                                       double carrier_hz,
                                       allan_noise_type_t noise_type)
{
    if (tau <= 0.0 || carrier_hz <= 0.0) return -INFINITY;

    double h_alpha = 0.0;
    double f_offset = 1.0 / tau; /* Use tau inverse as representative offset */

    switch (noise_type) {
    case ALLAN_NOISE_WHITE_FM:
        h_alpha = 2.0 * tau * allan_dev * allan_dev;
        /* L(f) for White FM at offset 1/tau:
         * S_phi(f) = h_0 / f^2, L(f) = 10*log(S_phi/(2*f^2)) */
        return 10.0 * log10(h_alpha / (2.0 * f_offset * f_offset));

    case ALLAN_NOISE_FLICKER_FM:
        h_alpha = allan_dev * allan_dev / (2.0 * log(2.0));
        return 10.0 * log10(h_alpha / (2.0 * f_offset * f_offset * f_offset));

    case ALLAN_NOISE_RANDOM_WALK_FM:
        h_alpha = 3.0 * allan_dev * allan_dev / (2.0 * M_PI * M_PI * tau);
        return 10.0 * log10(h_alpha / (2.0 * f_offset * f_offset * f_offset * f_offset));

    case ALLAN_NOISE_WHITE_PM:
        h_alpha = 3.0 * tau * allan_dev * allan_dev /
                  (2.0 * M_PI * M_PI * tau * tau);
        return 10.0 * log10(h_alpha / 2.0);

    default:
        return -INFINITY;
    }
}

/* ======================================================================
 * L5: Phase Noise to Allan Deviation (Inverse)
 *
 * Integrate phase noise over measurement bandwidth to estimate
 * Allan deviation at averaging time tau = 1/(2*f_cutoff).
 * ====================================================================== */

double phase_noise_to_allan_deviation(double ssb_dbc_hz,
                                       double offset_hz,
                                       double carrier_hz)
{
    if (offset_hz <= 0.0 || carrier_hz <= 0.0) return -1.0;

    /* For White FM at offset f: sigma_y(tau) = sqrt(L(f)*f^2/carrier^2) */
    double s_phi = phase_noise_dbc_to_sphi(ssb_dbc_hz);
    double sigma_y = sqrt(s_phi) * offset_hz / carrier_hz;
    return sigma_y;
}

/* ======================================================================
 * L5: Compute Fractional Frequency from Phase Data
 *
 * y_i = (phi_{i+1} - phi_i) / (2 * pi * f_nominal * tau0)
 *
 * Phase data phi(t) in radians, sampled at tau0 intervals.
 * ====================================================================== */

int allan_compute_fractional_freq(const double *phase_data,
                                   size_t n,
                                   double tau0,
                                   double nominal_freq,
                                   double *y_out)
{
    if (!phase_data || !y_out || n < 2 || tau0 <= 0.0 ||
        nominal_freq <= 0.0) return -1;

    for (size_t i = 0; i < n - 1; i++) {
        double phase_diff = phase_data[i + 1] - phase_data[i];
        y_out[i] = phase_diff / (2.0 * M_PI * nominal_freq * tau0);
    }
    return 0;
}

double allan_mean_fractional_freq(const double *y, size_t n)
{
    if (!y || n == 0) return 0.0;
    double sum = 0.0;
    for (size_t i = 0; i < n; i++) sum += y[i];
    return sum / (double)n;
}

/* ======================================================================
 * L5: Linear Frequency Drift Rate Estimation
 *
 * Models aging: y(t) = y0 + d * t
 * where d is the linear drift rate.
 *
 * Estimated via least squares:
 *   d = Σ(t_i - tbar)(y_i - ybar) / Σ(t_i - tbar)^2
 * ====================================================================== */

double allan_drift_rate_linear(const double *y, size_t n, double tau0)
{
    if (!y || n < 3) return 0.0;

    double sum_t = 0.0, sum_y = 0.0, sum_ty = 0.0, sum_tt = 0.0;
    for (size_t i = 0; i < n; i++) {
        double t = (double)i * tau0;
        sum_t += t; sum_y += y[i];
        sum_ty += t * y[i]; sum_tt += t * t;
    }

    double denom = n * sum_tt - sum_t * sum_t;
    if (fabs(denom) < 1e-15) return 0.0;
    return (n * sum_ty - sum_t * sum_y) / denom;
}

/* ======================================================================
 * L5: Allan Deviation to Power-Law Conversion
 *
 * Uses the known analytical relationships between Allan deviation
 * at different tau values and the power-law coefficients.
 *
 * This is a system identification problem: given sigma_y(tau) at
 * multiple tau, solve for h_{-2}..h_2.
 * ====================================================================== */

int allan_to_powerlaw(const allan_variance_t *av,
                       double carrier_hz,
                       phase_noise_powerlaw_t *coeffs)
{
    if (!av || !coeffs || av->tau_count < 1 || carrier_hz <= 0.0)
        return -1;

    /* For each tau, identify dominant noise type and estimate
     * corresponding h coefficient. Take weighted average. */
    int counts[5] = {0, 0, 0, 0, 0};
    coeffs->h_m2 = 0.0; coeffs->h_m1 = 0.0; coeffs->h_0 = 0.0;
    coeffs->h_p1 = 0.0; coeffs->h_p2 = 0.0;

    for (size_t i = 0; i < av->tau_count; i++) {
        allan_noise_type_t nt = allan_identify_noise_type(av, av->tau_values[i]);
        double sigma = av->allan_dev[i];
        double tau   = av->tau_values[i];

        switch (nt) {
        case ALLAN_NOISE_WHITE_PM:
            /* sigma^2 = 3 * h_2 / (4*pi^2 * tau^2 * tau0) */
            coeffs->h_p2 += 3.0 * sigma * sigma /
                (4.0 * M_PI * M_PI * tau * tau * av->sample_interval);
            counts[4]++;
            break;
        case ALLAN_NOISE_FLICKER_PM:
            coeffs->h_p1 += sigma * sigma * tau /
                (2.0 * M_PI * M_PI * tau * tau);
            counts[3]++;
            break;
        case ALLAN_NOISE_WHITE_FM:
            coeffs->h_0 += 2.0 * tau * sigma * sigma;
            counts[2]++;
            break;
        case ALLAN_NOISE_FLICKER_FM:
            coeffs->h_m1 += sigma * sigma / (2.0 * log(2.0));
            counts[1]++;
            break;
        case ALLAN_NOISE_RANDOM_WALK_FM:
            coeffs->h_m2 += 3.0 * sigma * sigma /
                (2.0 * M_PI * M_PI * tau);
            counts[0]++;
            break;
        default: break;
        }
    }

    /* Average over valid estimates */
    if (counts[0] > 0) coeffs->h_m2 /= counts[0];
    if (counts[1] > 0) coeffs->h_m1 /= counts[1];
    if (counts[2] > 0) coeffs->h_0  /= counts[2];
    if (counts[3] > 0) coeffs->h_p1 /= counts[3];
    if (counts[4] > 0) coeffs->h_p2 /= counts[4];

    return 0;
}

/* ======================================================================
 * L5: Power-Law to Allan Deviation (Forward Model)
 *
 * Given h_alpha coefficients, predict Allan deviation at any tau.
 *
 * sigma_y^2(tau) = integral of S_y(f) * |H(f)|^2 df
 * where H(f) is the Allan variance transfer function.
 * ====================================================================== */

int powerlaw_to_allan(const phase_noise_powerlaw_t *coeffs,
                       double carrier_hz,
                       double *tau_values,
                       size_t tau_count,
                       double *allan_dev_out)
{
    if (!coeffs || !tau_values || !allan_dev_out || tau_count == 0)
        return -1;

    (void)carrier_hz; /* Reserved for carrier-dependent scaling */

    for (size_t i = 0; i < tau_count; i++) {
        double tau = tau_values[i];
        if (tau <= 0.0) { allan_dev_out[i] = 0.0; continue; }

        /* Analytical contributions:
         * White PM:  sigma^2 = 3 * f_h * h_2 / (4*pi^2 * tau^2)
         * Flicker PM: sigma^2 = [1.038 + 3*ln(2*pi*f_h*tau)] * h_1 / (4*pi^2 * tau^2)
         * White FM:  sigma^2 = h_0 / (2*tau)
         * Flicker FM: sigma^2 = 2*ln(2) * h_{-1}
         * RW FM:     sigma^2 = (2*pi^2/3) * h_{-2} * tau
         */
        double f_h = 500.0; /* Measurement system high-pass cutoff */

        double var = 0.0;

        /* White PM */
        var += 3.0 * f_h * coeffs->h_p2 / (4.0 * M_PI * M_PI * tau * tau);

        /* Flicker PM (approximate) */
        double ln_term = 1.038 + 3.0 * log(2.0 * M_PI * f_h * tau);
        var += ln_term * coeffs->h_p1 / (4.0 * M_PI * M_PI * tau * tau);

        /* White FM */
        var += coeffs->h_0 / (2.0 * tau);

        /* Flicker FM */
        var += 2.0 * log(2.0) * coeffs->h_m1;

        /* Random Walk FM */
        var += (2.0 * M_PI * M_PI / 3.0) * coeffs->h_m2 * tau;

        allan_dev_out[i] = (var > 0.0) ? sqrt(var) : 0.0;
    }

    return 0;
}
