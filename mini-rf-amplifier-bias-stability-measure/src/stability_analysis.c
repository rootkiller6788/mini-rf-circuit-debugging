/**
 * @file stability_analysis.c
 * @brief RF amplifier stability factor computation
 *
 * L1-L6: Rollett K-factor, Stern mu, Edwards-Sinsky mu,
 * stability circles, MAG/MSG computation.
 *
 * L4 Theorems:
 * - Rollett: unconditional stability iff K>1 AND |Delta|<1
 * - Stern: mu>1 iff unconditionally stable
 * - Edwards-Sinsky: geometric interpretation on Smith chart
 */
#include "stability_factors.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>


/* Complex magnitude squared */
static inline double c_abs_sq(double re, double im) { return re*re + im*im; }

/* Complex magnitude */
static inline double c_abs(double re, double im) { return sqrt(re*re + im*im); }

/* Complex multiply: (ar+j*ai)*(br+j*bi) -> (*rr + j* *ri) */
static void cmul(double ar, double ai, double br, double bi, double *rr, double *ri) {
    *rr = ar*br - ai*bi;
    *ri = ar*bi + ai*br;
}


/**
 * @brief Compute Rollett stability K-factor and Delta
 *
 * L4: Rollett (1962) stability criterion:
 *   K = (1 - |S11|^2 - |S22|^2 + |Delta|^2) / (2 * |S12 * S21|)
 *   Delta = S11*S22 - S12*S21
 *
 * Unconditional stability requires: K > 1 AND |Delta| < 1
 *
 * If |S12*S21| = 0 (unilateral device), K -> infinity (always stable).
 *
 * Reference: Rollett, "Stability and Power-Gain Invariants of
 * Linear Twoports", IRE Trans. Circuit Theory, 1962.
 * Complexity: O(1)
 */
RollettStability compute_rollett_stability(const SMatrix *s) {
    RollettStability result;
    memset(&result, 0, sizeof(result));

    double s11_sq = c_abs_sq(s->s11_re, s->s11_im);
    double s22_sq = c_abs_sq(s->s22_re, s->s22_im);
    double s12_sq = c_abs_sq(s->s12_re, s->s12_im);
    double s21_sq = c_abs_sq(s->s21_re, s->s21_im);

    /* Delta = S11*S22 - S12*S21 */
    double s11s22_re, s11s22_im;
    cmul(s->s11_re, s->s11_im, s->s22_re, s->s22_im, &s11s22_re, &s11s22_im);

    double s12s21_re, s12s21_im;
    cmul(s->s12_re, s->s12_im, s->s21_re, s->s21_im, &s12s21_re, &s12s21_im);

    result.delta_re = s11s22_re - s12s21_re;
    result.delta_im = s11s22_im - s12s21_im;
    result.delta_mag = c_abs(result.delta_re, result.delta_im);

    double delta_sq = result.delta_mag * result.delta_mag;

    /* Denominator: 2 * |S12 * S21| */
    double s12s21_mag = sqrt(s12_sq * s21_sq);
    double denom = 2.0 * s12s21_mag;

    if (denom < 1e-30) {
        result.K = 1e30;  /* Unilateral or zero feedback -> always stable */
    } else {
        result.K = (1.0 - s11_sq - s22_sq + delta_sq) / denom;
    }

    /* Auxiliary quantities for stability circles */
    result.B1 = 1.0 + s11_sq - s22_sq - delta_sq;
    result.B2 = 1.0 + s22_sq - s11_sq - delta_sq;

    /* Classification */
    if (result.K > 1.0 && result.delta_mag < 1.0) {
        result.classification = STABILITY_ABSOLUTELY_STABLE;
        result.is_unconditionally_stable = true;
    } else if (result.K < -1.0 || result.delta_mag > 2.0) {
        result.classification = STABILITY_UNCONDITIONALLY_UNSTABLE;
        result.is_unconditionally_stable = false;
    } else if (fabs(result.K - 1.0) < 1e-6) {
        result.classification = STABILITY_MARGINAL;
        result.is_unconditionally_stable = false;
    } else {
        result.classification = STABILITY_CONDITIONALLY_STABLE;
        result.is_unconditionally_stable = false;
    }

    return result;
}


/**
 * @brief Compute Stern stability mu-factor
 *
 * L4: Stern (1966) derived:
 *   mu = (1 - |S11|^2) / (|S22 - Delta*conj(S11)| + |S12*S21|)
 *
 * where conj(S11) = S11_re - j*S11_im.
 * mu > 1 is necessary and sufficient for unconditional stability.
 *
 * Advantage over K-factor: single parameter instead of two (K and |Delta|).
 * Physically, mu^-1 is the distance from center of Smith chart to
 * the nearest instability boundary, normalized by the maximum
 * reflection coefficient magnitude.
 *
 * Reference: Stern, "Stability and Power Gain of Tuned Transistor
 * Amplifiers", Proc. IRE, 1957.
 */
SternStability compute_stern_stability(const SMatrix *s) {
    SternStability result;
    memset(&result, 0, sizeof(result));

    double s11_sq = c_abs_sq(s->s11_re, s->s11_im);

    /* Delta = S11*S22 - S12*S21 */
    double s11s22_re, s11s22_im;
    cmul(s->s11_re, s->s11_im, s->s22_re, s->s22_im, &s11s22_re, &s11s22_im);

    double s12s21_re, s12s21_im;
    cmul(s->s12_re, s->s12_im, s->s21_re, s->s21_im, &s12s21_re, &s12s21_im);

    double delta_re = s11s22_re - s12s21_re;
    double delta_im = s11s22_im - s12s21_im;

    /* conj(S11) = S11_re - j*S11_im */
    double c11_re = s->s11_re;
    double c11_im = -s->s11_im;

    /* Delta * conj(S11) */
    double dc_re, dc_im;
    cmul(delta_re, delta_im, c11_re, c11_im, &dc_re, &dc_im);

    /* mu numerator */
    double num = 1.0 - s11_sq;

    /* mu denominator term 1: |S22 - Delta*conj(S11)| */
    double diff_re = s->s22_re - dc_re;
    double diff_im = s->s22_im - dc_im;
    double term1 = c_abs(diff_re, diff_im);

    /* mu denominator term 2: |S12 * S21| */
    double term2 = c_abs(s12s21_re, s12s21_im);

    double denom = term1 + term2;
    if (denom < 1e-30) {
        result.mu = 1e30;
    } else {
        result.mu = num / denom;
    }

    /* mu_prime: swap ports 1<->2 */
    double s22_sq = c_abs_sq(s->s22_re, s->s22_im);
    double c22_re = s->s22_re;
    double c22_im = -s->s22_im;
    double dc2_re, dc2_im;
    cmul(delta_re, delta_im, c22_re, c22_im, &dc2_re, &dc2_im);

    double diff2_re = s->s11_re - dc2_re;
    double diff2_im = s->s11_im - dc2_im;
    double term1p = c_abs(diff2_re, diff2_im);

    double num_p = 1.0 - s22_sq;
    double denom_p = term1p + term2;
    if (denom_p < 1e-30) {
        result.mu_prime = 1e30;
    } else {
        result.mu_prime = num_p / denom_p;
    }

    if (result.mu > 1.0 && result.mu_prime > 1.0) {
        result.classification = STABILITY_ABSOLUTELY_STABLE;
        result.is_stable = true;
    } else if (result.mu < 0.5) {
        result.classification = STABILITY_UNCONDITIONALLY_UNSTABLE;
        result.is_stable = false;
    } else {
        result.classification = STABILITY_CONDITIONALLY_STABLE;
        result.is_stable = false;
    }

    return result;
}


/**
 * @brief Compute Edwards-Sinsky single-parameter stability mu_es
 *
 * L4: Edwards & Sinsky (1992) proposed a single geometric stability
 * parameter:
 *   mu_es = (1 - |S11|^2) / (|S22 - conj(S11)*Delta| + |S21*S12|)
 *
 * This is the distance from the center of the Smith chart to the
 * nearest instability boundary. mu_es > 1 is equivalent to
 * unconditional stability.
 *
 * The value mu_es^-1 indicates how close the device is to potential
 * oscillation. In CAD tools, target mu_es > 1.2 for margin.
 *
 * Reference: Edwards, Sinsky, "A New Criterion for Linear 2-Port
 * Stability Using a Single Geometrically Derived Parameter",
 * IEEE Trans. MTT, 1992.
 */
EdwardsSinskyStability compute_edwards_sinsky_stability(const SMatrix *s) {
    EdwardsSinskyStability result;
    memset(&result, 0, sizeof(result));

    double s11_sq = s->s11_re * s->s11_re + s->s11_im * s->s11_im;
    double s22_sq = s->s22_re * s->s22_re + s->s22_im * s->s22_im;

    /* Delta = S11*S22 - S12*S21 */
    double d_re = s->s11_re * s->s22_re - s->s11_im * s->s22_im
                - s->s12_re * s->s21_re + s->s12_im * s->s21_im;
    double d_im = s->s11_re * s->s22_im + s->s11_im * s->s22_re
                - s->s12_re * s->s21_im - s->s12_im * s->s21_re;

    /* conj(S11) * Delta */
    double cd_re = s->s11_re * d_re + s->s11_im * d_im;
    double cd_im = s->s11_re * d_im - s->s11_im * d_re;

    /* |S22 - conj(S11)*Delta| */
    double diff_re = s->s22_re - cd_re;
    double diff_im = s->s22_im - cd_im;
    double diff_mag = sqrt(diff_re * diff_re + diff_im * diff_im);

    /* |S21 * S12| */
    double s21s12_re = s->s21_re * s->s12_re - s->s21_im * s->s12_im;
    double s21s12_im = s->s21_re * s->s12_im + s->s21_im * s->s12_re;
    double s21s12_mag = sqrt(s21s12_re * s21s12_re + s21s12_im * s21s12_im);

    double denom = diff_mag + s21s12_mag;
    if (denom < 1e-30) {
        result.mu_es = 1e30;
    } else {
        result.mu_es = (1.0 - s11_sq) / denom;
    }

    /* mu_es_prime (swap ports) */
    double cd2_re = s->s22_re * d_re + s->s22_im * d_im;
    double cd2_im = s->s22_re * d_im - s->s22_im * d_re;
    double diff2_re = s->s11_re - cd2_re;
    double diff2_im = s->s11_im - cd2_im;
    double diff2_mag = sqrt(diff2_re * diff2_re + diff2_im * diff2_im);
    double denom2 = diff2_mag + s21s12_mag;
    if (denom2 < 1e-30) {
        result.mu_es_prime = 1e30;
    } else {
        result.mu_es_prime = (1.0 - s22_sq) / denom2;
    }

    result.stability_margin_db = 10.0 * log10(
        result.mu_es > result.mu_es_prime ? result.mu_es : result.mu_es_prime);

    if (result.mu_es > 1.0 && result.mu_es_prime > 1.0) {
        result.classification = STABILITY_ABSOLUTELY_STABLE;
    } else if (result.mu_es < 0.3) {
        result.classification = STABILITY_UNCONDITIONALLY_UNSTABLE;
    } else {
        result.classification = STABILITY_CONDITIONALLY_STABLE;
    }
    return result;
}


/**
 * @brief Compute stability circles on source and load planes
 *
 * L2: Stability circles define the boundary between stable and
 * unstable regions on the Smith chart.
 *
 * Input stability circle:
 *   Center: C_in = conj(S11 - Delta*conj(S22)) / (|S11|^2 - |Delta|^2)
 *   Radius: R_in = |S12*S21| / | |S11|^2 - |Delta|^2 |
 *
 * Output stability circle:
 *   Center: C_out = conj(S22 - Delta*conj(S11)) / (|S22|^2 - |Delta|^2)
 *   Radius: R_out = |S12*S21| / | |S22|^2 - |Delta|^2 |
 *
 * If |S11| < 1: stable region is OUTSIDE the input circle
 * If |S11| > 1: stable region is INSIDE the input circle
 */
StabilityCircles compute_stability_circles(const SMatrix *s) {
    StabilityCircles sc;
    memset(&sc, 0, sizeof(sc));

    double s11_mag_sq = s->s11_re * s->s11_re + s->s11_im * s->s11_im;
    double s22_mag_sq = s->s22_re * s->s22_re + s->s22_im * s->s22_im;

    /* Delta */
    double d_re = s->s11_re * s->s22_re - s->s11_im * s->s22_im
                - s->s12_re * s->s21_re + s->s12_im * s->s21_im;
    double d_im = s->s11_re * s->s22_im + s->s11_im * s->s22_re
                - s->s12_re * s->s21_im - s->s12_im * s->s21_re;
    double d_mag_sq = d_re * d_re + d_im * d_im;

    /* |S12 * S21| */
    double s12s21_re = s->s12_re * s->s21_re - s->s12_im * s->s21_im;
    double s12s21_im = s->s12_re * s->s21_im + s->s12_im * s->s21_re;
    double s12s21_mag = sqrt(s12s21_re * s12s21_re + s12s21_im * s12s21_im);

    /* Input stability circle */
    double denom_in = s11_mag_sq - d_mag_sq;
    if (fabs(denom_in) > 1e-30) {
        double c_in_re = s->s11_re - (d_re * s->s22_re + d_im * s->s22_im);
        double c_in_im = -(s->s11_im - (d_im * s->s22_re - d_re * s->s22_im));
        sc.c_in_re = c_in_re / denom_in;
        sc.c_in_im = c_in_im / denom_in;
        sc.r_in = s12s21_mag / fabs(denom_in);
    } else {
        sc.c_in_re = 0.0;
        sc.c_in_im = 0.0;
        sc.r_in = 1e30;  /* Infinite radius = entire Smith chart */
    }
    sc.source_stable_outside = (sqrt(s11_mag_sq) < 1.0);

    /* Output stability circle */
    double denom_out = s22_mag_sq - d_mag_sq;
    if (fabs(denom_out) > 1e-30) {
        double c_out_re = s->s22_re - (d_re * s->s11_re + d_im * s->s11_im);
        double c_out_im = -(s->s22_im - (d_im * s->s11_re - d_re * s->s11_im));
        sc.c_out_re = c_out_re / denom_out;
        sc.c_out_im = c_out_im / denom_out;
        sc.r_out = s12s21_mag / fabs(denom_out);
    } else {
        sc.c_out_re = 0.0;
        sc.c_out_im = 0.0;
        sc.r_out = 1e30;
    }
    sc.load_stable_outside = (sqrt(s22_mag_sq) < 1.0);

    return sc;
}


MaxGain compute_max_gain(const SMatrix *s, const RollettStability *stab) {
    MaxGain mg;
    memset(&mg, 0, sizeof(mg));
    double s21_mag = sqrt(s->s21_re*s->s21_re + s->s21_im*s->s21_im);
    double s12_mag = sqrt(s->s12_re*s->s12_re + s->s12_im*s->s12_im);
    if (s12_mag < 1e-30) mg.msg_db = 1e6;
    else mg.msg_db = 10.0 * log10(s21_mag / s12_mag);
    if (stab->is_unconditionally_stable) {
        double K = stab->K;
        double mag_linear = (s21_mag/s12_mag) * (K - sqrt(K*K - 1.0));
        mg.mag_db = 10.0 * log10(mag_linear > 0 ? mag_linear : 1e-30);
        mg.g_max_db = mg.mag_db;
        double s11_sq = s->s11_re*s->s11_re + s->s11_im*s->s11_im;
        double denom1 = s11_sq - stab->delta_mag*stab->delta_mag;
        if (fabs(denom1) > 1e-30) {
            double C1_re = s->s11_re - stab->delta_re*s->s22_re + stab->delta_im*s->s22_im;
            double C1_im = s->s11_im - stab->delta_re*s->s22_im - stab->delta_im*s->s22_re;
            mg.gamma_s_opt_re = C1_re / denom1;
            mg.gamma_s_opt_im = C1_im / denom1;
        }
        double s22_sq = s->s22_re*s->s22_re + s->s22_im*s->s22_im;
        double denom2 = s22_sq - stab->delta_mag*stab->delta_mag;
        if (fabs(denom2) > 1e-30) {
            double C2_re = s->s22_re - stab->delta_re*s->s11_re + stab->delta_im*s->s11_im;
            double C2_im = s->s22_im - stab->delta_re*s->s11_im - stab->delta_im*s->s11_re;
            mg.gamma_l_opt_re = C2_re / denom2;
            mg.gamma_l_opt_im = C2_im / denom2;
        }
    } else {
        mg.mag_db = -200.0;
        mg.g_max_db = mg.msg_db;
    }
    return mg;
}

bool is_source_stable(const SMatrix *s, double gs_re, double gs_im) {
    StabilityCircles sc = compute_stability_circles(s);
    double dist = sqrt((gs_re-sc.c_in_re)*(gs_re-sc.c_in_re) + (gs_im-sc.c_in_im)*(gs_im-sc.c_in_im));
    return sc.source_stable_outside ? (dist >= sc.r_in) : (dist <= sc.r_in);
}

bool is_load_stable(const SMatrix *s, double gl_re, double gl_im) {
    StabilityCircles sc = compute_stability_circles(s);
    double dist = sqrt((gl_re-sc.c_out_re)*(gl_re-sc.c_out_re) + (gl_im-sc.c_out_im)*(gl_im-sc.c_out_im));
    return sc.load_stable_outside ? (dist >= sc.r_out) : (dist <= sc.r_out);
}

bool find_most_unstable_point(const StabilitySweep *sweep, double *freq, double *min_k) {
    if (!sweep || sweep->n_points <= 0) return false;
    double k_min = 1e30;
    int idx = -1;
    for (int i = 0; i < sweep->n_points; i++) {
        if (sweep->K_factor[i] < k_min) { k_min = sweep->K_factor[i]; idx = i; }
    }
    if (idx >= 0) { *freq = sweep->freq_hz[idx]; *min_k = k_min; return k_min < 1.0; }
    return false;
}

void estimate_stabilization_resistance(const SMatrix *s, double target_k,
                                        double *r_in, double *r_out, double z0) {
    *r_in = 0.0; *r_out = 0.0;
    RollettStability stab = compute_rollett_stability(s);
    if (stab.K >= target_k) return;
    double reduction = (target_k - stab.K) * 2.0;
    if (reduction > 1.0) reduction = 1.0;
    double gamma_target = reduction / 2.0;
    if (gamma_target >= 1.0) gamma_target = 0.99;
    *r_out = z0 * (1.0 + gamma_target) / (1.0 - gamma_target);
    double s11_mag = sqrt(s->s11_re*s->s11_re + s->s11_im*s->s11_im);
    if (s11_mag > 0.8) *r_in = z0 * 0.5;
}

StabilitySweep *stability_sweep_alloc(int n_points) {
    StabilitySweep *sw = malloc(sizeof(StabilitySweep));
    if (!sw) return NULL;
    memset(sw, 0, sizeof(StabilitySweep));
    sw->n_points = n_points;
    sw->freq_hz = malloc(n_points * sizeof(double));
    sw->K_factor = malloc(n_points * sizeof(double));
    sw->mu_factor = malloc(n_points * sizeof(double));
    sw->delta_mag = malloc(n_points * sizeof(double));
    sw->msg_db = malloc(n_points * sizeof(double));
    sw->mag_db = malloc(n_points * sizeof(double));
    sw->is_stable = malloc(n_points * sizeof(bool));
    return sw;
}

void stability_sweep_free(StabilitySweep *sw) {
    if (!sw) return;
    free(sw->freq_hz); free(sw->K_factor); free(sw->mu_factor);
    free(sw->delta_mag); free(sw->msg_db); free(sw->mag_db);
    free(sw->is_stable); free(sw);
}

/* ============================================================================
 * L5: Additional stability analysis utilities
 * ============================================================================ */

/**
 * @brief Compute the frequency at which K-factor crosses unity
 *
 * L6: K(f) = 1 defines the boundary between stable and
 * potentially unstable operation. Finding this frequency
 * is critical for determining the usable bandwidth.
 *
 * Uses linear interpolation between two frequency points.
 */
double find_k_unity_crossover(double f1, double K1, double f2, double K2) {
    if (fabs(K2 - K1) < 1e-9) return (f1 + f2) / 2.0;
    return f1 + (1.0 - K1) * (f2 - f1) / (K2 - K1);
}

/**
 * @brief Estimate stability improvement from emitter degeneration
 *
 * L6: Adding emitter/source inductance creates series feedback
 * that improves stability at the cost of reduced gain.
 *
 * For an inductor L in the emitter:
 * Modified S11' ~ S11 + j*omega*L*gm/(1+gm*Z0)
 *
 * Typical L = 0.5-2 nH at 2 GHz improves K from 0.8 to 1.2.
 */
double estimate_degeneration_inductance(double K_current, double K_target,
                                         double freq_hz, double gm, double z0) {
    if (K_current >= K_target) return 0.0;
    double delta_K = K_target - K_current;
    double omega = 2.0 * M_PI * freq_hz;
    /* Approximation: delta_K proportional to omega*L*gm */
    double L_est = delta_K / (omega * gm / z0);
    return L_est > 0.0 ? L_est : 0.0;
}

/**
 * @brief Compute the bandwidth over which K > threshold
 *
 * L6: For a stability sweep, determine the frequency range
 * where the amplifier is unconditionally stable (K > Kmin).
 */
typedef struct {
    double f_lower_hz;
    double f_upper_hz;
    double bandwidth_hz;
    bool has_stable_region;
} StableBandwidth;

StableBandwidth compute_stable_bandwidth(const StabilitySweep *sweep,
                                           double K_threshold) {
    StableBandwidth sb;
    memset(&sb, 0, sizeof(sb));
    if (!sweep || sweep->n_points < 2) return sb;

    sb.f_lower_hz = 0.0;
    sb.f_upper_hz = 0.0;
    bool in_band = false;
    double band_start = 0.0, band_end = 0.0;
    double max_bandwidth = 0.0;

    for (int i = 0; i < sweep->n_points; i++) {
        if (sweep->K_factor[i] > K_threshold) {
            if (!in_band) {
                band_start = sweep->freq_hz[i];
                in_band = true;
            }
            band_end = sweep->freq_hz[i];
        } else {
            if (in_band) {
                double bw = band_end - band_start;
                if (bw > max_bandwidth) {
                    max_bandwidth = bw;
                    sb.f_lower_hz = band_start;
                    sb.f_upper_hz = band_end;
                }
                in_band = false;
            }
        }
    }
    if (in_band) {
        double bw = band_end - band_start;
        if (bw > max_bandwidth) {
            max_bandwidth = bw;
            sb.f_lower_hz = band_start;
            sb.f_upper_hz = band_end;
        }
    }
    sb.bandwidth_hz = max_bandwidth;
    sb.has_stable_region = (max_bandwidth > 0.0);
    return sb;
}

/**
 * @brief Check if the device is stable at any passive source impedance
 *
 * L4: A device is unconditionally stable iff the input stability
 * circle lies completely outside the unit Smith chart.
 *
 * Mathematically: |C_in| + R_in < 1 for |S11| < 1
 * and |C_out| + R_out < 1 for |S22| < 1
 */
bool is_stability_circle_outside_smith(const StabilityCircles *sc) {
    if (!sc) return false;
    double c_in_mag = sqrt(sc->c_in_re*sc->c_in_re + sc->c_in_im*sc->c_in_im);
    double c_out_mag = sqrt(sc->c_out_re*sc->c_out_re + sc->c_out_im*sc->c_out_im);
    bool input_ok = (c_in_mag + sc->r_in) < 1.0;
    bool output_ok = (c_out_mag + sc->r_out) < 1.0;
    return input_ok && output_ok;
}

/**
 * @brief Compute the distance from Smith chart center to instability
 *
 * L4: For Edwards-Sinsky: distance = mu^(-1)
 * Smaller distance = closer to oscillation.
 *
 * This geometric interpretation makes mu more intuitive
 * than K-factor for many designers.
 */
double instability_distance_from_center(double mu_factor) {
    if (mu_factor <= 0.0) return 1.0;  /* Entire chart is unstable */
    return 1.0 / mu_factor;
}

/**
 * @brief Compute K-factor at a different bias point using scaling
 *
 * L2: K approximately scales with:
 * K(Ic2) ~ K(Ic1) * (gm2/gm1) for small changes
 *
 * This is an approximation useful for bias sensitivity analysis.
 */
double estimate_k_at_new_bias(double K_ref, double gm_new, double gm_ref) {
    if (gm_ref <= 0.0) return K_ref;
    return K_ref * (gm_new / gm_ref);
}
