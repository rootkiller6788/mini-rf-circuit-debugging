/**
 * @file stability_factors.h
 * @brief RF amplifier stability factor definitions and API
 *
 * Covers L1-L4: Rollett K-factor, Stern stability, mu-factor,
 * stability circles, and two-port network stability theory.
 *
 * @section L4_Theorems Level 4 - Fundamental Laws
 * - Rollett Stability Criterion: K > 1 and |Delta| < 1 for unconditional stability
 * - Stern Stability Factor: mu > 1 iff unconditionally stable
 * - Edwards-Sinsky mu-factor: single geometric metric for stability
 * - Barkhausen Criterion: loop gain = 1 angle 0 for oscillation
 *
 * @section course_mapping
 * - Stanford EE359: Wireless - PA stability
 * - Berkeley EE142: RF circuit design - stability analysis
 */
#ifndef STABILITY_FACTORS_H
#define STABILITY_FACTORS_H

#include "bias_types.h"

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief Rollett stability K-factor
 *
 * L4: Rollett (1962) proved a two-port is unconditionally stable iff:
 *   K = (1 - |S11|^2 - |S22|^2 + |Delta|^2) / (2 * |S12 * S21|) > 1
 *   AND |Delta| < 1, where Delta = S11*S22 - S12*S21
 */
typedef struct {
    double K;              /**< Rollett K-factor (dimensionless) */
    double delta_mag;      /**< |Delta| = |S11*S22 - S12*S21| */
    double delta_re;       /**< Re(Delta) */
    double delta_im;       /**< Im(Delta) */
    double B1;             /**< B1 = 1 + |S11|^2 - |S22|^2 - |Delta|^2 */
    double B2;             /**< B2 = 1 + |S22|^2 - |S11|^2 - |Delta|^2 */
    StabilityClass classification;
    bool is_unconditionally_stable;
} RollettStability;

/**
 * @brief Stern stability mu-factor
 *
 * L4: Stern (1966): mu = (1 - |S11|^2) / (|S22 - Delta*conj(S11)| + |S12*S21|)
 * mu > 1 is necessary and sufficient for unconditional stability.
 */
typedef struct {
    double mu;             /**< Stern mu-factor */
    double mu_prime;       /**< mu with ports swapped */
    StabilityClass classification;
    bool is_stable;
} SternStability;

/**
 * @brief Edwards-Sinsky mu-factor (single-parameter stability)
 *
 * L4: Edwards & Sinsky (1992): mu_es = (1 - |S11|^2) /
 *   (|S22 - conj(S11)*Delta| + |S21*S12|)
 * The larger of mu_es and mu_es_prime must exceed 1 for stability.
 */
typedef struct {
    double mu_es;
    double mu_es_prime;
    double stability_margin_db;
    StabilityClass classification;
} EdwardsSinskyStability;

/**
 * @brief Stability circles on the Smith chart
 *
 * L2: For potentially unstable device, stability circles define
 * boundary between stable and unstable regions.
 * Input circle: |Gamma_S - C_in| = R_in
 * Output circle: |Gamma_L - C_out| = R_out
 */
typedef struct {
    double c_in_re, c_in_im, r_in;
    double c_out_re, c_out_im, r_out;
    bool source_stable_outside;
    bool load_stable_outside;
} StabilityCircles;

/**
 * @brief Maximum available/stable gain
 *
 * L6: MSG = |S21|/|S12| (K<1)
 * MAG = |S21/S12| * (K - sqrt(K^2 - 1)) (K>1)
 */
typedef struct {
    double mag_db, msg_db, g_max_db;
    double gamma_s_opt_re, gamma_s_opt_im;
    double gamma_l_opt_re, gamma_l_opt_im;
} MaxGain;

/**
 * @brief Frequency sweep of stability parameters
 */
typedef struct {
    int n_points;
    double *freq_hz;
    double *K_factor;
    double *mu_factor;
    double *delta_mag;
    double *msg_db;
    double *mag_db;
    double min_stable_freq;
    bool *is_stable;
} StabilitySweep;

/* API */
RollettStability compute_rollett_stability(const SMatrix *s);
SternStability compute_stern_stability(const SMatrix *s);
EdwardsSinskyStability compute_edwards_sinsky_stability(const SMatrix *s);
StabilityCircles compute_stability_circles(const SMatrix *s);
MaxGain compute_max_gain(const SMatrix *s, const RollettStability *stab);
bool is_source_stable(const SMatrix *s, double gs_re, double gs_im);
bool is_load_stable(const SMatrix *s, double gl_re, double gl_im);
bool find_most_unstable_point(const StabilitySweep *sweep,
                               double *freq_unstable, double *min_k);
void estimate_stabilization_resistance(const SMatrix *s, double target_k,
                                        double *r_in, double *r_out, double z0);
StabilitySweep *stability_sweep_alloc(int n_points);
void stability_sweep_free(StabilitySweep *sweep);

#ifdef __cplusplus
}
#endif

#endif /* STABILITY_FACTORS_H */
