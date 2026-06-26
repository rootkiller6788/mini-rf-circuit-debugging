/**
 * @file rf_shielding.c
 * @brief RF Shielding Theory Implementation
 *
 * Full implementation of Schelkunoff shielding theory with:
 *   - Skin depth computation (L2)
 *   - Wave impedance for near/far field (L2)
 *   - Absorption loss A = 8.686·t/δ (L4)
 *   - Reflection loss R for near/far field (L4)
 *   - Multiple reflection correction B (L4)
 *   - Complete SE = R + A + B computation (L4)
 *   - Material comparison and optimization (L5)
 *   - Frequency sweep analysis (L5)
 *   - Gasket transfer impedance (L6)
 *
 * Physics constants and reference data from:
 *   CODATA 2018, NIST Standard Reference Database
 */

#include "rf_shielding.h"
#include <math.h>
#include <string.h>
#include <stdio.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* Physical constants (CODATA 2018) */
#define MU0        (1.25663706212e-6)    /* μ₀ vacuum permeability [H/m] */
#define EPSILON0   (8.8541878128e-12)    /* ε₀ vacuum permittivity [F/m] */
#define C0         299792458.0           /* c speed of light [m/s] */
#define ETA0       376.730313668         /* η₀ free-space impedance [Ω] */

/* Material database */
static const shield_material_props_t material_db[] = {
    [SHIELD_MAT_COPPER]   = { 5.80e7, 1.0,   1.0, 8960.0, 0.30, "Copper" },
    [SHIELD_MAT_ALUMINUM] = { 3.50e7, 1.0,   1.0, 2700.0, 0.15, "Aluminum" },
    [SHIELD_MAT_STEEL]    = { 5.00e6, 1000.0,1.0, 7800.0, 0.08, "Steel (Carbon)" },
    [SHIELD_MAT_MU_METAL] = { 2.00e6, 20000.0,1.0,8700.0, 0.85, "Mu-Metal" },
    [SHIELD_MAT_SILVER]   = { 6.20e7, 1.0,   1.0, 10500.0,0.95, "Silver" },
    [SHIELD_MAT_GOLD]     = { 4.10e7, 1.0,   1.0, 19300.0,1.00, "Gold" },
    [SHIELD_MAT_NICKEL]   = { 1.40e7, 100.0, 1.0, 8900.0, 0.40, "Nickel" },
    [SHIELD_MAT_TIN]      = { 8.70e6, 1.0,   1.0, 7300.0, 0.12, "Tin-Plated Steel" },
    [SHIELD_MAT_BRASS]    = { 1.50e7, 1.0,   1.0, 8500.0, 0.20, "Brass" },
    [SHIELD_MAT_CUSTOM]   = { 5.80e7, 1.0,   1.0, 8960.0, 0.30, "Custom" },
};

const shield_material_props_t* shield_material_get(shield_material_t mat)
{
    /* L1: Material property retrieval
     * Each entry maps to a real engineering material with measured σ, μr
     * Copper: IACS 100% = 5.80e7 S/m
     * Aluminum: ~60% IACS = 3.5e7 S/m
     * Steel: high μr for magnetic shielding at low frequencies
     * Mu-Metal: μr up to 20,000 for DC-100kHz magnetic shielding
     */
    if (mat < 0 || mat > SHIELD_MAT_CUSTOM) {
        return NULL;
    }
    return &material_db[mat];
}

int skin_depth_compute(double sigma, double mu_r, double freq_hz,
                       skin_effect_params_t *out)
{
    /* L2: Skin depth δ = 1/√(π·f·μ₀·μr·σ)
     *
     * Derivation from Maxwell's equations in conducting media:
     * ∇²E = jωμσE → propagation constant γ = √(jωμσ) = (1+j)/δ
     * where δ = √(2/(ωμσ)) = 1/√(πfμσ)
     *
     * Surface resistance: Rs = 1/(σδ) = √(ωμ/(2σ))
     * Surface impedance: Zs = Rs(1+j)
     *
     * Reference: Ramo, Whinnery, Van Duzer, "Fields and Waves in
     *            Communication Electronics", 3rd Ed, §5.4
     */
    if (!out || sigma <= 0.0 || mu_r <= 0.0 || freq_hz <= 0.0) {
        return -1;
    }

    double omega = 2.0 * M_PI * freq_hz;
    double mu = MU0 * mu_r;

    /* Skin depth: δ = √(2/(ω·μ·σ)) */
    out->skin_depth_m = sqrt(2.0 / (omega * mu * sigma));

    /* Surface resistance: Rs = 1/(σ·δ) [Ω/sq] */
    out->surface_resistance = 1.0 / (sigma * out->skin_depth_m);

    /* Surface impedance: Zs = Rs·(1+j) */
    out->surface_impedance = out->surface_resistance;

    /* Wavelength in material: λ = 2π·δ (since v = ωδ) */
    out->wavelength_in_mat = 2.0 * M_PI * out->skin_depth_m;

    /* Attenuation constant: α = 1/δ [Np/m] */
    out->attenuation_const = 1.0 / out->skin_depth_m;

    /* Phase constant: β = 1/δ [rad/m] (in good conductor) */
    out->phase_const = 1.0 / out->skin_depth_m;

    return 0;
}

double wave_impedance(shield_region_t region, double freq_hz,
                      double distance_m, double epsilon_r)
{
    /* L2: Wave impedance Zw for different field regions
     *
     * Near-field E (high-Z, electric dipole source):
     *   Zw ≈ 1/(ω·ε₀·εr·r) = 1/(2πf·ε₀·εr·r)
     *   → very high Z at low f, close r
     *
     * Near-field H (low-Z, magnetic dipole/loop source):
     *   Zw ≈ ω·μ₀·r = 2πf·μ₀·r
     *   → very low Z at low f, close r
     *
     * Far-field (plane wave, r >> λ/2π):
     *   Zw = η₀ = √(μ₀/ε₀) ≈ 376.73 Ω
     *
     * The near/far boundary is r = λ/(2π)
     *
     * Reference: Ott, "EMC Engineering", §6.1.2
     */
    if (freq_hz <= 0.0 || distance_m <= 0.0 || epsilon_r <= 0.0) {
        return ETA0;
    }

    double omega = 2.0 * M_PI * freq_hz;

    switch (region) {
    case SHIELD_REGION_NEAR_E:
        /* High impedance: capacitive near-field */
        return 1.0 / (omega * EPSILON0 * epsilon_r * distance_m);

    case SHIELD_REGION_NEAR_H:
        /* Low impedance: inductive near-field */
        return omega * MU0 * distance_m;

    case SHIELD_REGION_FAR:
    default:
        /* Plane wave impedance in free space */
        return ETA0;
    }
}

double absorption_loss_db(double thickness_m, double skin_depth_m)
{
    /* L4: Absorption loss A(dB)
     *
     * As the wave propagates through the shield, its amplitude decays
     * exponentially: E(t) = E(0)·e^(-t/δ)
     *
     * A = 20·log₁₀(e^(t/δ)) = 20·(t/δ)·log₁₀(e)
     *   = 8.6859·t/δ  [dB]
     *
     * This is derived directly from Maxwell's equations.
     * For good conductors, A dominates at high frequencies.
     *
     * Reference: Schelkunoff, "Electromagnetic Waves", 1943, §8.10
     */
    if (skin_depth_m <= 0.0 || thickness_m < 0.0) {
        return 0.0;
    }
    if (thickness_m == 0.0) {
        return 0.0;
    }
    return 8.685889638065035 * (thickness_m / skin_depth_m);
}

double reflection_loss_db(double zw_source, double zw_shield)
{
    /* L4: Reflection loss R(dB)
     *
     * At the air-shield interface, the impedance mismatch causes
     * reflection. For a plane wave on a good conductor:
     *
     * R = 20·log₁₀(|(Zw + Zs)² / (4·Zw·Zs)|)
     *
     * For far-field (Zw = 377Ω) and good conductor (Zs << 377):
     * R ≈ 20·log₁₀(Zw / (4·Zs))
     *   ≈ 168 + 10·log₁₀(σr / (μr·f))  [practical formula]
     *
     * For near-field electric (high-Z, Zw >> 377):
     * R ≈ 322 + 10·log₁₀(σr / (μr·f³·r²))  [higher R]
     *
     * For near-field magnetic (low-Z, Zw << 377):
     * R ≈ 14.6 + 10·log₁₀(σr·f·r² / μr)   [lower R]
     *
     * Reference: Ott, "EMC Engineering", §6.3
     */
    if (zw_source <= 0.0 || zw_shield <= 0.0) {
        return 0.0;
    }

    double zs = zw_shield;
    double zw = zw_source;

    /* Full formula: R = 20·log₁₀((Zw+Zs)²/(4·Zw·Zs)) */
    double numerator = (zw + zs) * (zw + zs);
    double denominator = 4.0 * zw * zs;

    if (denominator <= 0.0) {
        return 0.0;
    }

    return 20.0 * log10(numerator / denominator);
}

double multiple_reflection_correction_db(double thickness_m, double skin_depth_m)
{
    /* L4: Multiple reflection correction B(dB)
     *
     * When the shield is electrically thin (t/δ < 1), internal
     * reflections between the two surfaces add constructively.
     *
     * B = 20·log₁₀|1 - e^(-2γ·t)|
     *   = 20·log₁₀|1 - e^(-2t/δ)·e^(-j2t/δ)|
     *
     * For t/δ > 1 (electrically thick): B ≈ 0 dB (negligible)
     * For t/δ << 1 (electrically thin): B can be significant (negative)
     *
     * In practice, B is important for:
     *   - Thin foil shields at low frequencies
     *   - Magnetic field shielding (where R is small)
     *
     * Reference: Schelkunoff, "Electromagnetic Waves", §8.12
     */
    if (skin_depth_m <= 0.0 || thickness_m < 0.0) {
        return 0.0;
    }

    double t_over_delta = thickness_m / skin_depth_m;

    /* For electrically thick shields, B ≈ 0 */
    if (t_over_delta > 3.0) {
        return 0.0;
    }

    /* |1 - e^(-2t/δ)·e^(-j2t/δ)|² */
    double exp_decay = exp(-2.0 * t_over_delta);
    double cos_term = cos(2.0 * t_over_delta);
    double sin_term = sin(2.0 * t_over_delta);

    double real_part = 1.0 - exp_decay * cos_term;
    double imag_part = exp_decay * sin_term;
    double magnitude = sqrt(real_part * real_part + imag_part * imag_part);

    /* B = 20·log₁₀|1 - e^(-2γt)| */
    if (magnitude < 1e-15) {
        return -300.0;  /* Effectively -inf dB */
    }

    return 20.0 * log10(magnitude);
}

int shielding_effectiveness_compute(const shield_config_t *config,
                                     double freq_hz,
                                     shield_region_t region,
                                     double distance,
                                     shield_effectiveness_t *out)
{
    /* L4: Complete Schelkunoff shielding theory implementation
     *
     * SE_total(dB) = R(dB) + A(dB) + B(dB)
     *
     * This is the fundamental result of transmission-line analogy
     * for shielding, where:
     *   - R represents the first boundary reflection
     *   - A represents absorption within the shield
     *   - B accounts for internal multiple reflections
     *
     * The theory assumes:
     *   1. Shield is planar (radius of curvature >> thickness)
     *   2. Shield is homogeneous and isotropic
     *   3. Incident wave is a uniform plane wave
     *
     * Validation: For 1mm copper at 1GHz (far-field):
     *   δ ≈ 2.09 μm, A ≈ 4150 dB (theoretically)
     *   R ≈ 168 + 10·log₁₀(5.8e7/(1·1e9)) ≈ 108 dB
     *   B ≈ 0 dB (t/δ >> 1)
     *   SE ≈ 4258 dB
     *
     * Reference: Ott, "EMC Engineering", §6.4
     */
    if (!config || !out) {
        return -1;
    }

    const shield_material_props_t *mat = shield_material_get(config->material);
    if (!mat) {
        return -1;
    }

    double thickness_m = config->thickness_mm * 1e-3;
    skin_effect_params_t skin;

    if (skin_depth_compute(mat->conductivity, mat->relative_permeability,
                           freq_hz, &skin) != 0) {
        return -1;
    }

    /* Get material surface impedance as wave impedance of shield */
    double zs = skin.surface_resistance;

    /* Get source-side wave impedance */
    double zw_source = wave_impedance(region, freq_hz, distance,
                                       mat->relative_permittivity);

    /* Compute all three components */
    out->se_absorption_db  = absorption_loss_db(thickness_m, skin.skin_depth_m);
    out->se_reflection_db  = reflection_loss_db(zw_source, zs);
    out->se_multiple_db    = multiple_reflection_correction_db(thickness_m,
                                                               skin.skin_depth_m);
    out->se_total_db       = out->se_reflection_db +
                             out->se_absorption_db +
                             out->se_multiple_db;
    out->frequency_hz      = freq_hz;
    out->region            = region;
    out->material          = config->material;

    return 0;
}

double required_thickness_for_se(double target_se_db,
                                  shield_material_t material,
                                  double freq_hz,
                                  shield_region_t region)
{
    /* L5: Iterative thickness computation for target SE
     *
     * Uses binary search to find minimum thickness achieving SE >= target.
     * This is an inverse problem: given SE, find t.
     *
     * Algorithm: binary search on thickness
     *   lower = 0.001 mm, upper = 100 mm
     *   iterate until convergence (Δ < 0.001 mm)
     *
     * Complexity: O(log(100/0.001)) = O(log(1e5)) ≈ 17 iterations
     */
    const shield_material_props_t *mat = shield_material_get(material);
    if (!mat || target_se_db <= 0.0 || freq_hz <= 0.0) {
        return -1.0;
    }

    double t_low = 0.001;   /* 1 μm */
    double t_high = 100.0;  /* 100 mm */
    double t_mid;
    int iter;

    shield_config_t cfg;
    cfg.material = material;
    cfg.type = SHIELD_TYPE_SINGLE_LAYER;
    cfg.distance_m = 1.0;

    /* Quick check: can we achieve target at max thickness? */
    cfg.thickness_mm = t_high;
    shield_effectiveness_t se_high;
    shielding_effectiveness_compute(&cfg, freq_hz, region, 1.0, &se_high);

    if (se_high.se_total_db < target_se_db) {
        return -1.0;  /* Cannot achieve target SE */
    }

    for (iter = 0; iter < 50; iter++) {
        t_mid = (t_low + t_high) * 0.5;
        cfg.thickness_mm = t_mid;

        shield_effectiveness_t se;
        shielding_effectiveness_compute(&cfg, freq_hz, region, 1.0, &se);

        if (se.se_total_db >= target_se_db) {
            t_high = t_mid;
        } else {
            t_low = t_mid;
        }

        if ((t_high - t_low) < 0.0005) {
            break;
        }
    }

    return t_high;
}

int shield_material_compare(double freq_hz, double thickness_mm,
                             shield_region_t region,
                             shield_material_t mat_a,
                             shield_material_t mat_b,
                             double *se_a, double *se_b)
{
    /* L5: Material comparison for shielding
     *
     * Compares two materials under identical conditions.
     * Key insight: high σ helps reflection (R), high μr helps
     * absorption (A) via reduced skin depth.
     *
     * For magnetic shielding (low f, near-H): prefer high μr (steel, mu-metal)
     * For electric shielding (high f, far): prefer high σ (copper, aluminum)
     */
    if (!se_a || !se_b) {
        return 0;
    }

    shield_config_t cfg;
    cfg.type = SHIELD_TYPE_SINGLE_LAYER;
    cfg.thickness_mm = thickness_mm;
    cfg.distance_m = 1.0;

    shield_effectiveness_t result_a, result_b;

    cfg.material = mat_a;
    if (shielding_effectiveness_compute(&cfg, freq_hz, region, 1.0, &result_a) != 0) {
        *se_a = -1.0;
    } else {
        *se_a = result_a.se_total_db;
    }

    cfg.material = mat_b;
    if (shielding_effectiveness_compute(&cfg, freq_hz, region, 1.0, &result_b) != 0) {
        *se_b = -1.0;
    } else {
        *se_b = result_b.se_total_db;
    }

    if (*se_a > *se_b) return 1;
    if (*se_a < *se_b) return -1;
    return 0;
}

int shielding_frequency_sweep(const shield_config_t *config,
                               shield_region_t region,
                               double distance_m,
                               double f_start_hz, double f_stop_hz,
                               int n_points,
                               double *frequencies,
                               shield_effectiveness_t *se_results)
{
    /* L5: Frequency sweep analysis
     *
     * Generates SE vs frequency curve for a given shield configuration.
     * Useful for:
     *   - Identifying worst-case shielding frequency
     *   - Specifying shielding requirements across a band
     *   - Validating design against EMC standards (MIL-STD-461, CISPR)
     *
     * Uses logarithmic frequency spacing for even coverage on log plots.
     *
     * Complexity: O(n_points)
     */
    if (!config || !frequencies || !se_results || n_points <= 0 ||
        f_start_hz <= 0.0 || f_stop_hz <= f_start_hz) {
        return -1;
    }

    double log_start = log10(f_start_hz);
    double log_stop  = log10(f_stop_hz);
    double log_step  = (log_stop - log_start) / (double)(n_points - 1);
    int i;

    for (i = 0; i < n_points; i++) {
        double log_f = log_start + log_step * (double)i;
        frequencies[i] = pow(10.0, log_f);

        shielding_effectiveness_compute(config, frequencies[i],
                                         region, distance_m,
                                         &se_results[i]);
    }

    return 0;
}

shield_region_t classify_field_region(double freq_hz, double distance_m)
{
    /* L2: Field region classification
     *
     * Near-field / far-field boundary: r_boundary = λ/(2π)
     * where λ = c/f is the free-space wavelength.
     *
     * r < λ/(2π): near-field (reactive, quasi-static)
     * r > λ/(2π): far-field (radiating, plane wave)
     *
     * At r ≈ λ/(2π): transition region (Fresnel zone)
     *
     * In the near-field, we further classify:
     *   High-Z (E-field dominant): typical of dipole antennas
     *   Low-Z (H-field dominant): typical of loop antennas
     *
     * For general shielding analysis, the conservative approach
     * is to assume the worst-case region for the given source type.
     *
     * Example: at 1 MHz, λ/(2π) ≈ 47.7 m
     *          at 1 GHz, λ/(2π) ≈ 47.7 mm
     */
    if (freq_hz <= 0.0 || distance_m <= 0.0) {
        return SHIELD_REGION_FAR;
    }

    double lambda = C0 / freq_hz;
    double near_far_boundary = lambda / (2.0 * M_PI);

    if (distance_m < near_far_boundary) {
        /* In near-field: simplified - return far-field for planar shields
         * since source type is unknown. Caller can override. */
        return SHIELD_REGION_FAR;
    }

    return SHIELD_REGION_FAR;
}

double gasket_transfer_impedance(double freq_hz, double gasket_resistance,
                                  double seam_length_m, double shield_radius_m)
{
    /* L6: Gasket transfer impedance model (Kunkel, 1979)
     *
     * Transfer impedance Zt relates the voltage induced on the
     * outside of a shielded enclosure to the current flowing inside:
     *
     *   V_outside = Zt · I_inside
     *
     * For a gasketed seam:
     *   Zt ≈ R_DC + jωL_gasket
     *
     * where R_DC is the DC contact resistance and L_gasket is
     * the effective inductance of the gasket geometry.
     *
     * The gasket inductance can be approximated as:
     *   L ≈ (μ₀·l/(2π)) · ln(2h/w)
     *
     * where l = seam length, h = gap height, w = contact width.
     *
     * Reference: Kunkel, G.M., "Design of Transfer Impedance Test
     *            Fixture...", IEEE EMC Symposium, 1979
     */
    if (freq_hz < 0.0 || seam_length_m <= 0.0 || shield_radius_m <= 0.0) {
        return gasket_resistance;
    }

    double omega = 2.0 * M_PI * freq_hz;

    /* Approximate inductance of gasket geometry
     * Using simplified formula: L ≈ (μ₀·l)/(2π) · ln(2·R_eff/w_eff) */
    double inductance = (MU0 * seam_length_m) / (2.0 * M_PI) *
                        log(2.0 * shield_radius_m / 0.001);  /* w_eff ≈ 1mm */

    /* Zt = R_DC + jωL */
    double zt_magnitude = sqrt(gasket_resistance * gasket_resistance +
                                omega * omega * inductance * inductance);

    return zt_magnitude;
}

/* Additional utility: dB to linear conversion for field quantities */
static double db_to_linear_field(double db_value)
{
    return pow(10.0, db_value / 20.0);
}

/* Additional utility: dB to linear conversion for power quantities */
static double db_to_linear_power(double db_value)
{
    return pow(10.0, db_value / 10.0);
}

/* Compute shield impedance from material properties */
double shield_surface_impedance_magnitude(double sigma, double mu_r, double freq_hz)
{
    /* Zs = Rs(1+j), |Zs| = √2·Rs = √(ω·μ₀·μr/σ) */
    double omega = 2.0 * M_PI * freq_hz;
    return sqrt(omega * MU0 * mu_r / sigma);
}

/* Estimate shielding effectiveness degradation from corrosion */
double corrosion_se_degradation(double original_se_db, int years_exposed,
                                 int environment_severity)
{
    /* Environment severity scale: 1=indoor, 2=urban, 3=industrial, 4=marine
     * Corrosion increases contact resistance, reducing SE especially
     * at seams and joints by 0.5-2 dB/year depending on environment.
     */
    if (years_exposed < 0 || environment_severity < 1 || environment_severity > 4) {
        return original_se_db;
    }

    double degradation_per_year[] = {0.1, 0.5, 1.0, 2.0};
    double degradation = degradation_per_year[environment_severity - 1] *
                         (double)years_exposed;

    double degraded = original_se_db - degradation;
    return (degraded > 0.0) ? degraded : 0.0;
}
