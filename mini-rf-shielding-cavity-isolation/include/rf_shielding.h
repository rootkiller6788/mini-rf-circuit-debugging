/**
 * @file rf_shielding.h
 * @brief RF Shielding Theory and Computation
 *
 * Electromagnetic shielding for radio frequency and microwave circuits.
 * Based on Schelkunoff's shielding theory and the transmission line analogy
 * for plane wave shielding.
 *
 * References:
 *   - Ott, H.W., "Electromagnetic Compatibility Engineering", Wiley, 2009
 *   - Paul, C.R., "Introduction to Electromagnetic Compatibility", Wiley, 2006
 *   - Schelkunoff, S.A., "Electromagnetic Waves", Van Nostrand, 1943
 *
 * Knowledge Mapping:
 *   L1 - Definitions: shielding effectiveness, skin depth, wave impedance
 *   L2 - Core Concepts: near-field/far-field, reflection/absorption loss
 *   L3 - Math Structures: Maxwell equations in conducting media
 *   L4 - Fundamental Laws: Schelkunoff shielding theory
 *
 * Courses:
 *   MIT 6.630 EM Waves · Stanford EE247 · Berkeley EE117
 *   Illinois ECE 451 · Michigan EECS 411 · Georgia Tech ECE 6350
 */

#ifndef RF_SHIELDING_H
#define RF_SHIELDING_H

#include <stddef.h>
#include <complex.h>

/* =========================================================================
 * L1: Core Definitions - Material Properties, Shielding Types
 * ========================================================================= */

/** Conductor material type for shielding */
typedef enum {
    SHIELD_MAT_COPPER = 0,
    SHIELD_MAT_ALUMINUM,
    SHIELD_MAT_STEEL,
    SHIELD_MAT_MU_METAL,
    SHIELD_MAT_SILVER,
    SHIELD_MAT_GOLD,
    SHIELD_MAT_NICKEL,
    SHIELD_MAT_TIN,
    SHIELD_MAT_BRASS,
    SHIELD_MAT_CUSTOM
} shield_material_t;

/** Shielding region type (distance-dependent wave impedance) */
typedef enum {
    SHIELD_REGION_NEAR_E,
    SHIELD_REGION_NEAR_H,
    SHIELD_REGION_FAR
} shield_region_t;

/** Shielding structure types */
typedef enum {
    SHIELD_TYPE_SINGLE_LAYER,
    SHIELD_TYPE_DOUBLE_LAYER,
    SHIELD_TYPE_MULTI_LAYER,
    SHIELD_TYPE_BRAIDED,
    SHIELD_TYPE_PERFORATED,
    SHIELD_TYPE_CONDUCTIVE_COAT
} shield_type_t;

/** Shielding effectiveness component flags */
typedef enum {
    SE_COMPONENT_ABSORPTION  = (1 << 0),
    SE_COMPONENT_REFLECTION  = (1 << 1),
    SE_COMPONENT_MULTIPLE    = (1 << 2),
    SE_COMPONENT_ALL         = (0x07)
} se_component_t;

/**
 * @brief Material electromagnetic properties
 */
typedef struct {
    double conductivity;
    double relative_permeability;
    double relative_permittivity;
    double density;
    double cost_factor;
    const char *name;
} shield_material_props_t;

/**
 * @brief Shielding effectiveness (SE) result
 * SE = R + A + B (all in dB)
 */
typedef struct {
    double se_total_db;
    double se_reflection_db;
    double se_absorption_db;
    double se_multiple_db;
    double frequency_hz;
    shield_region_t region;
    shield_material_t material;
} shield_effectiveness_t;

/**
 * @brief Skin depth calculation parameters
 * δ = 1/√(π·f·μ·σ) = √(2/(ω·μ·σ))
 */
typedef struct {
    double skin_depth_m;
    double surface_resistance;
    double surface_impedance;
    double wavelength_in_mat;
    double attenuation_const;
    double phase_const;
} skin_effect_params_t;

/**
 * @brief Shielding configuration for full analysis
 */
typedef struct {
    shield_type_t type;
    shield_material_t material;
    double thickness_mm;
    double distance_m;
    double aperture_diam_mm;
    int    num_apertures;
    double seam_length_m;
    double contact_resistance;
} shield_config_t;

/* L2-L4: Shielding Functions */

const shield_material_props_t* shield_material_get(shield_material_t mat);
int skin_depth_compute(double sigma, double mu_r, double freq_hz,
                       skin_effect_params_t *out);
double wave_impedance(shield_region_t region, double freq_hz,
                      double distance_m, double epsilon_r);
double absorption_loss_db(double thickness_m, double skin_depth_m);
double reflection_loss_db(double zw_source, double zw_shield);
double multiple_reflection_correction_db(double thickness_m, double skin_depth_m);
int shielding_effectiveness_compute(const shield_config_t *config,
                                     double freq_hz,
                                     shield_region_t region,
                                     double distance,
                                     shield_effectiveness_t *out);
double required_thickness_for_se(double target_se_db,
                                  shield_material_t material,
                                  double freq_hz,
                                  shield_region_t region);
int shield_material_compare(double freq_hz, double thickness_mm,
                             shield_region_t region,
                             shield_material_t mat_a,
                             shield_material_t mat_b,
                             double *se_a, double *se_b);
int shielding_frequency_sweep(const shield_config_t *config,
                               shield_region_t region,
                               double distance_m,
                               double f_start_hz, double f_stop_hz,
                               int n_points,
                               double *frequencies,
                               shield_effectiveness_t *se_results);
shield_region_t classify_field_region(double freq_hz, double distance_m);
double gasket_transfer_impedance(double freq_hz, double gasket_resistance,
                                  double seam_length_m, double shield_radius_m);

#endif /* RF_SHIELDING_H */
