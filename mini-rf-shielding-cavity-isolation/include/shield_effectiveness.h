/**
 * @file shield_effectiveness.h
 * @brief Advanced Shielding Effectiveness Models
 *
 * Frequency-dependent SE computation using full-wave methods,
 * multi-layer shield analysis, and near-field corrections.
 *
 * References:
 *   - Schulz, R.B., "Shielding Theory and Practice", IEEE Trans EMC, 1988
 *   - Kunkel, G.M., "Design of Transfer Impedance Test Fixture...", 1979
 *   - Hemming, L.H., "Architectural Electromagnetic Shielding Handbook", 2000
 *
 * Knowledge Mapping:
 *   L3 - Math Structures: Transmission line analogy for multi-layer shields
 *   L5 - Algorithms: Iterative SE computation, multi-layer matrix method
 *   L6 - Canonical Problems: Enclosure SE with apertures, PCB shielding
 *
 * Courses:
 *   MIT 6.630 · Stanford EE247 · Michigan EECS 411 · Illinois ECE 451
 */

#ifndef SHIELD_EFFECTIVENESS_H
#define SHIELD_EFFECTIVENESS_H

#include "rf_shielding.h"

typedef struct {
    shield_material_t material;
    double thickness_mm;
    double spacing_mm;
} shield_layer_t;

typedef struct {
    int    num_layers;
    shield_layer_t layers[5];
    double total_thickness_mm;
    double inter_layer_dielectric_er;
} multilayer_shield_t;

typedef struct {
    double aperture_width_mm;
    double aperture_height_mm;
    double panel_thickness_mm;
    int    num_identical_apertures;
    double aperture_spacing_mm;
} aperture_config_t;

typedef struct {
    double freq_hz;
    double se_total_db;
    double se_plane_wave_db;
    double se_electric_field_db;
    double se_magnetic_field_db;
    double se_aperture_limited_db;
    double se_seam_limited_db;
} shield_se_detailed_t;

double multilayer_se_compute(const multilayer_shield_t *shield,
                              double freq_hz, shield_region_t region,
                              double distance_m);

double aperture_se(const aperture_config_t *aperture,
                    double freq_hz, shield_region_t region);

double seam_leakage_se(double seam_length_m, double seam_resistance_ohm,
                        double freq_hz, double enclosure_dim_m);

int shield_se_detailed_compute(const shield_config_t *config,
                                double freq_hz, shield_region_t region,
                                double distance_m,
                                shield_se_detailed_t *out);

double near_field_electric_se(double freq_hz, double distance_m,
                               double thickness_m, double sigma,
                               double mur);

double near_field_magnetic_se(double freq_hz, double distance_m,
                               double thickness_m, double sigma,
                               double mur);

double aperture_resonance_freq(const aperture_config_t *aperture);

double conductive_gasket_se(double freq_hz, double gasket_conductivity,
                             double gasket_width_mm, double gasket_thickness_mm,
                             double flange_pressure_psi);

int shield_optimize_material(double target_se_db, double freq_hz,
                              shield_region_t region, double max_thickness_mm,
                              shield_material_t *best_material,
                              double *best_thickness_mm, double *best_se_db);

double enclosure_resonance_freq(double width_m, double height_m,
                                 double length_m, int m, int n, int p);

double cable_shield_transfer_impedance(double freq_hz,
                                        double shield_radius_mm,
                                        double shield_thickness_mm,
                                        double shield_conductivity,
                                        double optical_coverage_percent);

double pcb_guard_trace_isolation(double trace_spacing_mm,
                                  double guard_width_mm,
                                  double freq_hz,
                                  double board_er,
                                  double board_thickness_mm);

#endif /* SHIELD_EFFECTIVENESS_H */
