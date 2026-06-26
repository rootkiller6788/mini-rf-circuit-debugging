/**
 * @file rf_leakage.h
 * @brief RF Leakage, Aperture Radiation, and Seam Transfer Impedance
 *
 * Analysis of electromagnetic leakage through apertures, seams, joints,
 * and cable penetrations in shielded enclosures.
 *
 * References:
 *   - Mendez, H.A., "Shielding Theory of Enclosures with Apertures",
 *     IEEE Trans EMC, 1978
 *   - Robinson, M.P., "Analytical Formulation for the Shielding
 *     Effectiveness of Enclosures with Apertures", IEEE Trans EMC, 1998
 *   - Belokour, I., "Shielding Effectiveness Estimation...",
 *     IEEE EMC Symposium, 2002
 *
 * Knowledge Mapping:
 *   L3 - Math Structures: Bethe's small aperture theory, Babinet's principle
 *   L4 - Fundamental Laws: Bethe-Bouwkamp aperture coupling
 *   L5 - Algorithms: Robinson's TLM-based analytical method
 *   L6 - Canonical Problems: Enclosure with front-panel aperture
 *
 * Courses:
 *   MIT 6.630 · Berkeley EE117 · Illinois ECE 451 · Georgia Tech ECE 6350
 */

#ifndef RF_LEAKAGE_H
#define RF_LEAKAGE_H

#include "rf_shielding.h"

typedef enum {
    APERTURE_SHAPE_RECTANGULAR = 0,
    APERTURE_SHAPE_CIRCULAR,
    APERTURE_SHAPE_ELLIPTICAL,
    APERTURE_SHAPE_SLOT_NARROW,
    APERTURE_SHAPE_HONEYCOMB,
    APERTURE_SHAPE_ARRAY
} aperture_shape_t;

typedef struct {
    aperture_shape_t shape;
    double width_mm;
    double height_mm;
    double radius_mm;
    double panel_thickness_mm;
    double waveguide_below_cutoff_atten_db;
    int    is_honeycomb;
    double honeycomb_cell_size_mm;
} aperture_geom_t;

typedef struct {
    aperture_geom_t geom;
    double polarizability_electric;
    double polarizability_magnetic_x;
    double polarizability_magnetic_y;
    double equivalent_dipole_moment;
} aperture_model_t;

typedef struct {
    double length_m;
    double width_mm;
    double contact_resistance_ohm;
    double screw_spacing_mm;
    double gasket_conductivity;
    double gasket_compression_percent;
} seam_config_t;

typedef struct {
    double freq_hz;
    double leakage_power_dbm;
    double radiation_resistance_ohm;
    double effective_aperture_m2;
    double directivity_dbi;
    double polarization_mismatch_db;
} leakage_radiation_t;

int aperture_polarizability_compute(const aperture_geom_t *geom,
                                     aperture_model_t *model);

double aperture_radiation_efficiency(const aperture_model_t *model,
                                      double freq_hz);

double bethe_aperture_coupling_db(const aperture_model_t *model,
                                   double freq_hz,
                                   double incident_field_vpm,
                                   shield_region_t region,
                                   double distance_m);

double waveguide_below_cutoff_attenuation(const aperture_geom_t *geom,
                                           double freq_hz);

int robinson_enclosure_se(const aperture_geom_t *aperture,
                           double enclosure_width_m,
                           double enclosure_height_m,
                           double enclosure_depth_m,
                           double observation_x_m,
                           double observation_y_m,
                           double observation_z_m,
                           double freq_hz,
                           double *se_electric_db,
                           double *se_magnetic_db);

double seam_leakage_power(const seam_config_t *seam,
                           double freq_hz,
                           double incident_field_dbm,
                           double enclosure_volume_m3);

double gasket_shielding_effectiveness(const seam_config_t *seam,
                                       double freq_hz);

int honeycomb_waveguide_attenuation(double cell_diameter_mm,
                                     double depth_mm,
                                     double freq_hz,
                                     double *attenuation_db);

double cable_penetration_leakage(double freq_hz,
                                  double cable_diameter_mm,
                                  double penetration_hole_mm,
                                  double shield_contact_ohm);

double enclosure_q_from_leakage(double enclosure_volume_m3,
                                 double total_aperture_area_m2,
                                 double freq_hz);

int leak_detection_sensitivity(double leakage_power_dbm,
                                double receiver_sensitivity_dbm,
                                double antenna_gain_dbi,
                                double *max_detection_distance_m);

#endif /* RF_LEAKAGE_H */
