/**
 * @file rf_cavity_modes.h
 * @brief Cavity Mode Enumeration, Classification, and Degeneracy Analysis
 *
 * Complete mode analysis for rectangular, cylindrical, and spherical
 * cavities. Mode degeneracy detection, mode chart generation, and
 * spurious mode identification for filter design.
 *
 * References:
 *   - Matthaei, G.L., "Microwave Filters, Impedance-Matching Networks,
 *     and Coupling Structures", Artech House, 1980
 *   - Cameron, R.J., "Microwave Filters for Communication Systems",
 *     2nd Ed, Wiley, 2018
 *
 * Knowledge Mapping:
 *   L3 - Math Structures: Bessel functions, associated Legendre polynomials
 *   L5 - Algorithms: Mode search/sort, degeneracy detection
 *   L6 - Canonical Problems: Multi-mode cavity filters
 *
 * Courses:
 *   Stanford EE247 · Michigan EECS 411 · Georgia Tech ECE 6350
 */

#ifndef RF_CAVITY_MODES_H
#define RF_CAVITY_MODES_H

#include "cavity_resonator.h"

typedef struct {
    cavity_mode_indices_t *modes;
    int num_modes;
    double cavity_volume_m3;
    double freq_min_hz;
    double freq_max_hz;
} cavity_mode_spectrum_t;

typedef struct {
    cavity_mode_indices_t mode_a;
    cavity_mode_indices_t mode_b;
    double freq_a_hz;
    double freq_b_hz;
    double freq_separation_hz;
    int is_overlapping;
} mode_overlap_t;

typedef struct {
    double freq_hz;
    double mode_density_per_ghz;
    double avg_spacing_hz;
    int    num_modes_in_bw;
} mode_density_t;

int cavity_mode_spectrum_generate(const cavity_spec_t *spec,
                                   double freq_min_hz, double freq_max_hz,
                                   cavity_mode_spectrum_t *spectrum);

void cavity_mode_spectrum_free(cavity_mode_spectrum_t *spectrum);

int mode_degeneracy_check(const cavity_spec_t *spec,
                           const cavity_mode_indices_t *mode,
                           cavity_mode_indices_t *degenerate_modes,
                           int max_degenerate, int *num_degenerate);

int mode_overlap_analyze(const cavity_mode_spectrum_t *spectrum,
                          double bandwidth_3db_hz,
                          mode_overlap_t *overlaps,
                          int max_overlaps, int *num_overlaps);

mode_density_t mode_density_compute(const cavity_mode_spectrum_t *spectrum,
                                     double center_freq_hz,
                                     double bandwidth_hz);

int spurious_mode_identify(const cavity_mode_spectrum_t *spectrum,
                            const cavity_mode_indices_t *desired_mode,
                            double desired_freq_hz,
                            double bandwidth_hz,
                            cavity_mode_indices_t *spurious_modes,
                            int max_spurious, int *num_spurious);

int cavity_mode_sort_by_frequency(cavity_mode_indices_t *modes,
                                   double *frequencies, int count);

double spherical_cavity_resonant_freq(double radius_m,
                                       const cavity_mode_indices_t *mode,
                                       double er, double mur);

double spherical_cavity_quality_factor(double radius_m, double freq_hz,
                                        double sigma, cavity_mode_type_t type,
                                        int n_mode);

int cavity_aspect_ratio_optimize(double target_freq_hz,
                                  cavity_geometry_t geometry,
                                  const cavity_mode_indices_t *mode,
                                  double er, double *aspect_ratio,
                                  double *spurious_separation_hz);

#endif /* RF_CAVITY_MODES_H */
