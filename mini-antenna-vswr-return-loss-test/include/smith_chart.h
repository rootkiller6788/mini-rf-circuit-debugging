/**
 * @file smith_chart.h
 * @brief Smith chart computation utilities
 *
 * Knowledge Coverage: L1 Definitions, L2 Core Concepts, L3 Mathematical Structures
 *
 * Reference: Smith, "Transmission Line Calculator" (1939)
 * Reference: Pozar, "Microwave Engineering" (2012), Ch. 2
 * Reference: Balanis, "Antenna Theory" (2016), Ch. 14
 *
 * The Smith chart maps the complex reflection coefficient plane (Gamma-plane)
 * to normalized impedance/admittance coordinates via the bilinear transformation:
 *   Gamma = (z - 1) / (z + 1)    where z = Z/Z0 (normalized impedance)
 *
 * Constant resistance circles: centers at (r/(r+1), 0), radius 1/(r+1)
 * Constant reactance arcs: centers at (1, 1/x), radius 1/|x|
 * Constant VSWR circles: centered at origin, radius |Gamma|
 */

#ifndef SMITH_CHART_H
#define SMITH_CHART_H

#include "antenna_vswr.h"
#include "impedance.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ── L1: Type Definitions ────────────────────────────────── */

/** Point in the Smith chart Cartesian coordinate system (Gamma-plane) */
typedef struct {
    double x;  /**< Cartesian x-coordinate (= Re{Gamma}) */
    double y;  /**< Cartesian y-coordinate (= Im{Gamma}) */
} smith_point_t;

/** A circle on the Smith chart (used for constant r, x, VSWR) */
typedef struct {
    double radius;
    smith_point_t center;
} smith_circle_t;

/** A contour line on the Smith chart */
typedef struct {
    int is_resistance;       /**< 1 = constant R circle, 0 = constant X arc */
    double normalized_value; /**< r or x value */
    smith_circle_t circle;
} smith_contour_t;

/** Types of movement on the Smith chart (adding circuit elements) */
typedef enum {
    SMITH_ADD_SERIES_L,
    SMITH_ADD_SERIES_C,
    SMITH_ADD_SHUNT_L,
    SMITH_ADD_SHUNT_C,
    SMITH_ADD_SERIES_TLINE,
    SMITH_ADD_SHUNT_STUB
} smith_movement_t;

/** One segment of a matching path on the Smith chart */
typedef struct {
    smith_point_t start;
    smith_point_t end;
    smith_movement_t movement;
    double value;
    double rotation_angle_deg;
    char label[64];
} smith_path_segment_t;

/** Complete matching path on the Smith chart */
typedef struct {
    size_t num_segments;
    smith_path_segment_t *segments;
    smith_point_t initial_normalized_z;
    smith_point_t final_normalized_z;
} smith_matching_path_t;

/* ── L2: Smith Chart Core Transformations ────────────────── */

smith_point_t normalized_impedance_to_smith(double r_norm, double x_norm);
impedance_t smith_to_normalized_impedance(smith_point_t sp);
smith_point_t normalized_admittance_to_smith(double g_norm, double b_norm);
admittance_t smith_to_normalized_admittance(smith_point_t sp);

/* ── L3: Smith Chart Geometric Operations ────────────────── */

smith_circle_t smith_vswr_circle(double vswr);
smith_circle_t smith_constant_r_circle(double r_norm);
smith_circle_t smith_constant_x_arc(double x_norm);
smith_point_t smith_point_on_vswr_circle(double vswr, double phase_deg);
double smith_phase_deg(smith_point_t sp);
double smith_distance_to_generator_wavelengths(smith_point_t sp);
double smith_distance_to_load_wavelengths(smith_point_t sp);

/* ── L4: Circuit Element Movements on Smith Chart ────────── */

smith_point_t smith_move_series_reactance(smith_point_t start, double delta_x);
smith_point_t smith_move_shunt_susceptance(smith_point_t start, double delta_b);
smith_point_t smith_move_transmission_line(smith_point_t start,
                                            double electrical_length_deg);
smith_point_t smith_rotate_180(smith_point_t sp);

/* ── L5: Matching Path Design on Smith Chart ─────────────── */

int smith_find_unit_conductance_intersections(double vswr,
                                               smith_point_t *sol1,
                                               smith_point_t *sol2);
int smith_find_unit_resistance_intersections(double vswr,
                                              smith_point_t *sol1,
                                              smith_point_t *sol2);
smith_matching_path_t smith_compute_matching_path(
    double r_norm_start, double x_norm_start,
    const smith_movement_t *movements,
    const double *values,
    size_t num_steps);
void smith_chart_print_ascii(const smith_point_t *points, size_t n_points,
                              const smith_matching_path_t *paths,
                              size_t n_paths);
void smith_matching_path_free(smith_matching_path_t *path);

#ifdef __cplusplus
}
#endif

#endif /* SMITH_CHART_H */
