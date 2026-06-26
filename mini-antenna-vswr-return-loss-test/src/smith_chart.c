#include "smith_chart.h"
#include "antenna_vswr.h"
#include "impedance.h"
#include <math.h>
#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

smith_point_t normalized_impedance_to_smith(double r, double x) {
    smith_point_t sp;
    double den = (r + 1.0) * (r + 1.0) + x * x;
    sp.x = (r * r + x * x - 1.0) / den;
    sp.y = 2.0 * x / den;
    return sp;
}

impedance_t smith_to_normalized_impedance(smith_point_t sp) {
    impedance_t z;
    double den = (1.0 - sp.x) * (1.0 - sp.x) + sp.y * sp.y;
    if (den < 1e-15) { z.resistance = 1e15; z.reactance = 0; return z; }
    z.resistance = (1.0 - sp.x * sp.x - sp.y * sp.y) / den;
    z.reactance = 2.0 * sp.y / den;
    return z;
}

smith_point_t normalized_admittance_to_smith(double g, double b) {
    smith_point_t sp = normalized_impedance_to_smith(g, b);
    sp.x = -sp.x;
    sp.y = -sp.y;
    return sp;
}

admittance_t smith_to_normalized_admittance(smith_point_t sp) {
    smith_point_t rotated = { -sp.x, -sp.y };
    impedance_t zn = smith_to_normalized_impedance(rotated);
    admittance_t y;
    double den = zn.resistance * zn.resistance + zn.reactance * zn.reactance;
    if (den < 1e-15) { y.conductance = 1e15; y.susceptance = 0; return y; }
    y.conductance = zn.resistance / den;
    y.susceptance = -zn.reactance / den;
    return y;
}

smith_circle_t smith_vswr_circle(double vswr) {
    smith_circle_t circ;
    double gamma_mag = (vswr - 1.0) / (vswr + 1.0);
    circ.radius = gamma_mag;
    circ.center.x = 0.0;
    circ.center.y = 0.0;
    return circ;
}

smith_circle_t smith_constant_r_circle(double r) {
    smith_circle_t circ;
    circ.center.x = r / (r + 1.0);
    circ.center.y = 0.0;
    circ.radius = 1.0 / (r + 1.0);
    return circ;
}

smith_circle_t smith_constant_x_arc(double x) {
    smith_circle_t circ;
    if (fabs(x) < 1e-15) {
        circ.center.x = 0.0; circ.center.y = 0.0;
        circ.radius = 1e15;
        return circ;
    }
    circ.center.x = 1.0;
    circ.center.y = 1.0 / x;
    circ.radius = 1.0 / fabs(x);
    return circ;
}

smith_point_t smith_point_on_vswr_circle(double vswr, double phase_deg) {
    smith_point_t sp;
    double gamma_mag = (vswr - 1.0) / (vswr + 1.0);
    double phase_rad = phase_deg * M_PI / 180.0;
    sp.x = gamma_mag * cos(phase_rad);
    sp.y = gamma_mag * sin(phase_rad);
    return sp;
}

double smith_phase_deg(smith_point_t sp) {
    double phase = atan2(sp.y, sp.x) * 180.0 / M_PI;
    if (phase < 0.0) phase += 360.0;
    return phase;
}

double smith_distance_to_generator_wavelengths(smith_point_t sp) {
    double phase_deg = smith_phase_deg(sp);
    return phase_deg / 720.0;
}

double smith_distance_to_load_wavelengths(smith_point_t sp) {
    double phase_deg = smith_phase_deg(sp);
    return (360.0 - phase_deg) / 720.0;
}

smith_point_t smith_move_series_reactance(smith_point_t start, double delta_x) {
    impedance_t zn = smith_to_normalized_impedance(start);
    zn.reactance += delta_x;
    return normalized_impedance_to_smith(zn.resistance, zn.reactance);
}

smith_point_t smith_move_shunt_susceptance(smith_point_t start, double delta_b) {
    admittance_t yn = smith_to_normalized_admittance(start);
    yn.susceptance += delta_b;
    return normalized_admittance_to_smith(yn.conductance, yn.susceptance);
}

smith_point_t smith_move_transmission_line(smith_point_t start, double el_deg) {
    double phase_start = atan2(start.y, start.x);
    double phase_end = phase_start - 2.0 * el_deg * M_PI / 180.0;
    double mag = sqrt(start.x * start.x + start.y * start.y);
    smith_point_t sp;
    sp.x = mag * cos(phase_end);
    sp.y = mag * sin(phase_end);
    return sp;
}

smith_point_t smith_rotate_180(smith_point_t sp) {
    smith_point_t r = { -sp.x, -sp.y };
    return r;
}

int smith_find_unit_conductance_intersections(double vswr, smith_point_t *s1, smith_point_t *s2) {
    double gm = (vswr - 1.0) / (vswr + 1.0);
    if (gm < 1e-15) { if(s1){s1->x=0;s1->y=0;} if(s2){s2->x=0;s2->y=0;} return 1; }
    double discrim = 4.0 * gm * gm - 1.0;
    if (discrim < 0.0) return 0;
    double sqrt_disc = sqrt(discrim);
    if (s1) { s1->x = 0.5; s1->y = sqrt_disc / 2.0; }
    if (s2) { s2->x = 0.5; s2->y = -sqrt_disc / 2.0; }
    return (discrim > 1e-15) ? 2 : 1;
}

int smith_find_unit_resistance_intersections(double vswr, smith_point_t *s1, smith_point_t *s2) {
    double gm = (vswr - 1.0) / (vswr + 1.0);
    if (gm < 1e-15) { if(s1){s1->x=0;s1->y=0;} if(s2){s2->x=0;s2->y=0;} return 1; }
    return smith_find_unit_conductance_intersections(vswr, s1, s2);
}

smith_matching_path_t smith_compute_matching_path(
    double r0, double x0, const smith_movement_t *moves,
    const double *vals, size_t n) {
    smith_matching_path_t path;
    path.num_segments = n;
    path.segments = (smith_path_segment_t *)calloc(n, sizeof(smith_path_segment_t));
    path.initial_normalized_z = normalized_impedance_to_smith(r0, x0);
    smith_point_t current = path.initial_normalized_z;
    for (size_t i = 0; i < n; i++) {
        path.segments[i].start = current;
        path.segments[i].movement = moves[i];
        path.segments[i].value = vals[i];
        switch (moves[i]) {
            case SMITH_ADD_SERIES_L:
                current = smith_move_series_reactance(current, vals[i]);
                path.segments[i].rotation_angle_deg = 0;
                break;
            case SMITH_ADD_SERIES_C:
                current = smith_move_series_reactance(current, -vals[i]);
                path.segments[i].rotation_angle_deg = 0;
                break;
            case SMITH_ADD_SHUNT_L:
                current = smith_move_shunt_susceptance(current, -vals[i]);
                path.segments[i].rotation_angle_deg = 0;
                break;
            case SMITH_ADD_SHUNT_C:
                current = smith_move_shunt_susceptance(current, vals[i]);
                path.segments[i].rotation_angle_deg = 0;
                break;
            case SMITH_ADD_SERIES_TLINE:
                path.segments[i].rotation_angle_deg = 2.0 * vals[i];
                current = smith_move_transmission_line(current, vals[i]);
                break;
            default: break;
        }
        path.segments[i].end = current;
        snprintf(path.segments[i].label, 64, "step_%zu", i);
    }
    path.final_normalized_z = current;
    return path;
}

void smith_chart_print_ascii(const smith_point_t *pts, size_t np,
                              const smith_matching_path_t *paths, size_t npaths) {
    printf("Smith Chart (ASCII)\n");
    printf("Outer circle = |Gamma| = 1\n");
    for (size_t i = 0; i < np; i++) {
        printf("  Point %zu: (%.3f, %.3f) |Gamma|=%.3f angle=%.1f deg\n",
            i, pts[i].x, pts[i].y,
            sqrt(pts[i].x*pts[i].x + pts[i].y*pts[i].y),
            smith_phase_deg(pts[i]));
    }
    for (size_t i = 0; i < npaths; i++) {
        printf("  Path %zu: %zu segments, start=(%.3f,%.3f) end=(%.3f,%.3f)\n",
            i, paths[i].num_segments,
            paths[i].initial_normalized_z.x, paths[i].initial_normalized_z.y,
            paths[i].final_normalized_z.x, paths[i].final_normalized_z.y);
    }
}
void smith_matching_path_free(smith_matching_path_t *path) {
    if (!path) return;
    free(path->segments);
    path->segments = NULL;
    path->num_segments = 0;
}


/* Additional Smith chart analysis functions */

int smith_point_is_inside_chart(smith_point_t sp) {
    double mag_sq = sp.x * sp.x + sp.y * sp.y;
    return (mag_sq <= 1.0) ? 1 : 0;
}

double smith_vswr_at_point(smith_point_t sp) {
    double mag = sqrt(sp.x * sp.x + sp.y * sp.y);
    if (mag >= 1.0) return 1e300;
    return (1.0 + mag) / (1.0 - mag);
}

smith_point_t smith_normalize_from_impedance(impedance_t z, double z0) {
    return normalized_impedance_to_smith(z.resistance / z0, z.reactance / z0);
}

impedance_t smith_denormalize_to_impedance(smith_point_t sp, double z0) {
    impedance_t zn = smith_to_normalized_impedance(sp);
    zn.resistance *= z0;
    zn.reactance *= z0;
    return zn;
}

int smith_is_matched(smith_point_t sp, double tolerance) {
    double mag = sqrt(sp.x * sp.x + sp.y * sp.y);
    return (mag < tolerance) ? 1 : 0;
}

double smith_calculate_line_length_for_rotation(double rotation_deg, double wavelength_m) {
    return (rotation_deg / 720.0) * wavelength_m;
}

smith_point_t smith_add_parallel_inductor(smith_point_t start, double l_norm, double z0) { (void)z0;
    admittance_t yn = smith_to_normalized_admittance(start);
    double b_l = -1.0 / l_norm;
    yn.susceptance += b_l;
    return normalized_admittance_to_smith(yn.conductance, yn.susceptance);
}

smith_point_t smith_add_parallel_capacitor(smith_point_t start, double c_norm, double z0) { (void)z0;
    admittance_t yn = smith_to_normalized_admittance(start);
    yn.susceptance += c_norm;
    return normalized_admittance_to_smith(yn.conductance, yn.susceptance);
}

smith_point_t smith_add_series_inductor(smith_point_t start, double l_norm, double z0) { (void)z0;
    impedance_t zn = smith_to_normalized_impedance(start);
    zn.reactance += l_norm;
    return normalized_impedance_to_smith(zn.resistance, zn.reactance);
}

smith_point_t smith_add_series_capacitor(smith_point_t start, double c_norm, double z0) { (void)z0;
    impedance_t zn = smith_to_normalized_impedance(start);
    zn.reactance -= 1.0 / c_norm;
    return normalized_impedance_to_smith(zn.resistance, zn.reactance);
}

int smith_find_matching_l_network(smith_point_t target, smith_point_t *solution) {
    if (!solution) return -1;
    double mag = sqrt(target.x * target.x + target.y * target.y);
    double vswr = (1.0 + mag) / (1.0 - mag);
    smith_point_t s1, s2;
    int n = smith_find_unit_conductance_intersections(vswr, &s1, &s2);
    if (n >= 1) {
        *solution = s1;
        return 0;
    }
    return -1;
}

void smith_print_impedance_at_point(smith_point_t sp, double z0) {
    impedance_t z = smith_denormalize_to_impedance(sp, z0);
    double vswr = smith_vswr_at_point(sp);
    double rl = -20.0 * log10(sqrt(sp.x * sp.x + sp.y * sp.y) + 1e-15);
    printf("Z = %.2f + j%.2f Ohm, VSWR = %.2f, RL = %.1f dB\n",
        z.resistance, z.reactance, vswr, rl);
}

