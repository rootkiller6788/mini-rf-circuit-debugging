/**
 * @example smith_chart_demo.c
 * @brief Smith chart impedance matching path demonstration
 *
 * L6 Canonical Problem: Impedance matching visualization on Smith chart
 */
#include "smith_chart.h"
#include "antenna_vswr.h"
#include "impedance.h"
#include <stdio.h>
#include <math.h>

int main(void) {
    printf("=== Smith Chart Matching Demo ===

");

    double z0 = 50.0;

    /* Plot a load impedance on the Smith chart */
    printf("1. Load impedance Z_L = 25 + j30 Ohm on 50 Ohm system
");
    impedance_t z_load = {25.0, 30.0};
    impedance_t z_norm = impedance_normalize(z_load, z0);
    printf("   Normalized: %.2f + j%.2f
", z_norm.resistance, z_norm.reactance);

    smith_point_t sp = normalized_impedance_to_smith(z_norm.resistance, z_norm.reactance);
    printf("   Smith point: (%.4f, %.4f)
", sp.x, sp.y);

    double vswr_initial = smith_vswr_at_point(sp);
    printf("   VSWR = %.3f, Return Loss = %.1f dB

",
        vswr_initial, -20.0 * log10(sqrt(sp.x*sp.x + sp.y*sp.y) + 1e-15));

    /* Show constant VSWR circle */
    printf("2. Constant VSWR circle:
");
    smith_circle_t vswr_circ = smith_vswr_circle(vswr_initial);
    printf("   Radius = %.4f, Center = (%.4f, %.4f)

",
        vswr_circ.radius, vswr_circ.center.x, vswr_circ.center.y);

    /* Demonstrate moving along the Smith chart */
    printf("3. Adding series inductance (normalized x = +0.5):
");
    smith_point_t sp_after_l = smith_move_series_reactance(sp, 0.5);
    impedance_t z_after_l = smith_denormalize_to_impedance(sp_after_l, z0);
    printf("   New Z = %.1f + j%.1f Ohm
", z_after_l.resistance, z_after_l.reactance);
    double vswr_l = smith_vswr_at_point(sp_after_l);
    printf("   VSWR = %.3f

", vswr_l);

    printf("4. Adding shunt capacitance (normalized b = +0.3):
");
    smith_point_t sp_after_c = smith_move_shunt_susceptance(sp, 0.3);
    impedance_t z_after_c = smith_denormalize_to_impedance(sp_after_c, z0);
    printf("   New Z = %.1f + j%.1f Ohm
", z_after_c.resistance, z_after_c.reactance);
    double vswr_c = smith_vswr_at_point(sp_after_c);
    printf("   VSWR = %.3f

", vswr_c);

    /* Transmission line rotation */
    printf("5. Adding lambda/8 transmission line (45 degree rotation):
");
    smith_point_t sp_after_tl = smith_move_transmission_line(sp, 90.0);
    impedance_t z_after_tl = smith_denormalize_to_impedance(sp_after_tl, z0);
    printf("   New Z = %.1f + j%.1f Ohm
", z_after_tl.resistance, z_after_tl.reactance);
    double vswr_tl = smith_vswr_at_point(sp_after_tl);
    printf("   VSWR = %.3f (unchanged on lossless line)

", vswr_tl);

    /* 180-degree rotation (impedance to admittance) */
    printf("6. 180-degree rotation (Z -> Y conversion):
");
    smith_point_t sp_180 = smith_rotate_180(sp);
    printf("   Rotated point: (%.4f, %.4f)
", sp_180.x, sp_180.y);
    admittance_t y_from_smith = smith_to_normalized_admittance(sp);
    printf("   Admittance: G_norm=%.3f, B_norm=%.3f
",
        y_from_smith.conductance, y_from_smith.susceptance);

    /* Multi-step matching path */
    printf("
7. Multi-step matching path (L-network equivalent on Smith chart):
");
    smith_movement_t moves[] = {SMITH_ADD_SERIES_L, SMITH_ADD_SHUNT_C};
    double values[] = {0.5, 0.3};
    smith_matching_path_t path = smith_compute_matching_path(
        z_norm.resistance, z_norm.reactance, moves, values, 2);
    printf("   Path: %zu segments
", path.num_segments);
    for (size_t i = 0; i < path.num_segments; i++) {
        impedance_t z_at_step = smith_denormalize_to_impedance(
            path.segments[i].end, z0);
        printf("   Step %zu end: Z = %.1f + j%.1f Ohm
",
            i, z_at_step.resistance, z_at_step.reactance);
    }
    smith_matching_path_free(&path);

    /* Print ASCII Smith chart overview */
    printf("
8. ASCII Smith chart overview:
");
    smith_point_t sample_pts[3];
    sample_pts[0] = normalized_impedance_to_smith(0.0, 0.0);   /* Short */
    sample_pts[1] = normalized_impedance_to_smith(1.0, 0.0);   /* Match */
    sample_pts[2] = normalized_impedance_to_smith(100.0, 0.0); /* Near-open */
    smith_chart_print_ascii(sample_pts, 3, NULL, 0);

    return 0;
}
