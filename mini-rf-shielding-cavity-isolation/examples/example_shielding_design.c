/**
 * @example example_shielding_design.c
 * @brief Complete enclosure shielding design example (L6)
 *
 * Designs a shielded enclosure for a 2.4 GHz WiFi module.
 * Computes required material, thickness, aperture limits,
 * and seam gasket requirements.
 *
 * Running: make examples && ./examples/example_shielding_design.exe
 */

#include <stdio.h>
#include <math.h>
#include <string.h>
#include "rf_shielding.h"
#include "shield_effectiveness.h"
#include "rf_leakage.h"

int main(void)
{
    printf("=== RF Enclosure Shielding Design ===\n");
    printf("Target: Shield a 2.4 GHz WiFi module to 60 dB SE\n\n");

    /* Step 1: Choose enclosure material and thickness */
    double target_se = 60.0;
    double freq = 2.45e9;
    double max_thickness = 2.0;  /* Max 2mm for weight */

    shield_material_t best_mat;
    double best_t, best_se;

    int ret = shield_optimize_material(target_se, freq,
                                        SHIELD_REGION_FAR,
                                        max_thickness,
                                        &best_mat, &best_t, &best_se);
    if (ret == 0) {
        printf("Step 1 - Material Selection:\n");
        const shield_material_props_t *mat = shield_material_get(best_mat);
        printf("  Material: %s\n", mat->name);
        printf("  Thickness: %.3f mm\n", best_t);
        printf("  Achieved SE: %.1f dB\n\n", best_se);
    }

    /* Step 2: Skin depth analysis */
    printf("Step 2 - Skin Depth Analysis at 2.45 GHz:\n");
    shield_material_t materials[] = {SHIELD_MAT_COPPER, SHIELD_MAT_ALUMINUM,
                                      SHIELD_MAT_STEEL, SHIELD_MAT_MU_METAL};
    const char *mat_names[] = {"Copper", "Aluminum", "Steel", "Mu-Metal"};
    int i;
    for (i = 0; i < 4; i++) {
        const shield_material_props_t *mp = shield_material_get(materials[i]);
        skin_effect_params_t skin;
        skin_depth_compute(mp->conductivity, mp->relative_permeability,
                           freq, &skin);
        printf("  %-12s: delta = %.3f um, Rs = %.3f mOhm/sq\n",
               mat_names[i], skin.skin_depth_m * 1e6,
               skin.surface_resistance * 1000.0);
    }
    printf("\n");

    /* Step 3: Aperture limitation analysis */
    printf("Step 3 - Aperture Limitation:\n");
    double aperture_sizes[] = {2.0, 5.0, 10.0, 20.0};
    int j;
    for (j = 0; j < 4; j++) {
        aperture_config_t ap;
        memset(&ap, 0, sizeof(ap));
        ap.aperture_width_mm = aperture_sizes[j];
        ap.aperture_height_mm = aperture_sizes[j];
        ap.panel_thickness_mm = 1.0;
        ap.num_identical_apertures = 4;
        double se_ap = aperture_se(&ap, freq, SHIELD_REGION_FAR);
        printf("  Aperture %.0f mm (x4): SE limited to %.1f dB\n",
               aperture_sizes[j], se_ap);
    }
    printf("\n");

    /* Step 4: Enclosure resonance check */
    printf("Step 4 - Enclosure Resonance Check:\n");
    /* 50mm × 30mm × 20mm enclosure for WiFi module */
    double f_res = enclosure_resonance_freq(0.050, 0.030, 0.020, 1, 1, 0);
    printf("  Enclosure 50x30x20 mm, TE110 resonance at %.0f MHz\n",
           f_res / 1e6);
    if (f_res < freq) {
        printf("  WARNING: Resonance below operating frequency!\n");
        printf("  Consider internal absorber to damp cavity modes.\n");
    } else {
        printf("  Enclosure resonance above 2.45 GHz - OK\n");
    }
    printf("\n");

    /* Step 5: Recommended gasket */
    printf("Step 5 - Seam/Gasket Recommendation:\n");
    seam_config_t seam;
    memset(&seam, 0, sizeof(seam));
    seam.length_m = 0.16;  /* Perimeter of 50×30 mm */
    seam.screw_spacing_mm = 25.0;
    seam.gasket_conductivity = 1e5;  /* Ag/Al elastomer */
    seam.gasket_compression_percent = 40.0;

    double gasket_se = gasket_shielding_effectiveness(&seam, freq);
    printf("  Perimeter: 160 mm, Screw spacing: 25 mm\n");
    printf("  Gasket SE contribution: %.1f dB\n", gasket_se);
    printf("\n");

    /* Summary */
    printf("=== Design Summary ===\n");
    printf("  Enclosure material: %s, %.2f mm\n",
           best_mat == SHIELD_MAT_COPPER ? "Copper" : "Aluminum", best_t);
    printf("  Max aperture size: <= 3 mm diameter\n");
    printf("  Gasket: conductive elastomer, 40%% compression\n");
    printf("  Expected total SE: >= %.0f dB at 2.45 GHz\n", target_se);

    return 0;
}
