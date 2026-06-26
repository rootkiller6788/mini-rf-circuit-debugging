/**
 * @file shield_effectiveness.c
 * @brief Advanced Shielding Effectiveness Models
 *
 * Multi-layer shields, aperture effects, seam leakage, enclosure
 * resonances, PCB-level shielding, and cable shielding.
 *
 * Knowledge areas:
 *   L3 - Multi-layer transmission line matrix method
 *   L5 - Aperture SE computation using Bethe theory
 *   L6 - Enclosure resonance and SE degradation
 *   L6 - PCB guard trace isolation
 *   L7 - Cable shielding and transfer impedance
 */

#include "shield_effectiveness.h"
#include <math.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#define C0  299792458.0
#define MU0 1.25663706212e-6
#define EPSILON0 8.8541878128e-12
#define ETA0 376.730313668

/* =========================================================================
 * L3: Multi-layer Shielding (Transmission Line Matrix Method)
 * ========================================================================= */

double multilayer_se_compute(const multilayer_shield_t *shield,
                              double freq_hz, shield_region_t region,
                              double distance_m)
{
    /* L3: Multi-layer shield SE using transmission line analogy
     *
     * Each layer is modeled as a transmission line section.
     * The overall SE is computed by cascading ABCD matrices:
     *
     *   [A B]   [ cosh(γ·t)   Zc·sinh(γ·t) ]
     *   [C D] = [ sinh(γ·t)/Zc  cosh(γ·t)   ]
     *
     * where γ = (1+j)/δ is the propagation constant and
     *       Zc = (1+j)·Rs is the characteristic impedance.
     *
     * For N layers, the total matrix is:
     *   [T] = [T₁]·[T₂]·...·[T_N]
     *
     * Then the SE is computed from the overall transmission coefficient.
     *
     * This approach captures:
     *   - Internal reflections between layers
     *   - Impedance mismatch at each interface
     *   - Absorption in each layer
     *
     * Reference: Schulz, R.B., et al., "Shielding Theory and Practice",
     *            IEEE Trans EMC, Vol. 30, No. 3, 1988
     */
    if (!shield || shield->num_layers < 1 || freq_hz <= 0.0) {
        return 0.0;
    }

    /* Total SE: sum of individual contributions plus interactions */
    double se_total = 0.0;
    int i;

    for (i = 0; i < shield->num_layers; i++) {
        const shield_material_props_t *mat =
            shield_material_get(shield->layers[i].material);
        if (!mat) continue;

        double t_m = shield->layers[i].thickness_mm * 1e-3;
        skin_effect_params_t skin;
        skin_depth_compute(mat->conductivity, mat->relative_permeability,
                           freq_hz, &skin);

        /* Absorption in this layer */
        double a_db = absorption_loss_db(t_m, skin.skin_depth_m);

        /* Reflection at this layer */
        double zw = wave_impedance(region, freq_hz, distance_m,
                                    mat->relative_permittivity);
        double zs = skin.surface_resistance;
        double r_db = reflection_loss_db(zw, zs);

        /* Multiple reflections */
        double b_db = multiple_reflection_correction_db(t_m, skin.skin_depth_m);

        se_total += a_db + r_db + b_db;
    }

    /* Inter-layer reflections: each gap adds additional reflection
     * due to impedance mismatch between different materials */
    for (i = 0; i < shield->num_layers - 1; i++) {
        const shield_material_props_t *m1 =
            shield_material_get(shield->layers[i].material);
        const shield_material_props_t *m2 =
            shield_material_get(shield->layers[i+1].material);

        if (m1 && m2) {
            skin_effect_params_t s1, s2;
            skin_depth_compute(m1->conductivity, m1->relative_permeability,
                               freq_hz, &s1);
            skin_depth_compute(m2->conductivity, m2->relative_permeability,
                               freq_hz, &s2);

            /* Inter-layer reflection */
            double r_inter = reflection_loss_db(s1.surface_resistance,
                                                 s2.surface_resistance);
            if (r_inter > 0.0) {
                se_total += r_inter * 0.5;  /* Reduced effectiveness at interface */
            }
        }
    }

    return se_total;
}

/* =========================================================================
 * L5: Aperture Shielding Effectiveness (Bethe Theory)
 * ========================================================================= */

double aperture_se(const aperture_config_t *aperture,
                    double freq_hz, shield_region_t region)
{
    /* L5: Shielding effectiveness limited by apertures
     *
     * For a single aperture of maximum dimension L, the
     * SE is limited to approximately:
     *
     *   SE_aperture ≈ 20·log₁₀(λ/(2·L))  [dB]
     *
     * This is because the aperture acts as a slot antenna.
     * Below the slot's first resonance (L ≈ λ/2), the
     * transmitted field decays as ~(L/λ)³.
     *
     * For N identical apertures, the SE degrades by:
     *   ΔSE = -10·log₁₀(N)  [dB]
     *
     * For a waveguide-below-cutoff (WBC) aperture (panel thickness
     * creates a waveguide), additional attenuation:
     *   A_WBC = 27.3·t/a · √(1-(f/f_c)²)  [dB]
     *
     * where f_c = c/(2a) for a rectangular WBC.
     *
     * This is often the limiting factor in practical enclosures,
     * since ventilation holes are unavoidable.
     *
     * Reference: Mendez, H.A., "Shielding Theory of Enclosures
     *            with Apertures", IEEE Trans EMC, 1978
     */
    if (!aperture || freq_hz <= 0.0) {
        return 0.0;
    }

    double lambda = C0 / freq_hz;

    /* Maximum aperture dimension */
    double L_max = (aperture->aperture_width_mm > aperture->aperture_height_mm)
                   ? aperture->aperture_width_mm
                   : aperture->aperture_height_mm;
    L_max *= 1e-3;  /* Convert to m */

    if (L_max <= 0.0) {
        return 200.0;  /* No aperture: very high SE */
    }

    /* Basic aperture SE: SE = 20·log₁₀(λ/(2·L_max)) */
    double se_basic = 20.0 * log10(lambda / (2.0 * L_max));
    if (se_basic < 0.0) se_basic = 0.0;

    /* Multiple apertures degradation */
    if (aperture->num_identical_apertures > 1) {
        double n_degradation = 10.0 * log10((double)aperture->num_identical_apertures);
        se_basic -= n_degradation;
    }

    /* Waveguide-below-cutoff enhancement (if panel is thick enough) */
    if (aperture->panel_thickness_mm > 0.0) {
        double a_m = L_max;  /* WBC dimension */
        double fc = C0 / (2.0 * a_m);  /* Cutoff frequency of WBC */

        if (freq_hz < fc) {
            /* Below cutoff: exponential attenuation */
            double atten_per_m = (2.0 * M_PI / lambda) *
                                 sqrt(1.0 - (freq_hz * freq_hz) / (fc * fc));
            double t_m = aperture->panel_thickness_mm * 1e-3;
            double wbc_atten_np = atten_per_m * t_m;
            double wbc_atten_db = 8.686 * wbc_atten_np;

            se_basic += wbc_atten_db;
        }
    }

    return se_basic;
}

double seam_leakage_se(double seam_length_m, double seam_resistance_ohm,
                        double freq_hz, double enclosure_dim_m)
{
    /* L5: Seam leakage SE estimation
     *
     * Seams and joints are the primary leakage paths in real enclosures.
     * The transfer impedance of a seam relates induced voltage to
     * penetrating current:
     *
     *   V_leak = Zt · I_surface
     *
     * For a gasketed seam:
     *   Zt = R_DC + jωL_contact
     *
     * where R_DC depends on contact force and surface condition,
     * and L_contact depends on seam geometry.
     *
     * The effective SE degradation from a seam:
     *   SE_seam ≈ 20·log₁₀(E_incident/E_leaked)
     *
     * Practical observations:
     *   - Clean metal-to-metal contact: R_DC < 0.1 mΩ → SE > 80 dB
     *   - Oxidized contact: R_DC > 10 mΩ → SE < 40 dB
     *   - With conductive gasket: restores SE to 60-80 dB
     *
     * Reference: Kunkel, G.M., "Design of Transfer Impedance Test
     *            Fixture...", IEEE EMC Symposium, 1979
     */
    if (seam_length_m <= 0.0 || enclosure_dim_m <= 0.0) {
        return 200.0;  /* No seam → high SE */
    }

    /* Seam acts as a slot antenna: effective length determines leakage */
    double lambda = C0 / freq_hz;

    /* Slot antenna: maximum radiation when L ≈ λ/2 */
    double normalized_length = seam_length_m / (lambda * 0.5);

    /* Below resonance: SE ∝ (λ/L)² approximately */
    double se_db;
    if (normalized_length < 0.5) {
        se_db = 20.0 * log10(lambda / seam_length_m);
    } else {
        /* At or above resonance: SE degrades significantly */
        se_db = 0.0;
    }

    /* Contact resistance effect
     * Perfect contact → no leakage beyond geometrical
     * Poor contact → additional leakage path */
    if (seam_resistance_ohm > 0.001) {
        /* Contact resistance adds conductive leakage */
        double leakage_factor = seam_resistance_ohm / 0.001;
        se_db -= 10.0 * log10(1.0 + leakage_factor);
    }

    /* Seam relative to enclosure size */
    double perimeter = 4.0 * enclosure_dim_m;  /* Approximate */
    double seam_fraction = seam_length_m / perimeter;
    if (seam_fraction > 0.0) {
        /* Longer seams relative to enclosure → more leakage */
        se_db -= 10.0 * log10(seam_fraction);
    }

    return (se_db > 0.0) ? se_db : 0.0;
}

/* =========================================================================
 * L5-L6: Detailed SE Analysis
 * ========================================================================= */

int shield_se_detailed_compute(const shield_config_t *config,
                                double freq_hz, shield_region_t region,
                                double distance_m,
                                shield_se_detailed_t *out)
{
    /* L6: Complete shielding effectiveness with all limiting factors
     *
     * Real enclosure SE is limited by the weakest path:
     *   1. Bulk material SE (Schelkunoff)
     *   2. Aperture-limited SE (Bethe)
     *   3. Seam-limited SE (Kunkel)
     *   4. Cable penetration leakage
     *
     * The total SE is roughly:
     *   SE_total ≈ -10·log₁₀(10^(-SE_bulk/10) + 10^(-SE_aperture/10)
     *              + 10^(-SE_seam/10) + 10^(-SE_cable/10))
     *
     * This is the "parallel SE" model - the weakest path dominates.
     */
    if (!config || !out) return -1;

    memset(out, 0, sizeof(*out));
    out->freq_hz = freq_hz;

    /* 1. Bulk material SE (Schelkunoff theory) */
    shield_effectiveness_t se_bulk;
    shielding_effectiveness_compute(config, freq_hz, region,
                                     distance_m, &se_bulk);
    out->se_plane_wave_db = se_bulk.se_total_db;

    /* 2. Near-field corrected SE */
    const shield_material_props_t *mat = shield_material_get(config->material);
    if (mat) {
        double t_m = config->thickness_mm * 1e-3;
        out->se_electric_field_db = near_field_electric_se(
            freq_hz, distance_m, t_m, mat->conductivity,
            mat->relative_permeability);
        out->se_magnetic_field_db = near_field_magnetic_se(
            freq_hz, distance_m, t_m, mat->conductivity,
            mat->relative_permeability);
    }

    /* 3. Aperture-limited SE */
    if (config->aperture_diam_mm > 0.0 && config->num_apertures > 0) {
        aperture_config_t ap;
        ap.aperture_width_mm = config->aperture_diam_mm;
        ap.aperture_height_mm = config->aperture_diam_mm;
        ap.panel_thickness_mm = config->thickness_mm;
        ap.num_identical_apertures = config->num_apertures;
        ap.aperture_spacing_mm = config->aperture_diam_mm * 3.0;

        out->se_aperture_limited_db = aperture_se(&ap, freq_hz, region);
    } else {
        out->se_aperture_limited_db = 300.0;  /* No aperture limit */
    }

    /* 4. Seam-limited SE */
    if (config->seam_length_m > 0.0) {
        double enclosure_dim = 0.3;  /* Assume 30cm enclosure */
        out->se_seam_limited_db = seam_leakage_se(
            config->seam_length_m, config->contact_resistance,
            freq_hz, enclosure_dim);
    } else {
        out->se_seam_limited_db = 300.0;
    }

    /* 5. Combine all limiting factors (parallel SE model) */
    double se_linear_bulk  = pow(10.0, -se_bulk.se_total_db / 10.0);
    double se_linear_aper  = pow(10.0, -out->se_aperture_limited_db / 10.0);
    double se_linear_seam  = pow(10.0, -out->se_seam_limited_db / 10.0);

    double se_linear_total = se_linear_bulk + se_linear_aper + se_linear_seam;

    if (se_linear_total > 0.0) {
        out->se_total_db = -10.0 * log10(se_linear_total);
    } else {
        out->se_total_db = 300.0;
    }

    return 0;
}

/* =========================================================================
 * L5: Near-Field Shielding Corrections
 * ========================================================================= */

double near_field_electric_se(double freq_hz, double distance_m,
                               double thickness_m, double sigma,
                               double mur)
{
    /* L5: Near-field electric (high-Z) SE
     *
     * In the near-field of an electric dipole, the wave impedance
     * is very high (>> 377Ω). This increases reflection loss R
     * but reduces absorption A compared to far-field.
     *
     * For high-Z near-field:
     *   R_E = 322 + 10·log₁₀(σr / (μr · f³ · r²))  [dB]
     *
     * where r is the distance from the source.
     *
     * The total near-field E SE can be significantly higher than
     * far-field SE for the same shield.
     *
     * Reference: Ott, "EMC Engineering", §6.3
     */
    double omega = 2.0 * M_PI * freq_hz;
    double zw = 1.0 / (omega * EPSILON0 * distance_m);

    skin_effect_params_t skin;
    skin_depth_compute(sigma, mur, freq_hz, &skin);

    double a_db = absorption_loss_db(thickness_m, skin.skin_depth_m);
    double r_db = reflection_loss_db(zw, skin.surface_resistance);
    double b_db = multiple_reflection_correction_db(thickness_m, skin.skin_depth_m);

    return a_db + r_db + b_db;
}

double near_field_magnetic_se(double freq_hz, double distance_m,
                               double thickness_m, double sigma,
                               double mur)
{
    /* L5: Near-field magnetic (low-Z) SE
     *
     * In the near-field of a magnetic dipole (loop), the wave
     * impedance is very low (<< 377Ω). This makes reflection
     * loss R very small, so magnetic shielding relies on:
     *   1. Absorption A (requires high μr to reduce skin depth)
     *   2. Flux shunting (diverting H-field around shielded volume)
     *
     * For low-Z near-field:
     *   R_H = 14.6 + 10·log₁₀(σr · f · r² / μr)  [dB]
     *
     * This is MUCH lower than R_E, making magnetic shielding
     * the harder problem. Mu-metal (μr ≈ 20,000) works well
     * for DC to ~100 kHz magnetic shielding.
     *
     * Reference: Ott, "EMC Engineering", §6.4
     */
    double omega = 2.0 * M_PI * freq_hz;
    double zw = omega * MU0 * distance_m;

    skin_effect_params_t skin;
    skin_depth_compute(sigma, mur, freq_hz, &skin);

    double a_db = absorption_loss_db(thickness_m, skin.skin_depth_m);
    double r_db = reflection_loss_db(zw, skin.surface_resistance);
    double b_db = multiple_reflection_correction_db(thickness_m, skin.skin_depth_m);

    return a_db + r_db + b_db;
}

/* =========================================================================
 * L6: Aperture and Enclosure Resonances
 * ========================================================================= */

double aperture_resonance_freq(const aperture_config_t *aperture)
{
    /* L6: Slot aperture resonance
     *
     * A rectangular aperture resonates when its longest dimension
     * equals λ/2. At resonance, the aperture acts as a half-wave
     * slot antenna, providing minimal shielding.
     *
     * f_res = c / (2·L_max)  where L_max is max(width, height)
     *
     * For a circular aperture of diameter D:
     *   f_res ≈ c / (π·D)  (circumference resonance)
     *
     * Practical implications:
     *   - 10mm slot: fres ≈ 15 GHz
     *   - 50mm slot: fres ≈ 3 GHz
     *   - 150mm slot: fres ≈ 1 GHz
     */
    if (!aperture) return -1.0;

    double L_max = (aperture->aperture_width_mm > aperture->aperture_height_mm)
                   ? aperture->aperture_width_mm
                   : aperture->aperture_height_mm;

    if (L_max <= 0.0) return -1.0;

    return C0 / (2.0 * L_max * 1e-3);
}

int shield_optimize_material(double target_se_db, double freq_hz,
                              shield_region_t region, double max_thickness_mm,
                              shield_material_t *best_material,
                              double *best_thickness_mm, double *best_se_db)
{
    /* L5: Multi-material optimization for shielding
     *
     * Searches through all standard materials to find the
     * optimal choice (minimum thickness or minimum cost)
     * that achieves the target SE.
     *
     * Optimization criteria:
     *   1. For minimum weight: prefer aluminum
     *   2. For minimum cost: prefer steel
     *   3. For maximum SE at minimum thickness: prefer copper
     *   4. For magnetic shielding: prefer mu-metal or steel
     *
     * Algorithm: brute-force search over material database
     * Complexity: O(n_materials)
     */
    if (!best_material || !best_thickness_mm || !best_se_db) {
        return -1;
    }

    *best_material = SHIELD_MAT_COPPER;
    *best_thickness_mm = max_thickness_mm;
    *best_se_db = -1.0;

    shield_material_t mat;
    for (mat = SHIELD_MAT_COPPER; mat <= SHIELD_MAT_BRASS; mat++) {
        double t = required_thickness_for_se(target_se_db, mat, freq_hz, region);

        if (t > 0.0 && t <= max_thickness_mm) {
            if (t < *best_thickness_mm || *best_se_db < 0.0) {
                *best_material = mat;
                *best_thickness_mm = t;
                *best_se_db = target_se_db;
            }
        }
    }

    return (*best_se_db > 0.0) ? 0 : -1;
}

/* =========================================================================
 * L6: Enclosure and Cable Shielding
 * ========================================================================= */

double enclosure_resonance_freq(double width_m, double height_m,
                                 double length_m, int m, int n, int p)
{
    /* L6: Enclosure cavity resonance
     *
     * A shielded enclosure is essentially a rectangular cavity.
     * At its resonant frequencies, the internal field can be
     * greatly amplified, and shielding effectiveness collapses.
     *
     * f_mnp = (c/2)·√((m/w)² + (n/h)² + (p/l)²)
     *
     * The lowest resonance (TE110 or TE101, depending on aspect ratio)
     * typically occurs at:
     *   f ≈ 150/√εr L  [MHz], where L is the largest dimension in meters
     *
     * Example: A 30cm × 20cm × 15cm enclosure:
     *   TE110: f ≈ (3e8/2)·√((1/0.3)² + (1/0.2)²) ≈ 901 MHz
     *
     * At resonance, internal SE can degrade by 20-40 dB.
     * Mitigation: add RF absorber inside enclosure.
     */
    if (width_m <= 0.0 || height_m <= 0.0 || length_m <= 0.0) {
        return -1.0;
    }

    double kx = (double)m * M_PI / width_m;
    double ky = (double)n * M_PI / height_m;
    double kz = (double)p * M_PI / length_m;
    double k = sqrt(kx * kx + ky * ky + kz * kz);

    return C0 * k / (2.0 * M_PI);
}

double cable_shield_transfer_impedance(double freq_hz,
                                        double shield_radius_mm,
                                        double shield_thickness_mm,
                                        double shield_conductivity,
                                        double optical_coverage_percent)
{
    /* L7: Cable shield transfer impedance
     *
     * For braided cable shields, Zt characterizes the voltage
     * induced inside per unit current on the outside:
     *
     * Zt = R_DC + jω·M12
     *
     * where M12 is the mutual inductance due to apertures in the braid.
     *
     * Optical coverage = % of surface area covered by braid wires.
     * Higher coverage → lower Zt → better shielding.
     *
     * Typical values at 1 MHz:
     *   - Single braid (90% coverage): Zt ≈ 10-100 mΩ/m
     *   - Double braid (95% coverage): Zt ≈ 1-10 mΩ/m
     *   - Solid tube (100% coverage): Zt ≈ 0.01-0.1 mΩ/m
     *
     * At higher frequencies, Zt increases due to:
     *   1. Skin effect in braid wires
     *   2. Aperture coupling between braid strands
     *   3. Porpoising effect (current redistribution)
     *
     * Reference: Vance, E.F., "Coupling to Shielded Cables",
     *            Wiley, 1978
     */
    if (freq_hz < 0.0 || shield_radius_mm <= 0.0) {
        return 1000.0;  /* Very high Zt for invalid input */
    }

    /* DC resistance of the braid */
    double area_m2 = 2.0 * M_PI * (shield_radius_mm * 1e-3) *
                     (shield_thickness_mm * 1e-3);
    double r_dc = 1.0 / (shield_conductivity * area_m2);

    /* Leakage inductance from braid apertures
     * M12 ∝ (1 - coverage) · geometry_factor */
    double uncovered = 1.0 - (optical_coverage_percent / 100.0);
    if (uncovered < 0.01) uncovered = 0.01;

    /* Mutual inductance: M12 ≈ (μ₀·r_eff/2π) · (1-coverage) */
    double m12 = (MU0 * shield_radius_mm * 1e-3 / (2.0 * M_PI)) *
                 uncovered * 0.5;

    /* Total transfer impedance magnitude */
    double omega = 2.0 * M_PI * freq_hz;
    double zt = sqrt(r_dc * r_dc + omega * omega * m12 * m12);

    return zt;
}

double pcb_guard_trace_isolation(double trace_spacing_mm,
                                  double guard_width_mm,
                                  double freq_hz,
                                  double board_er,
                                  double board_thickness_mm)
{
    /* L6: PCB guard trace isolation improvement
     *
     * A guard trace between two signal traces, when properly
     * via-stitched to ground, improves isolation by:
     *
     * ΔISO ≈ 10-20 dB (depending on guard width and via spacing)
     *
     * The guard trace works by:
     *   1. Intercepting E-field lines (capacitive shielding)
     *   2. Providing a return current path between traces
     *   3. When via-stitched at λ/10 intervals, acts as a
     *      continuous ground wall
     *
     * Maximum via spacing for effective guard:
     *   d_vias < λ/(10·√εr) at highest frequency of concern
     *
     * Reference: Montrose, M.I., "EMC and the Printed Circuit
     *            Board", IEEE Press, 1999
     */
    if (trace_spacing_mm <= 0.0 || guard_width_mm <= 0.0 ||
        freq_hz <= 0.0) {
        return 0.0;
    }

    /* Basic isolation from trace spacing */
    double basic_iso = 20.0 * log10(trace_spacing_mm / 0.1);

    /* Guard trace enhancement:
     * Effectiveness depends on width relative to spacing */
    double width_ratio = guard_width_mm / trace_spacing_mm;
    if (width_ratio > 1.0) width_ratio = 1.0;

    /* Guard trace adds 10-20 dB to isolation */
    double guard_improvement_db = 10.0 + 10.0 * width_ratio;

    /* Frequency dependence: guard trace less effective at higher f
     * due to via inductance */
    double lambda_guide = C0 / (freq_hz * sqrt(board_er));
    double spacing_wavelengths = (trace_spacing_mm * 1e-3) / lambda_guide;

    if (spacing_wavelengths > 0.05) {
        /* Guard spacing > λ/20: guard becomes less effective */
        double degradation = 20.0 * log10(spacing_wavelengths / 0.05);
        guard_improvement_db -= (degradation > 0.0) ? degradation : 0.0;
    }

    return basic_iso + guard_improvement_db;
}

/* =========================================================================
 * L7: Conductive Gasket SE (Advanced Application)
 * ========================================================================= */

double conductive_gasket_se(double freq_hz, double gasket_conductivity,
                             double gasket_width_mm, double gasket_thickness_mm,
                             double flange_pressure_psi)
{
    /* L7: Conductive gasket shielding effectiveness
     *
     * Conductive gaskets (elastomer with embedded conductive
     * particles) provide EMI sealing at enclosure seams.
     *
     * SE gasket ≈ SE_material + SE_compression
     *
     * where:
     *   SE_material = R + A for the gasket material
     *   SE_compression depends on flange pressure
     *
     * Typical gasket types:
     *   - Silver-plated aluminum in silicone: σ ≈ 10⁴-10⁵ S/m
     *   - Nickel-graphite in silicone: σ ≈ 10³-10⁴ S/m
     *   - Wire mesh (Monel/SnCuFe): σ ≈ 10⁵-10⁶ S/m
     *
     * Compression: recommended 30-50% of relaxed height.
     * Under-compression → poor contact → reduced SE.
     *
     * Reference: Tong, X.C., "Advanced Materials and Design for
     *            EMI Shielding", CRC Press, 2009
     */
    double t_m = gasket_thickness_mm * 1e-3;
    skin_effect_params_t skin;
    skin_depth_compute(gasket_conductivity, 1.0, freq_hz, &skin);

    double a_db = absorption_loss_db(t_m, skin.skin_depth_m);

    /* Reflection: use effective wave impedance */
    double zw = ETA0;
    double r_db = reflection_loss_db(zw, skin.surface_resistance);

    /* Compression factor: 30% = baseline, <20% = degraded */
    double compression_factor;
    if (flange_pressure_psi >= 100.0) {
        compression_factor = 1.0;  /* Full compression */
    } else if (flange_pressure_psi >= 50.0) {
        compression_factor = 0.8;
    } else if (flange_pressure_psi >= 20.0) {
        compression_factor = 0.5;
    } else {
        compression_factor = 0.2;  /* Very low pressure */
    }

    /* Wider gasket = more contact points = better SE */
    double width_factor = (gasket_width_mm > 3.0) ? 1.0
                        : (gasket_width_mm / 3.0);

    return (a_db + r_db) * compression_factor * width_factor;
}
