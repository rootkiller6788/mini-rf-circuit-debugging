/**
 * @file rf_leakage.c
 * @brief RF Leakage, Aperture Radiation, Seam Transfer Impedance
 *
 * Electromagnetic leakage analysis through apertures and seams:
 *   - Bethe small aperture theory (L3)
 *   - Waveguide-below-cutoff attenuation (L4)
 *   - Robinson enclosure SE method (L5)
 *   - Honeycomb waveguide ventilation panels (L6)
 *   - Cable penetration leakage (L6)
 *   - Leak detection and diagnostics (L7)
 */

#include "rf_leakage.h"
#include <math.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#define C0      299792458.0
#define MU0     1.25663706212e-6
#define EPSILON0 8.8541878128e-12
#define ETA0    376.730313668

/* =========================================================================
 * L3: Bethe Small Aperture Theory
 * ========================================================================= */

int aperture_polarizability_compute(const aperture_geom_t *geom,
                                     aperture_model_t *model)
{
    /* L3: Electric and magnetic polarizabilities of apertures
     *
     * Bethe's small aperture theory (1944):
     * When an aperture is small compared to wavelength (L << λ),
     * it can be modeled as a combination of an electric dipole
     * (normal to the plane) and a magnetic dipole (in the plane).
     *
     * The aperture polarizabilities are geometric quantities:
     *
     * Circular aperture (radius r):
     *   α_e = r³/3  (electric)
     *   α_mx = α_my = 4r³/3  (magnetic)
     *
     * Rectangular slot (w × h, w > h):
     *   α_e ≈ π·w·h²/16  (electric)
     *   α_mx ≈ π·w³/(24·[ln(4w/h)-1])  (magnetic, long dimension)
     *   α_my ≈ π·h³/24  (magnetic, short dimension)
     *
     * Narrow slot (w >> h):
     *   α_mx ≈ π·w³/(24·ln(4w/h))  (dominant term)
     *
     * These polarizabilities determine the equivalent dipole
     * moments that radiate on the other side of the aperture.
     *
     * Reference: Bethe, H.A., "Theory of Diffraction by Small
     *            Holes", Physical Review, Vol. 66, 1944
     */
    if (!geom || !model) return -1;

    memset(model, 0, sizeof(*model));
    model->geom = *geom;

    double w, h, r;

    switch (geom->shape) {
    case APERTURE_SHAPE_CIRCULAR:
        r = geom->radius_mm * 1e-3;  /* Convert to meters */
        model->polarizability_electric = r * r * r / 3.0;
        model->polarizability_magnetic_x = 4.0 * r * r * r / 3.0;
        model->polarizability_magnetic_y = 4.0 * r * r * r / 3.0;
        break;

    case APERTURE_SHAPE_RECTANGULAR:
        w = geom->width_mm * 1e-3;
        h = geom->height_mm * 1e-3;
        if (w <= 0.0 || h <= 0.0) return -1;

        model->polarizability_electric = M_PI * w * h * h / 16.0;

        if (w / h > 2.0) {
            /* Narrow slot */
            double log_term = log(4.0 * w / h) - 1.0;
            if (log_term > 0.0) {
                model->polarizability_magnetic_x = M_PI * w * w * w /
                                                   (24.0 * log_term);
            } else {
                model->polarizability_magnetic_x = M_PI * w * w * w / 24.0;
            }
        } else {
            model->polarizability_magnetic_x = M_PI * w * w * w / 24.0;
        }
        model->polarizability_magnetic_y = M_PI * h * h * h / 24.0;
        break;

    case APERTURE_SHAPE_SLOT_NARROW:
        w = geom->width_mm * 1e-3;
        h = geom->height_mm * 1e-3;
        if (w <= 0.0) return -1;

        model->polarizability_electric = 0.0;  /* Negligible for very narrow slot */
        model->polarizability_magnetic_x = M_PI * w * w * w /
                                           (24.0 * (log(4.0*w/(h>0?h:1e-6)) - 1.0));
        model->polarizability_magnetic_y = 0.0;
        break;

    case APERTURE_SHAPE_HONEYCOMB:
        /* Honeycomb waveguide: each cell is a small WBC
         * Effective polarizability depends on cell size and depth */
        r = geom->honeycomb_cell_size_mm * 1e-3 / 2.0;
        model->polarizability_electric = r * r * r / 3.0;
        model->polarizability_magnetic_x = 4.0 * r * r * r / 3.0;
        model->polarizability_magnetic_y = 4.0 * r * r * r / 3.0;
        break;

    default:
        return -1;
    }

    /* Equivalent dipole moment (scaled by incident field) */
    double geom_mean = cbrt(model->polarizability_magnetic_x *
                             model->polarizability_magnetic_y);
    model->equivalent_dipole_moment = geom_mean;

    return 0;
}

/* =========================================================================
 * L4: Bethe Aperture Coupling and Radiation
 * ========================================================================= */

double aperture_radiation_efficiency(const aperture_model_t *model,
                                      double freq_hz)
{
    /* L4: Aperture radiation efficiency
     *
     * An aperture radiates like a magnetic dipole. Its radiation
     * resistance is:
     *
     *   R_rad = (Z₀·k⁴·α_m²) / (6π)
     *
     * where k = 2π/λ is the wave number and α_m is the
     * magnetic polarizability.
     *
     * The radiation efficiency η_rad = R_rad/(R_rad + R_loss)
     *
     * For small apertures (k·L << 1), efficiency is very low
     * because R_rad ∝ (L/λ)⁴.
     *
     * Example: 10mm circular aperture at 1 GHz:
     *   k·a ≈ 0.105 → R_rad ≈ 0.02 Ω → η_rad ≈ 0.2%
     *
     * Reference: Collin, R.E., "Field Theory of Guided Waves",
     *            2nd Ed, §7.9
     */
    if (!model || freq_hz <= 0.0) return 0.0;

    double k = 2.0 * M_PI * freq_hz / C0;
    double alpha_m = model->polarizability_magnetic_x;
    double alpha_m2 = alpha_m * alpha_m;

    /* Radiation resistance of equivalent magnetic dipole */
    double r_rad = ETA0 * k * k * k * k * alpha_m2 / (6.0 * M_PI);

    /* Assume small loss resistance for sub-wavelength aperture */
    double r_loss = ETA0 * 0.001;  /* ~0.4Ω for small aperture */

    if (r_rad + r_loss <= 0.0) return 0.0;
    return r_rad / (r_rad + r_loss);
}

double bethe_aperture_coupling_db(const aperture_model_t *model,
                                   double freq_hz,
                                   double incident_field_vpm,
                                   shield_region_t region,
                                   double distance_m)
{
    /* L4: Aperture coupling loss from Bethe theory
     *
     * The field transmitted through a small aperture:
     *
     *   E_transmitted ∝ (α_m/λ³) · E_incident
     *
     * The coupling in dB:
     *   C(dB) = 20·log₁₀(E_transmitted/E_incident)
     *         ≈ 20·log₁₀(α_m/λ³)
     *
     * For a circular aperture of radius r:
     *   C(dB) ≈ 20·log₁₀(4r³/(3λ³))
     *         ≈ -120 dB for r=1mm, f=1GHz
     *
     * This shows why small apertures provide excellent shielding
     * at low frequencies: the coupling scales as (r/λ)³.
     */
    if (!model || freq_hz <= 0.0) return 0.0;

    double lambda = C0 / freq_hz;
    double lambda3 = lambda * lambda * lambda;

    double alpha_eff = model->polarizability_magnetic_x;
    if (model->polarizability_magnetic_y > alpha_eff) {
        alpha_eff = model->polarizability_magnetic_y;
    }

    if (alpha_eff <= 0.0 || lambda3 <= 0.0) return -300.0;

    /* Field coupling: E_t/E_i ≈ α_m/λ³ */
    double coupling_magnitude = alpha_eff / lambda3;

    if (coupling_magnitude < 1e-15) return -300.0;

    double coupling_db = 20.0 * log10(coupling_magnitude);

    /* Distance correction: near-field effect */
    if (region == SHIELD_REGION_NEAR_E || region == SHIELD_REGION_NEAR_H) {
        double near_correction = 20.0 * log10(lambda / (2.0 * M_PI * distance_m));
        coupling_db += near_correction;
    }

    return coupling_db;
}

/* =========================================================================
 * L4: Waveguide-Below-Cutoff (WBC) Attenuation
 * ========================================================================= */

double waveguide_below_cutoff_attenuation(const aperture_geom_t *geom,
                                           double freq_hz)
{
    /* L4: Waveguide-below-cutoff attenuation
     *
     * When an aperture has significant depth (panel thickness),
     * it behaves as a waveguide operating below cutoff.
     *
     * For rectangular WBC:
     *   f_c = c/(2a)  where a is the largest cross-section dimension
     *
     * For circular WBC (TE11 mode):
     *   f_c = 1.841·c/(2π·r)
     *
     * Below cutoff (f < f_c):
     *   α = (2π/λ)·√(1 - (f/f_c)²)  [Np/m]
     *
     *   A_WBC(dB) = 8.686 · α · t
     *
     * where t is the panel thickness (depth of WBC).
     *
     * For f << f_c (deeply below cutoff):
     *   α ≈ 2π/λ_c = π/a  [Np/m]
     *   A_WBC ≈ 27.3 · t/a  [dB]
     *
     * Example: 3mm circular hole in 2mm thick panel, f=1GHz:
     *   f_c ≈ 17.5 GHz (for r=1.5mm)
     *   A_WBC ≈ 27.3·2/3 ≈ 18.2 dB additional attenuation
     *
     * Reference: Marcuvitz, N., "Waveguide Handbook", 1951, §2.1
     */
    if (!geom || freq_hz <= 0.0 || geom->panel_thickness_mm <= 0.0) {
        return 0.0;
    }

    double t_m = geom->panel_thickness_mm * 1e-3;
    double fc;

    if (geom->shape == APERTURE_SHAPE_CIRCULAR) {
        double r_m = geom->radius_mm * 1e-3;
        if (r_m <= 0.0) return 0.0;
        /* TE11 cutoff for circular waveguide */
        fc = 1.8412 * C0 / (2.0 * M_PI * r_m);
    } else {
        /* Rectangular WBC: largest dimension */
        double a_m = (geom->width_mm > geom->height_mm)
                     ? geom->width_mm * 1e-3
                     : geom->height_mm * 1e-3;
        if (a_m <= 0.0) return 0.0;
        fc = C0 / (2.0 * a_m);
    }

    if (freq_hz >= fc) {
        /* At or above cutoff: no WBC attenuation */
        return 0.0;
    }

    double lambda = C0 / freq_hz;
    double alpha_np_per_m = (2.0 * M_PI / lambda) *
                             sqrt(1.0 - (freq_hz * freq_hz) / (fc * fc));

    double atten_db = 8.685889638065035 * alpha_np_per_m * t_m;

    return atten_db;
}

/* =========================================================================
 * L5: Robinson Enclosure SE Method
 * ========================================================================= */

int robinson_enclosure_se(const aperture_geom_t *aperture,
                           double enclosure_width_m,
                           double enclosure_height_m,
                           double enclosure_depth_m,
                           double observation_x_m,
                           double observation_y_m,
                           double observation_z_m,
                           double freq_hz,
                           double *se_electric_db,
                           double *se_magnetic_db)
{
    /* L5: Robinson's analytical enclosure SE model
     *
     * Robinson et al. (1998) developed an analytical formulation
     * combining:
     *   1. Transmission line model for the enclosure as a
     *      shorted waveguide
     *   2. Bethe's small aperture theory for the front-panel
     *      aperture coupling
     *
     * The model treats the enclosure as a rectangular waveguide
     * shorted at one end, with the aperture modeled as a
     * coplanar strip transmission line.
     *
     * Key result: SE depends strongly on observation position
     * due to standing wave patterns inside the enclosure.
     *
     * Input impedance at observation point:
     *   Z_in = j·Z_g · tan(k_g·(d-z))
     *
     * where Z_g is the waveguide modal impedance and k_g is
     * the waveguide propagation constant.
     *
     * Reference: Robinson, M.P., et al., "Analytical Formulation
     *            for the Shielding Effectiveness of Enclosures
     *            with Apertures", IEEE Trans EMC, Vol. 40, No. 3, 1998
     */
    if (!aperture || !se_electric_db || !se_magnetic_db) return -1;

    double a = enclosure_width_m;
    double b = enclosure_height_m;
    double d = enclosure_depth_m;

    if (a <= 0.0 || b <= 0.0 || d <= 0.0 || freq_hz <= 0.0) return -1;

    double lambda = C0 / freq_hz;
    double k0 = 2.0 * M_PI / lambda;

    /* Waveguide TE10 mode impedance */
    double kc = M_PI / a;  /* TE10 cutoff wave number */
    double k_cutoff = M_PI / a;

    if (k0 <= k_cutoff) {
        /* Below waveguide cutoff: very high SE */
        if (se_electric_db) *se_electric_db = 150.0;
        if (se_magnetic_db) *se_magnetic_db = 120.0;
        return 0;
    }

    double kg = sqrt(k0 * k0 - kc * kc);
    double zg = ETA0 / sqrt(1.0 - (kc * kc) / (k0 * k0));

    /* Aperture impedance (simplified coplanar strip model) */
    double l_ap;
    if (aperture->shape == APERTURE_SHAPE_CIRCULAR) {
        l_ap = aperture->radius_mm * 1e-3 * M_PI;  /* Effective length */
    } else {
        l_ap = aperture->width_mm * 1e-3;
    }

    double w_ap;
    if (aperture->shape == APERTURE_SHAPE_CIRCULAR) {
        w_ap = aperture->radius_mm * 1e-3 * 2.0;
    } else {
        w_ap = aperture->height_mm * 1e-3;
    }

    double zap = 0.5 * (l_ap / a) * zg;  /* Aperture impedance factor */

    /* Reflection coefficient at aperture plane */
    double gamma_aperture = (zap - zg) / (zap + zg);

    /* SE at observation point */
    double z_obs = observation_z_m;
    double x_obs = observation_x_m;

    /* Standing wave pattern: E ∝ sin(kg·(d-z))
     *                      H ∝ cos(kg·(d-z)) */
    double e_pattern = sin(kg * (d - z_obs));
    double h_pattern = cos(kg * (d - z_obs));

    /* Also depends on x position: TE10 mode: E ∝ sin(πx/a) */
    e_pattern *= sin(M_PI * x_obs / a);

    /* SE: ratio of field with/without enclosure
     * Approximate: SE ≈ 20·log₁₀(1/|S21|) from equivalent circuit */
    double s21_e = (1.0 + gamma_aperture) * e_pattern * (zap / zg);
    double s21_h = (1.0 + gamma_aperture) * h_pattern * (zap / zg);

    if (se_electric_db) {
        double s21_e_mag = fabs(s21_e);
        if (s21_e_mag > 0.0) {
            *se_electric_db = -20.0 * log10(s21_e_mag);
        } else {
            *se_electric_db = 150.0;
        }
    }

    if (se_magnetic_db) {
        double s21_h_mag = fabs(s21_h);
        if (s21_h_mag > 0.0) {
            *se_magnetic_db = -20.0 * log10(s21_h_mag);
        } else {
            *se_magnetic_db = 150.0;
        }
    }

    return 0;
}

/* =========================================================================
 * L6: Seam and Gasket Shielding
 * ========================================================================= */

double seam_leakage_power(const seam_config_t *seam,
                           double freq_hz,
                           double incident_field_dbm,
                           double enclosure_volume_m3)
{
    /* L6: Power leakage through seams
     *
     * A seam behaves as a slot antenna when its length approaches
     * λ/2. The radiated power through the seam:
     *
     *   P_leak = (|V_seam|² / R_rad) · η_rad
     *
     * where V_seam is the voltage induced across the seam by
     * the incident field, and R_rad is the radiation resistance.
     *
     * For a resonant slot (L ≈ λ/2):
     *   R_rad ≈ 73 Ω, η_rad ≈ 1
     *
     * For sub-resonant slot (L << λ/2):
     *   R_rad ∝ (L/λ)², η_rad ∝ (L/λ)⁴
     *
     * Practical observation: a 1mm gap in a 1m seam reduces
     * enclosure SE from 80 dB to ~30 dB at 1 GHz.
     */
    if (!seam || freq_hz <= 0.0) return -200.0;  /* -200 dBm ≈ no leakage */

    double lambda = C0 / freq_hz;
    double l_over_lambda = seam->length_m / lambda;

    /* Slot radiation efficiency scaling */
    double rad_efficiency;
    if (l_over_lambda >= 0.5) {
        /* At or above resonance: near 100% coupling */
        rad_efficiency = 1.0;
    } else if (l_over_lambda >= 0.1) {
        rad_efficiency = l_over_lambda * 2.0;
    } else {
        /* Deeply sub-wavelength: ∝ (L/λ)⁴ */
        rad_efficiency = pow(l_over_lambda, 4.0) * 16.0;
    }

    /* Contact resistance reduces effective coupling */
    double contact_factor;
    if (seam->contact_resistance_ohm < 0.001) {
        contact_factor = 1.0;
    } else if (seam->contact_resistance_ohm < 0.01) {
        contact_factor = 0.7;
    } else if (seam->contact_resistance_ohm < 0.1) {
        contact_factor = 0.3;
    } else {
        contact_factor = 0.05;
    }

    /* Leakage power: incident power coupled through seam
     * scaled by radiation efficiency, contact quality, and
     * enclosure loading */
    double leakage = incident_field_dbm +
                     10.0 * log10(rad_efficiency * contact_factor);

    return leakage;
}

double gasket_shielding_effectiveness(const seam_config_t *seam,
                                       double freq_hz)
{
    /* L6: Conductive gasket SE
     *
     * Gasket types and typical performance:
     *
     * 1. Wire mesh (Monel): 60-80 dB up to 1 GHz
     * 2. Conductive elastomer (Ag/Al): 70-90 dB up to 10 GHz
     * 3. Finger stock (BeCu): 80-100 dB up to 10 GHz
     * 4. Conductive fabric over foam: 50-70 dB up to 1 GHz
     *
     * SE depends on:
     *   - Contact resistance (∝ pressure)
     *   - Gasket conductivity
     *   - Compression (30-50% for elastomers)
     *   - Frequency (higher f → lower SE)
     */
    if (!seam) return 0.0;

    /* Base SE from gasket conductivity */
    double base_se = 20.0 * log10(seam->gasket_conductivity / 10.0);

    if (base_se < 0.0) base_se = 0.0;

    /* Compression effect: 30-50% = optimal */
    double comp = seam->gasket_compression_percent;
    double comp_factor;
    if (comp >= 30.0 && comp <= 50.0) {
        comp_factor = 1.0;
    } else if (comp >= 20.0 && comp < 30.0) {
        comp_factor = 0.8;
    } else if (comp > 50.0 && comp <= 70.0) {
        comp_factor = 0.9;  /* Slightly degraded from over-compression */
    } else {
        comp_factor = 0.4;
    }

    /* Frequency roll-off: SE decreases ~6dB/octave above 100 MHz
     * due to increasing gasket inductance */
    double freq_factor;
    if (freq_hz < 100e6) {
        freq_factor = 1.0;
    } else {
        freq_factor = 1.0 / sqrt(freq_hz / 100e6);
    }

    /* Screw spacing: closer screws = better compression uniformity */
    double screw_factor;
    if (seam->screw_spacing_mm <= 25.0) {
        screw_factor = 1.0;
    } else if (seam->screw_spacing_mm <= 50.0) {
        screw_factor = 0.85;
    } else if (seam->screw_spacing_mm <= 100.0) {
        screw_factor = 0.6;
    } else {
        screw_factor = 0.3;
    }

    return base_se * comp_factor * freq_factor * screw_factor;
}

/* =========================================================================
 * L6: Honeycomb Waveguide Ventilation
 * ========================================================================= */

int honeycomb_waveguide_attenuation(double cell_diameter_mm,
                                     double depth_mm,
                                     double freq_hz,
                                     double *attenuation_db)
{
    /* L6: Honeycomb waveguide ventilation panel
     *
     * Honeycomb panels provide airflow while maintaining RF
     * shielding through waveguide-below-cutoff principle.
     *
     * Each cell is a circular waveguide with:
     *   f_c(TE11) = 1.841·c/(π·D) where D is cell diameter
     *
     * For typical honeycomb (D=3.2mm, depth=12.7mm):
     *   f_c ≈ 54.9 GHz
     *
     * At 10 GHz (well below cutoff):
     *   α ≈ 2π/λ_c = 2π·D/(1.841·λ) ≈ 1084 Np/m
     *   A ≈ 8.686·α·t ≈ 120 dB for 12.7mm depth
     *
     * Commercial honeycomb vents (Laird, Parker Chomerics):
     *   - 3.2mm cell: SE ≈ 50 dB @ 10 GHz (12.7mm thick)
     *   - 1.6mm cell: SE ≈ 70 dB @ 18 GHz
     *
     * Reference: Laird Technologies, "EMI Shielding Theory",
     *            Application Note, 2015
     */
    if (!attenuation_db || cell_diameter_mm <= 0.0 || depth_mm <= 0.0) {
        return -1;
    }

    double r_m = cell_diameter_mm * 0.5 * 1e-3;
    double t_m = depth_mm * 1e-3;

    /* TE11 cutoff for circular waveguide */
    double fc = 1.8412 * C0 / (2.0 * M_PI * r_m);

    if (freq_hz <= 0.0) {
        *attenuation_db = 0.0;
        return -1;
    }

    if (freq_hz >= fc) {
        /* Above cutoff: no WBC attenuation, only ohmic loss */
        *attenuation_db = 0.5;  /* Minimal attenuation */
        return 0;
    }

    double lambda = C0 / freq_hz;
    double alpha_np = (2.0 * M_PI / lambda) *
                      sqrt(1.0 - (freq_hz * freq_hz) / (fc * fc));

    *attenuation_db = 8.686 * alpha_np * t_m;

    return 0;
}

/* =========================================================================
 * L6: Cable Penetration and Enclosure Q
 * ========================================================================= */

double cable_penetration_leakage(double freq_hz,
                                  double cable_diameter_mm,
                                  double penetration_hole_mm,
                                  double shield_contact_ohm)
{
    /* L6: Cable penetration leakage
     *
     * When a cable enters a shielded enclosure, the annular gap
     * between the cable and the enclosure wall creates a leakage
     * path. This is one of the most common SE failure modes.
     *
     * The annular gap acts as a coaxial WBC:
     * Cutoff frequency for coaxial TE11 mode:
     *   f_c ≈ c/(π·(r_outer + r_inner))
     *
     * For tight-fitting penetration (gap < 1mm):
     *   f_c is very high → good WBC attenuation
     *
     * Best practices:
     *   - Use shielded connectors with 360° contact to enclosure
     *   - Conductive gasket at penetration point
     *   - Shield termination at entry point (not inside)
     *
     * Reference: Ott, "EMC Engineering", §9.6 (Cable Shielding)
     */
    double r_outer = penetration_hole_mm * 0.5 * 1e-3;
    double r_inner = cable_diameter_mm * 0.5 * 1e-3;
    double gap_mm = (penetration_hole_mm - cable_diameter_mm) * 0.5;

    if (r_outer <= 0.0 || r_inner < 0.0 || r_inner > r_outer) {
        return -300.0;  /* No penetration */
    }

    if (gap_mm <= 0.0) {
        return -200.0;  /* Perfect fit: very high isolation */
    }

    double lambda = C0 / freq_hz;

    /* Gap as a slot antenna: effective length = circumference */
    double circumference = 2.0 * M_PI * r_outer;
    double l_over_lambda = circumference / lambda;

    /* Coupling through annular gap */
    double coupling;
    if (l_over_lambda < 0.1) {
        /* Sub-wavelength: coupling ∝ (L/λ)³ from Bethe theory */
        coupling = l_over_lambda * l_over_lambda * l_over_lambda;
    } else {
        coupling = l_over_lambda;
    }

    /* Shield contact quality */
    double contact_db;
    if (shield_contact_ohm < 0.001) {
        contact_db = 80.0;
    } else if (shield_contact_ohm < 0.01) {
        contact_db = 60.0;
    } else if (shield_contact_ohm < 0.1) {
        contact_db = 40.0;
    } else if (shield_contact_ohm < 1.0) {
        contact_db = 20.0;
    } else {
        contact_db = 5.0;
    }

    /* Leakage = coupling converted to dB */
    double leakage_db = -20.0 * log10(coupling);

    /* Limited by contact quality */
    if (leakage_db > contact_db) {
        leakage_db = contact_db;
    }

    return leakage_db;
}

double enclosure_q_from_leakage(double enclosure_volume_m3,
                                 double total_aperture_area_m2,
                                 double freq_hz)
{
    /* L6: Enclosure Q factor from leakage
     *
     * An imperfectly sealed enclosure behaves like a cavity
     * with loss from aperture radiation:
     *
     *   Q_leak = ω·W_stored / P_radiated
     *
     * where P_radiated is the power escaping through apertures.
     *
     * For an electrically large enclosure with small apertures:
     *   Q_leak ≈ (4π·V)/(λ·A_eff)
     *
     * where A_eff is the total effective aperture area
     * (accounting for Bethe coupling efficiency).
     *
     * For typical enclosure with 0.1% aperture area:
     *   Q_leak ≈ 100-1000 at GHz frequencies
     *
     * Reference: Hill, D.A., "Electromagnetic Fields in Cavities",
     *            IEEE Press, 2009
     */
    if (enclosure_volume_m3 <= 0.0 || freq_hz <= 0.0) return -1.0;

    double lambda = C0 / freq_hz;

    /* Effective aperture area: real apertures have reduced
     * efficiency due to WBC and small-aperture effects */
    double a_eff = total_aperture_area_m2;
    if (total_aperture_area_m2 > 0.0) {
        /* Bethe efficiency factor: (k·L)² for small apertures */
        double L_eff = sqrt(total_aperture_area_m2);
        double kL = 2.0 * M_PI * L_eff / lambda;
        if (kL < 1.0) {
            a_eff *= kL * kL;
        }
    }

    if (a_eff <= 0.0) return 1e9;  /* Perfectly sealed → very high Q */

    double q_leak = 4.0 * M_PI * enclosure_volume_m3 / (lambda * a_eff);

    return (q_leak > 0.0) ? q_leak : -1.0;
}

/* =========================================================================
 * L7: Leak Detection and EMC Diagnostics
 * ========================================================================= */

int leak_detection_sensitivity(double leakage_power_dbm,
                                double receiver_sensitivity_dbm,
                                double antenna_gain_dbi,
                                double *max_detection_distance_m)
{
    /* L7: Leak detection range estimation
     *
     * In EMC troubleshooting, near-field probes and spectrum
     * analyzers are used to locate leakage sources in shielded
     * enclosures. The detection range depends on:
     *
     *   P_rx = P_leak + G_tx + G_rx - FSPL
     *
     * where FSPL = 20·log₁₀(4πd/λ) is the free-space path loss.
     *
     * Solving for maximum detection distance:
     *   d_max = (λ/4π)·10^((P_leak + G - P_sens)/20)
     *
     * Practical example:
     *   - Leak power: -30 dBm
     *   - Receiver sensitivity: -100 dBm
     *   - Probe gain: 3 dBi
     *   → d_max ≈ 470 m at 1 GHz (free space)
     *
     * In practice, near-field probes have much shorter range
     * (cm to m) but this gives an upper bound.
     */
    if (!max_detection_distance_m) return -1;

    double lambda = C0 / 1e9;  /* Assume 1 GHz for detection */

    /* Link budget: margin = P_leak + G - P_sens */
    double margin_db = leakage_power_dbm + antenna_gain_dbi
                       - receiver_sensitivity_dbm;

    /* FSPL = 20·log₁₀(4πd/λ) → d = (λ/4π)·10^(FSPL/20) */
    double freespace_loss_db = margin_db;
    if (freespace_loss_db < 0.0) {
        *max_detection_distance_m = 0.0;
        return 0;
    }

    *max_detection_distance_m = (lambda / (4.0 * M_PI)) *
                                 pow(10.0, freespace_loss_db / 20.0);

    return 0;
}
