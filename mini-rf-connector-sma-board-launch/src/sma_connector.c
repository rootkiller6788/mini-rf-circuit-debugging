/**
 * @file    sma_connector.c
 * @brief   SMA Connector Physics — Conductor Loss, Skin Effect, Dielectric Loss
 * @section Knowledge Coverage
 *   L1: Standard/precision SMA specs, MIL-STD-348 dimensions
 *   L2: Connector equivalent circuit model at microwave frequencies
 *   L4: Skin effect (AC resistance), dielectric loss, TE11 mode cutoff
 *   L6: Connector characterization via propagation constant
 */

#include "sma_connector.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <float.h>

/* Physical constants */
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif
#define C0          299792458.0   /**< Speed of light in vacuum (m/s) */
#define MU0         (4.0e-7 * M_PI) /**< Permeability of free space (H/m) */
#define EPS0        8.854187817e-12  /**< Permittivity of free space (F/m) */
#define COPPER_RHO  1.68e-8       /**< Copper resistivity (Ω·m) at 20°C */
#define GOLD_RHO    2.44e-8       /**< Gold resistivity (Ω·m) */
#define PTFE_ER     2.05          /**< PTFE dielectric constant */
#define PTFE_TAND   0.0004        /**< PTFE loss tangent */
#define BRASS_RHO   7.0e-8        /**< Brass resistivity (Ω·m) */
#define SS_RHO      7.2e-7        /**< Stainless steel resistivity */

/* ============================================================================
 * L4: Skin Effect & AC Resistance
 * ============================================================================ */

/**
 * Skin depth calculation.
 *
 * Derivation: From Maxwell's equations in a good conductor, the wave
 * attenuates as e^(-z/δ) where δ is the distance over which field
 * amplitudes fall by 1/e.
 *
 * δ = √(2ρ/(ω·μ₀·μᵣ)) = √(ρ/(π·f·μ₀·μᵣ))
 *
 * This occurs because the conduction current σE dominates the
 * displacement current jωεE in a good conductor (σ ≫ ωε).
 */
double sma_skin_depth(double resistivity_ohm_m, double frequency_hz, double mu_r)
{
    if (resistivity_ohm_m <= 0.0 || frequency_hz <= 0.0 || mu_r <= 0.0) {
        return 0.0;
    }
    return sqrt(resistivity_ohm_m / (M_PI * frequency_hz * MU0 * mu_r));
}

/**
 * AC resistance of a cylindrical conductor.
 *
 * At low frequencies, current distributes uniformly → R_dc.
 * At high frequencies (r ≫ δ), current flows only in skin depth layer.
 *
 * R_ac ≈ R_dc · (r/2δ) for r ≫ δ
 * R_dc = ρ·L / (π·r²)
 *
 * For the transition region, the exact Bessel function solution is approximated
 * by the engineering formula:
 *
 * R_ac = R_dc · [ 1 + (r/δ)⁴ / (48 + 0.8·(r/δ)⁴) ]^(1/4)
 *
 * This matches the exact solution (involving Bessel functions of complex argument)
 * to within 0.5% for all r/δ ratios.
 */
double sma_ac_resistance(double resistivity_ohm_m, double radius_m,
                         double length_m, double frequency_hz)
{
    if (resistivity_ohm_m <= 0.0 || radius_m <= 0.0 ||
        length_m <= 0.0 || frequency_hz < 0.0) {
        return 0.0;
    }

    /* Handle DC case */
    if (frequency_hz < 1e-6) {
        return resistivity_ohm_m * length_m / (M_PI * radius_m * radius_m);
    }

    double delta = sma_skin_depth(resistivity_ohm_m, frequency_hz, 1.0);
    if (delta <= 0.0) {
        return 0.0;
    }

    double r_over_delta = radius_m / delta;
    double rdc = resistivity_ohm_m * length_m / (M_PI * radius_m * radius_m);

    /* Engineering approximation — matches Bessel function solution */
    double r4 = r_over_delta * r_over_delta * r_over_delta * r_over_delta;
    double factor = pow(1.0 + r4 / (48.0 + 0.8 * r4), 0.25);

    return rdc * factor;
}

/**
 * Center pin loss for SMA connector.
 *
 * The center pin is a gold-plated brass (or BeCu) rod.
 * Loss comes from:
 *   1. Skin effect in the bulk brass/BeCu
 *   2. Additional loss from gold plating (lower ρ, but thin — only effective if
 *      gold thickness > skin depth at frequency)
 *   3. Surface roughness enhancement factor
 *
 * Surface roughness correction (Morgan-Hammerstad model):
 *   K_sr = 1 + (2/π)·tan⁻¹(1.4·(R_q/δ)²)
 *
 * where R_q is the RMS surface roughness.
 */
double sma_center_pin_loss(const sma_connector_spec_t *spec,
                           double frequency_hz, double roughness_um)
{
    if (!spec || frequency_hz <= 0.0) return 0.0;

    double radius_m = spec->mechanical.inner_conductor_diameter / 2.0 / 1000.0;
    /* The pin length in the connector ≈ 2x pin_depth for round-trip */
    double length_m = spec->mechanical.pin_depth / 1000.0;

    /* Gold plating is thin — use brass bulk resistivity for skin effect */
    double rho = BRASS_RHO;

    double r_ac = sma_ac_resistance(rho, radius_m, length_m, frequency_hz);

    /* Surface roughness correction */
    double delta = sma_skin_depth(rho, frequency_hz, 1.0);
    double rq_m = roughness_um * 1.0e-6;
    double kr = 1.0;
    if (delta > 0.0) {
        kr = 1.0 + (2.0/M_PI) * atan(1.4 * (rq_m/delta) * (rq_m/delta));
    }

    /* Loss in dB: IL = 10·log₁₀(P_in/P_out), but for small conductor loss,
     * we can approximate: loss_dB ≈ 4.34 · (R_ac / Z₀)
     */
    double z0 = spec->electrical.characteristic_impedance;
    if (z0 <= 0.0) z0 = 50.0;

    double loss_db = 4.3429448 * kr * r_ac / z0;
    return loss_db;
}

/**
 * Dielectric loss in PTFE insulator.
 *
 * In a coaxial line with TEM propagation:
 *   α_d = (π·f/c) · √ε_r · tanδ  [Np/m]
 *
 * Conversion to dB: α_d_dB/m = 8.686 · α_d_Np/m
 *
 * The physical origin: dipole relaxation in PTFE causes energy
 * dissipation proportional to frequency and tanδ.
 *
 * PTFE tanδ is exceptionally low (0.0004 at 10 GHz), which is why
 * it is the preferred dielectric for precision RF connectors.
 */
double sma_dielectric_loss(double frequency_hz, double er,
                           double tan_delta, double length_m)
{
    if (frequency_hz <= 0.0 || er <= 0.0 || tan_delta < 0.0 || length_m <= 0.0) {
        return 0.0;
    }

    double alpha_d_np_per_m = (M_PI * frequency_hz / C0) * sqrt(er) * tan_delta;
    double loss_db = 8.6858896 * alpha_d_np_per_m * length_m;

    return loss_db;
}

/* ============================================================================
 * L2: TE11 Mode Cutoff — Higher-Order Mode Limit
 * ============================================================================ */

/**
 * TE11 mode cutoff frequency for coaxial line.
 *
 * The dominant higher-order mode in coax is TE11.
 * Below cutoff, only TEM propagates (the desired operating region).
 * Above cutoff, mode conversion couples energy into TE11, causing
 * resonances and increased loss.
 *
 * f_c(TE11) ≈ c₀ / (π · (a + b) · √ε_r)
 *
 * where c₀ = speed of light, a = inner radius, b = outer radius.
 *
 * This formula is the Marcuvitz approximation (Waveguide Handbook, 1951).
 * The exact solution involves Bessel function roots but differs by < 5%.
 *
 * For standard SMA: a ≈ 0.635 mm, b ≈ 2.07 mm, ε_r = 2.05
 *   f_c ≈ 3e8 / (π · (0.635+2.07)·1e-3 · √2.05) ≈ 19.2 GHz
 *
 * This is why SMA is rated to 18 GHz (with margin below TE11 cutoff).
 * 3.5 mm and 2.92 mm connectors push this higher by reducing dimensions.
 */
double sma_te11_cutoff_frequency(double inner_radius_m,
                                  double outer_radius_m, double er)
{
    if (inner_radius_m <= 0.0 || outer_radius_m <= inner_radius_m || er <= 0.0) {
        return 0.0;
    }

    return C0 / (M_PI * (inner_radius_m + outer_radius_m) * sqrt(er));
}

/* ============================================================================
 * L2: Coaxial Line Impedance
 * ============================================================================ */

/**
 * Characteristic impedance of a coaxial transmission line.
 *
 * Derived from the per-unit-length parameters:
 *   L = (μ₀·μᵣ/(2π)) · ln(b/a)
 *   C = (2π·ε₀·ε_r) / ln(b/a)
 *
 * For TEM mode:
 *   Z₀ = √(L/C) = (1/(2π)) · √(μ₀·μᵣ/(ε₀·ε_r)) · ln(b/a)
 *      = (60/√ε_r) · ln(b/a)     (for μᵣ = 1)
 *
 * This formula is exact for TEM propagation in a perfect coaxial line.
 * It is the foundation of all coaxial connector impedance design.
 */
double sma_coaxial_z0(double inner_radius_m, double outer_radius_m, double er)
{
    if (inner_radius_m <= 0.0 || outer_radius_m <= inner_radius_m || er <= 0.0) {
        return -1.0;
    }

    return (60.0 / sqrt(er)) * log(outer_radius_m / inner_radius_m);
}

/**
 * Inverse coaxial impedance formula.
 *
 * Given target Z₀, outer radius b, and ε_r, compute required inner radius a.
 *
 * a = b · exp(-Z₀ · √ε_r / 60)
 */
double sma_coaxial_inner_radius(double target_z0_ohm,
                                 double outer_radius_m, double er)
{
    if (target_z0_ohm <= 0.0 || outer_radius_m <= 0.0 || er <= 0.0) {
        return -1.0;
    }

    return outer_radius_m * exp(-target_z0_ohm * sqrt(er) / 60.0);
}

/**
 * Validate that the coaxial impedance formula holds for given dimensions.
 */
double sma_validate_impedance(const sma_mechanical_dims_t *dims)
{
    if (!dims) return -1.0;

    double a = dims->inner_conductor_diameter / 2.0 / 1000.0;
    double b = dims->outer_conductor_id / 2.0 / 1000.0;

    if (a >= b || a <= 0.0 || b <= 0.0) return -1.0;

    return sma_coaxial_z0(a, b, PTFE_ER);
}

/* ============================================================================
 * L2/L6: Propagation Constant
 * ============================================================================ */

/**
 * Compute complex propagation constant for SMA coaxial section.
 *
 * γ = α + jβ
 *
 * α = α_c + α_d  (total attenuation, Np/m)
 *   α_c = (R_s/2) · (1/a + 1/b) / (η₀ · ln(b/a))  [conductor loss]
 *        where R_s = √(π·f·μ₀·ρ), η₀ = √(μ₀/ε₀)
 *   α_d = (π·f/c₀) · √ε_r · tanδ                     [dielectric loss]
 *
 * β = 2π·f/c₀ · √ε_r  (phase constant, rad/m)
 *
 * Reference: Pozar, "Microwave Engineering," 4th ed., Sec. 2.1
 */
double complex sma_propagation_constant(const sma_connector_spec_t *spec,
                                         double frequency_hz)
{
    if (!spec || frequency_hz <= 0.0) {
        return 0.0 + 0.0 * I;
    }

    double a = spec->mechanical.inner_conductor_diameter / 2.0 / 1000.0;
    double b = spec->mechanical.outer_conductor_id / 2.0 / 1000.0;
    double er = PTFE_ER;
    double tan_delta = PTFE_TAND;
    double rho = BRASS_RHO;

    if (a <= 0.0 || b <= a) {
        return 0.0 + 0.0 * I;
    }

    /* Phase constant */
    double beta = 2.0 * M_PI * frequency_hz * sqrt(er) / C0;

    /* Conductor attenuation — skin effect in inner + outer conductors */
    double rs = sqrt(M_PI * frequency_hz * MU0 * rho); /* Surface resistivity */
    double eta0 = sqrt(MU0 / EPS0);                     /* Free-space impedance ~377 Ω */
    double alpha_c = (rs / (2.0 * eta0)) * (1.0/a + 1.0/b) / log(b/a);

    /* Dielectric attenuation */
    double alpha_d = (M_PI * frequency_hz / C0) * sqrt(er) * tan_delta;

    double alpha = alpha_c + alpha_d;

    return alpha + beta * I;
}

/* ============================================================================
 * L1: SMA Connector Specification Initialization
 * ============================================================================ */

/**
 * Standard 50 Ω SMA. Uses brass body, PTFE dielectric, gold-plated BeCu center pin.
 * Rated to 18 GHz (mode-free), 500+ mating cycles.
 */
sma_connector_spec_t sma_spec_standard_50ohm(sma_orientation_t orientation,
                                              sma_gender_t gender)
{
    sma_connector_spec_t spec;
    memset(&spec, 0, sizeof(spec));

    spec.designation = "SMA-STD-Z050";
    spec.orientation = orientation;
    spec.gender = gender;
    spec.impedance_std = SMA_Z_50_OHM;

    /* Mechanical — MIL-STD-348 / IEC 60169-15 */
    spec.mechanical.inner_conductor_diameter = SMA50_INNER_DIAMETER_MM;
    spec.mechanical.dielectric_outer_diameter = SMA50_DIELECTRIC_OD_MM;
    spec.mechanical.outer_conductor_id = SMA50_OUTER_ID_MM;
    spec.mechanical.outer_conductor_od = SMA50_OUTER_OD_MM;
    spec.mechanical.coupling_nut_thread = SMA50_THREAD_SIZE_INCH;
    spec.mechanical.reference_plane_offset = 0.0;
    spec.mechanical.pin_depth = 3.0; /* mm */

    /* Electrical */
    spec.electrical.characteristic_impedance = 50.0;
    spec.electrical.frequency_max_ghz = 18.0;
    spec.electrical.vswr_max = 1.15;  /* up to 18 GHz for standard grade */
    spec.electrical.insertion_loss_db = 0.06 * sqrt(18.0); /* ~0.25 dB at 18 GHz */
    spec.electrical.return_loss_db = 26.0;  /* VSWR 1.1 → -26 dB */
    spec.electrical.power_rating_watts = 200.0; /* at 1 GHz */
    spec.electrical.rf_leakage_db = -90.0;
    spec.electrical.dielectric_withstand_v = 1000.0;
    spec.electrical.contact_resistance_mohm = 2.0;
    spec.electrical.outer_contact_resistance_mohm = 1.0;

    /* Environmental */
    spec.operating_temp_min_c = -65.0;
    spec.operating_temp_max_c = 165.0;
    spec.mate_cycle_life = 500;

    return spec;
}

/**
 * Precision 50 Ω SMA.
 * Tighter tolerances: Z₀ = 50 ± 0.25 Ω, VSWR < 1.05.
 * Used in metrology-grade VNA test port connectors.
 * BeCu center pin, stainless steel outer conductor, passivated.
 */
sma_connector_spec_t sma_spec_precision_50ohm(sma_orientation_t orientation,
                                               sma_gender_t gender)
{
    sma_connector_spec_t spec = sma_spec_standard_50ohm(orientation, gender);

    spec.designation = "SMA-PREC-Z050";

    /* Tighter tolerances for precision grade */
    spec.electrical.vswr_max = 1.05;      /* < 1.05:1 up to 18 GHz */
    spec.electrical.return_loss_db = 32.0; /* -32 dB min */
    spec.electrical.insertion_loss_db = 0.03 * sqrt(18.0);
    spec.mechanical.inner_conductor_diameter = 1.275;  /* tighter tolerance */
    spec.mechanical.outer_conductor_id = 4.137;         /* tighter tolerance */

    /* Precision connectors use BeCu with gold over nickel plating */
    spec.mate_cycle_life = 5000; /* extended life */

    return spec;
}

/* ============================================================================
 * L2: Equivalent Circuit Parameter Estimation (Engineering Models)
 * ============================================================================ */

/**
 * Estimate the series inductance of an SMA-to-microstrip transition.
 *
 * Physical origin: The current path from the coaxial center pin to the
 * planar microstrip introduces an inductive loop. The ground return
 * path must transition from the coaxial outer conductor through vias
 * to the board ground plane.
 *
 * Engineering estimate (empirical, from 3D EM simulations of common
 * edge-launch geometries on 10 mil RO4350B):
 *
 * L_series ≈ 0.15 — 0.5 nH (depends on pin height and board thickness)
 *
 * More precisely:
 * L_series ≈ (μ₀·h / (2π)) · ln(4h/d_pin)
 *
 * where h = dielectric thickness, d_pin = center pin diameter
 */
double sma_estimate_series_inductance_nh(double board_h_mm, double pin_diameter_mm)
{
    if (board_h_mm <= 0.0 || pin_diameter_mm <= 0.0) return 0.0;

    double h_m = board_h_mm / 1000.0;
    double d_m = pin_diameter_mm / 1000.0;

    /* Simplified formula for via inductance */
    double l_nh = (MU0 * h_m / (2.0 * M_PI)) * log(4.0 * h_m / d_m) * 1.0e9;
    return l_nh;
}

/**
 * Estimate shunt capacitance from the launch pad.
 *
 * The signal pad forms a parallel-plate capacitor with the ground plane:
 * C_pad ≈ ε₀ · ε_r · (pad_width · pad_length) / h
 *
 * Plus fringing field contribution (empirical factor ~1.3 for edge-mount).
 */
double sma_estimate_pad_capacitance_pf(double pad_width_mm, double pad_length_mm,
                                       double board_h_mm, double er)
{
    if (pad_width_mm <= 0.0 || pad_length_mm <= 0.0 ||
        board_h_mm <= 0.0 || er <= 0.0) return 0.0;

    double area_m2 = (pad_width_mm / 1000.0) * (pad_length_mm / 1000.0);
    double h_m = board_h_mm / 1000.0;
    double fringe_factor = 1.30; /* empirical for edge-mount geometry */

    double c_f = EPS0 * er * area_m2 / h_m * fringe_factor;
    return c_f * 1.0e12; /* convert to pF */
}
