#ifndef SMA_CONNECTOR_H
#define SMA_CONNECTOR_H

/**
 * @file    sma_connector.h
 * @brief   SMA Connector Definitions — L1 Definitions
 * @section Knowledge Coverage
 *   L1: Core definitions — SMA types, impedance standards, mechanical dimensions
 *   L2: Core concepts — connector parasitics, frequency limits, power handling
 *   L4: Fundamental laws — skin effect in connector body, dielectric loss in insulator
 *
 * @section Course Alignment
 *   TUM — High-Frequency Engineering (connector characterization)
 *   Stanford EE359 — Wireless (RF front-end interfaces)
 *   ETH 227-0455 — EM Waves & Guided Structures
 */

#include <stddef.h>
#include <stdint.h>
#include <math.h>
#include <complex.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ============================================================================
 * L1: Core Definitions — SMA Connector Physical & Electrical Parameters
 * ============================================================================ */

/** SMA connector orientation types (IEC 60169-15) */
typedef enum {
    SMA_ORIENT_STRAIGHT      = 0,  /**< Straight plug/jack */
    SMA_ORIENT_RIGHT_ANGLE   = 1,  /**< Right-angle (90°) */
    SMA_ORIENT_BULKHEAD      = 2,  /**< Bulkhead mount */
    SMA_ORIENT_EDGE_MOUNT    = 3,  /**< Edge-mount (PCB end-launch) */
    SMA_ORIENT_VERTICAL      = 4,  /**< Vertical PCB mount */
    SMA_ORIENT_PANEL_MOUNT   = 5,  /**< Panel mount with flange */
    SMA_ORIENT_COUNT         = 6
} sma_orientation_t;

/** SMA connector gender */
typedef enum {
    SMA_MALE     = 0,  /**< Plug — inner pin, outer threaded nut */
    SMA_FEMALE   = 1,  /**< Jack — inner socket, outer threaded body */
    SMA_GENDER_COUNT = 2
} sma_gender_t;

/** SMA impedance variants */
typedef enum {
    SMA_Z_50_OHM  = 0,  /**< Standard 50 Ω — most common */
    SMA_Z_75_OHM  = 1,  /**< 75 Ω variant — video/CATV */
    SMA_Z_CUSTOM   = 2   /**< Custom impedance */
} sma_impedance_standard_t;

/** Mechanical dimensions per MIL-STD-348 (all in mm) */
typedef struct {
    double inner_conductor_diameter;  /**< Center pin diameter (male) or socket ID (female) */
    double dielectric_outer_diameter; /**< PTFE dielectric outer diameter */
    double outer_conductor_id;        /**< Outer conductor inner diameter */
    double outer_conductor_od;        /**< Outer conductor outer diameter */
    double coupling_nut_thread;       /**< 1/4-36 UNS thread diameter */
    double reference_plane_offset;    /**< Offset from mechanical ref to electrical ref plane */
    double pin_depth;                 /**< Mating depth of center pin */
} sma_mechanical_dims_t;

/** Standard SMA 50 Ω mechanical dimensions (MIL-STD-348 / IEC 60169-15) */
#define SMA50_INNER_DIAMETER_MM    1.270   /**< Center conductor diameter */
#define SMA50_DIELECTRIC_OD_MM     4.100   /**< PTFE dielectric outer diameter */
#define SMA50_OUTER_ID_MM          4.140   /**< Outer conductor inner diameter */
#define SMA50_OUTER_OD_MM          6.350   /**< Outer conductor outer diameter (1/4 inch) */
#define SMA50_THREAD_SIZE_INCH     0.250   /**< 1/4-36 UNS thread nominal */
#define SMA50_PTFE_ER              2.05    /**< PTFE relative permittivity */
#define SMA50_TAND                  0.0004  /**< PTFE loss tangent at 10 GHz */

/** Electrical characteristics — standard 50 Ω SMA */
typedef struct {
    double characteristic_impedance;  /**< Z₀ = 50 ± 0.5 Ω (precision) or ±2 Ω (standard) */
    double frequency_max_ghz;         /**< Maximum operating frequency (mode-free) */
    double vswr_max;                  /**< Maximum VSWR over rated bandwidth */
    double insertion_loss_db;         /**< Typical insertion loss at 18 GHz */
    double return_loss_db;            /**< Typical return loss > 20 dB */
    double power_rating_watts;        /**< CW power rating at 1 GHz, sea level */
    double rf_leakage_db;             /**< RF leakage shielding effectiveness */
    double dielectric_withstand_v;    /**< Dielectric withstand voltage (RMS, sea level) */
    double contact_resistance_mohm;   /**< Center contact resistance */
    double outer_contact_resistance_mohm; /**< Outer contact resistance */
} sma_electrical_params_t;

/** SMA connector full specification structure */
typedef struct {
    const char *designation;             /**< e.g., "SMA-J-P-H-ST-50" */
    sma_orientation_t orientation;
    sma_gender_t gender;
    sma_impedance_standard_t impedance_std;
    sma_mechanical_dims_t mechanical;
    sma_electrical_params_t electrical;
    double operating_temp_min_c;         /**< Minimum operating temperature */
    double operating_temp_max_c;         /**< Maximum operating temperature */
    uint32_t mate_cycle_life;            /**< Rated mating cycles */
} sma_connector_spec_t;

/* ============================================================================
 * L2: Core Concepts — Connector Equivalent Circuit Model
 * ============================================================================ */

/**
 * Lumped-element equivalent circuit parameters for SMA connector transition
 *
 * The connector launch discontinuity can be modeled as:
 *   - Series inductance L_s (from current path interruption in ground return)
 *   - Shunt capacitance C_p (from pad-to-ground fringing fields)
 *   - Series resistance R_s (conductor loss including skin effect)
 *   - Shunt conductance G_p (dielectric loss in board substrate at launch)
 *
 * Reference: Eisenhart, "A Better Microstrip Connector," 1978 MTT-S
 *            Esteban & Rebollar, "Characterization of Coaxial-to-Microstrip Transitions"
 */
typedef struct {
    double L_series_nH;       /**< Series inductance from discontinuity (nH) */
    double C_parallel_pF;     /**< Shunt capacitance from pad/ground coupling (pF) */
    double R_series_ohm;      /**< Series resistance from skin effect + contact (Ω) */
    double G_parallel_mS;     /**< Shunt conductance from dielectric loss (mS) */
    double L_ground_nH;       /**< Ground return path inductance (nH) */
    double C_fringe_pF;       /**< Fringing field capacitance at pad edge (pF) */
    double mutual_L_pH;       /**< Mutual inductance between signal and ground paths (pH) */
} sma_equivalent_circuit_t;

/**
 * Higher-order model: coupled resonances
 *
 * At mmWave frequencies, the simple LC model breaks down.
 * Multiple resonances appear due to:
 *   - Cavity modes between connector body and board edge
 *   - Higher-order coaxial modes (TE11 cutoff ≈ 19 GHz for standard SMA)
 *   - Surface wave excitation on the dielectric substrate
 */
typedef struct {
    double f_resonance_ghz[8];  /**< Resonance frequencies (GHz) */
    double Q_factor[8];         /**< Quality factor of each resonance */
    double coupling_coeff[8];   /**< Coupling coefficient to transmission path */
    int    n_resonances;        /**< Number of significant resonances found */
} sma_resonance_model_t;

/* ============================================================================
 * L4: Conductor Loss Model — Skin Effect
 * ============================================================================ */

/**
 * Compute skin depth for given material at frequency.
 *
 * δ = √(ρ / (π · f · μ₀ · μᵣ))
 *
 * where:
 *   ρ = resistivity (Ω·m)
 *   f = frequency (Hz)
 *   μ₀ = 4π×10⁻⁷ H/m (permeability of free space)
 *   μᵣ = relative permeability
 *
 * @param resistivity_ohm_m  Material resistivity in Ω·m
 * @param frequency_hz       Frequency in Hz
 * @param mu_r               Relative permeability (1.0 for non-magnetic)
 * @return Skin depth in meters
 */
double sma_skin_depth(double resistivity_ohm_m, double frequency_hz, double mu_r);

/**
 * Compute AC resistance of a cylindrical conductor considering skin effect.
 *
 * R_ac = R_dc · (r / (2δ))  for r ≫ δ
 * R_dc = ρ·L / (π·r²)
 *
 * @param resistivity_ohm_m  Conductor resistivity
 * @param radius_m           Conductor radius in meters
 * @param length_m           Conductor length in meters
 * @param frequency_hz       Signal frequency
 * @return AC resistance in Ω
 */
double sma_ac_resistance(double resistivity_ohm_m, double radius_m,
                         double length_m, double frequency_hz);

/**
 * Compute connector center pin loss at frequency.
 * Includes both skin effect and surface roughness correction.
 *
 * @param spec        SMA connector specification
 * @param frequency_hz Operating frequency
 * @param roughness_um Surface roughness RMS in μm
 * @return Center pin loss in dB
 */
double sma_center_pin_loss(const sma_connector_spec_t *spec,
                           double frequency_hz, double roughness_um);

/**
 * Compute dielectric loss in PTFE insulator of SMA connector.
 *
 * α_d = (π·f / c) · √ε_r · tan δ   (loss per unit length, Np/m)
 *
 * @param frequency_hz  Frequency in Hz
 * @param er            Relative permittivity of dielectric
 * @param tan_delta     Loss tangent
 * @param length_m      Dielectric length in meters
 * @return Dielectric loss in dB
 */
double sma_dielectric_loss(double frequency_hz, double er,
                           double tan_delta, double length_m);

/* ============================================================================
 * Constructor & Helper Functions
 * ============================================================================ */

/**
 * Initialize standard 50 Ω SMA connector specification.
 * Uses MIL-STD-348 / IEC 60169-15 dimensional data.
 */
sma_connector_spec_t sma_spec_standard_50ohm(sma_orientation_t orientation,
                                              sma_gender_t gender);

/**
 * Initialize precision 50 Ω SMA connector specification.
 * Tight tolerances for metrology-grade connectors.
 */
sma_connector_spec_t sma_spec_precision_50ohm(sma_orientation_t orientation,
                                               sma_gender_t gender);

/**
 * Compute the TE11 mode cutoff frequency for the SMA coaxial section.
 *
 * f_c(TE11) ≈ c₀ / (π · (a + b) · √ε_r)
 *
 * where a = inner radius, b = outer radius, c₀ = speed of light
 *
 * @param inner_radius_m  Center conductor radius
 * @param outer_radius_m  Outer conductor inner radius
 * @param er              Dielectric relative permittivity
 * @return TE11 cutoff frequency in Hz
 */
double sma_te11_cutoff_frequency(double inner_radius_m,
                                  double outer_radius_m, double er);

/**
 * Compute TEM mode propagation constant for SMA coaxial line.
 *
 * γ = α_c + α_d + jβ
 * β = 2π·f / c₀ · √ε_r
 *
 * @param spec         SMA connector specification
 * @param frequency_hz Operating frequency
 * @return Complex propagation constant (Np/m + j·rad/m)
 */
double complex sma_propagation_constant(const sma_connector_spec_t *spec,
                                         double frequency_hz);

/**
 * Get characteristic impedance from dimensional ratio (coaxial line formula).
 *
 * Z₀ = (60 / √ε_r) · ln(b/a)
 *
 * @param inner_radius_m Center conductor radius
 * @param outer_radius_m Outer conductor inner radius
 * @param er             Dielectric permittivity
 * @return Characteristic impedance in Ω
 */
double sma_coaxial_z0(double inner_radius_m, double outer_radius_m, double er);

/**
 * Compute optimal dimensions for target coaxial impedance.
 * Given outer_radius and er, compute required inner_radius.
 *
 * a = b · exp(-Z₀·√ε_r / 60)
 *
 * @param target_z0_ohm  Desired characteristic impedance
 * @param outer_radius_m Outer conductor inner radius
 * @param er             Dielectric permittivity
 * @return Required inner conductor radius in meters
 */
double sma_coaxial_inner_radius(double target_z0_ohm,
                                 double outer_radius_m, double er);

/**
 * Convert mechanical dimensions to electrical impedance.
 * Validates that the coaxial formula holds (TEM mode, a < b).
 *
 * @param dims  SMA mechanical dimensions
 * @return Characteristic impedance, or -1 on error
 */
double sma_validate_impedance(const sma_mechanical_dims_t *dims);

#ifdef __cplusplus
}
#endif

#endif /* SMA_CONNECTOR_H */
