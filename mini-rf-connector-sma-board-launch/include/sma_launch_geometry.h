#ifndef SMA_LAUNCH_GEOMETRY_H
#define SMA_LAUNCH_GEOMETRY_H

/**
 * @file    sma_launch_geometry.h
 * @brief   SMA Board Launch Geometry — L2/L3 Structures
 * @section Knowledge Coverage
 *   L2: Core concepts — microstrip/CPW/grounded-CPW launch, via stitching,
 *       antipad design, impedance taper
 *   L3: Mathematical structures — transmission line matrices, S-parameter
 *       cascading, conformal mapping for CPW
 *   L6: Canonical problems — edge-mount transition, vertical launch,
 *       right-angle launch, differential launch
 *
 * @section Course Alignment
 *   Berkeley EE117 — EM Waves & Transmission Lines (microstrip/CPW)
 *   Illinois ECE 451 — Microwave Circuits (connector transitions)
 *   Michigan EECS 411 — Microwave Circuits (board launch design)
 *   ETH 227-0455 — EM for High-Frequency Design
 */

#include <stddef.h>
#include <stdint.h>
#include <math.h>
#include <complex.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ============================================================================
 * L1/L2: PCB Stackup & Transmission Line Types
 * ============================================================================ */

/** PCB transmission line topology for SMA launch */
typedef enum {
    TL_MICROSTRIP        = 0,  /**< Standard microstrip on top layer */
    TL_GROUNDED_CPW      = 1,  /**< Grounded coplanar waveguide */
    TL_GCPW              = 1,  /**< Alias for grounded CPW */
    TL_STRIPLINE          = 2,  /**< Stripline (inner layer) */
    TL_DIFFERENTIAL_MS    = 3,  /**< Edge-coupled differential microstrip */
    TL_DIFFERENTIAL_CPW   = 4,  /**< Differential CPW */
    TL_COUNT              = 5
} sma_tline_type_t;

/** PCB substrate material properties */
typedef struct {
    double er;                 /**< Relative permittivity (ε_r) */
    double tan_delta;          /**< Loss tangent at 10 GHz */
    double thickness_mm;       /**< Substrate thickness */
    double copper_thickness_um; /**< Copper cladding thickness (μm) */
    double copper_conductivity_sm; /**< Copper conductivity (S/m), default 5.8e7 */
    double surface_roughness_um;   /**< RMS surface roughness */
    const char *material_name;     /**< e.g., "FR-4", "Rogers RO4350B", "Isola I-Tera MT40" */
} sma_substrate_t;

/** PCB stackup layer description */
typedef struct {
    sma_substrate_t dielectric;  /**< Dielectric material properties */
    double layer_thickness_mm;   /**< This layer's thickness */
    int    is_copper;            /**< 1 if copper layer, 0 if dielectric */
    const char *layer_name;      /**< e.g., "L1_Top", "L2_GND", "L3_Sig" */
} sma_stackup_layer_t;

/** Full PCB stackup */
typedef struct {
    sma_stackup_layer_t layers[12]; /**< Up to 12 layers */
    int n_layers;                   /**< Actual number of layers */
    double total_thickness_mm;      /**< Total board thickness */
} sma_pcb_stackup_t;

/* ============================================================================
 * L2/L6: Board Launch Geometry — e.g., Edge-Mount SMA
 * ============================================================================ */

/**
 * Edge-mount SMA launch geometry.
 *
 * The SMA connector is mounted at the board edge.
 * The center pin lands on a pad connected to a microstrip or CPW line.
 * Ground pins/vias connect the connector body to the board ground plane.
 *
 * Key parameters for minimizing reflection:
 *   - Pad width ~= microstrip width for Z₀=50 Ω
 *   - Pad length short enough to avoid excess capacitance
 *   - Ground via spacing < λ/8 at max frequency
 *   - Antipad clearance in ground plane below pad
 *
 * Reference: "Optimizing Test Port Connector Launches on High-Speed Digital Boards"
 *            DesignCon 2019
 */
typedef struct {
    /* Signal pad */
    double pad_width_mm;         /**< Signal pad width */
    double pad_length_mm;         /**< Signal pad length (from board edge) */
    double pad_to_edge_mm;        /**< Gap from pad to board edge */

    /* Ground pads / ground ring */
    double ground_pad_width_mm;   /**< Ground pad width (each side of CPW) */
    double signal_to_ground_gap_mm; /**< Gap between signal and ground pads */

    /* Via fence parameters */
    double via_diameter_mm;       /**< Ground via drill diameter */
    double via_pad_diameter_mm;   /**< Ground via pad diameter */
    double via_spacing_mm;        /**< Center-to-center via spacing along edge */
    double via_to_edge_mm;        /**< Distance from vias to board edge */
    int    n_ground_vias;         /**< Number of ground vias in fence */

    /* Antipad (clearance in ground plane under signal pad) */
    double antipad_width_mm;      /**< Antipad width (x-direction) */
    double antipad_length_mm;     /**< Antipad length (y-direction, into board) */
    int    antipad_layers;        /**< Number of ground layers with antipad */

    /* Trace transition */
    double trace_width_mm;        /**< Microstrip/CPW trace width for 50 Ω */
    double taper_length_mm;       /**< Taper length from pad to trace (0 = no taper) */
    sma_tline_type_t tline_type;  /**< Transmission line type */

    /* Connector mounting */
    double connector_protrusion_mm; /**< How far connector extends past board edge */
    double board_thickness_mm;      /**< Board thickness at launch edge */
} sma_edge_launch_geometry_t;

/**
 * Vertical SMA launch geometry.
 *
 * SMA connector mounted perpendicular to the board surface.
 * Signal transitions from coaxial to through-hole via or surface pad.
 *
 * Challenges:
 *   - Via stub resonance (for through-hole)
 *   - Ground return path discontinuity
 *   - Impedance of the through-hole via itself
 */
typedef struct {
    double signal_via_diameter_mm;   /**< Signal via drill diameter */
    double signal_via_pad_diameter_mm; /**< Signal via pad on each layer */
    double signal_via_antipad_mm;     /**< Antipad diameter on ground layers */
    double stub_length_mm;            /**< Via stub length (0 for back-drilled) */
    int    is_backdrilled;            /**< 1 if via stub removed */
    double ground_via_diameter_mm;    /**< Ground return vias */
    double ground_via_distance_mm;    /**< Distance from signal via to ground vias */
    int    n_ground_vias;             /**< Number of ground return vias */
    double top_pad_diameter_mm;       /**< Top layer pad for SMA pin */
    double inner_layer_trace_width_mm; /**< Trace width on target layer */
    int    target_layer;              /**< Which layer the trace connects to */
    sma_tline_type_t tline_type;
} sma_vertical_launch_geometry_t;

/**
 * Right-angle SMA launch geometry.
 *
 * The SMA body is parallel to the board surface with center pin bent 90°.
 * Used when vertical clearance is constrained.
 */
typedef struct {
    double signal_pad_width_mm;
    double signal_pad_length_mm;
    double ground_clearance_mm;       /**< Clearance for connector body */
    double center_pin_height_mm;      /**< Pin height above board surface */
    double center_pin_bend_radius_mm; /**< Bend radius */
    double trace_width_mm;
    double taper_length_mm;
    sma_tline_type_t tline_type;
} sma_right_angle_launch_geometry_t;

/**
 * Differential SMA launch (e.g., for 100 Ω differential pair).
 * Uses two closely-spaced edge-mount SMAs or a dual SMA.
 */
typedef struct {
    sma_edge_launch_geometry_t channel_p;  /**< Positive channel */
    sma_edge_launch_geometry_t channel_n;  /**< Negative channel */
    double pair_spacing_mm;                /**< Center-to-center spacing */
    double differential_impedance_ohm;     /**< Target Z_diff */
    double common_mode_impedance_ohm;      /**< Target Z_comm */
    int    anti_phase;                     /**< 1 for 180° out of phase launch */
} sma_differential_launch_geometry_t;

/* ============================================================================
 * L2/L6: Microstrip/CPW Line Calculator
 * ============================================================================ */

/**
 * Compute microstrip characteristic impedance.
 *
 * Wheeler's formula (valid for w/h ≤ 1):
 *   Z₀ = (60 / √ε_eff) · ln(8h/w + w/(4h))
 *
 * For w/h ≥ 1:
 *   Z₀ = (120π / √ε_eff) / (w/h + 1.393 + 0.667·ln(w/h + 1.444))
 *
 * where ε_eff = (ε_r+1)/2 + (ε_r-1)/2 · (1 + 12h/w)^(-1/2)
 *
 * Reference: Wheeler, "Transmission-Line Properties of a Strip...," IEEE MTT-25, 1977
 *
 * @param trace_width_mm   Microstrip trace width
 * @param substrate_height_mm Substrate height from trace to ground plane
 * @param er               Substrate relative permittivity
 * @param trace_thickness_mm Copper thickness
 * @return Characteristic impedance in Ω
 */
double sma_microstrip_z0(double trace_width_mm, double substrate_height_mm,
                         double er, double trace_thickness_mm);

/**
 * Compute microstrip effective dielectric constant.
 *
 * ε_eff is the effective permittivity experienced by the quasi-TEM wave.
 * Used for computing phase velocity and wavelength on microstrip.
 */
double sma_microstrip_eps_eff(double trace_width_mm, double substrate_height_mm,
                               double er);

/**
 * Compute microstrip width for a target impedance.
 * Inverse of sma_microstrip_z0 via iterative solver.
 */
double sma_microstrip_width_for_z0(double target_z0_ohm, double h_mm,
                                   double er, double t_um);

/**
 * Compute microstrip attenuation (conductor + dielectric loss).
 *
 * α_c = (R_s / (Z₀·w))  Np/m  (conductor loss, Wheeler incremental inductance rule)
 * α_d = (k₀·ε_r·(ε_eff - 1)·tanδ) / (2·√ε_eff·(ε_r - 1))  Np/m
 *
 * @return Total attenuation constant in dB/mm
 */
double sma_microstrip_attenuation(double trace_width_mm, double h_mm,
                                  double er, double tan_delta,
                                  double frequency_hz, double conductivity_sm);

/**
 * Compute grounded CPW characteristic impedance.
 *
 * Uses conformal mapping with elliptic integrals:
 *   Z₀ = (60π / √ε_eff) · K(k') / K(k)
 *
 * where k = w/(w+2s), k' = √(1-k²)
 * K(k) = complete elliptic integral of the first kind
 *
 * Elliptic integral approximated via the arithmetic-geometric mean (AGM).
 *
 * @param trace_width_mm  Center conductor width
 * @param gap_mm          Gap between center and ground
 * @param h_mm            Substrate height
 * @param er              Substrate relative permittivity
 * @return Characteristic impedance in Ω
 */
double sma_cpw_z0(double trace_width_mm, double gap_mm,
                  double h_mm, double er);

/**
 * Compute grounded CPW attenuation.
 * Includes conductor loss (three conductors: signal + two grounds) and dielectric loss.
 */
double sma_cpw_attenuation(double w_mm, double g_mm, double h_mm,
                           double er, double tan_delta,
                           double frequency_hz, double conductivity_sm);

/**
 * Stripline characteristic impedance.
 *
 * Cohn's formula:
 *   Z₀ = (60 / √ε_r) · ln(4b / (π·w·K))
 *
 * where b = ground plane spacing, w = trace width,
 * K ≈ 1 for thin traces
 *
 * @param trace_width_mm  Strip width
 * @param ground_spacing_mm Distance between upper and lower ground planes
 * @param er              Dielectric permittivity
 * @param trace_thickness_mm Strip thickness
 * @return Characteristic impedance in Ω
 */
double sma_stripline_z0(double trace_width_mm, double ground_spacing_mm,
                        double er, double trace_thickness_mm);

/**
 * Differential microstrip impedance (edge-coupled pair).
 *
 * Z_diff ≈ 2·Z₀₀  where Z₀₀ is odd-mode impedance
 * Z_comm ≈ Z₀ₑ/2  where Z₀ₑ is even-mode impedance
 *
 * Uses Hammerstad-Jensen formulation with empirical correction.
 *
 * @param w_mm     Trace width of each line
 * @param s_mm     Edge-to-edge spacing
 * @param h_mm     Substrate height
 * @param er       Substrate relative permittivity
 * @param z_diff_out  Output differential impedance
 * @param z_comm_out  Output common-mode impedance
 */
void sma_diff_microstrip_z(double w_mm, double s_mm, double h_mm, double er,
                           double *z_diff_out, double *z_comm_out);

/* ============================================================================
 * L3: Transmission Line Matrices & Cascading
 * ============================================================================ */

/**
 * 2x2 complex matrix for ABCD (chain/cascade) parameters.
 *
 * [V₁]   [A  B] [ V₂]
 * [I₁] = [C  D] [-I₂]
 *
 * ABCD parameters are convenient for cascading:
 *   ABCD_total = ABCD₁ · ABCD₂ · ... · ABCDₙ
 */
typedef struct {
    double complex a, b, c, d;
} sma_abcd_matrix_t;

/**
 * 2x2 complex matrix for S-parameters (2-port).
 *
 * [b₁]   [S₁₁  S₁₂] [a₁]
 * [b₂] = [S₂₁  S₂₂] [a₂]
 */
typedef struct {
    double complex s11, s12, s21, s22;
} sma_sparam_2port_t;

/**
 * Convert ABCD matrix to S-parameters (reference impedance Z₀).
 *
 * S₁₁ = (A + B/Z₀ - C·Z₀ - D) / Δ
 * S₁₂ = 2(A·D - B·C) / Δ
 * S₂₁ = 2 / Δ
 * S₂₂ = (-A + B/Z₀ - C·Z₀ + D) / Δ
 * where Δ = A + B/Z₀ + C·Z₀ + D
 *
 * @param abcd  ABCD matrix
 * @param z0    Reference impedance (Ω)
 * @return S-parameter matrix
 */
sma_sparam_2port_t sma_abcd_to_sparam(sma_abcd_matrix_t abcd, double z0);

/**
 * Convert S-parameters to ABCD matrix.
 */
sma_abcd_matrix_t sma_sparam_to_abcd(sma_sparam_2port_t s, double z0);

/**
 * Cascade two ABCD matrices.
 *
 * @return abcd1 · abcd2
 */
sma_abcd_matrix_t sma_abcd_cascade(sma_abcd_matrix_t abcd1,
                                    sma_abcd_matrix_t abcd2);

/**
 * Convert S-parameters to T-parameters (transfer scattering).
 *
 * [b₁]   [T₁₁  T₁₂] [a₂]
 * [a₁] = [T₂₁  T₂₂] [b₂]
 *
 * T-parameters multiply for cascading:
 *   T_total = T₁ · T₂
 */
typedef struct {
    double complex t11, t12, t21, t22;
} sma_tparam_2port_t;

sma_tparam_2port_t sma_sparam_to_tparam(sma_sparam_2port_t s);
sma_sparam_2port_t sma_tparam_to_sparam(sma_tparam_2port_t t);

/* ============================================================================
 * L5/L6: Launch Transition Modeling & Optimization
 * ============================================================================ */

/**
 * Model the SMA-to-microstrip transition as a cascade of:
 *   1. SMA coaxial section (uniform Z₀=50 Ω line)
 *   2. Coaxial-to-planar discontinuity (lumped L-C)
 *   3. Pad section (short low-impedance line)
 *   4. Taper section (continuous or stepped impedance taper)
 *   5. Uniform microstrip/CPW line
 *
 * @param geo          Edge launch geometry
 * @param er           Substrate permittivity
 * @param frequency_hz Analysis frequency
 * @return S-parameter matrix of the complete transition
 */
sma_sparam_2port_t sma_edge_launch_sparam(const sma_edge_launch_geometry_t *geo,
                                           double er, double frequency_hz);

/**
 * Compute the pad capacitance for microstrip launch.
 *
 * The pad is wider than the 50 Ω trace, creating excess capacitance.
 * C_pad ≈ ε₀·ε_r·(pad_width·pad_length) / h
 *
 * @param geo  Edge launch geometry
 * @param er   Substrate permittivity
 * @return Pad capacitance in F
 */
double sma_launch_pad_capacitance(const sma_edge_launch_geometry_t *geo,
                                   double er);

/**
 * Compute ground via inductance for the via fence.
 *
 * L_via ≈ (μ₀·h / (2π)) · ln(2h/r_via)  per via
 *
 * Total inductance of N vias in parallel: L_total = L_via / N
 *
 * @param geo  Edge launch geometry
 * @return Total ground return inductance in H
 */
double sma_launch_ground_via_inductance(const sma_edge_launch_geometry_t *geo);

/**
 * Klopfenstein taper design for impedance matching.
 *
 * The Klopfenstein taper provides the shortest possible taper for a given
 * maximum reflection coefficient in the passband.
 *
 * ln(Z(z)) = 0.5·ln(Z₀·Z_L) + 0.5·Γ₀/cosh(A)·∫₀ᶻ I₁(A·√(1-y²))/√(1-y²) dy
 *
 * where Γ₀ = (Z_L - Z₀)/(Z_L + Z₀), A = cosh⁻¹(|Γ₀|/Γ_m)
 *
 * Reference: Klopfenstein, "A Transmission Line Taper of Improved Design," IRE 1956
 *
 * @param z0_ohm         Source impedance (Ω)
 * @param zl_ohm         Load impedance (Ω)
 * @param max_reflection Maximum reflection magnitude in passband
 * @param length_mm      Physical taper length
 * @param er             Effective permittivity
 * @param n_points       Number of profile points to generate
 * @param profile_out    Output array of width values [n_points]
 * @return Number of points generated, or -1 on error
 */
int sma_klopfenstein_taper(double z0_ohm, double zl_ohm,
                           double max_reflection, double length_mm,
                           double er, int n_points, double *profile_out);

/**
 * Design optimal edge launch geometry.
 *
 * Iteratively adjusts pad width, taper length, and via positions
 * to minimize return loss at target frequency.
 *
 * @param freq_ghz        Target frequency in GHz
 * @param er              Substrate permittivity
 * @param h_mm            Substrate thickness
 * @param opt_geo_out     Optimized geometry output
 * @return Predicted return loss in dB, or 0 on failure
 */
double sma_optimize_edge_launch(double freq_ghz, double er, double h_mm,
                                sma_edge_launch_geometry_t *opt_geo_out);

/**
 * Standard edge launch geometry for common PCB materials.
 *
 * @param material_name  "FR-4", "RO4350B", "RO4003C", etc.
 * @param freq_ghz       Target frequency
 * @param geo_out        Output geometry
 * @return 0 on success, -1 if material not found
 */
int sma_standard_edge_launch(const char *material_name, double freq_ghz,
                             sma_edge_launch_geometry_t *geo_out);

#ifdef __cplusplus
}
#endif

#endif /* SMA_LAUNCH_GEOMETRY_H */
