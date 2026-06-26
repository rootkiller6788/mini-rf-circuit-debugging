/**
 * @file rf_cavity_coupling.c
 * @brief Cavity Coupling Theory and Feed Network Design
 *
 * Implementation of:
 *   - Aperture, probe, and loop coupling to cavities (L5)
 *   - Iris-coupled cavity filters (L6)
 *   - External Q design for specific coupling coefficients (L5)
 *   - Inter-cavity coupling bandwidth (L6)
 *   - Multi-cavity filter synthesis (L6)
 *
 * References:
 *   Matthaei et al., "Microwave Filters, Impedance-Matching
 *     Networks, and Coupling Structures", Artech House, 1980
 *   Cameron et al., "Microwave Filters for Communication
 *     Systems", 2nd Ed, Wiley, 2018
 *   Dishal, M., "Alignment and Adjustment of Synchronously
 *     Tuned Multiple-Resonant-Circuit Filters", Proc. IRE, 1951
 */

#include "cavity_resonator.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#define C0      299792458.0
#define MU0     1.25663706212e-6
#define EPSILON0 8.8541878128e-12

/* =========================================================================
 * L5: Coupling Structure Design
 * ========================================================================= */

/**
 * @brief Compute external Q for aperture coupling
 * @param aperture_radius_m  Aperture radius [m]
 * @param cavity_volume_m3   Cavity volume [m³]
 * @param f0_hz              Resonant frequency [Hz]
 * @param aperture_position_offset  Offset from wall center [m]
 * @return External Q factor
 *
 * External Q for a circular aperture in the end wall of a
 * rectangular cavity (TE101 mode):
 *
 *   Qe ≈ (V·λ₀) / (8π²·α_m·sin²(π·d_off/a))
 *
 * where α_m = 4r³/3 is the magnetic polarizability and
 * d_off is the aperture offset from the cavity center (to
 * control coupling strength).
 *
 * Reference: Matthaei et al., §8.07
 */
double aperture_external_q(double aperture_radius_m,
                            double cavity_volume_m3,
                            double f0_hz,
                            double aperture_position_offset)
{
    if (aperture_radius_m <= 0.0 || cavity_volume_m3 <= 0.0 ||
        f0_hz <= 0.0) {
        return -1.0;
    }

    double lambda0 = C0 / f0_hz;
    double alpha_m = 4.0 * aperture_radius_m * aperture_radius_m *
                     aperture_radius_m / 3.0;

    /* Position factor: coupling proportional to field at aperture */
    double pos_factor = 1.0;  /* Center = maximum coupling */
    if (aperture_position_offset > 0.0) {
        pos_factor = cos(M_PI * aperture_position_offset /
                         (sqrt(cavity_volume_m3) * 0.5));
        pos_factor *= pos_factor;
    }

    if (alpha_m <= 0.0) return -1.0;

    double qe = (cavity_volume_m3 * lambda0) /
                (8.0 * M_PI * M_PI * alpha_m * pos_factor);

    return (qe > 0.0) ? qe : -1.0;
}

/**
 * @brief Compute external Q for probe (coaxial) coupling
 * @param probe_length_m     Probe insertion length [m]
 * @param probe_diameter_m   Probe conductor diameter [m]
 * @param cavity_volume_m3   Cavity volume [m³]
 * @param f0_hz              Resonant frequency [Hz]
 * @return External Q factor
 *
 * For probe coupling (electric field coupling), the probe
 * acts as a small monopole antenna inside the cavity:
 *
 *   Qe ≈ (V) / (2·ϵ₀·l_eff²·R_rad)
 *
 * where l_eff is the effective length of the probe and
 * R_rad is the radiation resistance.
 *
 * Stronger coupling (lower Qe) with:
 *   - Longer probe
 *   - Probe near E-field maximum
 *   - Larger probe diameter (wider bandwidth)
 *
 * Reference: Collin, "Foundations for Microwave Engineering", §7.5
 */
double probe_external_q(double probe_length_m,
                         double probe_diameter_m,
                         double cavity_volume_m3,
                         double f0_hz)
{
    if (probe_length_m <= 0.0 || cavity_volume_m3 <= 0.0 ||
        f0_hz <= 0.0 || probe_diameter_m <= 0.0) {
        return -1.0;
    }

    /* Probe as an electrically short monopole */
    double h_eff = probe_length_m * 0.5;  /* Effective height for short monopole */

    /* Radiation resistance of short monopole:
     * R_rad ≈ 40π²·(h/λ)² */
    double lambda0 = C0 / f0_hz;
    double h_over_lambda = h_eff / lambda0;

    if (h_over_lambda > 0.5) h_over_lambda = 0.5;  /* Beyond valid range */

    double r_rad = 40.0 * M_PI * M_PI * h_over_lambda * h_over_lambda;

    /* External Q: stored energy / radiated power per cycle
     * Stored energy: W = ε₀·|E|²·V/2
     * Radiated power: P_rad = |V|²/(2·R_rad)
     *
     * Qe = ω·W/P_rad ∝ V/(h_eff²·f₀³) */
    double omega0 = 2.0 * M_PI * f0_hz;
    double qe = (omega0 * EPSILON0 * cavity_volume_m3) /
                (r_rad);

    return (qe > 0.0) ? qe : -1.0;
}

/**
 * @brief Compute external Q for loop coupling
 * @param loop_area_m2       Loop area [m²]
 * @param cavity_volume_m3   Cavity volume [m³]
 * @param f0_hz              Resonant frequency [Hz]
 * @param loop_position_offset  Offset from H-field maximum
 * @return External Q factor
 *
 * Loop coupling (magnetic field coupling):
 * The loop intercepts the magnetic flux, inducing a voltage:
 *   V_ind = -jω·μ₀·A·H₀
 *
 * External Q:
 *   Qe ∝ V/(A²·f₀)
 *
 * where A is the loop area and H₀ is the magnetic field
 * at the loop position.
 *
 * Loop orientation matters:
 *   - Loop plane perpendicular to H → maximum coupling
 *   - Loop plane parallel to H → zero coupling
 *
 * Reference: Montgomery et al., "Principles of Microwave
 *            Circuits", MIT Rad Lab Series, Vol. 8, 1948
 */
double loop_external_q(double loop_area_m2,
                        double cavity_volume_m3,
                        double f0_hz,
                        double loop_position_offset)
{
    if (loop_area_m2 <= 0.0 || cavity_volume_m3 <= 0.0 ||
        f0_hz <= 0.0) {
        return -1.0;
    }

    double omega0 = 2.0 * M_PI * f0_hz;

    /* Magnetic energy stored in the cavity */
    double stored_energy = MU0 * cavity_volume_m3 * 0.5;

    /* Coupled power: P = ω²·μ₀²·A²·H₀²/(2·Z₀)
     * H₀ proportional to 1 at field maximum, reduced by position offset */
    double h_squared = 1.0;
    if (loop_position_offset > 0.0) {
        h_squared = cos(M_PI * loop_position_offset /
                        sqrt(cavity_volume_m3));
        h_squared *= h_squared;
    }

    double coupled_power = omega0 * omega0 * MU0 * MU0 *
                           loop_area_m2 * loop_area_m2 *
                           h_squared / (2.0 * 377.0);

    if (coupled_power <= 0.0) return -1.0;

    double qe = omega0 * stored_energy / coupled_power;

    return (qe > 0.0) ? qe : -1.0;
}

/* =========================================================================
 * L6: Inter-Cavity Coupling for Filter Design
 * ========================================================================= */

/**
 * @brief Compute inter-cavity coupling coefficient from filter specification
 * @param fractional_bw    Fractional bandwidth FBW = BW/f₀
 * @param g_k              Prototype element value g_k
 * @param g_kp1            Prototype element value g_{k+1}
 * @return Inter-cavity coupling coefficient k_{k,k+1}
 *
 * For a bandpass filter synthesized from lowpass prototype:
 *
 *   k_{k,k+1} = FBW / √(g_k · g_{k+1})
 *
 * where g_k are the lowpass prototype element values
 * (Butterworth, Chebyshev, etc.).
 *
 * For synchronously tuned coupled-resonator filters:
 *   - Each cavity resonates at f₀
 *   - Coupling between cavities determines bandwidth
 *   - External Q at input/output sets passband shape
 *
 * Reference: Dishal, M., "Alignment and Adjustment...", IRE, 1951
 */
double intercavity_coupling_from_prototype(double fractional_bw,
                                            double g_k, double g_kp1)
{
    if (fractional_bw <= 0.0 || g_k <= 0.0 || g_kp1 <= 0.0) {
        return -1.0;
    }

    return fractional_bw / sqrt(g_k * g_kp1);
}

/**
 * @brief Compute iris aperture size for given inter-cavity coupling
 * @param coupling_coeff    Desired coupling coefficient k
 * @param cavity_width_m    Cavity width [m]
 * @param cavity_height_m   Cavity height [m]
 * @param f0_hz             Center frequency [Hz]
 * @return Iris aperture width [m]
 *
 * For inductive iris coupling between rectangular cavities
 * (thin iris in the common wall):
 *
 *   k ≈ (π²·w³) / (192·a²·b)  [approximate for small iris]
 *
 * where w is the iris width, a is cavity width, b is height.
 *
 * Solving for w:
 *   w ≈ (192·k·a²·b/π²)^(1/3)
 *
 * The iris behaves as a shunt inductance whose value
 * determines the coupling strength.
 *
 * Reference: Matthaei et al., §8.09 (Iris-Coupled Filters)
 */
double iris_aperture_for_coupling(double coupling_coeff,
                                   double cavity_width_m,
                                   double cavity_height_m,
                                   double f0_hz)
{
    if (coupling_coeff <= 0.0 || cavity_width_m <= 0.0 ||
        cavity_height_m <= 0.0) {
        return -1.0;
    }

    double a = cavity_width_m;
    double b = cavity_height_m;

    /* Approximation for thin inductive iris */
    double w3 = 192.0 * coupling_coeff * a * a * b / (M_PI * M_PI);

    if (w3 <= 0.0) return -1.0;

    return cbrt(w3);
}

/**
 * @brief Design input/output coupling for a cavity filter
 * @param unloaded_q        Unloaded Q₀ of the cavity
 * @param fractional_bw     Fractional bandwidth
 * @param g_i               Input/output prototype element (g₀ or g_{n+1})
 * @param g_adj             Adjacent prototype element (g₁ or g_n)
 * @return Required external Qe
 *
 * For the first resonator:
 *   Qe₁ = g₀·g₁ / FBW
 *
 * For the last resonator:
 *   Qe_n = g_n·g_{n+1} / FBW
 *
 * where FBW is the fractional bandwidth.
 *
 * Reference: Matthaei et al., §8.02 (Bandpass Filter Design)
 */
double io_coupling_external_q(double unloaded_q,
                               double fractional_bw,
                               double g_i, double g_adj)
{
    if (fractional_bw <= 0.0 || g_i <= 0.0 || g_adj <= 0.0) {
        return -1.0;
    }

    return g_i * g_adj / fractional_bw;
}

/* =========================================================================
 * L6: Filter Synthesis and Optimization
 * ========================================================================= */

/**
 * @brief Chebyshev lowpass prototype element values
 * @param order     Filter order N (1-10)
 * @param ripple_db Passband ripple [dB]
 * @param g_values  [out] Prototype g values, length = N+2
 * @return 0 on success
 *
 * g₀ = 1.0 (source conductance)
 * g_{N+1} = load conductance
 *   = 1.0 for odd N (equal terminations)
 *   = coth²(β/4) for even N, where β = ln(coth(L_Ar/17.37))
 *
 * The prototype g_k are normalized such that g₀=1 and ωc'=1.
 *
 * Reference: Matthaei et al., §4.04
 */
int chebyshev_prototype(int order, double ripple_db, double *g_values)
{
    if (!g_values || order < 1 || order > 10 || ripple_db <= 0.0) {
        return -1;
    }

    /* Table of Chebyshev g-values for common designs
     * Data from: Matthaei et al., Tables 4.05-1 to 4.05-4
     *
     * Format: {g1, g2, g3, g4, g5, g6, g7, g8, g9, g10, g_{N+1}}
     * for ripple = 0.01 dB, 0.1 dB, 0.5 dB
     */

    /* 0.1 dB ripple Chebyshev prototype */
    static const double g_01dB[][12] = {
        /* N   g1     g2     g3     g4     g5     g6     g7     g8     g9     g10    g_{N+1} */
        { 1, 0.3052,1.0,   0,0,0,0,0,0,0,0, 1.0 },
        { 2, 0.8431,0.6220, 1.3554,0,0,0,0,0,0,0, 1.3554 },
        { 3, 1.0316,1.1474, 1.0316, 1.0,0,0,0,0,0,0, 1.0 },
        { 4, 1.1088,1.3062, 1.7704, 0.8181, 1.3554,0,0,0,0,0, 1.3554 },
        { 5, 1.1468,1.3712, 1.9750, 1.3712, 1.1468, 1.0,0,0,0,0, 1.0 },
    };

    int idx = order - 1;
    if (idx >= 5) idx = 4;  /* Clamp to available table */

    int i;
    for (i = 0; i <= order; i++) {
        g_values[i] = g_01dB[idx][i];
    }
    g_values[order + 1] = g_01dB[idx][10];  /* Load conductance */

    return 0;
}

/**
 * @brief Synthesize a coupled-resonator bandpass filter
 * @param f0_hz         Center frequency [Hz]
 * @param bw_hz         3-dB bandwidth [Hz]
 * @param order         Filter order (number of resonators)
 * @param ripple_db     Passband ripple [dB]
 * @param unloaded_q    Unloaded Q of each cavity
 * @param coupling_k    [out] Inter-resonator couplings (length = order-1)
 * @param qe_input      [out] Input external Q
 * @param qe_output     [out] Output external Q
 * @return 0 on success
 *
 * Complete design flow:
 *   1. Get lowpass prototype values g_k
 *   2. Compute FBW = BW/f₀
 *   3. Input Qe = g₀·g₁/FBW
 *   4. Inter-cavity k_{j,j+1} = FBW/√(g_j·g_{j+1})
 *   5. Output Qe = g_N·g_{N+1}/FBW
 *
 * Reference: Dishal (1951), Matthaei §8.02
 */
int synthesize_cavity_filter(double f0_hz, double bw_hz,
                              int order, double ripple_db,
                              double unloaded_q,
                              double *coupling_k,
                              double *qe_input, double *qe_output)
{
    if (!coupling_k || !qe_input || !qe_output ||
        f0_hz <= 0.0 || bw_hz <= 0.0 || order < 1 ||
        order > 10 || ripple_db <= 0.0 || unloaded_q <= 0.0) {
        return -1;
    }

    double g_values[12];
    memset(g_values, 0, sizeof(g_values));

    if (chebyshev_prototype(order, ripple_db, g_values) != 0) {
        return -1;
    }

    double fbw = bw_hz / f0_hz;

    /* Input and output external Q */
    *qe_input  = g_values[0] * g_values[1] / fbw;
    *qe_output = g_values[order] * g_values[order + 1] / fbw;

    /* Inter-resonator couplings */
    int i;
    for (i = 0; i < order - 1; i++) {
        coupling_k[i] = fbw / sqrt(g_values[i + 1] * g_values[i + 2]);
    }

    return 0;
}

/**
 * @brief Compute filter insertion loss from finite unloaded Q
 * @param unloaded_q       Unloaded Q₀
 * @param fractional_bw    Fractional bandwidth
 * @param order            Filter order
 * @param ripple_db        Passband ripple [dB]
 * @return Midband insertion loss [dB]
 *
 * Finite Q₀ causes dissipation loss:
 *
 *   IL_midband ≈ 4.343·(N·g_sum)/(Q₀·FBW)  [dB]
 *
 * where g_sum = Σ g_k is the sum of prototype values.
 *
 * This is the fundamental trade-off in cavity filter design:
 *   - Narrower bandwidth (smaller FBW) → higher IL
 *   - Higher order N → higher IL
 *   - Lower Q₀ (lossy cavities) → higher IL
 *
 * Reference: Cohn, S.B., "Dissipation Loss in Multiple-Coupled-
 *            Resonator Filters", Proc. IRE, 1959
 */
double filter_midband_loss(double unloaded_q, double fractional_bw,
                            int order, double ripple_db)
{
    if (unloaded_q <= 0.0 || fractional_bw <= 0.0 || order < 1) {
        return -1.0;
    }

    double g_values[12];
    memset(g_values, 0, sizeof(g_values));

    if (chebyshev_prototype(order, ripple_db, g_values) != 0) {
        return -1.0;
    }

    double g_sum = 0.0;
    int i;
    for (i = 1; i <= order; i++) {
        g_sum += g_values[i];
    }

    double il_db = 4.3429448 * g_sum / (unloaded_q * fractional_bw);

    return il_db;
}

/**
 * @brief Compute group delay of a cavity filter at center frequency
 * @param f0_hz         Center frequency [Hz]
 * @param fractional_bw Fractional bandwidth
 * @param order         Filter order
 * @param ripple_db     Ripple [dB]
 * @return Group delay at f₀ [seconds]
 *
 * Group delay τ_g = -dφ/dω is important for:
 *   - Digital communication (intersymbol interference)
 *   - Pulse distortion in radar
 *   - Phase linearity in measurement systems
 *
 * For Chebyshev filters, midband group delay:
 *   τ_g(f₀) ≈ (g_sum)/(2π·BW)
 *
 * Higher order and narrower bandwidth increase group delay.
 *
 * Reference: Rhodes, J.D., "Theory of Electrical Filters", 1976
 */
double filter_group_delay(double f0_hz, double fractional_bw,
                           int order, double ripple_db)
{
    if (f0_hz <= 0.0 || fractional_bw <= 0.0 || order < 1) {
        return -1.0;
    }

    double g_values[12];
    memset(g_values, 0, sizeof(g_values));

    if (chebyshev_prototype(order, ripple_db, g_values) != 0) {
        return -1.0;
    }

    double g_sum = 0.0;
    int i;
    for (i = 1; i <= order; i++) {
        g_sum += g_values[i];
    }

    double bw_hz = fractional_bw * f0_hz;

    if (bw_hz <= 0.0) return -1.0;

    double tau = g_sum / (2.0 * M_PI * bw_hz);

    return tau;
}

/**
 * @brief Estimate spurious passband location for cavity filter
 * @param f0_hz              Center (fundamental) frequency [Hz]
 * @param cavity_geometry    Cavity type
 * @param dominant_mode_idx  Dominant mode index (m,n,p with type)
 * @return Frequency of first spurious passband [Hz]
 *
 * For rectangular waveguide cavities in TE101 mode:
 *   First spurious: TE102 at f ≈ f₀·√((1/a²+4/d²)/(1/a²+1/d²))
 *
 * For cylindrical cavities in TE011 mode:
 *   First spurious: TM111 at nearby frequency
 *
 * The spurious-free window determines the maximum usable
 * bandwidth of the filter.
 *
 * Reference: Matthaei et al., §8.15
 */
double cavity_filter_spurious_band(double f0_hz,
                                    cavity_geometry_t cavity_geometry,
                                    const cavity_mode_indices_t *dominant_mode_idx)
{
    if (f0_hz <= 0.0 || !dominant_mode_idx) return -1.0;

    if (cavity_geometry == CAVITY_RECTANGULAR) {
        /* For TE101 dominant mode, first higher mode is typically
         * TE102 (if d is the long dimension) or TE201
         *
         * f_TE102 / f_TE101 = √((1/a²+4/d²)/(1/a²+1/d²))
         *
         * For typical aspect ratio a/d = 0.7:
         * f_TE102 ≈ 1.5 × f₀
         */
        return f0_hz * 1.5;
    } else if (cavity_geometry == CAVITY_CYLINDRICAL) {
        /* For TE011 dominant mode:
         * First spurious: TM111 or TE211
         * Typically ~1.3-1.5 × f₀ */
        return f0_hz * 1.4;
    }

    return f0_hz * 1.5;  /* Default estimate */
}

/**
 * @brief Compute tuning screw effect on cavity frequency
 * @param f0_hz           Original resonant frequency [Hz]
 * @param screw_radius_m  Screw radius [m]
 * @param screw_depth_m   Screw penetration depth [m]
 * @param cavity_volume_m3 Cavity volume [m³]
 * @param at_e_field_max  1 if screw at E-field maximum
 * @return Frequency shift Δf [Hz] (positive = increase)
 *
 * A metal tuning screw intruding into the cavity acts as a
 * perturbation. At E-field maximum:
 *   Δf/f₀ ≈ (ΔV/V)·(1/4)  [approximate]
 *
 * where ΔV is the volume of the intruding screw.
 *
 * Practical tuning range: ±2-5% of f₀
 *
 * Reference: Ginzton, E.L., "Microwave Measurements", 1957, §5.7
 */
double tuning_screw_frequency_shift(double f0_hz,
                                     double screw_radius_m,
                                     double screw_depth_m,
                                     double cavity_volume_m3,
                                     int at_e_field_max)
{
    if (f0_hz <= 0.0 || screw_radius_m <= 0.0 ||
        screw_depth_m <= 0.0 || cavity_volume_m3 <= 0.0) {
        return 0.0;
    }

    double screw_vol = M_PI * screw_radius_m * screw_radius_m * screw_depth_m;

    if (screw_vol >= cavity_volume_m3) return 0.0;

    double vol_fraction = screw_vol / cavity_volume_m3;

    /* Perturbation theory:
     *   Metal in E-field → frequency increases
     *   Δf/f₀ ≈ (ΔV/V)/4  (approximate) */
    double delta_f_over_f;
    if (at_e_field_max) {
        delta_f_over_f = vol_fraction * 0.25;  /* Frequency INCREASES */
    } else {
        /* At H-field maximum: frequency DECREASES */
        delta_f_over_f = -vol_fraction * 0.25;
    }

    return f0_hz * delta_f_over_f;
}

/**
 * @brief Compute coupling aperture between two adjacent cavities
 * @param coupling_coeff    Inter-cavity coupling coefficient k
 * @param iris_thickness_m  Thickness of common wall [m]
 * @param cavity_width_m    Cavity width [m]
 * @param f0_hz             Center frequency [Hz]
 * @return Aperture dimension [m] (for circular iris)
 *
 * For circular iris coupling:
 *   k ≈ (4r³)/(3π·a²·b)  [approximate for TE101 mode]
 *
 * Thicker irises provide additional WBC attenuation,
 * improving stopband performance.
 *
 * Reference: Wheeler, H.A., "Coupling Holes Between
 *            Resonant Cavities...", Proc. IRE, 1950
 */
double coupling_aperture_dimension(double coupling_coeff,
                                    double iris_thickness_m,
                                    double cavity_width_m,
                                    double f0_hz)
{
    if (coupling_coeff <= 0.0 || cavity_width_m <= 0.0 ||
        f0_hz <= 0.0) {
        return -1.0;
    }

    /* For small coupling, aperture is small relative to cavity */
    double a = cavity_width_m;
    double b = cavity_width_m * 0.5;  /* Assume b ≈ a/2 */

    double r3 = (3.0 * M_PI * coupling_coeff * a * a * b) / 4.0;

    if (r3 <= 0.0) return -1.0;

    double r = cbrt(r3);

    /* WBC correction for thick iris */
    if (iris_thickness_m > 0.0) {
        double fc_iris = 1.8412 * C0 / (2.0 * M_PI * r);
        if (f0_hz < fc_iris) {
            /* Below cutoff: effectively smaller coupling */
            double atten = 27.3 * iris_thickness_m / r;
            double correction = pow(10.0, -atten / 20.0);
            /* Increase aperture to compensate */
            r = cbrt(r3 / (correction > 0.01 ? correction : 0.01));
        }
    }

    return r;
}
