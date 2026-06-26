/**
 * @file cavity_resonator.c
 * @brief Cavity Resonator Implementation
 *
 * Full electromagnetic cavity analysis:
 *   - Rectangular cavity resonant frequencies (L4)
 *   - Cylindrical cavity with Bessel function roots (L4)
 *   - Quality factor computation for TE/TM modes (L4)
 *   - Cavity perturbation theory (Slater's theorem) (L4)
 *   - Dominant mode identification (L5)
 *   - Multi-mode cavity chart generation (L5)
 *   - Input impedance from equivalent RLC model (L6)
 *   - Temperature stability analysis (L6)
 *
 * References:
 *   Pozar "Microwave Engineering" §6.3-6.5
 *   Collin "Foundations for Microwave Engineering" §7.1-7.5
 *   Balanis "Advanced Engineering Electromagnetics" §8.1-8.6
 */

#include "cavity_resonator.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#define C0         299792458.0
#define MU0        1.25663706212e-6
#define EPSILON0   8.8541878128e-12
#define ETA0       376.730313668

/* =========================================================================
 * Bessel Function Roots (Pre-computed table)
 * =========================================================================
 * J_m(x_mn) = 0: zeros of Bessel functions (for TM modes)
 * J'_m(x'_mn) = 0: zeros of Bessel function derivatives (for TE modes)
 *
 * Data from: Abramowitz & Stegun, "Handbook of Mathematical Functions"
 *            Tables 9.4-9.5 (NBS, 1964)
 */

typedef struct {
    int m;
    int n;
    double jm_root;    /* J_m root (TM) */
    double jm_prime_root; /* J'_m root (TE) */
} bessel_root_entry_t;

static const bessel_root_entry_t bessel_roots[] = {
    /* m, n,  J_m root (TM),   J'_m root (TE) */
    { 0, 1,  2.4048255577,    3.8317059702  },
    { 0, 2,  5.5200781103,    7.0155866698  },
    { 0, 3,  8.6537279129,   10.1734681351  },
    { 0, 4, 11.7915344390,   13.3236919363  },
    { 1, 1,  3.8317059702,    1.8411837813  },
    { 1, 2,  7.0155866698,    5.3314427735  },
    { 1, 3, 10.1734681351,    8.5363163663  },
    { 1, 4, 13.3236919363,   11.7060049026  },
    { 2, 1,  5.1356223018,    3.0542369282  },
    { 2, 2,  8.4172441404,    6.7061331942  },
    { 2, 3, 11.6198411721,    9.9694678231  },
    { 2, 4, 14.7959517824,   13.1703708560  },
    { 3, 1,  6.3801618959,    4.2011889412  },
    { 3, 2,  9.7610231300,    8.0152365984  },
    { 3, 3, 13.0152007217,   11.3459243108  },
    { 3, 4, 16.2234661603,   14.5858482862  },
};

#define NUM_BESSEL_ROOTS (sizeof(bessel_roots) / sizeof(bessel_roots[0]))

double bessel_root(int m, int n, int is_derivative)
{
    /* L3: Bessel function root lookup
     *
     * For cylindrical cavity modes:
     *   TM modes: k_c = x_mn / a     where J_m(x_mn) = 0
     *   TE modes: k_c = x'_mn / a    where J'_m(x'_mn) = 0
     *
     * The roots are eigenvalues of the transverse Helmholtz equation
     * in cylindrical coordinates:
     *   ∇²_t ψ + k_c² ψ = 0
     *
     * Solution: ψ(ρ,φ) = J_m(k_c·ρ) · e^(jmφ)
     * Boundary conditions determine which roots apply.
     */
    int i;

    if (m < 0 || n < 1) {
        return -1.0;
    }

    for (i = 0; i < (int)NUM_BESSEL_ROOTS; i++) {
        if (bessel_roots[i].m == m && bessel_roots[i].n == n) {
            return is_derivative ? bessel_roots[i].jm_prime_root
                                 : bessel_roots[i].jm_root;
        }
    }

    /* For higher-order roots not in table, use McMahon's asymptotic formula:
     * x_mn ≈ β - (4m²-1)/(8β) where β = (n + m/2 - 1/4)·π
     * This is valid for large n.
     */
    double beta = ((double)n + (double)m * 0.5 - 0.25) * M_PI;
    if (is_derivative) {
        /* For J'_m roots, approximation: x' ≈ β + (4m²+3)/(8β) */
        return beta + (4.0 * (double)(m * m) + 3.0) / (8.0 * beta);
    } else {
        return beta - (4.0 * (double)(m * m) - 1.0) / (8.0 * beta);
    }
}

/* =========================================================================
 * Rectangular Cavity
 * ========================================================================= */

double rect_cavity_resonant_freq(const rect_cavity_dims_t *dims,
                                  const cavity_mode_indices_t *mode,
                                  double er, double mur)
{
    /* L4: Rectangular cavity resonance condition
     *
     * Starting from wave equation in rectangular coordinates:
     *   (∂²/∂x² + ∂²/∂y² + ∂²/∂z² + k²)ψ = 0
     *
     * With PEC boundary conditions and separation of variables:
     *   ψ(x,y,z) = X(x)·Y(y)·Z(z)
     *
     * For TE modes:  H_z = cos(mπx/a)·cos(nπy/b)·sin(pπz/d)
     *           k² = (mπ/a)² + (nπ/b)² + (pπ/d)²
     *
     * For TM modes:  E_z = sin(mπx/a)·sin(nπy/b)·cos(pπz/d)
     *           k² = (mπ/a)² + (nπ/b)² + (pπ/d)²
     *
     * Resonant frequency: f_mnp = (c/(2π√(εr·μr))) · k
     *   = (c/(2√(εr·μr))) · √((m/a)² + (n/b)² + (p/d)²)
     *
     * Mode constraints:
     *   TE: m=0,1,2...; n=0,1,2...; p=1,2,3... (at least one of m,n != 0)
     *   TM: m=1,2,3...; n=1,2,3...; p=0,1,2...
     *
     * Dominant mode: TE101 (lowest frequency when a > b and d > b)
     *
     * Reference: Pozar, "Microwave Engineering", §6.3
     */
    if (!dims || !mode || dims->a_m <= 0.0 || dims->b_m <= 0.0 ||
        dims->d_m <= 0.0 || er <= 0.0 || mur <= 0.0) {
        return -1.0;
    }

    /* Validate mode indices */
    if (mode->m < 0 || mode->n < 0 || mode->p < 0) {
        return -1.0;
    }

    /* For TE modes: m,n >= 0, p >= 1, at least one of m,n > 0 */
    if (mode->type == CAVITY_MODE_TE) {
        if (mode->p < 1) return -1.0;
        if (mode->m == 0 && mode->n == 0) return -1.0;
    }

    /* For TM modes: m >= 1, n >= 1, p >= 0 */
    if (mode->type == CAVITY_MODE_TM) {
        if (mode->m < 1 || mode->n < 1) return -1.0;
    }

    double kx = (double)mode->m * M_PI / dims->a_m;
    double ky = (double)mode->n * M_PI / dims->b_m;
    double kz = (double)mode->p * M_PI / dims->d_m;

    double k_squared = kx * kx + ky * ky + kz * kz;
    double k = sqrt(k_squared);

    return C0 * k / (2.0 * M_PI * sqrt(er * mur));
}

double rect_cavity_quality_factor(const rect_cavity_dims_t *dims,
                                   double freq_hz, double sigma, double er)
{
    /* L4: Rectangular cavity Q factor
     *
     * Q = ω · (stored energy) / (power loss per cycle)
     *
     * For TE101 mode (most common for rectangular cavities):
     *
     * Q₀ = (η·k³·a·b·d) / (4π²·Rs) ·
     *      [ (a²+d²) / (2b(a³+d³) + ad(a²+d²)) ]
     *
     * where Rs = √(π·f·μ₀/σ) is the surface resistance.
     *
     * The factor in brackets accounts for ohmic losses in all
     * six walls, integrated over the modal current distribution.
     *
     * For a cubical cavity (a=b=d) with TE101:
     *   Q₀ ≈ 0.353 · η₀/Rs
     *
     * Typical values:
     *   Copper cavity at 10 GHz: Q₀ ≈ 10,000-15,000
     *   Superconducting cavity: Q₀ ≈ 10⁸-10¹⁰
     *
     * Reference: Collin, "Foundations for Microwave Engineering", §7.3
     */
    if (!dims || freq_hz <= 0.0 || sigma <= 0.0) {
        return -1.0;
    }

    double a = dims->a_m;
    double b = dims->b_m;
    double d = dims->d_m;

    if (a <= 0.0 || b <= 0.0 || d <= 0.0) {
        return -1.0;
    }

    /* Surface resistance at frequency f */
    double rs = sqrt(M_PI * freq_hz * MU0 / sigma);

    /* Free-space wave number */
    double k0 = 2.0 * M_PI * freq_hz * sqrt(er) / C0;

    /* TE101 energy storage and loss analysis
     *
     * Stored energy: W = (ε/4)∭|E|²dV
     * For TE101: Ex = E₀·sin(πx/a)·cos(πz/d)
     *            Ez = -E₀·(a/d)·cos(πx/a)·sin(πz/d)
     *
     * Power loss: P_loss = (Rs/2)∯|H_tan|²dS
     *
     * Integration yields the closed-form expression below.
     */
    double a2 = a * a, d2 = d * d;
    double a3 = a * a2, d3 = d * d2;

    double num = C0 * MU0 * k0 * k0 * k0 * a * b * d;
    double den = 4.0 * M_PI * M_PI * rs;

    /* Correction factor accounting for all walls */
    double wall_factor = 2.0 * b * (a3 + d3) + a * d * (a2 + d2);

    if (wall_factor <= 0.0) {
        return -1.0;
    }

    double q0 = (num / den) * ((a2 + d2) / wall_factor);

    /* Ensure physical: Q must be positive */
    return (q0 > 0.0) ? q0 : -1.0;
}

/* =========================================================================
 * Cylindrical Cavity
 * ========================================================================= */

double cyl_cavity_resonant_freq(const cyl_cavity_dims_t *dims,
                                 const cavity_mode_indices_t *mode,
                                 double er, double mur)
{
    /* L4: Cylindrical cavity resonance condition
     *
     * Starting from Helmholtz equation in cylindrical coordinates:
     *   ∂²ψ/∂ρ² + (1/ρ)·∂ψ/∂ρ + (1/ρ²)·∂²ψ/∂φ² + ∂²ψ/∂z² + k²ψ = 0
     *
     * Solution: ψ = J_m(k_c·ρ)·cos(mφ)·cos(pπz/d)
     *
     * For TM modes (E_z parallel to axis, H_z = 0):
     *   k_c = x_mn / a     where J_m(x_mn) = 0
     *   f = (c/(2π√(εrμr)))·√((x_mn/a)² + (pπ/d)²)
     *
     * For TE modes (H_z parallel to axis, E_z = 0):
     *   k_c = x'_mn / a    where J'_m(x'_mn) = 0
     *   f = (c/(2π√(εrμr)))·√((x'_mn/a)² + (pπ/d)²)
     *
     * Dominant modes:
     *   TE111 (lowest frequency overall)
     *   TM010 (lowest TM mode, independent of length)
     *
     * Reference: Pozar, "Microwave Engineering", §6.4
     */
    if (!dims || !mode || dims->radius_m <= 0.0 || dims->length_m <= 0.0 ||
        er <= 0.0 || mur <= 0.0) {
        return -1.0;
    }

    if (mode->m < 0 || mode->n < 1 || mode->p < 0) {
        return -1.0;
    }

    /* For TE modes: p >= 1 */
    if (mode->type == CAVITY_MODE_TE && mode->p < 1) {
        return -1.0;
    }

    double kc;
    if (mode->type == CAVITY_MODE_TE) {
        kc = bessel_root(mode->m, mode->n, 1) / dims->radius_m;
    } else {
        kc = bessel_root(mode->m, mode->n, 0) / dims->radius_m;
    }

    if (kc <= 0.0) {
        return -1.0;
    }

    double kz = (double)mode->p * M_PI / dims->length_m;
    double k = sqrt(kc * kc + kz * kz);

    return C0 * k / (2.0 * M_PI * sqrt(er * mur));
}

double cyl_cavity_quality_factor(const cyl_cavity_dims_t *dims,
                                  double freq_hz, double sigma)
{
    /* L4: Cylindrical cavity Q factor
     *
     * For TE011 mode (commonly used for high-Q applications):
     * This mode has no azimuthal wall currents (J_φ = 0 at ρ = a),
     * greatly reducing ohmic losses at the cylindrical wall.
     *
     * Q₀_TE011 = (η·k³·a²·d) / (2·Rs) ·
     *            [ (x'_01)² / ((x'_01)²·(a/d) + (π²·a³/d²)) ]
     *
     * where x'_01 ≈ 3.832 for TE0n modes.
     *
     * For TM010 mode (zero z-variation):
     * Q₀_TM010 = (η·x_01) / (2·Rs·(1 + a/d))
     *
     * where x_01 ≈ 2.405.
     *
     * The TE011 mode can achieve Q₀ ≈ 20,000-50,000 at X-band
     * in copper cavities, making it ideal for:
     *   - Frequency standards and wavemeters
     *   - Narrowband filters
     *   - Material property measurements
     *
     * Reference: Matthaei et al., "Microwave Filters...", §8.10
     */
    if (!dims || freq_hz <= 0.0 || sigma <= 0.0 ||
        dims->radius_m <= 0.0 || dims->length_m <= 0.0) {
        return -1.0;
    }

    double a = dims->radius_m;
    double d = dims->length_m;

    /* Surface resistance */
    double rs = sqrt(M_PI * freq_hz * MU0 / sigma);

    /* Free-space wave number (used for mode validation) */
    (void)(2.0 * M_PI * freq_hz / C0);

    /* x'_01 ≈ 3.8317 for TE011 */
    double x01_prime = bessel_root(0, 1, 1);
    if (x01_prime <= 0.0) {
        return -1.0;
    }

    double kc = x01_prime / a;
    double kz = M_PI / d;
    double k = sqrt(kc * kc + kz * kz);

    /* Stored energy / power loss for TE011
     * After integration over the cavity volume and surface */
    double num = ETA0 * k * k * k * a * a * d;
    double den = 2.0 * rs;
    double factor = (x01_prime * x01_prime) /
                    (x01_prime * x01_prime * (a / d) + M_PI * M_PI * a * a * a / (d * d));

    double q0 = (num / den) * factor;

    return (q0 > 0.0) ? q0 : -1.0;
}

/* =========================================================================
 * Cavity Mode Analysis
 * ========================================================================= */

int cavity_mode_analyze(const cavity_spec_t *spec,
                         const cavity_mode_indices_t *mode,
                         cavity_mode_t *out)
{
    /* L5: Complete cavity mode analysis
     *
     * For a given cavity and mode, compute:
     *   1. Resonant frequency f₀
     *   2. Free-space wavelength λ₀ = c/f₀
     *   3. Guide wavelength λg
     *   4. Unloaded Q₀
     *   5. Loaded Q_L from coupling
     *   6. External Q_e
     *   7. 3-dB bandwidth BW = f₀/Q_L
     *   8. Shunt impedance R_sh
     *
     * This is the comprehensive mode characterization needed
     * for filter design and cavity optimization.
     */
    if (!spec || !mode || !out) {
        return -1;
    }

    memset(out, 0, sizeof(*out));
    out->indices = *mode;

    double f0 = 0.0;
    double q0 = 0.0;
    double er = spec->material.fill_epsilon_r;
    double mur = spec->material.fill_mu_r;
    double sigma = spec->material.wall_conductivity;

    /* Step 1: Resonant frequency */
    switch (spec->geometry) {
    case CAVITY_RECTANGULAR:
        f0 = rect_cavity_resonant_freq(&spec->dims.rect, mode, er, mur);
        q0 = rect_cavity_quality_factor(&spec->dims.rect, f0, sigma, er);
        break;

    case CAVITY_CYLINDRICAL:
        f0 = cyl_cavity_resonant_freq(&spec->dims.cyl, mode, er, mur);
        q0 = cyl_cavity_quality_factor(&spec->dims.cyl, f0, sigma);
        break;

    default:
        return -1;
    }

    if (f0 <= 0.0 || q0 <= 0.0) {
        return -1;
    }

    out->resonant_freq_hz = f0;
    out->free_space_wavelength_m = C0 / f0;

    /* Guide wavelength */
    double k0 = 2.0 * M_PI * f0 * sqrt(er * mur) / C0;
    double kc = 0.0;

    switch (spec->geometry) {
    case CAVITY_RECTANGULAR: {
        double kx = mode->m * M_PI / spec->dims.rect.a_m;
        double ky = mode->n * M_PI / spec->dims.rect.b_m;
        kc = sqrt(kx * kx + ky * ky);
        break;
    }
    case CAVITY_CYLINDRICAL:
        kc = (mode->type == CAVITY_MODE_TE)
             ? bessel_root(mode->m, mode->n, 1) / spec->dims.cyl.radius_m
             : bessel_root(mode->m, mode->n, 0) / spec->dims.cyl.radius_m;
        break;
    default:
        kc = 0.0;
    }

    double beta_guide = sqrt(k0 * k0 - kc * kc);
    if (beta_guide > 0.0) {
        out->guide_wavelength_m = 2.0 * M_PI / beta_guide;
    }

    /* Quality factors */
    out->quality_factor_unloaded = q0;

    /* Loaded Q: Q_L = Q₀/(1+β) where β is coupling coefficient */
    double beta_coupling = spec->coupling.coupling_coefficient;
    if (beta_coupling < 0.0) beta_coupling = 0.0;
    out->quality_factor_loaded = q0 / (1.0 + beta_coupling);
    if (beta_coupling > 0.0) {
        out->quality_factor_external = q0 / beta_coupling;
    } else {
        out->quality_factor_external = 1e9;
    }

    /* 3-dB bandwidth */
    out->bandwidth_3db_hz = f0 / out->quality_factor_loaded;

    /* Shunt impedance: R_sh = Q₀/(ω₀·C) equivalent
     * Approximated from stored energy and power loss */
    double omega0 = 2.0 * M_PI * f0;
    double cavity_volume;

    switch (spec->geometry) {
    case CAVITY_RECTANGULAR:
        cavity_volume = spec->dims.rect.a_m * spec->dims.rect.b_m *
                        spec->dims.rect.d_m;
        break;
    case CAVITY_CYLINDRICAL:
        cavity_volume = M_PI * spec->dims.cyl.radius_m *
                        spec->dims.cyl.radius_m * spec->dims.cyl.length_m;
        break;
    default:
        cavity_volume = 1e-6;
    }

    /* Estimate stored energy for nominal 1V/m field */
    double E_peak = 1.0;
    out->stored_energy_J = 0.5 * EPSILON0 * er * E_peak * E_peak * cavity_volume;
    out->power_loss_W = omega0 * out->stored_energy_J / q0;
    out->shunt_impedance_ohm = q0 / (omega0 * EPSILON0 * er * cavity_volume /
                                     (2.0 * M_PI * f0));

    /* More accurate R_sh from the RLC equivalent:
     * R_sh = 2·Q₀/(ω₀·C) = 2·Q₀·d/(ω₀·ε·A_eff) */
    if (spec->geometry == CAVITY_RECTANGULAR) {
        double a = spec->dims.rect.a_m;
        double d = spec->dims.rect.d_m;
        out->shunt_impedance_ohm = 2.0 * q0 * d /
            (omega0 * EPSILON0 * er * a * spec->dims.rect.b_m);
    }

    return 0;
}

/* =========================================================================
 * Coupling Analysis
 * ========================================================================= */

double cavity_loaded_q(double q0, double beta)
{
    /* L2: Loaded Q from coupling coefficient
     *
     * The total Q is determined by both internal losses (Q₀)
     * and external loading (Qe):
     *
     *   1/Q_L = 1/Q₀ + 1/Qe
     *
     * With coupling coefficient β = Q₀/Qe:
     *   Q_L = Q₀/(1 + β)
     *
     * Coupling regimes:
     *   β < 1: undercoupled (Q_L close to Q₀)
     *   β = 1: critically coupled (Q_L = Q₀/2, max power transfer)
     *   β > 1: overcoupled (Q_L << Q₀, wider bandwidth)
     *
     * Reference: Pozar, "Microwave Engineering", §6.6
     */
    if (q0 <= 0.0 || beta < 0.0) {
        return -1.0;
    }
    return q0 / (1.0 + beta);
}

double coupling_from_vswr(double vswr, int is_overcoupled)
{
    /* L2: Coupling coefficient from VSWR measurement
     *
     * At resonance, the input reflection coefficient Γ depends
     * only on the coupling:
     *
     *   |Γ| = |(β-1)/(β+1)|  at resonance
     *
     * And VSWR = (1+|Γ|)/(1-|Γ|)
     *
     * Solving for β:
     *   If undercoupled (β < 1): β = (VSWR-1)/(VSWR+1)
     *                            or β = 1/VSWR
     *   If overcoupled (β > 1):  β = (VSWR+1)/(VSWR-1)
     *                            or β = VSWR
     *
     * The ambiguity between under/over-coupled is resolved by
     * observing the impedance locus on a Smith chart.
     */
    if (vswr < 1.0) {
        return -1.0;
    }

    if (vswr == 1.0) {
        return 1.0;  /* Perfect match: critically coupled */
    }

    if (is_overcoupled) {
        return (vswr + 1.0) / (vswr - 1.0);
    } else {
        double beta = (vswr - 1.0) / (vswr + 1.0);
        return (beta > 0.0) ? beta : 1.0 / vswr;
    }
}

/* =========================================================================
 * Cavity Perturbation Theory
 * ========================================================================= */

double cavity_perturbation_shift(double f0_hz, double delta_vol,
                                  double cavity_vol,
                                  int at_e_field, int at_h_field,
                                  double eps_pert, double mu_pert)
{
    /* L4: Slater's Perturbation Theorem
     *
     * When a small object (or deformation) is introduced into a cavity,
     * the resonant frequency shifts. For a small perturbation:
     *
     *   Δω/ω₀ ≈ -∭ΔV (Δε|E₀|² + Δμ|H₀|²)dV / (4·W_total)
     *
     * where:
     *   Δε = ε_pert - ε_cavity
     *   Δμ = μ_pert - μ_cavity
     *
     * Simplified for small volume:
     *   Δf/f₀ ≈ -(ΔV/V)·[Δε/ε·|E|² + Δμ/μ·|H|²]_at_perturbation
     *
     * Key results:
     *   - Dielectric in E-field → frequency DECREASES
     *   - Metal in E-field → frequency INCREASES
     *   - Metal in H-field → frequency DECREASES
     *   - Dielectric in H-field → frequency INCREASES
     *
     * Applications:
     *   - Tuning screws (metal intrusion for fine tuning)
     *   - Dielectric resonators
     *   - Material characterization (measure Δf to get εr, μr)
     *
     * Reference: Slater, J.C., "Microwave Electronics", 1950, §4.6
     */
    if (f0_hz <= 0.0 || cavity_vol <= 0.0 || delta_vol == 0.0) {
        return f0_hz;
    }

    if (fabs(delta_vol) > 0.5 * cavity_vol) {
        /* Perturbation too large: theory breaks down */
        return f0_hz;
    }

    double vol_fraction = delta_vol / cavity_vol;
    double delta_eps = eps_pert - 1.0;  /* Assume vacuum/air fill */
    double delta_mu  = mu_pert - 1.0;

    double field_factor = 0.0;

    if (at_e_field) {
        /* E-field perturbation: complete perturbation weight */
        field_factor += delta_eps * 1.0;
    }
    if (at_h_field) {
        field_factor += delta_mu * 1.0;
    }

    /* Full expression:
     * Δf/f₀ ≈ -(ΔV/(4V))·(Δε·⟨|E|²⟩ + Δμ·⟨|H|²⟩)
     *
     * Normalized: ⟨|E|²⟩ = ⟨|H|²⟩ = 1 at perturbation location
     * with factor 1/4 from energy normalization
     */
    double delta_f_over_f = -0.25 * vol_fraction * field_factor;

    return f0_hz * (1.0 + delta_f_over_f);
}

/* =========================================================================
 * Cavity Design
 * ========================================================================= */

int cavity_design_for_frequency(double target_freq_hz,
                                 cavity_geometry_t geometry,
                                 const cavity_mode_indices_t *mode,
                                 double er,
                                 void *out_dims)
{
    /* L5: Cavity dimension design for target frequency
     *
     * Inverse design problem: given f₀ and mode, compute dimensions.
     * For rectangular cavities with TE101, fix aspect ratios:
     *   a = 0.75·λ₀, b = 0.4·λ₀ → solve for d
     *
     * This is an underdetermined problem (3 variables, 1 equation),
     * so we use practical aspect ratio constraints from:
     *   - Mode separation (avoid spurious modes)
     *   - Size/weight constraints
     *   - Manufacturing tolerances
     */
    if (!out_dims || target_freq_hz <= 0.0 || er <= 0.0 || !mode) {
        return -1;
    }

    double lambda0 = C0 / (target_freq_hz * sqrt(er));
    double lambda0_2 = lambda0 / 2.0;

    if (geometry == CAVITY_RECTANGULAR) {
        rect_cavity_dims_t *rd = (rect_cavity_dims_t *)out_dims;

        /* For TE101 dominant mode, design with practical ratios:
         * a ≈ 0.75λ₀ (dominant dimension)
         * b ≈ 0.4λ₀ (height, can be smaller)
         * d computed from resonance condition
         */
        rd->a_m = 0.75 * lambda0;
        rd->b_m = 0.40 * lambda0;

        if (mode->type == CAVITY_MODE_TE && mode->m == 1 &&
            mode->n == 0 && mode->p == 1) {
            /* TE101: f = (c/(2√εr))·√((1/a)² + (1/d)²)
             * Solve for d: d = 1/√((2f√εr/c)² - (1/a)²)
             */
            double k0 = 2.0 * M_PI * target_freq_hz * sqrt(er) / C0;
            double kc = M_PI / rd->a_m;
            double kz_sq = k0 * k0 - kc * kc;

            if (kz_sq <= 0.0) {
                /* Cutoff: a is too small for this frequency */
                rd->a_m = 0.8 * lambda0;
                kc = M_PI / rd->a_m;
                kz_sq = k0 * k0 - kc * kc;
            }

            if (kz_sq > 0.0) {
                rd->d_m = M_PI / sqrt(kz_sq);
            } else {
                rd->d_m = lambda0_2;
            }
        } else {
            rd->d_m = lambda0_2;
        }
    } else if (geometry == CAVITY_CYLINDRICAL) {
        cyl_cavity_dims_t *cd = (cyl_cavity_dims_t *)out_dims;

        /* For TE111 mode: radius ~ 0.3λ₀, solve for length */
        cd->radius_m = 0.30 * lambda0;

        double kc = bessel_root(mode->m, mode->n,
                                mode->type == CAVITY_MODE_TE ? 1 : 0)
                    / cd->radius_m;
        double k0 = 2.0 * M_PI * target_freq_hz * sqrt(er) / C0;
        double kz_sq = k0 * k0 - kc * kc;

        if (kz_sq > 0.0) {
            cd->length_m = mode->p * M_PI / sqrt(kz_sq);
        } else {
            cd->length_m = lambda0_2;
        }
    } else {
        return -1;
    }

    return 0;
}

double cavity_dominant_mode(const cavity_spec_t *spec,
                             cavity_mode_indices_t *mode)
{
    /* L5: Find dominant (lowest resonant) mode
     *
     * Rectangular cavity:
     *   Dominant depends on aspect ratio:
     *   - TE101 if a > b and d > b
     *   - TE011 if d > a and a > b
     *   - TE110 if b is largest (unusual)
     *
     * Cylindrical cavity:
     *   - TE111 for d/a < 2.03 (most practical cases)
     *   - TM010 for d/a < 2.03 (sometimes lower)
     *   - TM010 is actually lower when (2.405/a)² < (1.841/a)² + (π/d)²
     *     → d/a < 2.03: TM010 is dominant
     *     → d/a > 2.03: TE111 is dominant
     */
    if (!spec || !mode) {
        return -1.0;
    }

    double f_lowest = 0.0;

    if (spec->geometry == CAVITY_RECTANGULAR) {
        cavity_mode_indices_t candidates[3];
        double freqs[3];
        int i, best = 0;

        /* Try TE101, TE011, TE110 */
        candidates[0] = (cavity_mode_indices_t){1, 0, 1, CAVITY_MODE_TE};
        candidates[1] = (cavity_mode_indices_t){0, 1, 1, CAVITY_MODE_TE};
        candidates[2] = (cavity_mode_indices_t){1, 1, 0, CAVITY_MODE_TE};

        for (i = 0; i < 3; i++) {
            freqs[i] = rect_cavity_resonant_freq(&spec->dims.rect,
                                                  &candidates[i],
                                                  spec->material.fill_epsilon_r,
                                                  spec->material.fill_mu_r);
            if (freqs[i] > 0.0 && (f_lowest <= 0.0 || freqs[i] < f_lowest)) {
                f_lowest = freqs[i];
                best = i;
            }
        }
        *mode = candidates[best];

    } else if (spec->geometry == CAVITY_CYLINDRICAL) {
        double ratio = spec->dims.cyl.length_m / spec->dims.cyl.radius_m;

        if (ratio < 2.03) {
            mode->m = 0; mode->n = 1; mode->p = 0;
            mode->type = CAVITY_MODE_TM;
        } else {
            mode->m = 1; mode->n = 1; mode->p = 1;
            mode->type = CAVITY_MODE_TE;
        }

        f_lowest = cyl_cavity_resonant_freq(&spec->dims.cyl, mode,
                                             spec->material.fill_epsilon_r,
                                             spec->material.fill_mu_r);
    }

    return f_lowest;
}

/* Mode comparison for sorting */
typedef struct {
    cavity_mode_indices_t mode;
    double freq;
} mode_entry_t;

static int mode_compare_freq(const void *a, const void *b)
{
    double diff = ((const mode_entry_t *)a)->freq -
                  ((const mode_entry_t *)b)->freq;
    if (diff < 0.0) return -1;
    if (diff > 0.0) return 1;
    return 0;
}

int cavity_mode_chart(const cavity_spec_t *spec,
                      int max_m, int max_n, int max_p,
                      double *frequencies,
                      cavity_mode_indices_t *modes,
                      int max_count)
{
    /* L5: Mode chart generation
     *
     * Enumerates all modes up to given indices, computes their
     * resonant frequencies, and returns them sorted by frequency.
     *
     * This is essential for:
     *   - Identifying spurious passbands in cavity filters
     *   - Ensuring mode separation in wideband designs
     *   - Avoiding mode degeneracy (overlapping modes)
     *
     * The number of modes grows as O(m·n·p), so for typical
     * values (m,n,p ≤ 5) we get up to 125 candidate modes.
     *
     * Complexity: O(M·N·P·log(M·N·P)) where M=m·n·p
     */
    if (!spec || !frequencies || !modes || max_count <= 0) {
        return 0;
    }

    if (max_m < 0) max_m = 2;
    if (max_n < 0) max_n = 2;
    if (max_p < 0) max_p = 2;

    int total_candidates = (max_m + 1) * (max_n + 1) * (max_p + 1) * 2;
    mode_entry_t *entries = (mode_entry_t *)malloc(
        (size_t)total_candidates * sizeof(mode_entry_t));

    if (!entries) {
        return 0;
    }

    int count = 0;
    int m, n, p, type_idx;

    for (m = 0; m <= max_m && count < total_candidates; m++) {
        for (n = 0; n <= max_n && count < total_candidates; n++) {
            for (p = 0; p <= max_p && count < total_candidates; p++) {
                for (type_idx = 0; type_idx < 2; type_idx++) {
                    cavity_mode_indices_t mi;
                    mi.m = m;
                    mi.n = n;
                    mi.p = p;
                    mi.type = (type_idx == 0) ? CAVITY_MODE_TE : CAVITY_MODE_TM;

                    double f = -1.0;

                    if (spec->geometry == CAVITY_RECTANGULAR) {
                        f = rect_cavity_resonant_freq(&spec->dims.rect,
                                                       &mi,
                                                       spec->material.fill_epsilon_r,
                                                       spec->material.fill_mu_r);
                    } else if (spec->geometry == CAVITY_CYLINDRICAL) {
                        f = cyl_cavity_resonant_freq(&spec->dims.cyl,
                                                      &mi,
                                                      spec->material.fill_epsilon_r,
                                                      spec->material.fill_mu_r);
                    }

                    if (f > 0.0 && count < total_candidates) {
                        entries[count].mode = mi;
                        entries[count].freq = f;
                        count++;
                    }
                }
            }
        }
    }

    /* Sort by frequency */
    qsort(entries, (size_t)count, sizeof(mode_entry_t), mode_compare_freq);

    /* Output limited to max_count */
    int output_count = (count < max_count) ? count : max_count;
    int i;
    for (i = 0; i < output_count; i++) {
        frequencies[i] = entries[i].freq;
        modes[i] = entries[i].mode;
    }

    free(entries);
    return output_count;
}

double cavity_temp_coefficient(double alpha_cte, double tau_eps)
{
    /* L6: Temperature stability of cavity resonators
     *
     * The resonant frequency changes with temperature due to
     * thermal expansion and dielectric constant variation:
     *
     *   τf = (1/f₀)·(df₀/dT) ≈ -(α + 0.5·τ_ε)
     *
     * where:
     *   α = linear CTE of cavity material [ppm/°C]
     *   τ_ε = (1/εr)·(dεr/dT), temperature coefficient of εr [ppm/°C]
     *
     * For air-filled copper cavity:
     *   α_Cu = 16.5 ppm/°C, τ_ε(air) ≈ -1 ppm/°C
     *   τf ≈ -(16.5 - 0.5) ≈ -16 ppm/°C
     *
     * Compensation techniques:
     *   - Invar (α ≈ 1.2 ppm/°C): τf ≈ -1.2 ppm/°C
     *   - Bimetal construction for zero τf
     *   - Temperature-controlled ovens
     *
     * Reference: Matthaei et al., "Microwave Filters...", §8.14
     */
    return -(alpha_cte + 0.5 * tau_eps);
}

double complex cavity_input_impedance(const cavity_spec_t *spec,
                                       const cavity_mode_indices_t *mode,
                                       double freq_hz)
{
    /* L6: Cavity input impedance from equivalent circuit
     *
     * Near resonance, a cavity behaves like a parallel RLC circuit:
     *
     *   Z_in(f) = R_sh / (1 + j·2·Q_L·δf/f₀)
     *
     * where δf = f - f₀ is the frequency offset.
     *
     * At resonance (δf = 0): Z_in = R_sh (purely real)
     * Off resonance: impedance rotates on Smith chart
     *
     * The RLC equivalence:
     *   R = R_sh (shunt resistance)
     *   L = R_sh/(ω₀·Q₀) (effective inductance)
     *   C = Q₀/(ω₀·R_sh) (effective capacitance)
     *
     * This model is key for matching network design.
     *
     * Reference: Pozar, "Microwave Engineering", §6.6
     */
    if (!spec || !mode) {
        return 0.0 + 0.0 * I;
    }

    cavity_mode_t cm;
    if (cavity_mode_analyze(spec, mode, &cm) != 0) {
        return 0.0 + 0.0 * I;
    }

    double f0 = cm.resonant_freq_hz;
    double ql = cm.quality_factor_loaded;
    double rsh = cm.shunt_impedance_ohm;

    if (f0 <= 0.0 || ql <= 0.0 || rsh <= 0.0) {
        return 0.0 + 0.0 * I;
    }

    double df = freq_hz - f0;
    double detuning = 2.0 * ql * df / f0;

    /* Z_in = R_sh / (1 + j·2·Q_L·δf/f₀) */
    double denom = 1.0 + detuning * detuning;
    double real_part = rsh / denom;
    double imag_part = -rsh * detuning / denom;

    return real_part + imag_part * I;
}
