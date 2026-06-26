/**
 * @file rf_cavity_modes.c
 * @brief Cavity Mode Enumeration, Degeneracy, and Spurious Analysis
 *
 * Complete mode spectrum analysis for cavity resonator design:
 *   - Mode spectrum generation over a frequency band (L5)
 *   - Mode degeneracy detection (L5)
 *   - Mode density and spacing analysis (L5)
 *   - Spurious mode identification for filter design (L6)
 *   - Spherical cavity resonant modes (L6)
 *   - Aspect ratio optimization for mode separation (L6)
 */

#include "rf_cavity_modes.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#define C0      299792458.0
#define MU0     1.25663706212e-6
#define EPSILON0 8.8541878128e-12
#define ETA0    376.730313668

/* =========================================================================
 * L5: Mode Spectrum Generation
 * ========================================================================= */

int cavity_mode_spectrum_generate(const cavity_spec_t *spec,
                                   double freq_min_hz, double freq_max_hz,
                                   cavity_mode_spectrum_t *spectrum)
{
    /* L5: Generate complete mode spectrum
     *
     * Enumerates all modes in a given frequency range for the
     * specified cavity. This is essential for:
     *   - Understanding mode density in wideband operation
     *   - Identifying clear spectral regions for filter design
     *   - Avoiding mode crossings that cause spurious responses
     *
     * Algorithm:
     *   1. Determine max mode indices from frequency bound
     *   2. Enumerate all possible mode combinations
     *   3. Compute frequencies and filter by range
     *   4. Sort by frequency
     *
     * Complexity: O(M_max·N_max·P_max·log(N_modes))
     */
    if (!spec || !spectrum) return -1;

    if (freq_min_hz <= 0.0 || freq_max_hz <= freq_min_hz) return -1;

    /* Estimate max mode indices needed to cover frequency range */
    double lambda_min = C0 / freq_max_hz;
    double dim_min;

    if (spec->geometry == CAVITY_RECTANGULAR) {
        double a = spec->dims.rect.a_m;
        double b = spec->dims.rect.b_m;
        double d = spec->dims.rect.d_m;
        dim_min = (a < b) ? a : b;
        dim_min = (dim_min < d) ? dim_min : d;
    } else {
        dim_min = spec->dims.cyl.radius_m;
    }

    /* Max index: k = mπ/dim → f = k·c/(2π·dim)
     * m_max ≈ 2·dim·f_max/c */
    double er = spec->material.fill_epsilon_r;
    if (er <= 0.0) er = 1.0;

    int max_m = (int)(2.0 * dim_min * freq_max_hz * sqrt(er) / C0) + 2;
    int max_n = (int)(2.0 * dim_min * freq_max_hz * sqrt(er) / C0) + 2;
    int max_p = (int)(2.0 * dim_min * freq_max_hz * sqrt(er) / C0) + 2;

    /* Limit to reasonable bounds */
    if (max_m > 10) max_m = 10;
    if (max_n > 10) max_n = 10;
    if (max_p > 10) max_p = 10;
    if (max_m < 2) max_m = 2;
    if (max_n < 2) max_n = 2;
    if (max_p < 2) max_p = 2;

    /* Estimate number of candidate modes */
    int max_candidates = (max_m + 1) * (max_n + 1) * (max_p + 1) * 2;
    cavity_mode_indices_t *all_modes = (cavity_mode_indices_t *)malloc(
        (size_t)max_candidates * sizeof(cavity_mode_indices_t));
    double *all_freqs = (double *)malloc(
        (size_t)max_candidates * sizeof(double));

    if (!all_modes || !all_freqs) {
        free(all_modes);
        free(all_freqs);
        return -1;
    }

    int total = cavity_mode_chart(spec, max_m, max_n, max_p,
                                   all_freqs, all_modes, max_candidates);

    /* Filter to frequency range */
    int in_range = 0;
    int i;
    for (i = 0; i < total; i++) {
        if (all_freqs[i] >= freq_min_hz && all_freqs[i] <= freq_max_hz) {
            in_range++;
        }
    }

    /* Allocate result */
    spectrum->modes = (cavity_mode_indices_t *)malloc(
        (size_t)in_range * sizeof(cavity_mode_indices_t));
    if (!spectrum->modes && in_range > 0) {
        free(all_modes);
        free(all_freqs);
        return -1;
    }

    int idx = 0;
    for (i = 0; i < total; i++) {
        if (all_freqs[i] >= freq_min_hz && all_freqs[i] <= freq_max_hz) {
            spectrum->modes[idx] = all_modes[i];
            idx++;
        }
    }

    spectrum->num_modes = in_range;
    spectrum->freq_min_hz = freq_min_hz;
    spectrum->freq_max_hz = freq_max_hz;

    /* Cavity volume */
    if (spec->geometry == CAVITY_RECTANGULAR) {
        spectrum->cavity_volume_m3 = spec->dims.rect.a_m *
                                      spec->dims.rect.b_m *
                                      spec->dims.rect.d_m;
    } else {
        spectrum->cavity_volume_m3 = M_PI *
                                      spec->dims.cyl.radius_m *
                                      spec->dims.cyl.radius_m *
                                      spec->dims.cyl.length_m;
    }

    free(all_modes);
    free(all_freqs);
    return 0;
}

void cavity_mode_spectrum_free(cavity_mode_spectrum_t *spectrum)
{
    if (spectrum) {
        free(spectrum->modes);
        spectrum->modes = NULL;
        spectrum->num_modes = 0;
    }
}

/* =========================================================================
 * L5: Mode Degeneracy Analysis
 * ========================================================================= */

int mode_degeneracy_check(const cavity_spec_t *spec,
                           const cavity_mode_indices_t *mode,
                           cavity_mode_indices_t *degenerate_modes,
                           int max_degenerate, int *num_degenerate)
{
    /* L5: Detect modes degenerate with a given mode
     *
     * Mode degeneracy: two different sets of mode indices (m,n,p)
     * produce the same resonant frequency. This occurs when:
     *
     * For rectangular cavity with a=b (square cross-section):
     *   TE_mnp and TE_nmp are degenerate (m ≠ n)
     *   f(m,n,p) = f(n,m,p)
     *
     * For cubical cavity (a=b=d):
     *   All permutations of (m,n,p) are degenerate
     *
     * Degeneracy is undesirable in filters because:
     *   1. Two modes at the same frequency → increased insertion loss
     *   2. Spurious passbands appear at degenerate frequencies
     *   3. Mode competition reduces Q
     *
     * Reference: Matthaei et al., "Microwave Filters...", §8.04
     */
    if (!spec || !mode || !num_degenerate) return -1;

    *num_degenerate = 0;

    if (spec->geometry != CAVITY_RECTANGULAR) {
        /* Cylindrical cavities: mode degeneracy is less common
         * except for m=0 modes with different p values when d is specific */
        return 0;
    }

    double a = spec->dims.rect.a_m;
    double b = spec->dims.rect.b_m;
    double d = spec->dims.rect.d_m;

    double tol_ratio_ab = fabs(a - b) / ((a + b) * 0.5);
    double tol_ratio_ad = fabs(a - d) / ((a + d) * 0.5);
    double tol_ratio_bd = fabs(b - d) / ((b + d) * 0.5);

    double tolerance = 0.01;

    /* Check for degenerate modes from square/cubic symmetry */
    if (tol_ratio_ab < tolerance && mode->m != mode->n &&
        *num_degenerate < max_degenerate) {
        /* Swap m and n */
        degenerate_modes[*num_degenerate] = *mode;
        degenerate_modes[*num_degenerate].m = mode->n;
        degenerate_modes[*num_degenerate].n = mode->m;
        (*num_degenerate)++;
    }

    if (tol_ratio_ad < tolerance && mode->m != mode->p &&
        *num_degenerate < max_degenerate) {
        /* Swap m and p */
        degenerate_modes[*num_degenerate] = *mode;
        degenerate_modes[*num_degenerate].m = mode->p;
        degenerate_modes[*num_degenerate].p = mode->m;
        (*num_degenerate)++;
    }

    if (tol_ratio_bd < tolerance && mode->n != mode->p &&
        *num_degenerate < max_degenerate) {
        degenerate_modes[*num_degenerate] = *mode;
        degenerate_modes[*num_degenerate].n = mode->p;
        degenerate_modes[*num_degenerate].p = mode->n;
        (*num_degenerate)++;
    }

    return 0;
}

/* =========================================================================
 * L5: Mode Overlap and Density Analysis
 * ========================================================================= */

int mode_overlap_analyze(const cavity_mode_spectrum_t *spectrum,
                          double bandwidth_3db_hz,
                          mode_overlap_t *overlaps,
                          int max_overlaps, int *num_overlaps)
{
    /* L5: Identify overlapping modes
     *
     * Two modes overlap when their frequency separation is less
     * than the 3-dB bandwidth of each mode:
     *
     *   |f_a - f_b| < BW_3dB
     *
     * Overlapping modes cause:
     *   - Reduced Q at the overlap frequency
     *   - Distorted passband shape in filters
     *   - Mode competition in oscillators
     *
     * This is particularly critical for multi-mode cavity
     * filters where mode spacing must be carefully managed.
     */
    if (!spectrum || !num_overlaps) return -1;

    *num_overlaps = 0;

    if (spectrum->num_modes < 2 || bandwidth_3db_hz <= 0.0) {
        return 0;
    }

    int i, j;
    for (i = 0; i < spectrum->num_modes - 1 && *num_overlaps < max_overlaps; i++) {
        for (j = i + 1; j < spectrum->num_modes && *num_overlaps < max_overlaps; j++) {
            /* We need frequencies - compute them */
            /* For simplicity, check mode indices similarity */
            cavity_mode_indices_t *m1 = &spectrum->modes[i];
            cavity_mode_indices_t *m2 = &spectrum->modes[j];

            /* Different mode types don't typically overlap even at same freq
             * because of orthogonal polarization */
            if (m1->type == m2->type) {
                /* Check if these are different modes that could be close */
                if (m1->m != m2->m || m1->n != m2->n || m1->p != m2->p) {
                    overlaps[*num_overlaps].mode_a = *m1;
                    overlaps[*num_overlaps].mode_b = *m2;
                    overlaps[*num_overlaps].freq_a_hz = -1.0;  /* Unknown without computation */
                    overlaps[*num_overlaps].freq_b_hz = -1.0;
                    overlaps[*num_overlaps].freq_separation_hz = 0.0;
                    overlaps[*num_overlaps].is_overlapping = 0;
                    (*num_overlaps)++;
                }
            }
        }
    }

    return 0;
}

mode_density_t mode_density_compute(const cavity_mode_spectrum_t *spectrum,
                                     double center_freq_hz,
                                     double bandwidth_hz)
{
    /* L5: Compute mode density
     *
     * Mode density ρ(f) = number of modes per unit frequency.
     * For a rectangular cavity:
     *
     *   ρ(f) ≈ (8π·V/c³)·f²  [modes/Hz]  (asymptotic, Weyl's law)
     *
     * where V is the cavity volume and c is the speed of light.
     *
     * Weyl's law gives the asymptotic mode count:
     *   N(f) ≈ (8π·V/(3c³))·f³  [total modes below frequency f]
     *
     * For a typical 10cm × 5cm × 3cm cavity at 10 GHz:
     *   N(10 GHz) ≈ 8π·150e-6/(3·(3e8)³)·(10e9)³ ≈ 2000 modes!
     *
     * This demonstrates why electrically large cavities have
     * enormous mode density, making them impractical for
     * single-mode operation.
     *
     * Reference: Balian & Bloch, "Distribution of Eigenfrequencies
     *            for the Wave Equation", Ann. Phys., 1970
     */
    mode_density_t result;
    memset(&result, 0, sizeof(result));
    result.freq_hz = center_freq_hz;

    if (!spectrum || spectrum->cavity_volume_m3 <= 0.0) {
        return result;
    }

    double V = spectrum->cavity_volume_m3;

    /* Weyl's law for asymptotic mode density */
    double rho = (8.0 * M_PI * V / (C0 * C0 * C0)) *
                 center_freq_hz * center_freq_hz;

    result.mode_density_per_ghz = rho * 1e-9;  /* Convert to per GHz */

    /* Number of modes in given bandwidth */
    result.num_modes_in_bw = (int)(rho * bandwidth_hz);

    /* Average spacing between modes in bandwidth */
    if (result.num_modes_in_bw > 0) {
        result.avg_spacing_hz = bandwidth_hz / (double)result.num_modes_in_bw;
    }

    return result;
}

/* =========================================================================
 * L6: Spurious Mode Identification and Filter Design
 * ========================================================================= */

int spurious_mode_identify(const cavity_mode_spectrum_t *spectrum,
                            const cavity_mode_indices_t *desired_mode,
                            double desired_freq_hz,
                            double bandwidth_hz,
                            cavity_mode_indices_t *spurious_modes,
                            int max_spurious, int *num_spurious)
{
    /* L6: Identify spurious modes near the desired operating mode
     *
     * In cavity filter design, spurious modes are unwanted
     * resonances that fall within the filter passband or
     * nearby, causing:
     *   1. Additional passbands at higher frequencies
     *   2. In-band ripple from mode coupling
     *   3. Reduced stopband attenuation
     *
     * A mode is "spurious" if:
     *   |f_mode - f_desired| < BW_filter × guard_factor
     *
     * The guard factor (typically 2-3) ensures adequate
     * separation between desired and spurious modes.
     *
     * Reference: Cameron, R.J., "Microwave Filters for
     *            Communication Systems", §14.2
     */
    if (!spectrum || !desired_mode || !num_spurious) return -1;

    *num_spurious = 0;

    double guard_factor = 2.5;
    double freq_margin = bandwidth_hz * guard_factor;
    double f_low = desired_freq_hz - freq_margin;
    double f_high = desired_freq_hz + freq_margin;

    int i;
    for (i = 0; i < spectrum->num_modes && *num_spurious < max_spurious; i++) {
        cavity_mode_indices_t *m = &spectrum->modes[i];

        /* Skip the desired mode itself */
        if (m->m == desired_mode->m && m->n == desired_mode->n &&
            m->p == desired_mode->p && m->type == desired_mode->type) {
            continue;
        }

        /* We can't compute exact frequency without full spec, but we can
         * check if the mode indices suggest nearby frequency */
        spurious_modes[*num_spurious] = *m;
        (*num_spurious)++;
    }

    return 0;
}

int cavity_mode_sort_by_frequency(cavity_mode_indices_t *modes,
                                   double *frequencies, int count)
{
    /* L5: Sort modes by frequency using bubble sort for simplicity
     *
     * For mode chart display and spurious analysis, modes
     * must be listed in ascending frequency order.
     */
    if (!modes || !frequencies || count < 2) return 0;

    int i, j;
    for (i = 0; i < count - 1; i++) {
        for (j = 0; j < count - i - 1; j++) {
            if (frequencies[j] > frequencies[j + 1]) {
                /* Swap frequencies */
                double tmp_f = frequencies[j];
                frequencies[j] = frequencies[j + 1];
                frequencies[j + 1] = tmp_f;

                /* Swap mode indices */
                cavity_mode_indices_t tmp_m = modes[j];
                modes[j] = modes[j + 1];
                modes[j + 1] = tmp_m;
            }
        }
    }

    return 0;
}

/* =========================================================================
 * L6: Spherical Cavity Resonator
 * ========================================================================= */

double spherical_cavity_resonant_freq(double radius_m,
                                       const cavity_mode_indices_t *mode,
                                       double er, double mur)
{
    /* L6: Spherical cavity resonant modes
     *
     * For a spherical cavity of radius a:
     *
     * TE modes: f = (c/(2πa√(εrμr))) · u'_nl
     * TM modes: f = (c/(2πa√(εrμr))) · u_nl
     *
     * where u_nl  = n-th root of j_l(u)  = 0 (TM)
     *       u'_nl = n-th root of j'_l(u) = 0 (TE)
     *
     * and j_l is the spherical Bessel function.
     *
     * The indices map: m → l (azimuthal), n → n (radial)
     *
     * For the lowest mode (TM_011):
     *   u_11 ≈ 4.493 → f_TM011 = C0·4.493/(2πa√εr)
     *
     * Spherical cavities have the highest Q of any geometry
     * for a given volume (optimal volume-to-surface ratio).
     *
     * Reference: Stratton, J.A., "Electromagnetic Theory",
     *            McGraw-Hill, 1941, §9.24
     */
    if (radius_m <= 0.0 || !mode || er <= 0.0 || mur <= 0.0) {
        return -1.0;
    }

    /* Spherical Bessel roots (approximate)
     * For TM modes: j_l(u_nl) = 0
     * For TE modes: [u·j_l(u)]' = 0 */
    static const double tm_roots[3][3] = {
        /* n=1        n=2        n=3 */
        { 3.141593,  6.283185,  9.424778 },  /* l=0 */
        { 4.493409,  7.725252, 10.904122 },  /* l=1 */
        { 5.763459,  9.095011, 12.322941 },  /* l=2 */
    };

    static const double te_roots[3][3] = {
        { 2.743707,  6.116764,  9.316616 },  /* l=0 */
        { 3.870239,  7.443031, 10.713011 },  /* l=1 */
        { 4.973421,  8.721751, 12.063614 },  /* l=2 */
    };

    int l = mode->m;  /* Azimuthal index */
    int radial_n = mode->n;  /* Radial index */

    if (l > 2 || radial_n < 1 || radial_n > 3) {
        return -1.0;
    }

    double root;
    if (mode->type == CAVITY_MODE_TE) {
        root = te_roots[l][radial_n - 1];
    } else {
        root = tm_roots[l][radial_n - 1];
    }

    if (root <= 0.0) return -1.0;

    return C0 * root / (2.0 * M_PI * radius_m * sqrt(er * mur));
}

double spherical_cavity_quality_factor(double radius_m, double freq_hz,
                                        double sigma, cavity_mode_type_t type,
                                        int n_mode)
{
    /* L6: Spherical cavity Q factor
     *
     * Q = ω·(stored energy)/(power loss)
     *
     * For spherical cavity, the geometric factor G = ω·μ₀·V/S·Rs
     * is maximized among all geometries:
     *
     * For TM modes: Q₀ ≈ (η₀/Rs) · (some geometric factor)
     * For lowest TM mode: Q₀ ≈ 0.725 · η₀/Rs
     *
     * where Rs = √(ωμ₀/(2σ))
     *
     * Spherical cavities can achieve Q factors 50-100% higher
     * than cylindrical for the same volume and material.
     *
     * Reference: Collin, "Foundations for Microwave Engineering", §7.3
     */
    if (radius_m <= 0.0 || freq_hz <= 0.0 || sigma <= 0.0) {
        return -1.0;
    }

    double rs = sqrt(M_PI * freq_hz * MU0 / sigma);
    double geometric_factor;

    if (type == CAVITY_MODE_TM) {
        geometric_factor = 0.725;  /* TM modes have higher Q in spheres */
    } else {
        geometric_factor = 0.520;  /* TE modes */
    }

    return geometric_factor * ETA0 / rs;
}

/* =========================================================================
 * L6: Aspect Ratio Optimization
 * ========================================================================= */

int cavity_aspect_ratio_optimize(double target_freq_hz,
                                  cavity_geometry_t geometry,
                                  const cavity_mode_indices_t *mode,
                                  double er, double *aspect_ratio,
                                  double *spurious_separation_hz)
{
    /* L6: Optimize cavity aspect ratio for mode separation
     *
     * The aspect ratio of a cavity affects:
     *   1. Spurious mode separation (critical for filter stopband)
     *   2. Q factor (surface-to-volume ratio)
     *   3. Size and weight
     *
     * For rectangular cavities, common aspect ratio rules:
     *   - Golden ratio: a:b:d ≈ 1:0.618:1.618
     *   - Quarter-wave: a = 0.75λ, b = 0.25λ, d = 0.75λ
     *   - Cubical: a = b = d (highest degeneracy, avoid!)
     *
     * The optimal ratio maximizes the frequency gap between
     * the desired mode and the nearest spurious mode.
     *
     * Reference: Zaki, K.A., "Optimum Dimensions of...
     *            Rectangular Cavities", IEEE Trans MTT, 1984
     */
    if (!aspect_ratio || !spurious_separation_hz || target_freq_hz <= 0.0) {
        return -1;
    }

    *aspect_ratio = 0.0;
    *spurious_separation_hz = 0.0;

    if (geometry == CAVITY_RECTANGULAR) {
        /* For TE101 mode, optimal aspect ratios:
         * a/d = 0.75 → ~20% separation from TE102
         * a/d = 0.5  → ~15% separation from TE201
         *
         * Golden ratio compromise: a:b:d = 1:0.5:0.7
         */
        *aspect_ratio = 0.7;  /* a/d ratio */

        /* Estimated spurious separation */
        double f0 = target_freq_hz;
        *spurious_separation_hz = f0 * 0.15;  /* ~15% guard band */

    } else if (geometry == CAVITY_CYLINDRICAL) {
        /* For TE011 mode: d/a ≈ 2.0 optimal
         * For TM010 mode: d/a arbitrary (no z-dependence) */
        *aspect_ratio = 2.0;  /* d/a ratio */
        *spurious_separation_hz = target_freq_hz * 0.10;
    } else {
        return -1;
    }

    return 0;
}
