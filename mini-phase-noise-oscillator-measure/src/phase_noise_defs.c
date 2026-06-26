/**
 * @file phase_noise_defs.c
 * @brief Core Phase Noise Computation Implementations
 *
 * Implements L1 (Definitions), L3 (Math Structures), L4 (Fundamental Laws):
 *   - dBc/Hz ↔ linear S_phi conversion
 *   - Phase noise integration (trapezoidal log-log)
 *   - AM/PM conversion analysis
 *   - Friis cascade noise figure
 *   - Phase noise measurement validation
 *   - Frequency scaling & multiplier effects
 *   - Spectrum management (init, add, free)
 *
 * Each function implements exactly one independent knowledge point.
 */

#include "phase_noise_defs.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

/* ======================================================================
 * L1: Spectrum Management
 * ====================================================================== */

int phase_noise_spectrum_init(phase_noise_spectrum_t *spectrum,
                              double carrier_hz, double carrier_dbm,
                              size_t max_points)
{
    if (!spectrum || max_points == 0) return -1;
    if (carrier_hz <= 0.0) return -1;
    spectrum->points = (phase_noise_point_t *)calloc(max_points,
                         sizeof(phase_noise_point_t));
    if (!spectrum->points) return -1;
    spectrum->count      = 0;
    spectrum->capacity   = max_points;
    spectrum->carrier_hz = carrier_hz;
    spectrum->carrier_dbm = carrier_dbm;
    return 0;
}

void phase_noise_spectrum_free(phase_noise_spectrum_t *spectrum)
{
    if (spectrum && spectrum->points) {
        free(spectrum->points);
        spectrum->points  = NULL;
        spectrum->count   = 0;
        spectrum->capacity = 0;
    }
}

int phase_noise_spectrum_add_point(phase_noise_spectrum_t *spectrum,
                                   double offset_hz, double ssb_dbc_hz)
{
    if (!spectrum || !spectrum->points) return -1;
    if (offset_hz <= 0.0) return -1;
    if (spectrum->count >= spectrum->capacity) return -1;

    /* Insert in sorted order by offset frequency */
    size_t insert_pos = spectrum->count;
    while (insert_pos > 0 &&
           spectrum->points[insert_pos - 1].offset_hz > offset_hz) {
        insert_pos--;
    }
    /* Shift elements right */
    if (insert_pos < spectrum->count) {
        memmove(&spectrum->points[insert_pos + 1],
                &spectrum->points[insert_pos],
                (spectrum->count - insert_pos) * sizeof(phase_noise_point_t));
    }
    spectrum->points[insert_pos].offset_hz    = offset_hz;
    spectrum->points[insert_pos].ssb_dbc_hz   = ssb_dbc_hz;
    spectrum->points[insert_pos].am_noise_dbc_hz = NAN;
    spectrum->count++;
    return 0;
}

/* ======================================================================
 * L3: dBc/Hz ↔ Linear S_phi Conversion (IEEE 1139-2008, Section 3.5)
 * ====================================================================== */

double phase_noise_dbc_to_sphi(double ssb_dbc_hz)
{
    /* L(f) [dBc/Hz] -> S_phi(f) [rad^2/Hz]
     * S_phi(f) = 2 * 10^(L(f)/10)  (small-angle approximation)
     */
    return 2.0 * pow(10.0, ssb_dbc_hz / 10.0);
}

double phase_noise_sphi_to_dbc(double sphi)
{
    if (sphi <= 0.0) return -INFINITY;
    return 10.0 * log10(sphi / 2.0);
}

/* ======================================================================
 * L2: AM-to-PM Conversion
 *
 * In amplifiers and frequency multipliers, AM noise can convert to
 * PM noise through device nonlinearities. The AM-PM coefficient
 * (degrees/dB) quantifies this.
 * ====================================================================== */

double phase_noise_am_pm_conversion(double am_noise_dbm,
                                    double am_pm_coeff_deg_per_db)
{
    /* PM_out(degrees) = AM_noise(dB) * K_AM-PM(deg/dB)
     *
     * For a typical GaAs amplifier: K_AM-PM ≈ 2-5 deg/dB
     * For a Si BJT amplifier: K_AM-PM ≈ 0.5-2 deg/dB
     * For a well-designed limiting amplifier: K_AM-PM ≈ 0.1-0.5 deg/dB
     *
     * Reference: Vendelin, Pavio, Rohde, "Microwave Circuit Design
     *            Using Linear and Nonlinear Techniques", 2nd Ed., 2005
     */
    return fabs(am_noise_dbm) * am_pm_coeff_deg_per_db;
}

/* ======================================================================
 * L2: Integration Bandwidth
 * ====================================================================== */

double phase_noise_integration_bandwidth(const phase_noise_spectrum_t *spectrum,
                                          double integration_start_hz,
                                          double integration_stop_hz)
{
    if (!spectrum || integration_start_hz <= 0.0 ||
        integration_stop_hz <= integration_start_hz)
        return 0.0;
    return integration_stop_hz - integration_start_hz;
}

/* ======================================================================
 * L5: Numerical Integration of Phase Noise (Trapezoidal Log-Log)
 *
 * sigma_phi^2 = 2 * ∫ 10^(L(f)/10) df  from f_start to f_stop
 *
 * Uses trapezoidal integration in log-log space for better accuracy
 * when phase noise spans many decades.
 * ====================================================================== */

double phase_noise_integrate_rms_phase(const phase_noise_spectrum_t *spectrum,
                                        double freq_start_hz,
                                        double freq_stop_hz)
{
    if (!spectrum || !spectrum->points || spectrum->count < 2)
        return 0.0;
    if (freq_start_hz <= 0.0 || freq_stop_hz <= freq_start_hz)
        return 0.0;

    double integral = 0.0;
    size_t i;

    /* Log-log trapezoidal integration:
     * For each adjacent pair (f_i, L_i) and (f_{i+1}, L_{i+1}):
     *
     * S_phi(f) = 2 * 10^(L(f)/10)  varies as f^alpha in each segment.
     *
     * Linear interpolation of L(f) in log-f space:
     *   L(f) = L_i + (L_{i+1} - L_i) * log10(f/f_i) / log10(f_{i+1}/f_i)
     *
     * Then numerical integration:
     *   ∫ S_phi(f) df ≈ Σ (S_i + S_{i+1}) * (f_{i+1} - f_i) / 2
     */

    for (i = 0; i < spectrum->count - 1; i++) {
        double f1 = spectrum->points[i].offset_hz;
        double f2 = spectrum->points[i + 1].offset_hz;

        /* Skip segments entirely outside integration range */
        if (f2 < freq_start_hz) continue;
        if (f1 > freq_stop_hz) break;

        /* Clip to integration range */
        double fa = (f1 < freq_start_hz) ? freq_start_hz : f1;
        double fb = (f2 > freq_stop_hz) ? freq_stop_hz : f2;
        if (fa >= fb) continue;

        /* Interpolate L(f) at endpoints */
        double L1 = spectrum->points[i].ssb_dbc_hz;
        double L2 = spectrum->points[i + 1].ssb_dbc_hz;

        double log_f1 = log10(f1);
        double log_f2 = log10(f2);
        double log_fa = log10(fa);
        double log_fb = log10(fb);

        /* Interpolated L at fa, fb in log-f space */
        double slope = (f2 > f1) ? (L2 - L1) / (log_f2 - log_f1) : 0.0;
        double La = L1 + slope * (log_fa - log_f1);
        double Lb = L1 + slope * (log_fb - log_f1);

        /* Linear spectral densities */
        double Sa = phase_noise_dbc_to_sphi(La);
        double Sb = phase_noise_dbc_to_sphi(Lb);

        /* Trapezoidal rule */
        integral += 0.5 * (Sa + Sb) * (fb - fa);
    }

    /* sigma_phi = sqrt(2 * integral) for SSB -> DSB conversion */
    double var_phi = 2.0 * integral;
    if (var_phi < 0.0) return 0.0;
    return sqrt(var_phi);
}

/* ======================================================================
 * L3: Phase Jitter to Time Jitter Conversion
 *
 * sigma_t = sigma_phi / (2 * pi * f_c)
 * ====================================================================== */

double phase_noise_phase_to_time_jitter(double rms_phase_rad,
                                         double carrier_hz)
{
    if (carrier_hz <= 0.0) return INFINITY;
    return rms_phase_rad / (2.0 * M_PI * carrier_hz);
}

/* ======================================================================
 * L4: Amplifier Noise Floor (Thermal Noise)
 *
 * N_out = k_B * T * B * G * F
 * where F = 10^(NF/10), G = 10^(gain_dB/10)
 *
 * N_out(dBm) = -174 + 10*log10(B) + gain_dB + NF_dB
 * ====================================================================== */

double phase_noise_amplifier_noise_floor(double gain_db,
                                          double noise_figure_db,
                                          double bandwidth_hz)
{
    if (bandwidth_hz <= 0.0) return -INFINITY;
    return PHASE_NOISE_THERMAL_NOISE_DBM_PER_HZ
           + 10.0 * log10(bandwidth_hz)
           + gain_db
           + noise_figure_db;
}

/* ======================================================================
 * L4: Friis Cascaded Noise Factor
 *
 * F_total = F1 + (F2-1)/G1 + (F3-1)/(G1*G2) + ...
 * NF_total = 10*log10(F_total)
 *
 * Reference: Friis, H.T., "Noise Figure of Radio Receivers",
 *            Proc. IRE, Vol. 32, No. 7, pp. 419-422, 1944
 * ====================================================================== */

double phase_noise_friis_cascade(const double *noise_figures_db,
                                  const double *gains_db,
                                  size_t stages)
{
    if (!noise_figures_db || !gains_db || stages == 0) return 0.0;

    double f_total = 1.0;  /* Start with ideal first stage */
    double g_product = 1.0; /* Linear gain product */

    for (size_t i = 0; i < stages; i++) {
        double fi = pow(10.0, noise_figures_db[i] / 10.0);
        double gi = pow(10.0, gains_db[i] / 10.0);

        if (i == 0) {
            f_total = fi;
        } else {
            f_total += (fi - 1.0) / g_product;
        }
        g_product *= gi;
    }

    return 10.0 * log10(f_total);
}

/* ======================================================================
 * L6: Phase Noise Measurement Validation
 *
 * Compares a measurement point against expected ranges for a given
 * oscillator type. Uses typical phase noise profiles.
 * ====================================================================== */

int phase_noise_validate_measurement(const phase_noise_point_t *point,
                                      const char *osc_type,
                                      double carrier_hz)
{
    if (!point || !osc_type || carrier_hz <= 0.0) return -1;
    if (point->offset_hz <= 0.0) return 0;

    double expected_floor;
    double expected_1khz;
    double expected_10khz;

    if (strcmp(osc_type, "LC") == 0) {
        expected_floor = PHASE_NOISE_FLOOR_LC_OSC_DBC_HZ;
        expected_1khz  = -80.0;  /* Typical at 1 kHz for 2 GHz LC */
        expected_10khz = -110.0;
    } else if (strcmp(osc_type, "SAW") == 0) {
        expected_floor = PHASE_NOISE_FLOOR_SAW_OSC_DBC_HZ;
        expected_1khz  = -100.0;
        expected_10khz = -135.0;
    } else if (strcmp(osc_type, "XTAL") == 0) {
        expected_floor = PHASE_NOISE_FLOOR_CRYSTAL_DBC_HZ;
        expected_1khz  = -140.0;
        expected_10khz = -160.0;
    } else if (strcmp(osc_type, "OCXO") == 0) {
        expected_floor = PHASE_NOISE_FLOOR_OCXO_DBC_HZ;
        expected_1khz  = -150.0;
        expected_10khz = -170.0;
    } else if (strcmp(osc_type, "ATOMIC") == 0) {
        expected_floor = PHASE_NOISE_FLOOR_ATOMIC_DBC_HZ;
        expected_1khz  = -130.0;
        expected_10khz = -155.0;
    } else {
        return -1; /* Unknown oscillator type */
    }

    /* Phase noise floor check */
    double margin = -15.0; /* Allow 15 dB margin */
    if (point->ssb_dbc_hz < expected_floor + margin) return 0; /* Too good to be true */
    if (point->ssb_dbc_hz > 0.0) return 0; /* Invalid positive dBc/Hz */

    /* Offset-specific sanity check */
    if (point->offset_hz >= 900.0 && point->offset_hz <= 1100.0) {
        /* 1 kHz offset: within 20 dB of expected */
        if (fabs(point->ssb_dbc_hz - expected_1khz) > 30.0) return 0;
    }
    if (point->offset_hz >= 9000.0 && point->offset_hz <= 11000.0) {
        if (fabs(point->ssb_dbc_hz - expected_10khz) > 30.0) return 0;
    }

    return 1; /* Measurement appears valid */
}

/* ======================================================================
 * L4: Phase Noise Frequency Scaling (Leeson Model)
 *
 * For constant resonator Q, phase noise scales as:
 *   L_new(f, f0_new) = L_ref(f, f0_ref) + 20*log10(f0_new/f0_ref)
 *
 * This comes from the Leeson equation where:
 *   1/f^2 region: L ∝ (f0/Q)^2
 *   At fixed offset, L ∝ f0^2
 * ====================================================================== */

double phase_noise_freq_scaling(double ref_noise_dbc_hz,
                                 double ref_carrier_hz,
                                 double new_carrier_hz)
{
    if (ref_carrier_hz <= 0.0 || new_carrier_hz <= 0.0) return 0.0;
    double ratio = new_carrier_hz / ref_carrier_hz;
    return ref_noise_dbc_hz + 20.0 * log10(ratio);
}

/* ======================================================================
 * L5: Frequency Multiplier Phase Noise Effect
 *
 * Multiplying frequency by N increases phase noise by 20*log10(N).
 * This is because the phase deviation is multiplied by N:
 *   phi_out(t) = N * phi_in(t)  →  S_phi_out = N^2 * S_phi_in
 *   L_out = 10*log10(N^2 * 10^(L_in/10)) = L_in + 20*log10(N)
 *
 * Reference: Manassewitsch, "Frequency Synthesizers: Theory and Design", 1987
 * ====================================================================== */

double phase_noise_multiplier_effect(double input_noise_dbc_hz,
                                      double multiplication_factor)
{
    if (multiplication_factor <= 0.0) return input_noise_dbc_hz;
    return input_noise_dbc_hz + 20.0 * log10(multiplication_factor);
}
