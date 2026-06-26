/**
 * @file    sdr_defs.h
 * @brief   Core SDR Definitions (L1: Definitions)
 *
 * Defines the fundamental data structures for Software Defined Radio:
 * IQ samples, SDR receiver parameters, ADC specifications, architecture
 * types, and frequency planning.
 *
 * Reference:
 * - Mitola, J. "Software Radio Architecture" (2000)
 * - Tuttlebee, W. "Software Defined Radio: Enabling Technologies" (2002)
 * - Oppenheim & Schafer "Discrete-Time Signal Processing" (2010) ��4
 */

#ifndef SDR_DEFS_H
#define SDR_DEFS_H

#include <stdint.h>
#include <stddef.h>
#define _USE_MATH_DEFINES
#include <math.h>
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

// ============================================================================
// L1: IQ Sample Representation - the fundamental data type of SDR
// ============================================================================

typedef struct {
    double i;  /**< In-phase (real) component */
    double q;  /**< Quadrature (imaginary) component */
} iq_sample_t;

typedef struct {
    float i;
    float q;
} iq_sample_f32_t;

typedef struct {
    double magnitude;
    double phase;
} iq_polar_t;

// ============================================================================
// L1: SDR Receiver Parameters
// ============================================================================

typedef struct {
    double  fs;
    double  fc;
    double  bw;
    double  flo;
    int     decimation;
    double  gain;
    double  noise_figure;
} sdr_rx_params_t;

// ============================================================================
// L1: ADC Specifications - ENOB, SNR, SFDR
// ============================================================================

typedef struct {
    int     bits;
    double  fs;
    double  snr_ideal;
    double  sinad;
    double  enob;
    double  sfdr;
    double  noise_floor;
    double  full_scale_dbm;
    double  jitter_rms;
} adc_spec_t;

// ============================================================================
// L1: SDR Architecture Classification
// ============================================================================

typedef enum {
    SDR_ARCH_DIRECT_SAMPLING = 0,
    SDR_ARCH_SUPERHETERODYNE,
    SDR_ARCH_ZERO_IF,
    SDR_ARCH_LOW_IF,
    SDR_ARCH_DIRECT_RF_DAC,
} sdr_arch_t;

// ============================================================================
// L1: IQ Imbalance Model
// ============================================================================

typedef struct {
    double  gain_imbalance;
    double  phase_imbalance;
    double  dc_offset_i;
    double  dc_offset_q;
    double  irr_db;
} iq_imbalance_t;

// ============================================================================
// L1: Frequency Planning
// ============================================================================

typedef struct {
    double  rf_center;
    double  if_center;
    double  lo_freq;
    double  image_freq;
    int     nyquist_zone;
    double  aliased_if;
    int     harmonic_ok;
} freq_plan_t;

// ============================================================================
// L1: SDR Capture Metadata
// ============================================================================

typedef struct {
    double  center_freq_hz;
    double  sample_rate_hz;
    double  bandwidth_hz;
    double  gain_db;
    uint64_t timestamp_unix_ns;
    size_t  num_samples;
} sdr_capture_meta_t;

// ============================================================================
// L4: Fundamental Constants
// ============================================================================

#define SDR_K_BOLTZMANN  1.380649e-23
#define SDR_T0           290.0
#define SDR_C            299792458.0
#define SDR_Z0           50.0

// ============================================================================
// Inline IQ Operations
// ============================================================================

static inline iq_sample_t iq_add(iq_sample_t a, iq_sample_t b) {
    iq_sample_t r = { a.i + b.i, a.q + b.q };
    return r;
}

static inline iq_sample_t iq_mul(iq_sample_t a, iq_sample_t b) {
    iq_sample_t r = { a.i * b.i - a.q * b.q, a.i * b.q + a.q * b.i };
    return r;
}

static inline double iq_magnitude(iq_sample_t s) {
    return sqrt(s.i * s.i + s.q * s.q);
}

static inline double iq_mag_sq(iq_sample_t s) {
    return s.i * s.i + s.q * s.q;
}

static inline double iq_phase(iq_sample_t s) {
    return atan2(s.q, s.i);
}

static inline iq_sample_t iq_conj(iq_sample_t s) {
    iq_sample_t r = { s.i, -s.q };
    return r;
}

static inline iq_sample_t iq_scale(iq_sample_t s, double k) {
    iq_sample_t r = { s.i * k, s.q * k };
    return r;
}

static inline double iq_instantaneous_freq(iq_sample_t prev, iq_sample_t curr,
                                           double sample_rate) {
    iq_sample_t prod = iq_mul(curr, iq_conj(prev));
    double dphase = atan2(prod.q, prod.i);
    return dphase * sample_rate / (2.0 * M_PI);
}

// ============================================================================
// Inline dB / Power Conversions
// ============================================================================

static inline double linear_to_db(double linear) {
    if (linear <= 0.0) return -200.0;
    return 10.0 * log10(linear);
}

static inline double db_to_linear(double db) {
    return pow(10.0, db / 10.0);
}

static inline double linear_to_db_voltage(double linear) {
    if (linear <= 0.0) return -200.0;
    return 20.0 * log10(linear);
}

static inline double dbm_to_watts(double dbm) {
    return pow(10.0, (dbm - 30.0) / 10.0);
}

static inline double watts_to_dbm(double watts) {
    if (watts <= 0.0) return -200.0;
    return 10.0 * log10(watts / 1e-3);
}

// ============================================================================
// Inline Thermal Noise
// ============================================================================

static inline double thermal_noise_watts(double bandwidth_hz, double temperature_k) {
    return SDR_K_BOLTZMANN * temperature_k * bandwidth_hz;
}

static inline double noise_floor_dbm(double bandwidth_hz, double noise_figure_db) {
    return -174.0 + 10.0 * log10(bandwidth_hz) + noise_figure_db;
}

// ============================================================================
// Inline ADC Metrics
// ============================================================================

static inline double adc_ideal_snr(int bits) {
    return 6.02 * bits + 1.76;
}

static inline double adc_enob(double sinad_db) {
    return (sinad_db - 1.76) / 6.02;
}

static inline double adc_snr_jitter_limit(double fin_hz, double tjitter_rms) {
    return -20.0 * log10(2.0 * M_PI * fin_hz * tjitter_rms);
}

// ============================================================================
// Function Declarations (implemented in src/)
// ============================================================================

double friis_cascade_nf_linear(const double *F_linear, const double *G_linear,
                               int num_stages);
double adc_quantize(double input, int bits);
double calc_image_rejection_ratio(double gain_imbalance, double phase_imbalance);
void   apply_iq_imbalance(iq_sample_t *samples, size_t n, iq_imbalance_t *imb);
int    freq_plan_validate(freq_plan_t *plan, sdr_rx_params_t *rx);
double adc_calc_thermal_noise(double fs, double noise_figure, int bits);
double sdr_link_budget(double tx_power, double tx_gain, double path_loss,
                       double rx_gain, double noise_figure, double bw);

/* From sdr_core.c — L2-L3 operations */
iq_sample_t iq_rotate(iq_sample_t s, double theta);
iq_polar_t  iq_to_polar(iq_sample_t s);
iq_sample_t polar_to_iq(iq_polar_t p);
void        iq_normalize(iq_sample_t *samples, size_t n);
double      iq_power(const iq_sample_t *samples, size_t n);
void        iq_generate_tone(iq_sample_t *buf, size_t n, double fs,
                             double freq, double amp, double phase);
void        gen_real_tone(double *buf, size_t n, double fs, double freq,
                          double amp, double phase);
void        iq_interleave(const double *i_buf, const double *q_buf,
                          iq_sample_t *out, size_t n);
void        iq_deinterleave(const iq_sample_t *in, double *i_buf,
                            double *q_buf, size_t n);
void        iq_zero_buffer(iq_sample_t *buf, size_t n);
iq_sample_t iq_dot_product(const iq_sample_t *a, const iq_sample_t *b, size_t n);
void        iq_xcorr(const iq_sample_t *x, size_t nx, const iq_sample_t *y,
                     size_t ny, double *corr_mag);
int         fft_forward(iq_sample_t *x, int n);
int         fft_inverse(iq_sample_t *x, int n);
int         compute_psd(const iq_sample_t *samples, size_t n, double fs,
                        double *freqs, double *psd, size_t psd_len);
int         detect_peak(const double *psd, const double *freqs, size_t n,
                        double *peak_freq, double *peak_power);
double      compute_snr_from_psd(const double *psd, const int *signal_bins,
                                 int n_sig, const int *noise_bins, int n_noise);
double      moving_average(double *history, int history_len, int *pos, double new_sample);
int         hilbert_fir_design(double *taps, int num_taps);
void        analytic_signal(const double *real_sig, iq_sample_t *analytic,
                            size_t n, const double *htaps, int ntaps);
void        envelope_hilbert(const double *real_sig, double *envelope, size_t n);
void        adc_spec_init(adc_spec_t *adc, int bits, double fs, double full_scale_dbm);
double      shannon_capacity(double bandwidth_hz, double snr_linear);
double      free_space_path_loss(double distance_m, double freq_hz);

#endif /* SDR_DEFS_H */
