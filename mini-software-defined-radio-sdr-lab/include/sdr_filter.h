#ifndef SDR_FILTER_H
#define SDR_FILTER_H

#include <stdint.h>
#include <stddef.h>
#include <math.h>
#include "sdr_defs.h"

/** Window function types for FIR filter design.
 *  Reference: Oppenheim & Schafer (2010) Ch.7 */
typedef enum {
    WINDOW_RECTANGULAR = 0,
    WINDOW_HANN,
    WINDOW_HAMMING,
    WINDOW_BLACKMAN,
    WINDOW_KAISER,
} window_type_t;

/** Direct-form FIR filter with circular delay line.
 *  y[n] = sum_{k=0}^{N-1} h[k] * x[n-k] */
typedef struct {
    double *taps;
    double *delay_line;
    int     num_taps;
    int     head;
} fir_filter_t;

/** CIC (Cascaded Integrator-Comb) filter.
 *  H(z) = [(1 - z^{-RM}) / (1 - z^{-1})]^N
 *  Reference: Hogenauer, IEEE Trans. ASSP (1981) */
typedef struct {
    double *integrator;
    double *comb;
    int    *comb_pos;
    int     num_stages;
    int     decimation;
    int     diff_delay;
    int     counter;
} cic_filter_t;

/** Half-band FIR filter: h[2k]=0 for k!=0.
 *  Passband and stopband are symmetric around fs/4. */
typedef struct {
    double *taps;
    double *delay_line;
    int     num_taps;
    int     head;
} halfband_filter_t;

/** Polyphase FIR decimator.
 *  M parallel sub-filters operating at 1/M rate.
 *  Reference: Bellanger (1984) */
typedef struct {
    double **polyphase;
    double  *delay_line;
    int      phases;
    int      taps_per_phase;
    int      head;
    int      phase_idx;
} polyphase_fir_t;

/** Rational resampler (L/M) with polyphase filter bank. */
typedef struct {
    double  *proto_taps;
    int      proto_len;
    int      L;
    int      M;
    double  *delay_line;
    int      delay_len;
    int      head;
    double   time_accum;
    double   step;
} resampler_t;

/* ---- FIR Design & Window API ---- */
fir_filter_t fir_design_lpf(double cutoff, int num_taps, window_type_t w, double beta);
fir_filter_t fir_design_bpf(double lo, double hi, int num_taps, window_type_t w, double beta);
fir_filter_t fir_design_bsf(double lo, double hi, int num_taps, window_type_t w, double beta);
fir_filter_t fir_design_hpf(double cutoff, int num_taps, window_type_t w, double beta);
void compute_window(double *w, int n, window_type_t type, double beta);
double fir_apply(fir_filter_t *f, double input);
void fir_apply_iq_block(fir_filter_t *f, const iq_sample_t *in, iq_sample_t *out, size_t n);
void fir_free(fir_filter_t *f);

/* ---- CIC Filter API ---- */
cic_filter_t cic_init(int num_stages, int decimation, int diff_delay);
int cic_decimate(cic_filter_t *c, double input, double *output);
double cic_interpolate(cic_filter_t *c, int *strobe);
double cic_magnitude_response(cic_filter_t *c, double freq, double fs);
void cic_free(cic_filter_t *c);

/* ---- Half-Band Filter API ---- */
halfband_filter_t halfband_design(int num_taps, window_type_t window);
int halfband_decimate(halfband_filter_t *h, double input, double *output);
void halfband_free(halfband_filter_t *h);

/* ---- Polyphase FIR API ---- */
polyphase_fir_t polyphase_from_fir(const double *taps, int num_taps, int decimation);
int polyphase_decimate(polyphase_fir_t *p, double input, double *output);
void polyphase_free(polyphase_fir_t *p);

/* ---- Resampler API ---- */
resampler_t resampler_init(int L, int M, int filter_len);
int resampler_process(resampler_t *r, double input, double *output);
void resampler_free(resampler_t *r);

/* ---- Kaiser Window & Bessel I0 ---- */
double bessel_i0(double x);
double kaiser_beta_for_attenuation(double stopband_atten_db);

/* ---- CIC Compensation FIR ---- */
fir_filter_t cic_compensation_design(int cic_stages, int cic_decim,
                                      int cic_delay, double fs, int ntaps);

/* ---- Root-Raised-Cosine (RRC) pulse shaping filter.
 *  Reference: Proakis & Salehi (2008) Section 9.2 */
fir_filter_t rrc_design(double beta, double sps, int span, int num_taps);

/* ---- DC Blocking Filter ---- */
fir_filter_t dc_blocking_fir(double alpha);

#endif
