#ifndef SDR_DEMOD_H
#define SDR_DEMOD_H

#include <stdint.h>
#include <stddef.h>
#include <math.h>
#include "sdr_defs.h"

/* ---- AM Demodulator ---- */
typedef struct { double carrier_freq,sample_rate,pll_phase,pll_freq,lp_alpha,last_output; } am_demod_t;
double am_envelope_detect(iq_sample_t s);
void   am_coherent_init(am_demod_t *d, double carrier_freq, double fs, double lp_alpha);
double am_coherent_demod(am_demod_t *d, double input);

/* ---- FM Demodulator ---- */
typedef struct { iq_sample_t prev_sample; double sample_rate,deviation_gain,lp_alpha,last_output; } fm_demod_t;
void   fm_demod_init(fm_demod_t *d, double fs, double max_dev);
double fm_demodulate(fm_demod_t *d, iq_sample_t s);
double fm_demodulate_approx(fm_demod_t *d, iq_sample_t s);

/* ---- PM Demodulator ---- */
double pm_demodulate(iq_sample_t s);
double pm_demodulate_diff(iq_sample_t curr, iq_sample_t prev);

/* ---- BPSK Costas Loop ---- */
typedef struct { double nco_phase,nco_freq,loop_bw,damping,alpha,beta,integrator,sample_rate,last_error; } costas_bpsk_t;
void costas_bpsk_init(costas_bpsk_t *c, double fs, double loop_bw);
iq_sample_t costas_bpsk_update(costas_bpsk_t *c, iq_sample_t in, double *demod_out);

/* ---- QPSK Costas Loop ---- */
typedef struct { double nco_phase,nco_freq,loop_bw,damping,alpha,beta,integrator,sample_rate; } costas_qpsk_t;
void costas_qpsk_init(costas_qpsk_t *c, double fs, double loop_bw);
iq_sample_t costas_qpsk_update(costas_qpsk_t *c, iq_sample_t in, double *di, double *dq);

/* ---- Gardner Timing Error Detector (2 samples/symbol) ---- */
typedef struct { double timing_phase,timing_period,loop_bw,alpha,beta,integrator,sample_rate; int symbol_counter,samples_per_symbol; iq_sample_t prev_mid_sample,prev_symbol; } gardner_ted_t;
void gardner_ted_init(gardner_ted_t *g, double fs, double symbol_rate);
int  gardner_ted_update(gardner_ted_t *g, iq_sample_t in, iq_sample_t *sym_out);

/* ---- Mueller-Muller TED (1 sample/symbol) ---- */
typedef struct { double timing_phase,timing_period,alpha,beta,integrator; iq_sample_t prev_sample; int samples_per_symbol; } mm_ted_t;
void mm_ted_init(mm_ted_t *m, double symbol_rate, double fs, double loop_bw);
int  mm_ted_update(mm_ted_t *m, iq_sample_t in, iq_sample_t *sym_out, int *decision);

/* ---- AGC ---- */
typedef struct { double target_level,gain,alpha,power_est,max_gain,min_gain,attack_rate,decay_rate; } agc_state_t;
void agc_init(agc_state_t *a, double target_level, double alpha, double max_gain_db, double min_gain_db);
iq_sample_t agc_process(agc_state_t *a, iq_sample_t input);

/* ---- IQ Imbalance Correction ---- */
typedef struct { double gain_corr,phase_corr; int estimated; } iq_correction_t;
void iq_imbalance_estimate(const iq_sample_t *samples, size_t n, iq_correction_t *corr);
void iq_imbalance_apply(const iq_sample_t *in, iq_sample_t *out, size_t n, const iq_correction_t *corr);

/* ---- DC Offset Removal ---- */
typedef struct { double dc_i,dc_q,alpha; } dc_block_t;
void dc_block_init(dc_block_t *d, double alpha);
iq_sample_t dc_block_process(dc_block_t *d, iq_sample_t s);

/* ---- FLL ---- */
typedef struct { double freq_est,alpha,beta,integrator,sample_rate; iq_sample_t prev_sample; } fll_state_t;
void fll_init(fll_state_t *f, double fs, double loop_bw);
double fll_update(fll_state_t *f, iq_sample_t s);

/* ---- Symbol Decision ---- */
int bpsk_decide(double i_value);
void qpsk_decide(double i_value, double q_value, int *bit_i, int *bit_q);
double compute_evm(const iq_sample_t *received, const iq_sample_t *ideal, size_t n);

/* ---- PLL Loop Filter ---- */
typedef struct { double alpha,beta,integrator,sample_rate,loop_bw,damping; } pll_loop_filter_t;
void pll_loop_init(pll_loop_filter_t *p, double fs, double loop_bw, double damping);
double pll_loop_update(pll_loop_filter_t *p, double error);

/* ---- Squaring Loop for BPSK ---- */
typedef struct { pll_loop_filter_t pll; double nco_phase,sample_rate; } squaring_loop_t;
void squaring_loop_init(squaring_loop_t *s, double fs, double loop_bw);
iq_sample_t squaring_loop_update(squaring_loop_t *s, iq_sample_t in, double *demod_out);

#endif
