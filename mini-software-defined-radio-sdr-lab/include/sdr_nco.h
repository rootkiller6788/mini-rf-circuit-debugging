#ifndef SDR_NCO_H
#define SDR_NCO_H

#include <stdint.h>
#include <math.h>
#include "sdr_defs.h"

typedef struct {
    uint32_t phase_accum;
    uint32_t phase_inc;
    int lut_bits,lut_size;
    double *cos_lut,*sin_lut,amplitude;
    uint32_t dither_state;
    int dither_bits;
} nco_t;

#define CORDIC_GAIN 0.6072529350088814
#define CORDIC_ITER 16

typedef struct { double x,y,z; int iterations; } cordic_state_t;

nco_t nco_init(double fs,double freq,int lut_bits,double amplitude);
iq_sample_t nco_step(nco_t *nco);
void nco_set_frequency(nco_t *nco,double fs,double freq);
void nco_phase_dither(nco_t *nco);
double nco_sfdr_estimate(int lut_bits,int dither_bits);
void nco_free(nco_t *nco);
void cordic_init(cordic_state_t *state,double theta,int iterations);
int cordic_iterate(cordic_state_t *state);
void cordic_finish(cordic_state_t *state);
void cordic_vectoring(double x,double y,double *mag,double *phase,int iters);
iq_sample_t cordic_nco_step(uint32_t *phase_acc,uint32_t phase_inc,int iters);
iq_sample_t nco_taylor_correct(const nco_t *nco,uint32_t phase,double frac);
void nco_chirp(nco_t *nco,double fs,double f_start,double f_end,double duration,iq_sample_t *out,size_t n);

#endif