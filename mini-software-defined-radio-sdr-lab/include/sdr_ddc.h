#ifndef SDR_DDC_H
#define SDR_DDC_H

#include "sdr_defs.h"
#include "sdr_nco.h"
#include "sdr_filter.h"

typedef enum {
    DDC_STAGE_CIC = 0,
    DDC_STAGE_HALFBAND,
    DDC_STAGE_FIR,
    DDC_STAGE_NONE
} ddc_stage_type_t;

typedef struct {
    ddc_stage_type_t type;
    int    decimation;
    int    differential_delay;
    int    num_stages;
    double fs_in;
    double fs_out;
    void  *filter_state;
} ddc_stage_t;

typedef struct {
    nco_t        nco;
    ddc_stage_t *stages;
    int          num_stages;
    double       fs_in;
    double       fs_out;
    double       center_freq;
    int          total_decimation;
    fir_filter_t comp_filter;
    iq_sample_t  last_iq;
    int          output_pending;
} ddc_chain_t;

ddc_chain_t ddc_chain_design(double fs_in, double cf, double fs_out,
                             int cic_decim, int num_hb, double ch_bw);
int    ddc_process_sample(ddc_chain_t *c, double in, iq_sample_t *out);
size_t ddc_process_block(ddc_chain_t *c, const double *in, size_t n, iq_sample_t *out);
size_t ddc_process_iq_block(ddc_chain_t *c, const iq_sample_t *in, size_t n, iq_sample_t *out);
void   ddc_chain_free(ddc_chain_t *c);

#endif