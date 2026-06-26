/**
 * @file    sdr_ddc.c
 * @brief   Digital Down Converter Chain Implementation (L5/L6)
 *
 * DDC converts digitized RF/IF to baseband IQ at reduced rate.
 * Chain: Mixer(NCO) -> CIC -> Half-Band -> FIR channel filter.
 *
 * Knowledge points:
 * 1. Complex mixing: frequency translation by e^{-j*2*pi*f*n/fs}
 * 2. Multi-stage decimation: cascade of CIC, half-band, FIR
 * 3. CIC compensation filter design and application
 * 4. Sample rate hierarchy management
 *
 * Reference:
 * - Hogenauer (1981) - CIC Filter
 * - Crochiere & Rabiner (1983) - Multirate DSP
 * - Harris, F. (2004) - Multirate Signal Processing
 */
#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <math.h>
#include "sdr_ddc.h"

/*============================================================================
 * L5/L6: DDC Chain Design
 *
 * Automatically designs a complete DDC processing chain:
 * 1. Determines total decimation factor
 * 2. Allocates NCO for frequency translation
 * 3. Designs CIC stage for high-rate decimation
 * 4. Designs half-band stages for decimate-by-2
 * 5. Designs final FIR channel filter with CIC compensation
 *
 * The chain converts <fs_in> real samples/sec at IF to <fs_out> complex
 * baseband samples/sec, centered at DC (after mixing).
 *
 * Complexity: O(1) for design (filter allocation)
 *============================================================================*/
ddc_chain_t ddc_chain_design(double fs_in, double center_freq, double fs_out,
                             int cic_decim, int num_hb, double channel_bw) {
    ddc_chain_t chain;
    memset(&chain, 0, sizeof(chain));

    chain.fs_in = fs_in;
    chain.fs_out = fs_out;
    chain.center_freq = center_freq;

    /* Total decimation: each HB stage decimates by 2 */
    int hb_decim = 1;
    for (int i = 0; i < num_hb; i++) hb_decim *= 2;
    chain.total_decimation = cic_decim * hb_decim;

    /* Initialize NCO for complex mixing (IF -> baseband) */
    chain.nco = nco_init(fs_in, -center_freq, 12, 1.0);

    /* Allocate stages: 1 CIC + num_hb HB + 1 FIR */
    chain.num_stages = 1 + num_hb + 1;
    chain.stages = (ddc_stage_t *)calloc(chain.num_stages, sizeof(ddc_stage_t));
    if (!chain.stages) return chain;

    int stage_idx = 0;
    double fs_current = fs_in;

    /* Stage 0: CIC decimation */
    chain.stages[stage_idx].type = DDC_STAGE_CIC;
    chain.stages[stage_idx].decimation = cic_decim;
    chain.stages[stage_idx].differential_delay = 1;
    chain.stages[stage_idx].num_stages = 4;
    chain.stages[stage_idx].fs_in = fs_current;
    fs_current /= cic_decim;
    chain.stages[stage_idx].fs_out = fs_current;
    cic_filter_t *cic = (cic_filter_t *)malloc(sizeof(cic_filter_t));
    *cic = cic_init(4, cic_decim, 1);
    chain.stages[stage_idx].filter_state = cic;
    stage_idx++;

    /* Stages 1..num_hb: Half-band decimation */
    for (int i = 0; i < num_hb; i++) {
        chain.stages[stage_idx].type = DDC_STAGE_HALFBAND;
        chain.stages[stage_idx].decimation = 2;
        chain.stages[stage_idx].fs_in = fs_current;
        fs_current /= 2;
        chain.stages[stage_idx].fs_out = fs_current;
        halfband_filter_t *hb = (halfband_filter_t *)malloc(sizeof(halfband_filter_t));
        *hb = halfband_design(15, WINDOW_HAMMING);
        chain.stages[stage_idx].filter_state = hb;
        stage_idx++;
    }

    /* Final stage: FIR channel filter with CIC compensation */
    double cutoff = channel_bw / fs_current;
    int fir_taps = 64;
    chain.comp_filter = cic_compensation_design(4, cic_decim, 1, fs_current, fir_taps);
    chain.stages[stage_idx].type = DDC_STAGE_FIR;
    chain.stages[stage_idx].decimation = 1;
    chain.stages[stage_idx].fs_in = fs_current;
    chain.stages[stage_idx].fs_out = fs_current;
    chain.stages[stage_idx].filter_state = &chain.comp_filter;

    return chain;
}

/*============================================================================
 * L5: DDC Single Sample Processing
 *
 * Processes one real IF sample through the complete DDC chain:
 * 1. NCO mixing: multiply by e^{-j*2*pi*f*n/fs}
 * 2. Pass complex result through CIC decimator
 * 3. Continue through half-band stages
 * 4. Final FIR channel filter
 *
 * Returns 1 when a baseband IQ output is available, 0 otherwise.
 *
 * The mixing operation frequency-translates the signal:
 *   I_out = real_in * cos(-2*pi*f*n/fs) = real_in * cos(2*pi*f*n/fs)
 *   Q_out = real_in * sin(-2*pi*f*n/fs) = -real_in * sin(2*pi*f*n/fs)
 *============================================================================*/
int ddc_process_sample(ddc_chain_t *chain, double input, iq_sample_t *output) {
    if (!chain || !chain->stages) return 0;

    /* Step 1: NCO mixing - frequency translate from IF to baseband */
    iq_sample_t nco_out = nco_step(&chain->nco);
    iq_sample_t mixed;
    mixed.i = input * nco_out.i;   /* real * cos(-wt) = real * cos(wt) */
    mixed.q = -input * nco_out.q;  /* real * -sin(-wt) = -real * sin(wt) */

    /* Step 2: Process I channel through multi-stage decimation */
    double i_val = mixed.i;
    int i_ready = 0;
    double i_out = 0.0;

    for (int s = 0; s < chain->num_stages; s++) {
        ddc_stage_t *stage = &chain->stages[s];
        switch (stage->type) {
            case DDC_STAGE_CIC: {
                cic_filter_t *cic = (cic_filter_t *)stage->filter_state;
                i_ready = cic_decimate(cic, i_val, &i_out);
                if (i_ready) i_val = i_out;
                else { i_val = i_val; i_ready = 0; }
                break;
            }
            case DDC_STAGE_HALFBAND: {
                halfband_filter_t *hb = (halfband_filter_t *)stage->filter_state;
                i_ready = halfband_decimate(hb, i_val, &i_out);
                if (i_ready) i_val = i_out;
                break;
            }
            case DDC_STAGE_FIR: {
                fir_filter_t *fir = (fir_filter_t *)stage->filter_state;
                i_out = fir_apply(fir, i_val);
                i_ready = 1;
                i_val = i_out;
                break;
            }
            default: break;
        }
        if (!i_ready) return 0;
    }

    /* Step 3: Process Q channel identically */
    double q_val = mixed.q;
    int q_ready = 0;
    double q_out = 0.0;

    for (int s = 0; s < chain->num_stages; s++) {
        ddc_stage_t *stage = &chain->stages[s];
        switch (stage->type) {
            case DDC_STAGE_CIC: {
                cic_filter_t *cic_q = (cic_filter_t *)stage->filter_state;
                q_ready = cic_decimate(cic_q, q_val, &q_out);
                if (q_ready) q_val = q_out;
                break;
            }
            case DDC_STAGE_HALFBAND: {
                halfband_filter_t *hb_q = (halfband_filter_t *)stage->filter_state;
                q_ready = halfband_decimate(hb_q, q_val, &q_out);
                if (q_ready) q_val = q_out;
                break;
            }
            case DDC_STAGE_FIR: {
                fir_filter_t *fir_q = (fir_filter_t *)stage->filter_state;
                q_out = fir_apply(fir_q, q_val);
                q_ready = 1;
                q_val = q_out;
                break;
            }
            default: break;
        }
        if (!q_ready) return 0;
    }

    if (output) {
        output->i = i_out;
        output->q = q_out;
    }
    return 1;
}

/*============================================================================
 * L5: DDC Block Processing with Independent I/Q Filter Chains
 *
 * Creates separate filter state copies for I and Q channels to avoid
 * state conflicts when processing both channels.
 *
 * Complexity: O(N * stages) where N = num_input
 *============================================================================*/
size_t ddc_process_block(ddc_chain_t *chain, const double *input,
                         size_t num_input, iq_sample_t *output) {
    if (!chain || !input || !output) return 0;

    /* Clone the CIC filter state for Q channel */
    cic_filter_t cic_i, cic_q;
    cic_filter_t *orig_cic = NULL;
    halfband_filter_t hb_i, hb_q;
    halfband_filter_t *orig_hb = NULL;

    /* Find CIC and HB in stages to clone */
    for (int s = 0; s < chain->num_stages; s++) {
        if (chain->stages[s].type == DDC_STAGE_CIC && !orig_cic) {
            orig_cic = (cic_filter_t *)chain->stages[s].filter_state;
            cic_i = *orig_cic;
            cic_q = *orig_cic;
            cic_q.integrator = (double *)calloc(orig_cic->num_stages, sizeof(double));
            cic_q.comb = (double *)calloc(orig_cic->num_stages * orig_cic->diff_delay, sizeof(double));
            cic_q.comb_pos = (int *)calloc(orig_cic->num_stages, sizeof(int));
        }
        if (chain->stages[s].type == DDC_STAGE_HALFBAND) {
            halfband_filter_t *src = (halfband_filter_t *)chain->stages[s].filter_state;
            hb_i = *src;
            hb_q = *src;
            hb_q.delay_line = (double *)calloc(src->num_taps, sizeof(double));
        }
    }

    /* Create temporary DDC chain copies */
    ddc_chain_t chain_i = *chain;
    ddc_chain_t chain_q = *chain;

    /* Replace CIC pointers */
    for (int s = 0; s < chain_i.num_stages; s++) {
        if (chain_i.stages[s].type == DDC_STAGE_CIC) {
            chain_i.stages[s].filter_state = &cic_i;
            chain_q.stages[s].filter_state = &cic_q;
        }
        if (chain_i.stages[s].type == DDC_STAGE_HALFBAND) {
            chain_i.stages[s].filter_state = &hb_i;
            chain_q.stages[s].filter_state = &hb_q;
        }
    }

    size_t out_count = 0;
    for (size_t k = 0; k < num_input; k++) {
        iq_sample_t nco_out = nco_step(&chain->nco);
        iq_sample_t mixed;
        mixed.i = input[k] * nco_out.i;
        mixed.q = -input[k] * nco_out.q;

        iq_sample_t iq_out;
        int ready_i = 0, ready_q = 0;
        double i_val = mixed.i, i_out;
        double q_val = mixed.q, q_out;

        /* I channel */
        for (int s = 0; s < chain_i.num_stages; s++) {
            ddc_stage_t *st = &chain_i.stages[s];
            switch (st->type) {
                case DDC_STAGE_CIC:
                    ready_i = cic_decimate((cic_filter_t *)st->filter_state, i_val, &i_out);
                    if (ready_i) i_val = i_out; break;
                case DDC_STAGE_HALFBAND:
                    ready_i = halfband_decimate((halfband_filter_t *)st->filter_state, i_val, &i_out);
                    if (ready_i) i_val = i_out; break;
                case DDC_STAGE_FIR:
                    i_out = fir_apply((fir_filter_t *)st->filter_state, i_val);
                    ready_i = 1; i_val = i_out; break;
                default: break;
            }
            if (!ready_i) break;
        }

        /* Q channel */
        for (int s = 0; s < chain_q.num_stages; s++) {
            ddc_stage_t *st = &chain_q.stages[s];
            switch (st->type) {
                case DDC_STAGE_CIC:
                    ready_q = cic_decimate((cic_filter_t *)st->filter_state, q_val, &q_out);
                    if (ready_q) q_val = q_out; break;
                case DDC_STAGE_HALFBAND:
                    ready_q = halfband_decimate((halfband_filter_t *)st->filter_state, q_val, &q_out);
                    if (ready_q) q_val = q_out; break;
                case DDC_STAGE_FIR:
                    q_out = fir_apply((fir_filter_t *)st->filter_state, q_val);
                    ready_q = 1; q_val = q_out; break;
                default: break;
            }
            if (!ready_q) break;
        }

        if (ready_i && ready_q && out_count < num_input / chain->total_decimation) {
            output[out_count].i = i_val;
            output[out_count].q = q_val;
            out_count++;
        }
    }

    /* Free cloned resources */
    free(cic_q.integrator);
    free(cic_q.comb);
    free(cic_q.comb_pos);
    free(hb_q.delay_line);

    return out_count;
}

/*============================================================================
 * L5: DDC IQ Block Processing
 *
 * Processes pre-complex (IQ) samples through decimation stages only.
 * Assumes input is already at baseband; skips mixer stage.
 *============================================================================*/
size_t ddc_process_iq_block(ddc_chain_t *chain, const iq_sample_t *input,
                            size_t num_input, iq_sample_t *output) {
    if (!chain || !input || !output) return 0;
    size_t out_count = 0;
    for (size_t k = 0; k < num_input; k++) {
        double i_val = input[k].i, q_val = input[k].q;
        double i_out, q_out;
        int ready_i = 0, ready_q = 0;

        for (int s = 0; s < chain->num_stages; s++) {
            ddc_stage_t *st = &chain->stages[s];
            switch (st->type) {
                case DDC_STAGE_CIC:
                    ready_i = cic_decimate((cic_filter_t *)st->filter_state, i_val, &i_out);
                    if (ready_i) i_val = i_out;
                    break;
                case DDC_STAGE_HALFBAND:
                    ready_i = halfband_decimate((halfband_filter_t *)st->filter_state, i_val, &i_out);
                    if (ready_i) i_val = i_out;
                    break;
                case DDC_STAGE_FIR:
                    i_out = fir_apply((fir_filter_t *)st->filter_state, i_val);
                    ready_i = 1; i_val = i_out;
                    break;
                default: break;
            }
            if (!ready_i) break;
        }

        for (int s = 0; s < chain->num_stages; s++) {
            ddc_stage_t *st = &chain->stages[s];
            switch (st->type) {
                case DDC_STAGE_CIC:
                    ready_q = cic_decimate((cic_filter_t *)st->filter_state, q_val, &q_out);
                    if (ready_q) q_val = q_out;
                    break;
                case DDC_STAGE_HALFBAND:
                    ready_q = halfband_decimate((halfband_filter_t *)st->filter_state, q_val, &q_out);
                    if (ready_q) q_val = q_out;
                    break;
                case DDC_STAGE_FIR:
                    q_out = fir_apply((fir_filter_t *)st->filter_state, q_val);
                    ready_q = 1; q_val = q_out;
                    break;
                default: break;
            }
            if (!ready_q) break;
        }

        if (ready_i && ready_q && out_count < num_input / chain->total_decimation) {
            output[out_count].i = i_val;
            output[out_count].q = q_val;
            out_count++;
        }
    }
    return out_count;
}

/*============================================================================
 * L5: Free DDC Chain
 *============================================================================*/
void ddc_chain_free(ddc_chain_t *chain) {
    if (!chain) return;
    nco_free(&chain->nco);
    if (chain->stages) {
        for (int i = 0; i < chain->num_stages; i++) {
            ddc_stage_t *st = &chain->stages[i];
            if (st->filter_state) {
                switch (st->type) {
                    case DDC_STAGE_CIC:
                        cic_free((cic_filter_t *)st->filter_state);
                        free(st->filter_state);
                        break;
                    case DDC_STAGE_HALFBAND:
                        halfband_free((halfband_filter_t *)st->filter_state);
                        free(st->filter_state);
                        break;
                    case DDC_STAGE_FIR:
                        /* comp_filter is inline, don't free separately */
                        break;
                    default: break;
                }
            }
        }
        free(chain->stages);
    }
    fir_free(&chain->comp_filter);
    memset(chain, 0, sizeof(*chain));
}
