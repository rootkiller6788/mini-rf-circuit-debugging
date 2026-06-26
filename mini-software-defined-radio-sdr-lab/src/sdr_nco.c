/**
 * @file    sdr_nco.c
 * @brief   Numerically Controlled Oscillator Implementation (L5: Algorithms)
 *
 * Implements NCO and CORDIC algorithms - the core frequency synthesis
 * building blocks for all SDR digital up/down conversion.
 *
 * Knowledge points:
 * 1. Phase accumulator: 32-bit, frequency resolution = fs/2^32
 * 2. LUT-based sin/cos: tradeoff between LUT size and SFDR
 * 3. Phase dithering: breaks spur periodicity, converts to noise floor
 * 4. SFDR estimation from phase truncation width
 * 5. CORDIC rotation mode: sin/cos via shift-and-add (no multipliers)
 * 6. CORDIC vectoring mode: magnitude/phase computation
 * 7. Taylor series correction for LUT interpolation
 * 8. Chirp generation through frequency sweep
 *
 * Reference:
 * - Vankka, J. "Digital Synthesizers and Transmitters for SDR" (2005)
 * - Volder, J.E. "The CORDIC Trigonometric Computing Technique" IRE (1959)
 * - Reinhardt, V. "Spur Reduction Techniques in DDS" IEEE FCS (1993)
 */
#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <math.h>
#include "sdr_nco.h"

/* ---- Pre-computed arctan(2^{-i}) table for CORDIC ---- */
static const double CORDIC_ATAN[32] = {
    0.7853981633974483, 0.4636476090008061, 0.24497866312686414,
    0.12435499454676144, 0.06241880999595735, 0.03123983343026828,
    0.01562372862047683, 0.00781234106010111, 0.00390623013196697,
    0.00195312251647882, 0.00097656218955932, 0.00048828121119490,
    0.00024414062014936, 0.00012207031189367, 0.00006103515617421,
    0.00003051757811552, 0.00001525878906132, 0.00000762939453110,
    0.00000381469726561, 0.00000190734863281, 0.00000095367431641,
    0.00000047683715820, 0.00000023841857910, 0.00000011920928955,
    0.00000005960464478, 0.00000002980232239, 0.00000001490116119,
    0.00000000745058060, 0.00000000372529030, 0.00000000186264515,
    0.00000000093132257, 0.00000000046566129
};

/*============================================================================
 * L5: NCO Initialization
 *
 * Pre-computes sine/cosine LUT using phase-space sampling.
 * phase_inc = (freq / fs) * 2^32 for 32-bit accumulator.
 * SFDR = 6.02 * lut_bits dBc (without dither).
 *
 * Reference: Vankka (2005) Ch.2 - DDS Architecture
 * Complexity: O(2^lut_bits) for LUT precomputation
 *============================================================================*/
nco_t nco_init(double fs, double freq, int lut_bits, double amplitude) {
    nco_t nco;
    memset(&nco, 0, sizeof(nco));
    if (lut_bits < 4) lut_bits = 4;
    if (lut_bits > 16) lut_bits = 16;
    nco.lut_bits = lut_bits;
    nco.lut_size = 1 << lut_bits;
    nco.amplitude = amplitude;
    nco.dither_bits = 4;
    nco.dither_state = 0xACE1u;
    nco.phase_inc = (uint32_t)(freq / fs * 4294967296.0);
    nco.cos_lut = (double *)malloc(nco.lut_size * sizeof(double));
    nco.sin_lut = (double *)malloc(nco.lut_size * sizeof(double));
    if (!nco.cos_lut || !nco.sin_lut) {
        free(nco.cos_lut); free(nco.sin_lut);
        nco.lut_size = 0; return nco;
    }
    for (int i = 0; i < nco.lut_size; i++) {
        double phase = 2.0 * M_PI * i / nco.lut_size;
        nco.cos_lut[i] = cos(phase);
        nco.sin_lut[i] = sin(phase);
    }
    return nco;
}

/*============================================================================
 * L5: NCO Step - Generate Next IQ Sample
 *
 * Reads LUT at phase-truncated address, optionally with dither.
 * The LUT maps phase [0, 2*pi) to (cos, sin) via nco.lut_bits address bits.
 *
 * Without dither: phase truncation error creates periodic spurs.
 * With dither: spurs are randomized into broadband noise floor.
 *============================================================================*/
iq_sample_t nco_step(nco_t *nco) {
    iq_sample_t out = { 0.0, 0.0 };
    if (!nco || nco->lut_size == 0) return out;
    uint32_t phase = nco->phase_accum;
    if (nco->dither_bits > 0) {
        uint32_t bit = nco->dither_state & 1u;
        nco->dither_state >>= 1;
        if (bit) nco->dither_state ^= 0xB400u;
        uint32_t dither = nco->dither_state & ((1u << nco->dither_bits) - 1u);
        phase += dither;
    }
    int lut_idx = (phase >> (32 - nco->lut_bits)) & (nco->lut_size - 1);
    out.i = nco->amplitude * nco->cos_lut[lut_idx];
    out.q = nco->amplitude * nco->sin_lut[lut_idx];
    nco->phase_accum += nco->phase_inc;
    return out;
}

/*============================================================================
 * L5: NCO Frequency Update
 *
 * Changes output frequency without phase discontinuity.
 * The phase accumulator continues from its current value,
 * only the increment changes - preserving phase coherence.
 *============================================================================*/
void nco_set_frequency(nco_t *nco, double fs, double freq) {
    if (!nco) return;
    nco->phase_inc = (uint32_t)(freq / fs * 4294967296.0);
}

/*============================================================================
 * L5: Phase Dithering
 *
 * Adds additive dither to the truncated phase bits before LUT addressing.
 * Uses 16-bit Galois LFSR with polynomial x^16 + x^5 + x^4 + x^3 + 1.
 * Breaks the deterministic phase-error periodicity.
 *
 * Trade-off: reduces spurious tones by ~12 dB but raises noise floor
 * by ~3-4 dB depending on dither width.
 *
 * Reference: Reinhardt (1993), Analog Devices AN-953
 *============================================================================*/
void nco_phase_dither(nco_t *nco) {
    if (!nco) return;
    for (int i = 0; i < 4; i++) {
        uint32_t bit = nco->dither_state & 1u;
        nco->dither_state >>= 1;
        if (bit) nco->dither_state ^= 0xB400u;
    }
}

/*============================================================================
 * L5: SFDR Estimation
 *
 * Without dither: SFDR ~ 6.02*lut_bits + 1.76 dBc (ideal DAC)
 * With dither:    SFDR improves by ~ 6*log2(dither_bits+1) dB
 *
 * Actual SFDR also depends on DAC nonlinearity (not modeled here).
 *============================================================================*/
double nco_sfdr_estimate(int lut_bits, int dither_bits) {
    double sfdr = 6.02 * (double)lut_bits + 1.76;
    if (dither_bits > 0)
        sfdr += 6.0 * log2((double)dither_bits + 1.0);
    return sfdr;
}

/*============================================================================
 * L5: Free NCO Resources
 *============================================================================*/
void nco_free(nco_t *nco) {
    if (!nco) return;
    free(nco->cos_lut); nco->cos_lut = NULL;
    free(nco->sin_lut); nco->sin_lut = NULL;
    nco->lut_size = 0;
}

/*============================================================================
 * L5: CORDIC Rotation Mode - Initialization
 *
 * Initializes CORDIC for computing cos(theta) and sin(theta).
 * Starting vector: (K, 0, theta) where K = CORDIC gain constant.
 *
 * After N iterations: x_N -> cos(theta), y_N -> sin(theta), z_N -> 0.
 *
 * The CORDIC algorithm rotates the vector (K,0) by successively smaller
 * angles atan(2^{-i}), driving z (residual angle) to zero.
 *============================================================================*/
void cordic_init(cordic_state_t *state, double theta, int iterations) {
    if (!state) return;
    if (iterations < 1) iterations = CORDIC_ITER;
    if (iterations > 32) iterations = 32;
    state->x = CORDIC_GAIN;
    state->y = 0.0;
    state->z = theta;
    state->iterations = iterations;
}

/*============================================================================
 * L5: CORDIC Single Iteration
 *
 * Rotation equations for iteration i:
 *   if z >= 0:  x' = x - y*2^{-i},  y' = y + x*2^{-i},  z' = z - atan(2^{-i})
 *   else:       x' = x + y*2^{-i},  y' = y - x*2^{-i},  z' = z + atan(2^{-i})
 *
 * Shift operations replace multiplications: multiply by 2^{-i} = right-shift.
 * This makes CORDIC ideal for FPGA/ASIC where multipliers are expensive.
 *
 * Returns 1 if more iterations remain, 0 when complete.
 *============================================================================*/
int cordic_iterate(cordic_state_t *state) {
    if (!state || state->iterations <= 0) return 0;
    int i = CORDIC_ITER - state->iterations;
    double shift = 1.0 / (double)(1 << i);
    double sigma = (state->z >= 0.0) ? 1.0 : -1.0;
    double x_new = state->x - sigma * state->y * shift;
    double y_new = state->y + sigma * state->x * shift;
    state->z -= sigma * CORDIC_ATAN[i];
    state->x = x_new;
    state->y = y_new;
    state->iterations--;
    return (state->iterations > 0) ? 1 : 0;
}

/*============================================================================
 * L5: CORDIC Finish - Complete All Remaining Iterations
 *============================================================================*/
void cordic_finish(cordic_state_t *state) {
    while (cordic_iterate(state)) { /* spin */ }
}

/*============================================================================
 * L5: CORDIC Vectoring Mode
 *
 * Given a vector (x, y), computes its magnitude and phase.
 * At each iteration, rotate towards x-axis:
 *   if y >= 0: rotate -atan(2^{-i}) (clockwise)
 *   else:      rotate +atan(2^{-i}) (counter-clockwise)
 *
 * Result: x -> K * sqrt(x^2 + y^2), y -> 0, z -> atan2(y, x).
 *
 * This replaces a sqrt() and atan2() with shift-and-add operations,
 * saving significant FPGA/DSP resources.
 *============================================================================*/
void cordic_vectoring(double x, double y, double *magnitude, double *phase,
                      int iterations) {
    if (iterations < 1) iterations = CORDIC_ITER;
    if (iterations > 32) iterations = 32;
    double cx = x, cy = y, cz = 0.0;
    for (int i = 0; i < iterations; i++) {
        double shift = 1.0 / (double)(1 << i);
        double sigma = (cy >= 0.0) ? -1.0 : 1.0;
        double x_new = cx - sigma * cy * shift;
        double y_new = cy + sigma * cx * shift;
        cz -= sigma * CORDIC_ATAN[i];
        cx = x_new; cy = y_new;
    }
    if (magnitude) *magnitude = cx * CORDIC_GAIN;
    if (phase) *phase = cz;
}

/*============================================================================
 * L5: CORDIC-based NCO Step
 *
 * Uses CORDIC rotation instead of LUT for sin/cos generation.
 * Phase accumulator provides rotation angle each sample.
 *
 * Advantage: no LUT RAM needed (~4KB saved for 10-bit LUT), no multiplier.
 * Disadvantage: 16 iterations per sample for full 32-bit precision.
 *
 * For 1 MSPS output: 16 million CORDIC iterations/sec - easily handled.
 *============================================================================*/
iq_sample_t cordic_nco_step(uint32_t *phase_accum, uint32_t phase_inc,
                            int iterations) {
    iq_sample_t zero = { 0.0, 0.0 };
    if (!phase_accum) return zero;
    double theta = (double)(*phase_accum) * 2.0 * M_PI / 4294967296.0;
    cordic_state_t state;
    cordic_init(&state, theta, iterations < 1 ? CORDIC_ITER : iterations);
    cordic_finish(&state);
    *phase_accum += phase_inc;
    iq_sample_t out = { state.x, state.y };
    return out;
}

/*============================================================================
 * L5: Taylor Series Correction for LUT Interpolation
 *
 * Reduces required LUT size by interpolating between LUT entries using
 * a 3-term Taylor expansion:
 *
 *   f(x0 + dx) ~ f(x0) + dx*f'(x0) + dx^2/2*f''(x0)
 *
 * For sin(x): f'(x) = cos(x), f''(x) = -sin(x)
 *
 * This achieves comparable SFDR with 4x smaller LUT, at the cost of
 * a few multiply-add operations.
 *
 * Reference: Vankka (2005) Section 5.3 - Taylor Series Correction
 *============================================================================*/
iq_sample_t nco_taylor_correct(const nco_t *nco, uint32_t phase, double frac) {
    iq_sample_t out = { 0.0, 0.0 };
    if (!nco || nco->lut_size == 0) return out;
    int idx = (phase >> (32 - nco->lut_bits)) & (nco->lut_size - 1);
    double sin0 = nco->sin_lut[idx];
    double cos0 = nco->cos_lut[idx];
    /* sin(x0 + dx) ~ sin(x0) + dx*cos(x0) - dx^2*sin(x0)/2 */
    out.q = sin0 + frac * cos0 - 0.5 * frac * frac * sin0;
    /* cos(x0 + dx) ~ cos(x0) - dx*sin(x0) - dx^2*cos(x0)/2 */
    out.i = cos0 - frac * sin0 - 0.5 * frac * frac * cos0;
    out.i *= nco->amplitude;
    out.q *= nco->amplitude;
    return out;
}

/*============================================================================
 * L6: Chirp (Linear Frequency Sweep)
 *
 * Generates a complex chirp signal through the NCO:
 *   freq(t) = f_start + (f_end - f_start) * t / duration
 *
 * Chirp signals are used in:
 * - FMCW radar: range-Doppler processing
 * - Channel sounding: measure frequency response
 * - Pulse compression: increase range resolution
 *
 * Complexity: O(N)
 *============================================================================*/
void nco_chirp(nco_t *nco, double fs, double f_start, double f_end,
               double duration, iq_sample_t *out, size_t n) {
    if (!nco || !out) return;
    double slope = (f_end - f_start) / duration;
    double dt = 1.0 / fs;
    for (size_t k = 0; k < n; k++) {
        double t = k * dt;
        if (t > duration) t = duration;
        double freq = f_start + slope * t;
        nco_set_frequency(nco, fs, freq);
        out[k] = nco_step(nco);
    }
}

/*============================================================================
 * L5: NCO with Quadrature Phase Offset
 *
 * Generates two NCO outputs: one at 0 phase (I/Q standard) and
 * one at 90 degree offset (Q-channel displaced by pi/2).
 * Used for quadrature LO generation in image-reject mixers.
 *============================================================================*/
void nco_quadrature_pair(nco_t *nco, iq_sample_t *i_out, iq_sample_t *q_out) {
    if (!nco) return;
    uint32_t phase_saved = nco->phase_accum;
    if (i_out) *i_out = nco_step(nco);
    /* Add 90-degree phase offset (2^30 = 90 degrees in 32-bit accumulator) */
    uint32_t phase_90 = nco->phase_accum + 0x40000000u;
    nco->phase_accum = phase_90;
    if (q_out) {
        int lut_idx = (phase_90 >> (32 - nco->lut_bits)) & (nco->lut_size - 1);
        q_out->i = nco->amplitude * nco->cos_lut[lut_idx];
        q_out->q = nco->amplitude * nco->sin_lut[lut_idx];
    }
    nco->phase_accum = phase_saved;
}

/*============================================================================
 * L2: Compute Phase Difference Between Two NCO States
 *
 * Useful for measuring phase coherence between two oscillators
 * or for phase-locked loop error detection.
 *============================================================================*/
double nco_phase_diff(uint32_t phase1, uint32_t phase2) {
    int32_t diff = (int32_t)(phase1 - phase2);
    return (double)diff * 2.0 * M_PI / 4294967296.0;
}
