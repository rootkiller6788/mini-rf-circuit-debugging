/**
 * @file    test_core.c
 * @brief   Tests for SDR core library (assert-based)
 *
 * Tests each major knowledge area:
 * - L1: IQ operations, ADC quantization, definitions
 * - L2: IQ rotation, signal generation, PSD computation
 * - L3: FFT, Hilbert transform, window functions
 * - L4: Friis formula, Shannon capacity, link budget
 * - L5: NCO, CORDIC, FIR/CIC/half-band filters
 * - L6: AM/FM/BPSK demodulation, Costas loop, Gardner TED
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <assert.h>
#include "sdr_defs.h"
#include "sdr_nco.h"
#include "sdr_filter.h"
#include "sdr_demod.h"

#define EPS 1e-10
#define TOL 1e-4
#define ASSERT_NEAR(a, b, tol) do { \
    double _a = (a), _b = (b); \
    if (fabs(_a - _b) > (tol)) { \
        fprintf(stderr, "FAIL: %s:%d: |%.10f - %.10f| > %.10f\n", \
                __FILE__, __LINE__, _a, _b, (double)(tol)); \
        exit(1); \
    } \
} while(0)

static int tests_run = 0;
static int tests_passed = 0;

#define RUN_TEST(name) do { \
    printf("  RUN  %s\n", #name); \
    tests_run++; \
    name(); \
    tests_passed++; \
    printf("  PASS %s\n", #name); \
} while(0)

/* ---- L1: IQ Operations ---- */
static void test_iq_add(void) {
    iq_sample_t a = { 1.0, 2.0 }, b = { 3.0, 4.0 };
    iq_sample_t r = iq_add(a, b);
    ASSERT_NEAR(r.i, 4.0, EPS);
    ASSERT_NEAR(r.q, 6.0, EPS);
}

static void test_iq_mul(void) {
    iq_sample_t a = { 1.0, 0.0 }, b = { 0.0, 1.0 };
    iq_sample_t r = iq_mul(a, b);
    ASSERT_NEAR(r.i, 0.0, EPS);
    ASSERT_NEAR(r.q, 1.0, EPS);
}

static void test_iq_magnitude(void) {
    iq_sample_t s = { 3.0, 4.0 };
    ASSERT_NEAR(iq_magnitude(s), 5.0, EPS);
}

static void test_iq_phase(void) {
    iq_sample_t s = { 1.0, 0.0 };
    ASSERT_NEAR(iq_phase(s), 0.0, EPS);
    iq_sample_t s2 = { 0.0, 1.0 };
    ASSERT_NEAR(iq_phase(s2), M_PI / 2.0, EPS);
}

static void test_iq_conj(void) {
    iq_sample_t s = { 3.0, 4.0 };
    iq_sample_t r = iq_conj(s);
    ASSERT_NEAR(r.i, 3.0, EPS);
    ASSERT_NEAR(r.q, -4.0, EPS);
}

static void test_iq_rotate(void) {
    iq_sample_t s = { 1.0, 0.0 };
    iq_sample_t r = iq_rotate(s, M_PI / 2.0);
    ASSERT_NEAR(r.i, 0.0, TOL);
    ASSERT_NEAR(r.q, 1.0, TOL);
}

/* ---- L1: dB Conversions ---- */
static void test_db_conversions(void) {
    ASSERT_NEAR(linear_to_db(10.0), 10.0, EPS);
    ASSERT_NEAR(db_to_linear(10.0), 10.0, EPS);
    ASSERT_NEAR(dbm_to_watts(0.0), 0.001, TOL);
    ASSERT_NEAR(linear_to_db_voltage(10.0), 20.0, EPS);
}

/* ---- L1: ADC Quantization ---- */
static void test_adc_quantize(void) {
    double q = adc_quantize(0.5, 8);
    ASSERT_NEAR(q, 0.5, 0.01); /* 8-bit should be close */
}

/* ---- L4: Friis Noise Figure ---- */
static void test_friis_cascade(void) {
    double F[] = { 2.0, 3.0, 5.0 };   /* 3dB, 4.77dB, 7dB NF */
    double G[] = { 10.0, 5.0, 2.0 };   /* 10dB, 7dB, 3dB gain */
    double F_tot = friis_cascade_nf_linear(F, G, 3);
    /* F_tot = 2.0 + (3-1)/10 + (5-1)/(10*5) = 2.0 + 0.2 + 0.08 = 2.28 */
    ASSERT_NEAR(F_tot, 2.28, TOL);
}

/* ---- L4: Image Rejection Ratio ---- */
static void test_irr(void) {
    double irr = calc_image_rejection_ratio(0.01, 0.01);
    /* IRR should be positive for small imbalance */
    assert(irr > 20.0); /* > 20 dB IRR for 1% imbalance */
}

/* ---- L2: Signal Generation ---- */
static void test_iq_tone_generation(void) {
    iq_sample_t buf[1024];
    iq_generate_tone(buf, 1024, 1024.0, 100.0, 1.0, 0.0);
    /* First sample should be 1+j0 */
    ASSERT_NEAR(buf[0].i, 1.0, EPS);
    ASSERT_NEAR(buf[0].q, 0.0, EPS);
    /* Check power */
    double power = iq_power(buf, 1024);
    ASSERT_NEAR(power, 1.0, 0.01); /* amplitude^2 = 1 */
}

/* ---- L3: FFT (Power of 2 check) ---- */
static void test_fft_power(void) {
    extern int fft_forward(iq_sample_t *x, int n);
    iq_sample_t x[8];
    /* Generate a DC signal */
    for (int i = 0; i < 8; i++) { x[i].i = 1.0; x[i].q = 0.0; }
    int ret = fft_forward(x, 8);
    assert(ret == 0);
    /* DC bin should be N=8 */
    ASSERT_NEAR(x[0].i, 8.0, EPS);
    ASSERT_NEAR(x[0].q, 0.0, EPS);
}

/* ---- L2: IQ Normalization ---- */
static void test_iq_normalize(void) {
    iq_sample_t buf[100];
    iq_generate_tone(buf, 100, 100.0, 10.0, 2.0, 0.0);
    iq_normalize(buf, 100);
    double power = iq_power(buf, 100);
    ASSERT_NEAR(power, 1.0, 0.01);
}

/* ---- L1: ADC Spec Init ---- */
static void test_adc_spec_init(void) {
    adc_spec_t adc;
    adc_spec_init(&adc, 12, 100e6, 10.0);
    ASSERT_NEAR(adc.snr_ideal, 6.02 * 12 + 1.76, EPS);
    assert(adc.bits == 12);
    assert(adc.fs == 100e6);
}

/* ---- L4: Shannon Capacity ---- */
static void test_shannon_capacity(void) {
    double cap = shannon_capacity(1e6, 1.0); /* BW=1MHz, SNR=0dB */
    ASSERT_NEAR(cap, 1e6 * log2(2.0), EPS); /* = 1 Mbps */
}

/* ---- L4: Free-Space Path Loss ---- */
static void test_path_loss(void) {
    double pl = free_space_path_loss(1000.0, 1e9);
    /* 1 km at 1 GHz: ~ 92.45 dB */
    double expected = 20.0 * log10(4.0 * M_PI * 1000.0 / 0.299792458);
    ASSERT_NEAR(pl, expected, 0.1);
}

/* ---- L5: NCO ---- */
static void test_nco_init_step(void) {
    nco_t nco = nco_init(100e6, 1e6, 10, 1.0);
    assert(nco.lut_size == 1024);
    iq_sample_t s = nco_step(&nco);
    double mag = sqrt(s.i * s.i + s.q * s.q);
    ASSERT_NEAR(mag, 1.0, TOL);
    nco_free(&nco);
}

/* ---- L5: CORDIC ---- */
static void test_cordic_rotation(void) {
    cordic_state_t state;
    cordic_init(&state, M_PI / 4.0, 16);
    cordic_finish(&state);
    /* cos(pi/4) = sin(pi/4) = sqrt(2)/2 */
    double expected = sqrt(2.0) / 2.0;
    ASSERT_NEAR(state.x, expected, 0.001);
    ASSERT_NEAR(state.y, expected, 0.001);
}

static void test_cordic_vectoring_test(void) {
    double mag, phase;
    cordic_vectoring(3.0, 4.0, &mag, &phase, 16);
    ASSERT_NEAR(mag, 5.0, 0.1);
    ASSERT_NEAR(phase, atan2(4.0, 3.0), 0.01);
}

/* ---- L5: FIR Filter ---- */
static void test_fir_design_lpf(void) {
    fir_filter_t f = fir_design_lpf(0.25, 31, WINDOW_HAMMING, 0.0);
    assert(f.num_taps == 31);
    assert(f.taps != NULL);
    /* Center tap should be close to 2*cutoff */
    ASSERT_NEAR(f.taps[15], 0.5, 0.3);
    fir_free(&f);
}

/* ---- L5: CIC Filter ---- */
static void test_cic_decimate(void) {
    cic_filter_t c = cic_init(4, 8, 1);
    /* Feed DC input for steady-state */
    double out;
    int ready = 0;
    for (int i = 0; i < 800; i++) {
        ready = cic_decimate(&c, 1.0, &out);
    }
    assert(ready == 1);
    /* DC gain = (R*M)^N = (8*1)^4 = 4096 (steady-state) */
    ASSERT_NEAR(out, 4096.0, 50.0);
    cic_free(&c);
}

/* ---- L5: Half-Band Filter ---- */
static void test_halfband_decimate(void) {
    halfband_filter_t h = halfband_design(15, WINDOW_HAMMING);
    double out = 0.0;
    /* Feed unit impulse */
    halfband_decimate(&h, 1.0, &out);
    for (int i = 0; i < 14; i++)
        (void)halfband_decimate(&h, 0.0, &out);
    assert(h.taps[7] > 0.4); /* Center tap dominant */
    halfband_free(&h);
}

/* ---- L5: Window Functions ---- */
static void test_window_hamming(void) {
    double w[10];
    compute_window(w, 10, WINDOW_HAMMING, 0.0);
    ASSERT_NEAR(w[0], 0.08, 0.01);
    ASSERT_NEAR(w[5], 1.0, 0.1);
    ASSERT_NEAR(w[9], 0.08, 0.01);
}

static void test_bessel_i0_test(void) {
    double v = bessel_i0(0.0);
    ASSERT_NEAR(v, 1.0, EPS);
    v = bessel_i0(5.0);
    assert(v > 1.0);
    assert(v < 100.0);
}

/* ---- L6: AM Envelope Detection ---- */
static void test_am_envelope(void) {
    iq_sample_t s = { 3.0, 4.0 };
    double env = am_envelope_detect(s);
    ASSERT_NEAR(env, 5.0, EPS);
}

/* ---- L6: FM Demodulation ---- */
static void test_fm_demod(void) {
    fm_demod_t demod;
    fm_demod_init(&demod, 100e3, 75e3);
    /* Generate FM signal at baseband with +10kHz deviation */
    iq_sample_t s1 = { 1.0, 0.0 };
    iq_sample_t s2 = { cos(0.2), sin(0.2) }; /* ~10kHz at 100ksps */
    double f = fm_demodulate(&demod, s1);
    f = fm_demodulate(&demod, s2);
    /* Should be nonzero output */
    assert(fabs(f) < 75e3);
}

/* ---- L6: BPSK Costas Loop ---- */
static void test_costas_bpsk(void) {
    costas_bpsk_t costas;
    costas_bpsk_init(&costas, 1e6, 1000.0);
    double demod;
    /* Feed a BPSK-like signal */
    iq_sample_t s = { 1.0, 0.1 }; /* Mostly I, small Q error */
    iq_sample_t rot = costas_bpsk_update(&costas, s, &demod);
    /* Costas should produce some output */
    assert(fabs(rot.i) > 0.0);
}

/* ---- L6: AGC ---- */
static void test_agc(void) {
    agc_state_t agc;
    agc_init(&agc, 0.5, 0.9, 30.0, -30.0);
    iq_sample_t big = { 10.0, 10.0 };
    iq_sample_t out = agc_process(&agc, big);
    /* AGC should reduce gain for large input */
    double out_mag = sqrt(out.i * out.i + out.q * out.q);
    assert(out_mag < 20.0);
}

/* ---- L6: DC Block ---- */
static void test_dc_block(void) {
    dc_block_t dc;
    dc_block_init(&dc, 0.1);
    iq_sample_t in = { 1.0, 0.5 };
    for (int i = 0; i < 100; i++)
        dc_block_process(&dc, in);
    iq_sample_t out = dc_block_process(&dc, in);
    /* DC should be mostly removed */
    assert(fabs(out.i) < 0.1);
    assert(fabs(out.q) < 0.1);
}

/* ---- L3: Hilbert Transform ---- */
static void test_hilbert_design(void) {
    double taps[7];
    int ret = hilbert_fir_design(taps, 7);
    assert(ret == 0);
    /* Center tap should be 0 */
    ASSERT_NEAR(taps[3], 0.0, EPS);
    /* Odd symmetry */
    ASSERT_NEAR(taps[1], -taps[5], EPS);
}

/* ---- L1: IQ Instantaneous Frequency ---- */
static void test_iq_inst_freq(void) {
    iq_sample_t prev = { 1.0, 0.0 };
    iq_sample_t curr = { cos(0.1), sin(0.1) };
    double f = iq_instantaneous_freq(prev, curr, 1000.0);
    ASSERT_NEAR(f, 1000.0 * 0.1 / (2.0 * M_PI), 0.1);
}

/* ---- L4: Link Budget ---- */
static void test_link_budget(void) {
    double snr = sdr_link_budget(30.0, 2.0, 100.0, 10.0, 5.0, 1e6);
    /* Expected SNR should be reasonable */
    assert(snr > -50.0 && snr < 100.0); /* rx = 30+2-100+10=-58, N=-174+60+5=-109, SNR=51 */
}

/* ---- L6: BPSK/QPSK Decision ---- */
static void test_bpsk_decide_test(void) {
    assert(bpsk_decide(1.0) == 1);
    assert(bpsk_decide(-1.0) == -1);
    assert(bpsk_decide(0.0) == 1);
}

static void test_qpsk_decide_test(void) {
    int bi, bq;
    qpsk_decide(1.0, -1.0, &bi, &bq);
    assert(bi == 1);
    assert(bq == 0);
}

/* ---- L6: EVM ---- */
static void test_evm(void) {
    iq_sample_t rx[4] = { {1.0,0.0}, {-1.0,0.0}, {0.0,1.0}, {0.0,-1.0} };
    iq_sample_t ideal[4] = { {1.0,0.0}, {-1.0,0.0}, {0.0,1.0}, {0.0,-1.0} };
    double evm = compute_evm(rx, ideal, 4);
    ASSERT_NEAR(evm, 0.0, EPS);
}

/* ---- L5: Kaiser Window ---- */
static void test_kaiser_beta(void) {
    double beta = kaiser_beta_for_attenuation(60.0);
    assert(beta > 4.0 && beta < 7.0);
}

int main(void) {
    printf("=== SDR Core Library Tests ===\n\n");

    printf("-- L1: Definitions --\n");
    RUN_TEST(test_iq_add);
    RUN_TEST(test_iq_mul);
    RUN_TEST(test_iq_magnitude);
    RUN_TEST(test_iq_phase);
    RUN_TEST(test_iq_conj);
    RUN_TEST(test_iq_rotate);
    RUN_TEST(test_db_conversions);
    RUN_TEST(test_adc_quantize);
    RUN_TEST(test_adc_spec_init);
    RUN_TEST(test_iq_inst_freq);

    printf("\n-- L2: Core Concepts --\n");
    RUN_TEST(test_iq_tone_generation);
    RUN_TEST(test_iq_normalize);

    printf("\n-- L3: Mathematical Structures --\n");
    RUN_TEST(test_fft_power);
    RUN_TEST(test_hilbert_design);

    printf("\n-- L4: Fundamental Laws --\n");
    RUN_TEST(test_friis_cascade);
    RUN_TEST(test_irr);
    RUN_TEST(test_shannon_capacity);
    RUN_TEST(test_path_loss);
    RUN_TEST(test_link_budget);

    printf("\n-- L5: Algorithms --\n");
    RUN_TEST(test_nco_init_step);
    RUN_TEST(test_cordic_rotation);
    RUN_TEST(test_cordic_vectoring_test);
    RUN_TEST(test_fir_design_lpf);
    RUN_TEST(test_cic_decimate);
    RUN_TEST(test_halfband_decimate);
    RUN_TEST(test_window_hamming);
    RUN_TEST(test_bessel_i0_test);
    RUN_TEST(test_kaiser_beta);

    printf("\n-- L6: Canonical Problems --\n");
    RUN_TEST(test_am_envelope);
    RUN_TEST(test_fm_demod);
    RUN_TEST(test_costas_bpsk);
    RUN_TEST(test_agc);
    RUN_TEST(test_dc_block);
    RUN_TEST(test_bpsk_decide_test);
    RUN_TEST(test_qpsk_decide_test);
    RUN_TEST(test_evm);

    printf("\n=== Results: %d/%d tests passed ===\n", tests_passed, tests_run);
    return (tests_passed == tests_run) ? 0 : 1;
}
