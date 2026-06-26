/**
 * @file filter_il_calibrate.c
 * @brief VNA Calibration Algorithms - L5 Knowledge Layer
 *
 * Implements: calibration standard modeling, one-port 3-term calibration,
 * SOLT full 2-port 12-term, TRL 8-term (Engen & Hoer algorithm),
 * response calibration, error correction, quality metrics,
 * error term interpolation over frequency.
 *
 * References:
 *   - Engen & Hoer, "Thru-Reflect-Line", IEEE T-MTT 1979
 *   - Rytting, "VNA Error Models and Calibration", ARFTG 2001
 *   - Marks, "Multiline TRL", IEEE T-MTT 1991
 *   - Keysight AN 1287-3: Applying Error Correction
 */

#include "filter_il_calibrate.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ========================================================================
 * Calibration Standard Modeling - L5
 * Compute actual reflection coefficient of a standard at a frequency.
 * Uses polynomial expansion for C(f) or L(f) with offset delay.
 * ======================================================================== */

int compute_cal_standard_gamma(const cal_standard_t *standard,
                               double freq_hz, complex_t *gamma) {
    if (!standard || !gamma || freq_hz <= 0.0) return -1;
    double w = 2.0 * M_PI * freq_hz;
    double freq_ghz = freq_hz / 1e9;
    double z0 = standard->z0_ohm;

    switch (standard->type) {
    case CAL_STD_OPEN: {
        /* C(f) = C0 + C1*f + C2*f^2 + C3*f^3 in fF */
        double cf = standard->c0_ff
                  + standard->c1_ff_per_ghz * freq_ghz
                  + standard->c2_ff_per_ghz2 * freq_ghz * freq_ghz
                  + standard->c3_ff_per_ghz3 * freq_ghz * freq_ghz * freq_ghz;
        double c_farad = cf * 1e-15;
        if (c_farad < 1e-18) c_farad = 1e-18;
        double loss_r = standard->loss_db_per_sqrt_ghz * sqrt(freq_ghz)
                      / (20.0 * log10(exp(1.0))) * z0;
        complex_t z = complex_make(z0 + loss_r, -1.0 / (w * c_farad));
        complex_t z0_c = complex_make(z0, 0.0);
        complex_t num = complex_sub(&z, &z0_c);
        complex_t den = complex_add(&z, &z0_c);
        *gamma = complex_div(&num, &den);
        break;
    }
    case CAL_STD_SHORT: {
        /* L(f) = L0 + L1*f + L2*f^2 + L3*f^3 in pH */
        double lf = standard->l0_ph
                  + standard->l1_ph_per_ghz * freq_ghz
                  + standard->l2_ph_per_ghz2 * freq_ghz * freq_ghz
                  + standard->l3_ph_per_ghz3 * freq_ghz * freq_ghz * freq_ghz;
        double l_henry = lf * 1e-12;
        if (l_henry < 1e-15) l_henry = 1e-15;
        complex_t z = complex_make(0.001 * z0, w * l_henry);
        complex_t z0_c = complex_make(z0, 0.0);
        complex_t num = complex_sub(&z, &z0_c);
        complex_t den = complex_add(&z, &z0_c);
        *gamma = complex_div(&num, &den);
        break;
    }
    case CAL_STD_LOAD: {
        double r = standard->r_dc_ohm
                 + (standard->r_rf_ohm - standard->r_dc_ohm) * sqrt(freq_ghz);
        double gl = (r - z0) / (r + z0);
        *gamma = complex_make(gl, 0.0);
        break;
    }
    case CAL_STD_THRU:
    case CAL_STD_AIRLINE:
    default:
        *gamma = complex_make(0.0, 0.0);
        break;
    }

    /* Apply offset delay: Gamma *= exp(-j*2*w*delay) */
    double delay_s = standard->delay_ps * 1e-12;
    if (delay_s > 0.0) {
        double phase = -2.0 * w * delay_s;
        complex_t rot = complex_make(cos(phase), sin(phase));
        *gamma = complex_mul(gamma, &rot);
    }
    return 0;
}

int compute_cal_thru_s_params(const cal_standard_t *thru_std,
                              double freq_hz, s_params_2port_t *s_thru) {
    if (!thru_std || !s_thru) return -1;
    double delay_s = thru_std->delay_ps * 1e-12;
    double w = 2.0 * M_PI * freq_hz;
    double freq_ghz = freq_hz / 1e9;
    double loss_db = thru_std->loss_db_per_sqrt_ghz * sqrt(freq_ghz)
                   * delay_s * 1e12;
    double loss_linear = db20_to_linear(-loss_db);
    double phase = -w * delay_s;
    complex_t s21 = complex_make(loss_linear * cos(phase),
                                 loss_linear * sin(phase));
    s_thru->s11 = complex_make(0.0, 0.0);
    s_thru->s22 = complex_make(0.0, 0.0);
    s_thru->s21 = s21;
    s_thru->s12 = s21;
    return 0;
}

/* ========================================================================
 * One-Port 3-Term Calibration - L5
 *
 * Error model: Gamma_m = E_D + E_R*Gamma_a / (1 - E_S*Gamma_a)
 * Linearized: x + y*(Gamma_m*Gamma_a) + z*Gamma_a = Gamma_m
 * with x=E_D, y=E_S, z=E_R-E_D*E_S.
 * Three standards (OPEN, SHORT, LOAD) -> 3x3 system.
 * ======================================================================== */

static int solve_3term_system(const complex_t *gm_o, const complex_t *gm_s,
                               const complex_t *gm_l,
                               const complex_t *ga_o, const complex_t *ga_s,
                               const complex_t *ga_l,
                               complex_t *ed, complex_t *es, complex_t *er) {
    /* Set up matrix and solve via Cramer's rule:
     * [1, gm_o*ga_o, ga_o] [x]   [gm_o]
     * [1, gm_s*ga_s, ga_s] [y] = [gm_s]
     * [1, gm_l*ga_l, ga_l] [z]   [gm_l]
     */
    complex_t one = complex_make(1.0, 0.0);
    complex_t a12 = complex_mul(gm_o, ga_o);
    complex_t a13 = *ga_o;
    complex_t a22 = complex_mul(gm_s, ga_s);
    complex_t a23 = *ga_s;
    complex_t a32 = complex_mul(gm_l, ga_l);
    complex_t a33 = *ga_l;

    /* Minors for determinant */
    complex_t a22a33 = complex_mul(&a22, &a33);
    complex_t a23a32 = complex_mul(&a23, &a32);
    complex_t m22 = complex_sub(&a22a33, &a23a32);

    complex_t a12a33 = complex_mul(&a12, &a33);
    complex_t a13a32 = complex_mul(&a13, &a32);
    complex_t m12 = complex_sub(&a12a33, &a13a32);

    complex_t a12a23 = complex_mul(&a12, &a23);
    complex_t a13a22 = complex_mul(&a13, &a22);
    complex_t m11 = complex_sub(&a12a23, &a13a22);

    complex_t m22_m12 = complex_sub(&m22, &m12);
    complex_t det = complex_add(&m22_m12, &m11);
    double det_mag = complex_mag(&det);
    if (det_mag < FILTER_IL_EPSILON) return -1;
    complex_t inv_det = complex_recip(&det);

    /* Cramer for x: replace column 1 with [gm_o, gm_s, gm_l] */
    /* Term1: gm_o * (a22*a33 - a23*a32) = gm_o * m22 */
    complex_t term1 = complex_mul(gm_o, &m22);

    /* Term2: a12 * (gm_s*a33 - a23*gm_l) */
    complex_t gms_a33 = complex_mul(gm_s, &a33);
    complex_t a23_gml = complex_mul(&a23, gm_l);
    complex_t inner2 = complex_sub(&gms_a33, &a23_gml);
    complex_t term2 = complex_mul(&a12, &inner2);

    /* Term3: a13 * (gm_s*a32 - a22*gm_l) */
    complex_t gms_a32 = complex_mul(gm_s, &a32);
    complex_t a22_gml = complex_mul(&a22, gm_l);
    complex_t inner3 = complex_sub(&gms_a32, &a22_gml);
    complex_t term3 = complex_mul(&a13, &inner3);

    complex_t t1_t2 = complex_sub(&term1, &term2);
    complex_t dx = complex_add(&t1_t2, &term3);
    complex_t x = complex_mul(&dx, &inv_det);

    /* Cramer for y: replace column 2 */
    /* Term1: 1 * (gm_s*a33 - a23*gm_l) = inner2 */
    /* Term2: gm_o * (1*a33 - a13*1) */
    complex_t one_a33 = complex_mul(&one, &a33);
    complex_t a13_one = complex_mul(&a13, &one);
    complex_t inner_y2 = complex_sub(&one_a33, &a13_one);
    complex_t ty2 = complex_mul(gm_o, &inner_y2);

    /* Term3: a13 * (1*gm_l - gm_s*1) */
    complex_t one_gml = complex_mul(&one, gm_l);
    complex_t gms_one = complex_mul(gm_s, &one);
    complex_t inner_y3 = complex_sub(&one_gml, &gms_one);
    complex_t ty3 = complex_mul(&a13, &inner_y3);

    complex_t t1y_t2y = complex_sub(&inner2, &ty2);
    complex_t dy = complex_add(&t1y_t2y, &ty3);
    complex_t y = complex_mul(&dy, &inv_det);

    /* Cramer for z: replace column 3 */
    /* Term1: 1 * (a22*gm_l - gm_s*a32) */
    complex_t a22_gml_z = complex_mul(&a22, gm_l);
    complex_t gms_a32_z = complex_mul(gm_s, &a32);
    complex_t inner_z1 = complex_sub(&a22_gml_z, &gms_a32_z);
    complex_t tz1 = complex_mul(&one, &inner_z1);

    /* Term2: a12 * (1*gm_l - gm_s*1) = a12 * inner_y3 */
    complex_t tz2 = complex_mul(&a12, &inner_y3);

    /* Term3: gm_o * (1*a32 - a22*1) */
    complex_t one_a32_z = complex_mul(&one, &a32);
    complex_t a22_one_z = complex_mul(&a22, &one);
    complex_t inner_z3 = complex_sub(&one_a32_z, &a22_one_z);
    complex_t tz3 = complex_mul(gm_o, &inner_z3);

    complex_t tz2_tz3 = complex_sub(&tz2, &tz3);
    complex_t dz = complex_add(&tz1, &tz2_tz3);
    complex_t z = complex_mul(&dz, &inv_det);

    *ed = x;
    *es = y;
    complex_t x_y = complex_mul(&x, &y);
    *er = complex_add(&z, &x_y);
    return 0;
}

int calibrate_one_port(const complex_t *gm_open, const complex_t *gm_short,
                       const complex_t *gm_load,
                       const complex_t *ga_open, const complex_t *ga_short,
                       const complex_t *ga_load,
                       complex_t *ed, complex_t *es, complex_t *er) {
    if (!gm_open || !gm_short || !gm_load ||
        !ga_open || !ga_short || !ga_load ||
        !ed || !es || !er) return -1;
    return solve_3term_system(gm_open, gm_short, gm_load,
                              ga_open, ga_short, ga_load,
                              ed, es, er);
}

complex_t correct_one_port(const complex_t *gm, const complex_t *ed,
                           const complex_t *es, const complex_t *er) {
    if (!gm || !ed || !es || !er) return complex_make(0.0, 0.0);
    complex_t num = complex_sub(gm, ed);
    complex_t es_num = complex_mul(es, &num);
    complex_t den = complex_add(&es_num, er);
    double den_mag = complex_mag(&den);
    if (den_mag < FILTER_IL_EPSILON) return complex_make(0.0, 0.0);
    return complex_div(&num, &den);
}

/* ========================================================================
 * Full 2-Port SOLT Calibration (12-Term) - L5
 *
 * Forward: S11M=EDF+ERF*(S11A-ELF*det)/(1-ESF*S11A-ELF*S22A+ESF*ELF*det)
 *           S21M=EXF+ETF*S21A/(1-ESF*S11A-ELF*S22A+ESF*ELF*det)
 * Reverse analog.
 *
 * Cal steps: 1-port cal on each port -> Thru -> Isolation
 * ======================================================================== */

int calibrate_solt_full(const s_params_2port_t *meas_open,
                        const s_params_2port_t *meas_short,
                        const s_params_2port_t *meas_load,
                        const s_params_2port_t *meas_thru,
                        const cal_kit_t *cal_kit,
                        double freq_hz,
                        error_box_12term_t *errors) {
    if (!meas_open || !meas_short || !meas_load || !meas_thru ||
        !cal_kit || !errors) return -1;

    complex_t ga_open, ga_short, ga_load;
    if (compute_cal_standard_gamma(&cal_kit->open_std, freq_hz, &ga_open)) return -1;
    if (compute_cal_standard_gamma(&cal_kit->short_std, freq_hz, &ga_short)) return -1;
    if (compute_cal_standard_gamma(&cal_kit->load_std, freq_hz, &ga_load)) return -1;

    /* Forward 1-port cal on port 1 */
    complex_t edf, esf, erf;
    if (calibrate_one_port(&meas_open->s11, &meas_short->s11, &meas_load->s11,
                           &ga_open, &ga_short, &ga_load,
                           &edf, &esf, &erf) != 0) return -1;

    /* Reverse 1-port cal on port 2 */
    complex_t edr, esr, err;
    if (calibrate_one_port(&meas_open->s22, &meas_short->s22, &meas_load->s22,
                           &ga_open, &ga_short, &ga_load,
                           &edr, &esr, &err) != 0) return -1;

    /* Load match from thru */
    complex_t s11d = complex_sub(&meas_thru->s11, &edf);
    complex_t esf_s11d = complex_mul(&esf, &s11d);
    complex_t elf_den = complex_add(&erf, &esf_s11d);
    complex_t elf = (complex_mag(&elf_den) > FILTER_IL_EPSILON)
                  ? complex_div(&s11d, &elf_den) : complex_make(0.0, 0.0);

    complex_t s22d = complex_sub(&meas_thru->s22, &edr);
    complex_t esr_s22d = complex_mul(&esr, &s22d);
    complex_t elr_den = complex_add(&err, &esr_s22d);
    complex_t elr = (complex_mag(&elr_den) > FILTER_IL_EPSILON)
                  ? complex_div(&s22d, &elr_den) : complex_make(0.0, 0.0);

    /* Transmission tracking */
    complex_t one = complex_make(1.0, 0.0);
    complex_t esf_elf = complex_mul(&esf, &elf);
    complex_t one_esf_elf = complex_sub(&one, &esf_elf);
    complex_t etf = complex_mul(&meas_thru->s21, &one_esf_elf);

    complex_t esr_elr = complex_mul(&esr, &elr);
    complex_t one_esr_elr = complex_sub(&one, &esr_elr);
    complex_t etr = complex_mul(&meas_thru->s12, &one_esr_elr);

    /* Isolation from dual-load measurement */
    errors->edf = edf;  errors->esf = esf;  errors->erf = erf;
    errors->elf = elf;  errors->etf = etf;  errors->exf = meas_load->s21;
    errors->edr = edr;  errors->esr = esr;  errors->err = err;
    errors->elr = elr;  errors->etr = etr;  errors->exr = meas_load->s12;
    return 0;
}

int apply_12term_correction(const s_params_2port_t *raw,
                            const error_box_12term_t *e,
                            s_params_2port_t *corr) {
    if (!raw || !e || !corr) return -1;
    complex_t one = complex_make(1.0, 0.0);

    /* Remove crosstalk */
    complex_t s11m = complex_sub(&raw->s11, &e->exf);
    complex_t s21m = complex_sub(&raw->s21, &e->exf);
    complex_t s12m = complex_sub(&raw->s12, &e->exr);
    complex_t s22m = complex_sub(&raw->s22, &e->exr);

    /* Forward */
    complex_t s11e = complex_sub(&s11m, &e->edf);
    complex_t esf_s11e = complex_mul(&e->esf, &s11e);
    complex_t d11 = complex_add(&e->erf, &esf_s11e);
    if (complex_mag(&d11) > FILTER_IL_EPSILON)
        corr->s11 = complex_div(&s11e, &d11);
    else corr->s11 = complex_make(0.0, 0.0);

    complex_t esf_s11c = complex_mul(&e->esf, &corr->s11);
    complex_t d21 = complex_sub(&one, &esf_s11c);
    if (complex_mag(&d21) > FILTER_IL_EPSILON &&
        complex_mag(&e->etf) > FILTER_IL_EPSILON) {
        complex_t s21_over_etf = complex_div(&s21m, &e->etf);
        corr->s21 = complex_div(&s21_over_etf, &d21);
    } else corr->s21 = complex_make(0.0, 0.0);

    /* Reverse */
    complex_t s22e = complex_sub(&s22m, &e->edr);
    complex_t esr_s22e = complex_mul(&e->esr, &s22e);
    complex_t d22 = complex_add(&e->err, &esr_s22e);
    if (complex_mag(&d22) > FILTER_IL_EPSILON)
        corr->s22 = complex_div(&s22e, &d22);
    else corr->s22 = complex_make(0.0, 0.0);

    complex_t esr_s22c = complex_mul(&e->esr, &corr->s22);
    complex_t d12 = complex_sub(&one, &esr_s22c);
    if (complex_mag(&d12) > FILTER_IL_EPSILON &&
        complex_mag(&e->etr) > FILTER_IL_EPSILON) {
        complex_t s12_over_etr = complex_div(&s12m, &e->etr);
        corr->s12 = complex_div(&s12_over_etr, &d12);
    } else corr->s12 = complex_make(0.0, 0.0);

    return 0;
}

int apply_12term_correction_sweep(const s_params_sweep_t *raw_sweep,
                                  const error_box_12term_t *errs,
                                  s_params_sweep_t *corr_sweep) {
    if (!raw_sweep || !errs || !corr_sweep) return -1;
    if (raw_sweep->num_points != corr_sweep->num_points) return -1;
    for (int32_t i = 0; i < raw_sweep->num_points; i++) {
        if (apply_12term_correction(&raw_sweep->s_data[i], &errs[i],
                                    &corr_sweep->s_data[i]) != 0)
            corr_sweep->s_data[i] = raw_sweep->s_data[i];
    }
    return 0;
}

/* ========================================================================
 * TRL Calibration (8-Term) - L5
 *
 * Engen & Hoer algorithm: T_meas = X * T_actual * Y^(-1)
 * Steps:
 *   1. T_thru = X*Y^(-1), T_line = X*D*Y^(-1) with D = diag(e^(-gl), e^(+gl))
 *   2. M = T_line * T_thru^(-1) = X*D*X^(-1)
 *   3. Eigenvectors of M = columns of X, eigenvalues = e^(+/-gamma*l)
 *   4. Y = T_thru^(-1) * X
 * ======================================================================== */

int calibrate_trl(const trl_measurement_data_t *trl_data,
                  double freq_hz, int freq_idx,
                  error_box_8term_t *errors) {
    (void)freq_hz; /* freq_hz is passed for future use, not needed in current implementation */
    if (!trl_data || !errors) return -1;
    if (freq_idx < 0 || freq_idx >= trl_data->thru_meas.num_points) return -1;

    s_params_2port_t s_thru = trl_data->thru_meas.s_data[freq_idx];
    s_params_2port_t s_line = trl_data->line_meas.s_data[freq_idx];

    t_params_t t_thru, t_line;
    if (s_to_t(&s_thru, &t_thru) != 0) return -1;
    if (s_to_t(&s_line, &t_line) != 0) return -1;

    /* inv(T_thru) */
    complex_t t11t22 = complex_mul(&t_thru.t11, &t_thru.t22);
    complex_t t12t21 = complex_mul(&t_thru.t12, &t_thru.t21);
    complex_t dt = complex_sub(&t11t22, &t12t21);
    double dt_mag = complex_mag(&dt);
    if (dt_mag < FILTER_IL_EPSILON) return -1;

    complex_t idt = complex_recip(&dt);
    complex_t it11a = complex_mul(&t_thru.t22, &idt);
    complex_t it12a = complex_mul(&t_thru.t12, &idt);
    complex_t it12 = complex_scale(&it12a, -1.0);
    complex_t it21a = complex_mul(&t_thru.t21, &idt);
    complex_t it21 = complex_scale(&it21a, -1.0);
    complex_t it22 = complex_mul(&t_thru.t11, &idt);

    /* M = T_line * inv(T_thru) */
    complex_t m11_a = complex_mul(&t_line.t11, &it11a);
    complex_t m11_b = complex_mul(&t_line.t12, &it21);
    complex_t m11 = complex_add(&m11_a, &m11_b);

    complex_t m12_a = complex_mul(&t_line.t11, &it12);
    complex_t m12_b = complex_mul(&t_line.t12, &it22);
    complex_t m12 = complex_add(&m12_a, &m12_b);

    complex_t m21_a = complex_mul(&t_line.t21, &it11a);
    complex_t m21_b = complex_mul(&t_line.t22, &it21);
    complex_t m21 = complex_add(&m21_a, &m21_b);

    complex_t m22_a = complex_mul(&t_line.t21, &it12);
    complex_t m22_b = complex_mul(&t_line.t22, &it22);
    complex_t m22 = complex_add(&m22_a, &m22_b);

    /* Characteristic equation: lambda^2 - trace*lambda + det = 0 */
    complex_t trace = complex_add(&m11, &m22);
    complex_t m11m22 = complex_mul(&m11, &m22);
    complex_t m12m21 = complex_mul(&m12, &m21);
    complex_t det_m = complex_sub(&m11m22, &m12m21);
    complex_t ht = complex_scale(&trace, 0.5);
    complex_t ht_ht = complex_mul(&ht, &ht);
    complex_t disc = complex_sub(&ht_ht, &det_m);
    complex_t sd = complex_sqrt(&disc);

    complex_t l1 = complex_add(&ht, &sd);
    complex_t l2 = complex_sub(&ht, &sd);

    /* lambda1 = e^(-gamma*l) has |lambda1| < 1 for passive line */
    if (complex_mag(&l1) > complex_mag(&l2)) {
        complex_t tmp = l1; l1 = l2; l2 = tmp;
    }

    /* Eigenvector for lambda1 */
    complex_t one = complex_make(1.0, 0.0);
    complex_t l1m22 = complex_sub(&l1, &m22);
    complex_t l1m11 = complex_sub(&l1, &m11);

    errors->x11 = one;
    if (complex_mag(&l1m22) > FILTER_IL_EPSILON)
        errors->x12 = complex_div(&m12, &l1m22);
    else errors->x12 = complex_make(0.0, 0.0);

    if (complex_mag(&l1m11) > FILTER_IL_EPSILON)
        errors->x21 = complex_div(&m21, &l1m11);
    else errors->x21 = complex_make(0.0, 0.0);

    errors->x22 = one;

    /* Y = inv(T_thru) * X */
    /* Use it11a (pre-scale) and the already-computed inv elements */
    complex_t y11a = complex_mul(&it11a, &errors->x11);
    complex_t y11b = complex_mul(&it12, &errors->x21);
    errors->y11 = complex_add(&y11a, &y11b);

    complex_t y12a = complex_mul(&it11a, &errors->x12);
    complex_t y12b = complex_mul(&it12, &errors->x22);
    errors->y12 = complex_add(&y12a, &y12b);

    complex_t y21a = complex_mul(&it21, &errors->x11);
    complex_t y21b = complex_mul(&it22, &errors->x21);
    errors->y21 = complex_add(&y21a, &y21b);

    complex_t y22a = complex_mul(&it21, &errors->x12);
    complex_t y22b = complex_mul(&it22, &errors->x22);
    errors->y22 = complex_add(&y22a, &y22b);

    return 0;
}

int apply_8term_correction(const s_params_2port_t *raw,
                           const error_box_8term_t *e,
                           s_params_2port_t *corr) {
    if (!raw || !e || !corr) return -1;
    t_params_t tm;
    if (s_to_t(raw, &tm) != 0) return -1;

    /* inv(X) */
    complex_t x11x22 = complex_mul(&e->x11, &e->x22);
    complex_t x12x21 = complex_mul(&e->x12, &e->x21);
    complex_t dx = complex_sub(&x11x22, &x12x21);
    if (complex_mag(&dx) < FILTER_IL_EPSILON) return -1;
    complex_t idx = complex_recip(&dx);
    complex_t ix11 = complex_mul(&e->x22, &idx);
    complex_t ix12a = complex_mul(&e->x12, &idx);
    complex_t ix12 = complex_scale(&ix12a, -1.0);
    complex_t ix21a = complex_mul(&e->x21, &idx);
    complex_t ix21 = complex_scale(&ix21a, -1.0);
    complex_t ix22 = complex_mul(&e->x11, &idx);

    /* temp = inv(X) * T_meas */
    t_params_t tmp;
    complex_t t11a = complex_mul(&ix11, &tm.t11);
    complex_t t11b = complex_mul(&ix12, &tm.t21);
    tmp.t11 = complex_add(&t11a, &t11b);

    complex_t t12a = complex_mul(&ix11, &tm.t12);
    complex_t t12b = complex_mul(&ix12, &tm.t22);
    tmp.t12 = complex_add(&t12a, &t12b);

    complex_t t21a = complex_mul(&ix21, &tm.t11);
    complex_t t21b = complex_mul(&ix22, &tm.t21);
    tmp.t21 = complex_add(&t21a, &t21b);

    complex_t t22a = complex_mul(&ix21, &tm.t12);
    complex_t t22b = complex_mul(&ix22, &tm.t22);
    tmp.t22 = complex_add(&t22a, &t22b);

    /* T_actual = temp * Y */
    t_params_t ta;
    complex_t ta11a = complex_mul(&tmp.t11, &e->y11);
    complex_t ta11b = complex_mul(&tmp.t12, &e->y21);
    ta.t11 = complex_add(&ta11a, &ta11b);

    complex_t ta12a = complex_mul(&tmp.t11, &e->y12);
    complex_t ta12b = complex_mul(&tmp.t12, &e->y22);
    ta.t12 = complex_add(&ta12a, &ta12b);

    complex_t ta21a = complex_mul(&tmp.t21, &e->y11);
    complex_t ta21b = complex_mul(&tmp.t22, &e->y21);
    ta.t21 = complex_add(&ta21a, &ta21b);

    complex_t ta22a = complex_mul(&tmp.t21, &e->y12);
    complex_t ta22b = complex_mul(&tmp.t22, &e->y22);
    ta.t22 = complex_add(&ta22a, &ta22b);

    return t_to_s(&ta, corr);
}

int apply_8term_correction_sweep(const s_params_sweep_t *raw,
                                 const error_box_8term_t *errs,
                                 s_params_sweep_t *corr) {
    if (!raw || !errs || !corr) return -1;
    if (raw->num_points != corr->num_points) return -1;
    for (int32_t i = 0; i < raw->num_points; i++) {
        if (apply_8term_correction(&raw->s_data[i], &errs[i],
                                   &corr->s_data[i]) != 0)
            corr->s_data[i] = raw->s_data[i];
    }
    return 0;
}

/* ========================================================================
 * Response Calibration (Normalization) - L5
 * ======================================================================== */

int calibrate_response(const s_params_sweep_t *thru_sweep,
                       s_params_sweep_t *cal) {
    if (!thru_sweep || !cal) return -1;
    if (thru_sweep->num_points != cal->num_points) return -1;
    for (int32_t i = 0; i < thru_sweep->num_points; i++) {
        cal->s_data[i].s21 = thru_sweep->s_data[i].s21;
        cal->freq_array_hz[i] = thru_sweep->freq_array_hz[i];
    }
    return 0;
}

int apply_response_calibration(const s_params_sweep_t *raw,
                               const s_params_sweep_t *cal,
                               s_params_sweep_t *corr) {
    if (!raw || !cal || !corr) return -1;
    if (raw->num_points != cal->num_points ||
        raw->num_points != corr->num_points) return -1;
    for (int32_t i = 0; i < raw->num_points; i++) {
        corr->s_data[i].s21 = complex_div(&raw->s_data[i].s21,
                                          &cal->s_data[i].s21);
        corr->s_data[i].s11 = raw->s_data[i].s11;
        corr->s_data[i].s12 = raw->s_data[i].s12;
        corr->s_data[i].s22 = raw->s_data[i].s22;
        corr->freq_array_hz[i] = raw->freq_array_hz[i];
    }
    return 0;
}

/* ========================================================================
 * Calibration Quality Metrics - L5
 * ======================================================================== */

double calibration_residual_load(const s_params_2port_t *l) {
    if (!l) return 999.0;
    double m = complex_mag(&l->s11);
    if (m < FILTER_IL_EPSILON) return -100.0;
    return linear_to_db20(m);
}

double calibration_residual_open(const s_params_2port_t *o) {
    if (!o) return -999.0;
    return complex_mag(&o->s11) - 1.0;
}

double calibration_quality_score(const s_params_2port_t *t) {
    if (!t) return 0.0;
    double me = fabs(complex_mag(&t->s21) - 1.0);
    double pe = fabs(complex_phase_deg(&t->s21));
    double re = complex_mag(&t->s11);
    double s = 100.0 - me * 100.0 - pe * 0.5 - re * 200.0;
    return (s < 0.0) ? 0.0 : s;
}

/* ========================================================================
 * Error Term Interpolation Over Frequency - L5
 * ======================================================================== */

static complex_t interp_c(const complex_t *c0, const complex_t *c1, double t) {
    return complex_make(c0->re + t*(c1->re - c0->re),
                        c0->im + t*(c1->im - c0->im));
}

int interpolate_12term_errors(const error_box_12term_t *e,
                              const double *f, int n,
                              double tf, error_box_12term_t *ie) {
    if (!e || !f || !ie || n < 2) return -1;
    if (tf < f[0] || tf > f[n-1]) return -1;
    int i = 0;
    for (; i < n-1; i++) if (tf >= f[i] && tf <= f[i+1]) break;
    double t = (tf - f[i]) / (f[i+1] - f[i]);
    ie->edf = interp_c(&e[i].edf, &e[i+1].edf, t);
    ie->esf = interp_c(&e[i].esf, &e[i+1].esf, t);
    ie->erf = interp_c(&e[i].erf, &e[i+1].erf, t);
    ie->elf = interp_c(&e[i].elf, &e[i+1].elf, t);
    ie->etf = interp_c(&e[i].etf, &e[i+1].etf, t);
    ie->exf = interp_c(&e[i].exf, &e[i+1].exf, t);
    ie->edr = interp_c(&e[i].edr, &e[i+1].edr, t);
    ie->esr = interp_c(&e[i].esr, &e[i+1].esr, t);
    ie->err = interp_c(&e[i].err, &e[i+1].err, t);
    ie->elr = interp_c(&e[i].elr, &e[i+1].elr, t);
    ie->etr = interp_c(&e[i].etr, &e[i+1].etr, t);
    ie->exr = interp_c(&e[i].exr, &e[i+1].exr, t);
    return 0;
}

int interpolate_8term_errors(const error_box_8term_t *e,
                             const double *f, int n,
                             double tf, error_box_8term_t *ie) {
    if (!e || !f || !ie || n < 2) return -1;
    if (tf < f[0] || tf > f[n-1]) return -1;
    int i = 0;
    for (; i < n-1; i++) if (tf >= f[i] && tf <= f[i+1]) break;
    double t = (tf - f[i]) / (f[i+1] - f[i]);
    ie->x11 = interp_c(&e[i].x11, &e[i+1].x11, t);
    ie->x12 = interp_c(&e[i].x12, &e[i+1].x12, t);
    ie->x21 = interp_c(&e[i].x21, &e[i+1].x21, t);
    ie->x22 = interp_c(&e[i].x22, &e[i+1].x22, t);
    ie->y11 = interp_c(&e[i].y11, &e[i+1].y11, t);
    ie->y12 = interp_c(&e[i].y12, &e[i+1].y12, t);
    ie->y21 = interp_c(&e[i].y21, &e[i+1].y21, t);
    ie->y22 = interp_c(&e[i].y22, &e[i+1].y22, t);
    return 0;
}
