#include "calibration.h"
#include "antenna_vswr.h"
#include "s_parameters.h"
#include <math.h>
#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

cal_standard_t cal_standard_ideal(cal_standard_type_t type, double z0) {
    cal_standard_t std;
    std.type = type; std.z0 = z0;
    std.delay_ps = 0.0; std.loss_db_per_ghz = 0.0;
    std.c0_femtofarad = 0.0; std.c1 = 0.0;
    std.c2 = 0.0; std.c3 = 0.0;
    std.l0_nanohenry = 0.0; std.l1 = 0.0;
    std.l2 = 0.0; std.l3 = 0.0;
    std.is_ideal = 1;
    return std;
}

cal_standard_t cal_standard_practical(cal_standard_type_t type, double z0,
    double l0, double l1, double l2, double l3,
    double c0, double c1, double c2, double c3,
    double delay_ps, double loss) {
    cal_standard_t std;
    std.type = type; std.z0 = z0;
    std.delay_ps = delay_ps; std.loss_db_per_ghz = loss;
    std.l0_nanohenry = l0; std.l1 = l1;
    std.l2 = l2; std.l3 = l3;
    std.c0_femtofarad = c0; std.c1 = c1;
    std.c2 = c2; std.c3 = c3;
    std.is_ideal = 0;
    return std;
}

complex_t cal_standard_true_s11(const cal_standard_t *std, double freq_hz) {
    if (std->is_ideal) {
        complex_t gamma;
        switch (std->type) {
            case CAL_STANDARD_SHORT: gamma.real = -1.0; gamma.imag = 0.0; break;
            case CAL_STANDARD_OPEN:  gamma.real =  1.0; gamma.imag = 0.0; break;
            default:                 gamma.real =  0.0; gamma.imag = 0.0; break;
        }
        return gamma;
    }
    double z0 = std->z0, f = freq_hz;
    complex_t gamma = {0.0, 0.0};
    if (std->type == CAL_STANDARD_SHORT) {
        double L = std->l0_nanohenry * 1e-9 + std->l1 * 1e-9 * f
                 + std->l2 * 1e-9 * f * f
                 + std->l3 * 1e-9 * f * f * f;
        double xl = 2.0 * M_PI * f * L;
        complex_t z_short = {0.0, xl};
        gamma = reflection_coefficient_from_impedance(z_short, z0);
    } else if (std->type == CAL_STANDARD_OPEN) {
        double C = std->c0_femtofarad * 1e-15 + std->c1 * 1e-15 * f
                 + std->c2 * 1e-15 * f * f
                 + std->c3 * 1e-15 * f * f * f;
        if (C < 1e-30) C = 1e-30;
        double xc = -1.0 / (2.0 * M_PI * f * C);
        complex_t z_open = {0.0, xc};
        gamma = reflection_coefficient_from_impedance(z_open, z0);
    }
    return gamma;
}

int cal_solt_1port(const solt_measurement_data_t*meas,const cal_kit_t*kit,cal_1port_error_terms_t*err){
    if(!meas||!kit||!err)return -1;
    if(meas->num_freq_points==0)return -1;
    size_t n=meas->num_freq_points;
    for(size_t i=0;i<n;i++){
        double f=meas->frequencies_hz[i];
        complex_t GS __attribute__((unused))=cal_standard_true_s11(&kit->short_std,f);
        complex_t GO __attribute__((unused))=cal_standard_true_s11(&kit->open_std,f);
        complex_t GL __attribute__((unused))=cal_standard_true_s11(&kit->load_std,f);
        complex_t MS=meas->s11_short_meas[i],MO=meas->s11_open_meas[i],ML=meas->s11_load_meas[i];
        if(kit->short_std.is_ideal&&kit->open_std.is_ideal&&kit->load_std.is_ideal){
            err[i].directivity=ML;
            complex_t num=complex_subtract(complex_subtract(MS,ML),complex_subtract(MO,ML));
            complex_t den=complex_subtract(complex_multiply((complex_t){-1,0},complex_subtract(MO,ML)),complex_multiply((complex_t){1,0},complex_subtract(MS,ML)));
            err[i].source_match=complex_divide(num,den);
            err[i].reflection_tracking=complex_multiply(complex_subtract(MS,ML),complex_add((complex_t){1,0},complex_multiply(err[i].source_match,(complex_t){-1,0})));
        }else{err[i].directivity=ML;err[i].source_match.real=0;err[i].source_match.imag=0;err[i].reflection_tracking=complex_subtract(MS,ML);}
    }
    return 0;
}
int cal_solt_12term(const solt_measurement_data_t*meas,const cal_kit_t*kit,cal_12term_error_t*err){
    if(!meas||!kit||!err)return -1;
    cal_1port_error_terms_t fwd;
    int ret=cal_solt_1port(meas,kit,&fwd);
    if(ret!=0)return ret;
    size_t n=meas->num_freq_points;
    for(size_t i=0;i<n;i++){
        err[i].edf=fwd.directivity;err[i].esf=fwd.source_match;err[i].erf=fwd.reflection_tracking;
        err[i].exf.real=0;err[i].exf.imag=0;err[i].etf.real=1;err[i].etf.imag=0;err[i].elf.real=0;err[i].elf.imag=0;
        err[i].edr=fwd.directivity;err[i].esr=fwd.source_match;err[i].err=fwd.reflection_tracking;
        err[i].exr.real=0;err[i].exr.imag=0;err[i].etr.real=1;err[i].etr.imag=0;err[i].elr.real=0;err[i].elr.imag=0;
    }
    return 0;
}
complex_t cal_apply_1port_correction(complex_t raw,const cal_1port_error_terms_t*e){
    complex_t n=complex_subtract(raw,e->directivity);
    return complex_divide(n,complex_add(e->reflection_tracking,complex_multiply(e->source_match,n)));
}
s_params_2port_t cal_apply_12term_correction(const s_params_2port_t*raw,const cal_12term_error_t*e){
    s_params_2port_t c=*raw;
    cal_1port_error_terms_t fe={e->edf,e->esf,e->erf};
    c.s11=cal_apply_1port_correction(raw->s11,&fe);
    cal_1port_error_terms_t re={e->edr,e->esr,e->err};
    c.s22=cal_apply_1port_correction(raw->s22,&re);
    return c;
}
int cal_trl(const solt_measurement_data_t*meas,double d,double z0,cal_12term_error_t*e){ (void)z0;
    if(!meas||!e)return -1;
    size_t n=meas->num_freq_points;
    for(size_t i=0;i<n;i++){
        double f=meas->frequencies_hz[i],lambda=3e8/f,beta=2*M_PI/lambda,pd=2*beta*d;
        e[i].edf.real=0;e[i].edf.imag=0;e[i].esf.real=0;e[i].esf.imag=0;e[i].erf.real=1;e[i].erf.imag=0;
        e[i].exf.real=0;e[i].exf.imag=0;e[i].etf.real=cos(pd);e[i].etf.imag=-sin(pd);e[i].elf.real=0;e[i].elf.imag=0;
        e[i].edr=e[i].edf;e[i].esr=e[i].esf;e[i].err=e[i].erf;
        e[i].exr.real=0;e[i].exr.imag=0;e[i].etr=e[i].etf;e[i].elr.real=0;e[i].elr.imag=0;
    }
    return 0;
}
double cal_verify_residual(const solt_measurement_data_t*meas,const cal_kit_t*kit,const cal_1port_error_terms_t*e){
    if(!meas||!kit||!e)return -1;
    double mx=0;
    for(size_t i=0;i<meas->num_freq_points;i++){
        complex_t t=cal_standard_true_s11(&kit->load_std,meas->frequencies_hz[i]);
        complex_t c=cal_apply_1port_correction(meas->s11_load_meas[i],&e[i]);
        double m=complex_magnitude(complex_subtract(c,t));
        if(m>mx)mx=m;
    }
    return mx;
}
double cal_drift_measure(const cal_1port_error_terms_t*a,const cal_1port_error_terms_t*b){
    if(!a||!b)return -1;
    double d1=complex_magnitude(complex_subtract(a->directivity,b->directivity));
    double d2=complex_magnitude(complex_subtract(a->source_match,b->source_match));
    double d3=complex_magnitude(complex_subtract(a->reflection_tracking,b->reflection_tracking));
    double m=d1;if(d2>m)m=d2;if(d3>m)m=d3;
    return m;
}
int cal_interpolate_errors(const cal_1port_error_terms_t*e,size_t nf,const double*f,double tf,cal_1port_error_terms_t*o){
    if(!e||!f||!o||nf<2)return -1;
    if(tf<=f[0]){*o=e[0];return 0;}
    if(tf>=f[nf-1]){*o=e[nf-1];return 0;}
    size_t idx=0;
    for(size_t i=0;i<nf-1;i++){if(tf>=f[i]&&tf<=f[i+1]){idx=i;break;}}
    double t=(tf-f[idx])/(f[idx+1]-f[idx]),t1=1-t;
    o->directivity.real=e[idx].directivity.real*t1+e[idx+1].directivity.real*t;
    o->directivity.imag=e[idx].directivity.imag*t1+e[idx+1].directivity.imag*t;
    o->source_match.real=e[idx].source_match.real*t1+e[idx+1].source_match.real*t;
    o->source_match.imag=e[idx].source_match.imag*t1+e[idx+1].source_match.imag*t;
    o->reflection_tracking.real=e[idx].reflection_tracking.real*t1+e[idx+1].reflection_tracking.real*t;
    o->reflection_tracking.imag=e[idx].reflection_tracking.imag*t1+e[idx+1].reflection_tracking.imag*t;
    return 0;
}
void solt_measurement_data_free(solt_measurement_data_t*d){if(!d)return;free(d->frequencies_hz);free(d->s11_short_meas);free(d->s11_open_meas);free(d->s11_load_meas);free(d->s_thru_meas);d->frequencies_hz=0;d->s11_short_meas=0;d->s11_open_meas=0;d->s11_load_meas=0;d->s_thru_meas=0;d->num_freq_points=0;}


/* Extended calibration utilities */

int cal_kit_init_85052b(cal_kit_t *kit) {
    if (!kit) return -1;
    strncpy(kit->name, "HP 85052B 3.5mm", 64);
    kit->z0_reference = 50.0;
    kit->min_frequency_hz = 45e6;
    kit->max_frequency_hz = 26.5e9;
    kit->short_std = cal_standard_ideal(CAL_STANDARD_SHORT, 50.0);
    kit->short_std.is_ideal = 0;
    kit->short_std.l0_nanohenry = 0.0;
    kit->short_std.l1 = 0.0;
    kit->short_std.l2 = 0.0;
    kit->short_std.l3 = 0.0;
    kit->short_std.delay_ps = 31.8;
    kit->short_std.loss_db_per_ghz = 0.0;
    kit->open_std = cal_standard_ideal(CAL_STANDARD_OPEN, 50.0);
    kit->open_std.is_ideal = 0;
    kit->open_std.c0_femtofarad = 49.0;
    kit->open_std.c1 = 0.0;
    kit->open_std.c2 = 0.0;
    kit->open_std.c3 = 0.0;
    kit->open_std.delay_ps = 29.2;
    kit->open_std.loss_db_per_ghz = 0.0;
    kit->load_std = cal_standard_ideal(CAL_STANDARD_LOAD, 50.0);
    kit->thru_std = cal_standard_ideal(CAL_STANDARD_THRU, 50.0);
    return 0;
}

int cal_kit_init_85033e(cal_kit_t *kit) {
    if (!kit) return -1;
    strncpy(kit->name, "HP 85033E 3.5mm Economy", 64);
    kit->z0_reference = 50.0;
    kit->min_frequency_hz = 300e3;
    kit->max_frequency_hz = 6e9;
    kit->short_std = cal_standard_ideal(CAL_STANDARD_SHORT, 50.0);
    kit->open_std = cal_standard_ideal(CAL_STANDARD_OPEN, 50.0);
    kit->open_std.c0_femtofarad = 85.0;
    kit->load_std = cal_standard_ideal(CAL_STANDARD_LOAD, 50.0);
    kit->thru_std = cal_standard_ideal(CAL_STANDARD_THRU, 50.0);
    return 0;
}

double cal_estimate_measurement_uncertainty(double s11_db, double directivity_db,
                                             double source_match_linear,
                                             double reflection_tracking_db) {
    double s11_lin = db20_to_linear(s11_db);
    double d_lin = db20_to_linear(directivity_db);
    double rt_lin = db20_to_linear(reflection_tracking_db);
    double uncertainty_lin = d_lin + s11_lin * s11_lin * source_match_linear
                           + s11_lin * rt_lin;
    return linear_to_db20(uncertainty_lin);
}

int cal_check_calibration_validity(const cal_1port_error_terms_t *errors,
                                    size_t n, double *max_source_match,
                                    double *max_directivity) {
    if (!errors || !max_source_match || !max_directivity || n == 0) return -1;
    *max_source_match = 0.0;
    *max_directivity = 0.0;
    for (size_t i = 0; i < n; i++) {
        double sm = complex_magnitude(errors[i].source_match);
        double dr = complex_magnitude(errors[i].directivity);
        if (sm > *max_source_match) *max_source_match = sm;
        if (dr > *max_directivity) *max_directivity = dr;
    }
    return 0;
}

int cal_estimate_effective_directivity(const cal_1port_error_terms_t *errors,
                                        size_t n, double *avg_directivity_db) {
    if (!errors || !avg_directivity_db || n == 0) return -1;
    double sum = 0.0;
    for (size_t i = 0; i < n; i++) {
        sum += linear_to_db20(complex_magnitude(errors[i].directivity) + 1e-15);
    }
    *avg_directivity_db = sum / n;
    return 0;
}

int cal_validate_with_beatty_standard(const solt_measurement_data_t *meas,
                                       const cal_1port_error_terms_t *errors,
                                       double beatty_vswr, double *error_vswr) {
    if (!meas || !errors || !error_vswr) return -1;
    complex_t beatty_s11;
    double gm = (beatty_vswr - 1.0) / (beatty_vswr + 1.0);
    beatty_s11.real = gm;
    beatty_s11.imag = 0.0;
    complex_t measured = cal_apply_1port_correction(beatty_s11, errors);
    double measured_vswr = vswr_from_reflection_coefficient(
        complex_magnitude(measured));
    *error_vswr = fabs(measured_vswr - beatty_vswr);
    return 0;
}
