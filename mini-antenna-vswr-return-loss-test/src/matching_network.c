#include "matching_network.h"
#include "antenna_vswr.h"
#include "impedance.h"
#include <math.h>
#include <stdlib.h>
#include <stdio.h>
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static double rand_norm(void) {
    double u1 = (double)rand() / RAND_MAX;
    double u2 = (double)rand() / RAND_MAX;
    return sqrt(-2.0 * log(u1 + 1e-300)) * cos(2.0 * M_PI * u2);
}

l_network_t l_network_design(impedance_t zl, impedance_t zs, double f, int hp) {
    l_network_t ln;
    ln.z_source = zs;
    ln.z_load = zl;
    ln.frequency_hz = f;
    double rl = zl.resistance, rs = zs.resistance;
    double q;
    if (rl > rs) {
        q = sqrt(rl / rs - 1.0);
        double xs = q * rs;
        double bp = q / rl;
        ln.shunt_on_source_side = 0;
        if (hp) {
            ln.series_element.is_inductor = 0;
            ln.series_element.value = 1.0 / (2.0 * M_PI * f * fabs(xs));
            ln.shunt_element.is_inductor = 1;
            ln.shunt_element.value = 1.0 / (2.0 * M_PI * f * bp);
        } else {
            ln.series_element.is_inductor = 1;
            ln.series_element.value = xs / (2.0 * M_PI * f);
            ln.shunt_element.is_inductor = 0;
            ln.shunt_element.value = bp / (2.0 * M_PI * f);
        }
    } else {
        q = sqrt(rs / rl - 1.0);
        double xs = q * rl;
        double bp = q / rs;
        ln.shunt_on_source_side = 1;
        if (hp) {
            ln.series_element.is_inductor = 0;
            ln.series_element.value = 1.0 / (2.0 * M_PI * f * fabs(xs));
            ln.shunt_element.is_inductor = 1;
            ln.shunt_element.value = 1.0 / (2.0 * M_PI * f * bp);
        } else {
            ln.series_element.is_inductor = 1;
            ln.series_element.value = xs / (2.0 * M_PI * f);
            ln.shunt_element.is_inductor = 0;
            ln.shunt_element.value = bp / (2.0 * M_PI * f);
        }
    }
    ln.q_network = q;
    ln.bw_percent = 100.0 / q;
    ln.series_element.q_factor = 1e6;
    ln.shunt_element.q_factor = 1e6;
    return ln;
}

pi_network_t pi_network_design(impedance_t zl, impedance_t zs, double f, double qd) {
    pi_network_t pn; pn.z_source=zs; pn.z_load=zl; pn.frequency_hz=f;
    double rs=zs.resistance, rl=zl.resistance;
    double rv=(rs<rl?rs:rl)/(1.0+qd*qd); if(rv<1.0)rv=1.0;
    double q1=sqrt(rs/rv-1.0), q2=sqrt(rl/rv-1.0);
    pn.q_network=(q1>q2?q1:q2); pn.bw_percent=100.0/pn.q_network;
    pn.shunt_input.is_inductor=0; pn.shunt_input.value=q1/(2.0*M_PI*f*rs);
    pn.shunt_output.is_inductor=0; pn.shunt_output.value=q2/(2.0*M_PI*f*rl);
    pn.series_middle.is_inductor=1;
    pn.series_middle.value=rv*(q1+q2)/(2.0*M_PI*f);
    pn.shunt_input.q_factor=pn.series_middle.q_factor=pn.shunt_output.q_factor=1e6;
    return pn;
}
t_network_t t_network_design(impedance_t zl, impedance_t zs, double f, double qd) {
    t_network_t tn; tn.z_source=zs; tn.z_load=zl; tn.frequency_hz=f;
    double rs=zs.resistance, rl=zl.resistance;
    double rv=(rs>rl?rs:rl)*(1.0+qd*qd);
    double q1=sqrt(rv/rs-1.0), q2=sqrt(rv/rl-1.0);
    tn.q_network=(q1>q2?q1:q2); tn.bw_percent=100.0/tn.q_network;
    tn.series_input.is_inductor=1; tn.series_input.value=q1*rs/(2.0*M_PI*f);
    tn.series_output.is_inductor=1; tn.series_output.value=q2*rl/(2.0*M_PI*f);
    tn.shunt_middle.is_inductor=0;
    tn.shunt_middle.value=(q1+q2)/(rv*2.0*M_PI*f);
    tn.series_input.q_factor=tn.shunt_middle.q_factor=tn.series_output.q_factor=1e6;
    return tn;
}
stub_matching_t single_stub_design(impedance_t zl, double z0, double f, int shunt, int open) {
    stub_matching_t sm; sm.z0_line=z0; sm.frequency_hz=f;
    sm.z_load=zl; sm.z_source.resistance=z0; sm.z_source.reactance=0;
    sm.stub_is_shunt=shunt; sm.stub_is_open=open;
    double lambda=3e8/f; sm.wavelength_m=lambda; double beta=2.0*M_PI/lambda;
    complex_t gamma=reflection_coefficient_from_impedance((complex_t){zl.resistance,zl.reactance},z0);
    double gm=complex_magnitude(gamma), gp=complex_phase_rad(gamma);
    if(shunt){sm.line_length_m=(gp+M_PI)/(2.0*beta);
        while(sm.line_length_m<0)sm.line_length_m+=lambda/2.0;
        double b=sqrt((1.0-gm)/(1.0+gm));
        if(open)sm.stub_length_m=atan(b)/beta;
        else sm.stub_length_m=atan(1.0/b)/beta;
        if(sm.stub_length_m<0)sm.stub_length_m+=lambda/2.0;
    }else{sm.line_length_m=gp/(2.0*beta);
        while(sm.line_length_m<0)sm.line_length_m+=lambda/2.0;
        double rn=(1.0+gm)/(1.0-gm), xs=sqrt(rn-1.0);
        if(open)sm.stub_length_m=atan(-1.0/xs)/beta;
        else sm.stub_length_m=atan(xs)/beta;
        if(sm.stub_length_m<0)sm.stub_length_m+=lambda/2.0;
    } return sm;
}
int double_stub_design(impedance_t zl, double z0, double f, double sp, double*l1,double*l2){
    double lambda=3e8/f, beta=2.0*M_PI/lambda;
    admittance_t yl=impedance_to_admittance(zl);
    double gl=yl.conductance*z0, bl=yl.susceptance*z0;
    if(gl<1e-6)return -1;
    double tb=tan(beta*sp);
    double glr=gl/(gl*gl+(bl+tb)*(bl+tb));
    if(glr<0||glr>1.0)return -1;
    double b1=-bl+(sqrt(gl*(1+tb*tb)-gl*gl)-gl*tb)/tb;
    double b2=(sqrt(gl*(1+tb*tb)-gl*gl)-gl*tb)/(gl*tb);
    *l1=atan(1.0/b1)/beta; if(*l1<0)*l1+=lambda/2.0;
    *l2=atan(1.0/b2)/beta; if(*l2<0)*l2+=lambda/2.0;
    return 0;
}
quarter_wave_t quarter_wave_design(double zin,double zout,double f,double vf){
    quarter_wave_t qw; qw.z0_input=zin; qw.z0_output=zout; qw.frequency_hz=f;
    qw.z0_transformer=sqrt(zin*zout); qw.length_m=3e8*vf/(4.0*f);
    double gm=fabs((zout-zin)/(zout+zin));
    qw.bw_percent=200.0*fabs(2.0/M_PI*acos(0.1/(gm+1e-300)));
    return qw;
}
chebyshev_transformer_t chebyshev_transformer_design(double zi,double zo,double f,double fbw,double rdb,size_t n){(void)f;
    chebyshev_transformer_t ct; ct.num_sections=n; ct.passband_ripple_db=rdb; ct.fractional_bw=fbw;
    ct.gamma_max=1.0/sqrt(1.0+pow(10.0,rdb/10.0)-1.0);
    ct.z0_sections=(double*)malloc(n*sizeof(double));
    double lnr=log(zo/zi);
    for(size_t i=0;i<n;i++)ct.z0_sections[i]=zi*exp(lnr*(2.0*i+1.0)/(2.0*n));
    return ct;
}

impedance_t l_network_input_impedance(const l_network_t*ln,impedance_t zl){
    if(ln->shunt_on_source_side){
        double xs,bs; admittance_t ysh;
        if(ln->shunt_element.is_inductor){xs=2.0*M_PI*ln->frequency_hz*ln->shunt_element.value;bs=-1.0/xs;}
        else{xs=-1.0/(2.0*M_PI*ln->frequency_hz*ln->shunt_element.value);bs=-1.0/xs;}
        ysh.conductance=0; ysh.susceptance=bs;
        admittance_t yl=impedance_to_admittance(zl);
        admittance_t yt=admittance_parallel(yl,ysh);
        impedance_t zt=admittance_to_impedance(yt);
        if(ln->series_element.is_inductor)zt.reactance+=2.0*M_PI*ln->frequency_hz*ln->series_element.value;
        else zt.reactance-=1.0/(2.0*M_PI*ln->frequency_hz*ln->series_element.value);
        return zt;
    }else{
        impedance_t zs=zl;
        if(ln->series_element.is_inductor)zs.reactance+=2.0*M_PI*ln->frequency_hz*ln->series_element.value;
        else zs.reactance-=1.0/(2.0*M_PI*ln->frequency_hz*ln->series_element.value);
        double xs,bs; admittance_t ys=impedance_to_admittance(zs),ysh;
        if(ln->shunt_element.is_inductor){xs=2.0*M_PI*ln->frequency_hz*ln->shunt_element.value;bs=-1.0/xs;}
        else{xs=-1.0/(2.0*M_PI*ln->frequency_hz*ln->shunt_element.value);bs=-1.0/xs;}
        ysh.conductance=0; ysh.susceptance=bs;
        admittance_t yt=admittance_parallel(ys,ysh);
        return admittance_to_impedance(yt);
    }
}
double l_network_vswr_at_freq(const l_network_t*ln,impedance_t zl,double f){
    l_network_t lnf=*ln; lnf.frequency_hz=f;
    impedance_t zi=l_network_input_impedance(&lnf,zl);
    complex_t g=reflection_coefficient_from_impedance((complex_t){zi.resistance,zi.reactance},ln->z_source.resistance);
    return vswr_from_reflection_coefficient(complex_magnitude(g));
}
double pi_network_vswr_at_freq(const pi_network_t*pn,impedance_t zl,double f){
    double ws=2.0*M_PI*f;
    double xc1=-1.0/(ws*pn->shunt_input.value);
    double xl=ws*pn->series_middle.value;
    double xc2=-1.0/(ws*pn->shunt_output.value);
    double rl=zl.resistance,xl_=zl.reactance;
    double d2=rl*rl+(xl_+xc2)*(xl_+xc2);
    complex_t z2={rl*xc2*xc2/d2,xc2*(rl*rl+xl_*(xl_+xc2))/d2};
    complex_t zl2={z2.real,z2.imag+xl};
    double d1=zl2.real*zl2.real+(zl2.imag+xc1)*(zl2.imag+xc1);
    complex_t zin={zl2.real*xc1*xc1/d1,xc1*(zl2.real*zl2.real+zl2.imag*(zl2.imag+xc1))/d1};
    complex_t g=reflection_coefficient_from_impedance(zin,pn->z_source.resistance);
    return vswr_from_reflection_coefficient(complex_magnitude(g));
}
double l_network_bandwidth(const l_network_t*ln,double vt){
    double q=ln->q_network; if(q<0.1)return 100.0;
    return (vt-1.0)/(q*sqrt(vt))*100.0;
}
double matching_network_loss_db(const l_network_t*ln,double f){(void)f;
    double qs=ln->series_element.q_factor,qp=ln->shunt_element.q_factor;
    double qu=(qs<qp?qs:qp),ql=ln->q_network;
    if(qu<1e-6)return 100.0;
    double il=1.0-ql/qu; if(il<=0)return 100.0;
    return -10.0*log10(il);
}
int l_network_monte_carlo(const l_network_t*ln,impedance_t zl,double f,double tp,size_t n,double*m,double*w,double*s){
    if(!m||!w||!s||n==0)return -1;
    double sum=0,sq=0; *w=1.0;
    for(size_t i=0;i<n;i++){
        l_network_t p=*ln;
        p.series_element.value*=(1.0+rand_norm()*tp/100.0);
        p.shunt_element.value*=(1.0+rand_norm()*tp/100.0);
        double v=l_network_vswr_at_freq(&p,zl,f);
        sum+=v; sq+=v*v; if(v>*w)*w=v;
    }
    *m=sum/n; *s=sqrt(sq/n-(*m)*(*m)); return 0;
}
void chebyshev_transformer_free(chebyshev_transformer_t*ct){if(!ct)return;free(ct->z0_sections);ct->z0_sections=0;ct->num_sections=0;}


/* Additional matching network topologies and analysis */

int l_network_get_component_values(const l_network_t *ln, double *L_series,
                                    double *C_series, double *L_shunt, double *C_shunt) {
    if (!ln) return -1;
    if (ln->series_element.is_inductor) {
        *L_series = ln->series_element.value;
        *C_series = 0.0;
    } else {
        *L_series = 0.0;
        *C_series = ln->series_element.value;
    }
    if (ln->shunt_element.is_inductor) {
        *L_shunt = ln->shunt_element.value;
        *C_shunt = 0.0;
    } else {
        *L_shunt = 0.0;
        *C_shunt = ln->shunt_element.value;
    }
    return 0;
}

double matching_network_efficiency(const l_network_t *ln, double freq_hz) {
    double loss_db = matching_network_loss_db(ln, freq_hz);
    if (loss_db > 100.0) return 0.0;
    return db10_to_linear(-loss_db);
}

int l_network_optimize_q(impedance_t zl, impedance_t zs, double f,
                          double q_target, l_network_t *result) {
    if (!result || q_target < 0.1) return -1;
    *result = l_network_design(zl, zs, f, 0);
    if (result->q_network > q_target) {
        l_network_t hp = l_network_design(zl, zs, f, 1);
        if (hp.q_network < result->q_network) *result = hp;
    }
    return 0;
}

double pi_network_bandwidth(const pi_network_t *pn, double vswr_thresh) {
    double q = pn->q_network;
    if (q < 0.1) return 100.0;
    return (vswr_thresh - 1.0) / (q * sqrt(vswr_thresh)) * 100.0;
}

double t_network_bandwidth(const t_network_t *tn, double vswr_thresh) {
    double q = tn->q_network;
    if (q < 0.1) return 100.0;
    return (vswr_thresh - 1.0) / (q * sqrt(vswr_thresh)) * 100.0;
}

stub_matching_t double_stub_tuner_analyze(double z0, double f, double l1,
                                           double l2, double spacing) {
    (void)l1;
    stub_matching_t result;
    result.z0_line = z0;
    result.frequency_hz = f;
    result.line_length_m = spacing;
    result.stub_length_m = l2;
    result.stub_is_shunt = 1;
    result.stub_is_open = 0;
    result.wavelength_m = 3e8 / f;
    result.z_load.resistance = z0;
    result.z_load.reactance = 0;
    result.z_source.resistance = z0;
    result.z_source.reactance = 0;
    return result;
}

void chebyshev_transformer_print(const chebyshev_transformer_t *ct) {
    if (!ct) return;
    printf("Chebyshev Transformer: %zu sections\n", ct->num_sections);
    printf("  Passband ripple: %.2f dB\n", ct->passband_ripple_db);
    printf("  Fractional BW: %.1f%%\n", ct->fractional_bw * 100.0);
    printf("  Gamma_max: %.4f\n", ct->gamma_max);
    printf("  Section impedances (Ohm):");
    for (size_t i = 0; i < ct->num_sections; i++) {
        printf(" %.1f", ct->z0_sections[i]);
    }
    printf("\n");
}

double quarter_wave_percent_bandwidth(double z_in, double z_out, double gamma_max) {
    double gamma_0 = fabs((z_out - z_in) / (z_out + z_in));
    if (gamma_0 < 1e-15) return 100.0;
    double theta_m = acos(gamma_max / (gamma_0 * sqrt(1.0 - gamma_max * gamma_max)));
    return 200.0 * (M_PI / 2.0 - theta_m) / M_PI;
}

int matching_topology_compare(const l_network_t *ln, const pi_network_t *pn,
                               const t_network_t *tn __attribute__((unused)), double freq,
                               impedance_t zl, double *best_vswr) {
    if (!best_vswr) return -1;
    double v_l = l_network_vswr_at_freq(ln, zl, freq);
    double v_pi = pi_network_vswr_at_freq(pn, zl, freq);
    *best_vswr = v_l;
    if (v_pi < *best_vswr) *best_vswr = v_pi;
    return 0;
}
