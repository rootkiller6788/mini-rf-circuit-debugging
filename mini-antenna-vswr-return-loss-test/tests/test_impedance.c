#include "impedance.h"
#include "antenna_vswr.h"
#include <math.h>
#include <stdio.h>
#include <assert.h>

static int run = 0, pass = 0;
#define T(n) do { run++; printf("  %s... ", n); }
#define C(c) do { if(c){printf("PASS
");pass++;}else{printf("FAIL
");} } while(0)
#define CL(a,b,eps) (fabs((a)-(b))<(eps))

int main(void) {
    printf("=== Impedance Test Suite ===

");

    T("impedance_make"); { impedance_t z = impedance_make(50, 10); C(z.resistance==50&&z.reactance==10); }
    T("admittance_make"); { admittance_t y = admittance_make(0.02, 0.01); C(CL(y.conductance,0.02,1e-6)); }
    T("impedance_to_admittance"); { impedance_t z={50,0}; admittance_t y=impedance_to_admittance(z); C(CL(y.conductance,0.02,1e-6)&&CL(y.susceptance,0,1e-6)); }
    T("admittance_to_impedance"); { admittance_t y={0.02,0}; impedance_t z=admittance_to_impedance(y); C(CL(z.resistance,50,1e-6)); }
    T("impedance_series"); { impedance_t a={10,5},b={20,3},c=impedance_series(a,b); C(c.resistance==30&&c.reactance==8); }
    T("impedance_parallel 50||50"); { impedance_t a={50,0},b={50,0},c=impedance_parallel(a,b); C(CL(c.resistance,25,1e-6)); }
    T("impedance_magnitude"); { impedance_t z={3,4}; C(CL(impedance_magnitude(z),5,1e-6)); }
    T("impedance_phase"); { impedance_t z={1,0}; C(CL(impedance_phase_rad(z),0,1e-6)); }
    T("series_to_parallel"); { impedance_t zs={10,10},zp=impedance_series_to_parallel(zs); C(zp.resistance>10); }
    T("parallel_to_series"); { impedance_t zp={20,20},zs=impedance_parallel_to_series(zp); C(zs.resistance<20); }
    T("impedance_normalize"); { impedance_t z={100,50},zn=impedance_normalize(z,50); C(CL(zn.resistance,2,1e-6)&&CL(zn.reactance,1,1e-6)); }
    T("impedance_denormalize"); { impedance_t zn={2,1},z=impedance_denormalize(zn,50); C(CL(z.resistance,100,1e-6)); }
    T("q_series"); { impedance_t z={10,20}; C(CL(impedance_q_series(z),2,1e-6)); }
    T("reactance_inductive"); { double x=reactance_inductive(1e6,1e-6); C(CL(x,2*M_PI,1e-6)); }
    T("reactance_capacitive"); { double x=reactance_capacitive(1e6,1e-6); C(CL(x,-1/(2*M_PI),1e-6)); }
    T("conjugate_match"); { impedance_t zl={50,0},zs={50,0}; C(impedance_is_conjugate_matched(zl,zs,0.01)); }
    T("conjugate_match complex"); { impedance_t zl={50,-20},zs={50,20}; C(impedance_is_conjugate_matched(zl,zs,0.01)); }
    T("mismatch_efficiency matched"); { impedance_t zl={50,0},zs={50,0}; C(CL(mismatch_efficiency(zs,zl),1,1e-6)); }
    T("reflection_coefficient_general"); { impedance_t zl={100,0},zs={50,0}; complex_t g=reflection_coefficient_general(zl,zs); C(g.real>0); }
    T("impedance_is_inductive"); { impedance_t z={50,10}; C(impedance_is_inductive(z)); }
    T("impedance_is_capacitive"); { impedance_t z={50,-10}; C(impedance_is_capacitive(z)); }
    T("impedance_validate good"); { impedance_t z={50,0}; C(impedance_validate(z)); }
    T("impedance_validate bad"); { impedance_t z={-50,0}; C(!impedance_validate(z)); }

    printf("
=== %d/%d tests passed ===
", pass, run);
    return (pass==run)?0:1;
}
