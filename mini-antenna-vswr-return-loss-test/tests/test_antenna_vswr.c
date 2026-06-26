#include "antenna_vswr.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <assert.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static int run = 0, pass = 0;
#define T(n) do { run++; printf("  %s... ", n); } while(0)
#define C(c) do { if(c) { printf("PASS\n"); pass++; } else { printf("FAIL\n"); } } while(0)
#define CL(a,b,eps) (fabs((a)-(b)) < (eps))

int main(void) {
    printf("=== VSWR / Return Loss Test Suite ===\n\n");
    T("complex_magnitude"); { complex_t c = {3,4}; C(CL(complex_magnitude(c),5,1e-10)); }
    T("complex_phase"); { complex_t c = {1,0}; C(CL(complex_phase_rad(c),0,1e-10)); }
    T("complex_multiply"); { complex_t a = {2,3}, b = {4,-1}; complex_t r = complex_multiply(a,b); C(CL(r.real,11,1e-10) && CL(r.imag,10,1e-10)); }
    T("complex_divide"); { complex_t a = {6,8}, b = {2,0}; complex_t r = complex_divide(a,b); C(CL(r.real,3,1e-10) && CL(r.imag,4,1e-10)); }
    T("reflection_coeff matched"); { complex_t zl = {50,0}; complex_t g = reflection_coefficient_from_impedance(zl,50); C(CL(complex_magnitude(g),0,1e-10)); }
    T("reflection_coeff short"); { complex_t zl = {0,0}; complex_t g = reflection_coefficient_from_impedance(zl,50); C(CL(g.real,-1,1e-10) && CL(g.imag,0,1e-10)); }
    T("reflection_coeff open"); { complex_t zl = {1e10,0}; complex_t g = reflection_coefficient_from_impedance(zl,50); C(CL(g.real,1,0.01)); }
    T("reflection_coeff 75->50"); { complex_t zl = {75,0}; complex_t g = reflection_coefficient_from_impedance(zl,50); C(CL(g.real,0.2,1e-10)); }
    T("vswr matched=1.0"); C(CL(vswr_from_reflection_coefficient(0.0), 1.0, 1e-10));
    T("vswr |G|=0.2 => 1.5"); C(CL(vswr_from_reflection_coefficient(0.2), 1.5, 1e-10));
    T("vswr |G|=0.333 => 2.0"); C(CL(vswr_from_reflection_coefficient(0.33333333333), 2.0, 1e-6));
    T("vswr |G|=1 => large"); C(vswr_from_reflection_coefficient(1.0) > 1e100);
    T("return_loss |G|=1 => 0dB"); C(CL(return_loss_db_from_reflection_coefficient(1.0), 0.0, 1e-10));
    T("return_loss |G|=0.1 => 20dB"); C(CL(return_loss_db_from_reflection_coefficient(0.1), 20.0, 1e-6));
    T("return_loss |G|=0.01 => 40dB"); C(CL(return_loss_db_from_reflection_coefficient(0.01), 40.0, 1e-6));
    T("|G| from VSWR=2.0"); C(CL(reflection_coefficient_from_vswr(2.0), 0.33333333333, 1e-6));
    T("mismatch_loss |G|=0"); C(CL(mismatch_loss_db(0.0), 0.0, 1e-10));
    T("mismatch_loss |G|=0.333"); C(CL(mismatch_loss_db(0.33333333333), 0.5115, 0.01));
    T("power_delivered |G|=0"); C(CL(power_delivered_ratio(0.0), 1.0, 1e-10));
    T("power_delivered |G|=0.333"); C(CL(power_delivered_ratio(0.33333333333), 0.8889, 0.001));
    T("vswr_measure matched"); { complex_t zl={50,0}; vswr_result_t r=vswr_measure(zl,50); C(CL(r.vswr,1,1e-10) && CL(r.power_delivered_ratio,1,1e-10) && r.return_loss_db>40); }
    T("vswr_measure 100->50"); { complex_t zl={100,0}; vswr_result_t r=vswr_measure(zl,50); C(CL(r.vswr,2,1e-6)); }
    T("standing_wave matched"); { complex_t g={0,0}; double v=standing_wave_voltage(g,2*M_PI,0.125,1); C(CL(v,1,1e-10)); }
    T("standing_wave short@load"); { complex_t g={-1,0}; double v=standing_wave_voltage(g,2*M_PI,0,1); C(CL(v,0,1e-10)); }
    T("standing_wave Vmax"); { complex_t g={-1,0}; standing_wave_t sw=standing_wave_analyze(g,2*M_PI,0.25,1); C(CL(sw.voltage_max,2,1e-10) && CL(sw.voltage_min,0,1e-10)); }
    T("vswr_sweep null callback"); { antenna_test_params_t p; p.characteristic_impedance=50; double f[]={100e6,200e6,300e6,400e6,500e6}; vswr_sweep_t s; s.num_points=5; s.frequencies_hz=f; s.vswr=calloc(5,8); s.return_loss_db=calloc(5,8); s.reflection_coeff=calloc(5,8); C(vswr_frequency_sweep(&p,&s,NULL,NULL)==-1); vswr_sweep_free(&s); }
    T("db conversions"); { C(CL(db20_to_linear(-10),0.316227766,1e-6)); C(CL(linear_to_db20(0.5),-6.0206,0.01)); }
    T("Z_from_standing_wave"); { complex_t z=impedance_from_standing_wave(1,0,2*M_PI,50); C(CL(z.real,50,1e-6) && CL(z.imag,0,1e-6)); }
    printf("\n=== %d/%d tests passed ===\n", pass, run);
    return (pass==run)?0:1;
}
