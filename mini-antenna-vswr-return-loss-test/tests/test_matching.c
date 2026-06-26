#include "matching_network.h"
#include "impedance.h"
#include "antenna_vswr.h"
#include <math.h>
#include <stdio.h>
#include <assert.h>

static int run=0,pass=0;
#define T(n) do{run++;printf("  %s... ",n);}
#define C(c) do{if(c){printf("PASS
");pass++;}else{printf("FAIL
");}}while(0)
#define CL(a,b,e)(fabs((a)-(b))<(e))

int main(void){
    printf("=== Matching Network Test Suite ===

");

    T("L-network design 50->25"); {
        impedance_t zl={25,0},zs={50,0};
        l_network_t ln=l_network_design(zl,zs,1e9,0);
        C(ln.q_network>0&&ln.shunt_on_source_side==0);
    }
    T("L-network design 50->100"); {
        impedance_t zl={100,0},zs={50,0};
        l_network_t ln=l_network_design(zl,zs,1e9,0);
        C(ln.q_network>0&&ln.shunt_on_source_side==1);
    }
    T("L-network highpass"); {
        impedance_t zl={25,0},zs={50,0};
        l_network_t ln=l_network_design(zl,zs,1e9,1);
        C(ln.series_element.is_inductor==0);
    }
    T("Pi-network design"); {
        impedance_t zl={25,0},zs={50,0};
        pi_network_t pn=pi_network_design(zl,zs,1e9,2.0);
        C(pn.q_network>0&&pn.bw_percent>0);
    }
    T("T-network design"); {
        impedance_t zl={25,0},zs={50,0};
        t_network_t tn=t_network_design(zl,zs,1e9,2.0);
        C(tn.q_network>0);
    }
    T("single_stub_design shunt"); {
        impedance_t zl={50,0};
        stub_matching_t sm=single_stub_design(zl,50,1e9,1,1);
        C(sm.line_length_m>=0);
    }
    T("quarter_wave_design"); {
        quarter_wave_t qw=quarter_wave_design(50,100,1e9,0.7);
        C(CL(qw.z0_transformer,70.710678,1e-3)&&qw.length_m>0);
    }
    T("chebyshev_transformer_design"); {
        chebyshev_transformer_t ct=chebyshev_transformer_design(50,100,1e9,0.5,0.1,3);
        C(ct.num_sections==3&&ct.z0_sections!=NULL);
        chebyshev_transformer_free(&ct);
    }
    T("l_network_input_impedance matched"); {
        impedance_t zl={50,0},zs={50,0};
        l_network_t ln=l_network_design(zl,zs,1e9,0);
        impedance_t zin=l_network_input_impedance(&ln,zl);
        C(zin.resistance>0);
    }
    T("l_network_vswr_at_freq"); {
        impedance_t zl={25,0},zs={50,0};
        l_network_t ln=l_network_design(zl,zs,1e9,0);
        double v=l_network_vswr_at_freq(&ln,zl,1e9);
        C(v>=1.0);
    }
    T("l_network_bandwidth"); {
        impedance_t zl={25,0},zs={50,0};
        l_network_t ln=l_network_design(zl,zs,1e9,0);
        double bw=l_network_bandwidth(&ln,2.0);
        C(bw>0&&bw<100);
    }
    T("matching_network_loss_db"); {
        impedance_t zl={25,0},zs={50,0};
        l_network_t ln=l_network_design(zl,zs,1e9,0);
        double loss=matching_network_loss_db(&ln,1e9);
        C(loss>=0);
    }
    T("monte_carlo analysis"); {
        impedance_t zl={25,0},zs={50,0};
        l_network_t ln=l_network_design(zl,zs,1e9,0);
        double mean,worst,std;
        int r=l_network_monte_carlo(&ln,zl,1e9,5.0,100,&mean,&worst,&std);
        C(r==0&&mean>=1.0&&worst>=mean);
    }
    T("matching_network_efficiency"); {
        impedance_t zl={25,0},zs={50,0};
        l_network_t ln=l_network_design(zl,zs,1e9,0);
        double eff=matching_network_efficiency(&ln,1e9);
        C(eff>0&&eff<=1.0);
    }

    printf("
=== %d/%d tests passed ===
", pass, run);
    return (pass==run)?0:1;
}
