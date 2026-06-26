/**
 * @file example_class_a_bias.c
 * @brief L6: Complete Class A RF amplifier bias design example
 *
 * Demonstrates end-to-end bias network design for a 2.4 GHz
 * Class A amplifier using a BJT, including stability verification.
 *
 * Application: WiFi 802.11b/g PA driver stage
 */
#include "bias_types.h"
#include "bias_network.h"
#include "stability_factors.h"
#include "thermal_analysis.h"
#include "measurement_circuit.h"
#include <stdio.h>
#include <math.h>

int main(void) {
    printf("=== Class A RF Amplifier Bias Design ===

");
    double Vcc = 12.0;
    double Ic_target = 0.02;  /* 20 mA */
    double Vce_target = 6.0;   /* Vcc/2 for Class A */
    double freq = 2.4e9;

    BJTModelParams bjt = bjt_model_init_default_small_signal();
    printf("Device: Si NPN BJT (beta=%.0f, Vbe=%.2fV)
", bjt.beta_f, bjt.vbe_on);

    BiasSpecifications spec = {0};
    spec.vcc = Vcc; spec.target_ic = Ic_target; spec.target_vce = Vce_target;
    spec.topology = BJT_BIAS_VOLTAGE_DIVIDER;
    spec.nominal_beta = bjt.beta_f;
    spec.vbe_typical = bjt.vbe_on;
    spec.stability_target = 0.05;

    BiasDesign design = design_bjt_bias_network(&spec, &bjt);
    printf("Bias Network (Voltage Divider):
");
    printf("  R1 = %.0f Ohm, R2 = %.0f Ohm
", design.network.r1, design.network.r2);
    printf("  Rc = %.0f Ohm, Re = %.1f Ohm
", design.network.rc, design.network.re);
    printf("  Ic = %.2f mA, Vce = %.2f V
", design.actual_ic*1000, design.actual_vce);
    printf("  Bias Stability S_beta = %.4f (stable: %s)
",
           design.stability.S_beta, design.stability.is_beta_stable ? "YES" : "NO");
    printf("  Power dissipation: %.3f W
", design.achieved_bias.power_diss);

    ThermalModel tm = thermal_model_init(200.0, 25.0, 150.0);
    double Tj = compute_junction_temperature(&tm, design.achieved_bias.power_diss);
    printf("
Thermal:
  Junction temp: %.1f C
", Tj);

    RFIsolation iso = design_rf_isolation(freq, 50.0, 500.0, 5.0);
    printf("
RF Isolation at %.1f GHz:
", freq/1e9);
    printf("  Choke: %.2f nH, Bypass: %.2f pF
",
           iso.choke_inductance*1e9, iso.bypass_capacitance*1e12);
    printf("  Isolation: %.1f dB
", iso.isolation_db);

    printf("
=== Design Complete ===
");
    return 0;
}
