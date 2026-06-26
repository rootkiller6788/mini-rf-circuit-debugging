/**
 * @file example_thermal_comp.c
 * @brief L6: Temperature compensation design for RF PA bias
 *
 * Demonstrates thermal runaway analysis and temperature
 * compensation network design for reliable operation.
 *
 * Application: Tesla/SpaceX satellite LNA - wide temp range
 */
#include "bias_types.h"
#include "bias_network.h"
#include "thermal_analysis.h"
#include <stdio.h>
#include <math.h>

int main(void) {
    printf("=== Thermal Compensation Design ===

");
    BJTModelParams bjt = bjt_model_init_rf_power();
    printf("RF Power BJT: beta=%.0f, Vbe=%.3fV
", bjt.beta_f, bjt.vbe_on);

    BiasingPoint bp = bias_point_init_default(28.0, 0.5, DEVICE_BJT_NPN);
    printf("Q-point: Vce=%.1fV, Ic=%.2fA, Pdiss=%.1fW
",
           bp.vce, bp.ic, bp.power_diss);

    double rth_ja = 35.0;
    ThermalRunaway tr = analyze_thermal_runaway(&bp, &bjt, rth_ja, 25.0);
    printf("
Thermal Runaway Analysis:
");
    printf("  Runaway possible: %s
", tr.runaway_possible ? "YES - NEED HEATSINK" : "NO");
    printf("  Critical current: %.2f A
", tr.critical_current);
    printf("  Critical temperature: %.1f C
", tr.critical_temperature);
    printf("  Safety margin: %.1f C
", tr.safety_margin);
    printf("  Required Rth_ja: %.1f K/W
", tr.required_rth);

    HeatsinkSpec hs = design_heatsink(tr.required_rth, 1.0);
    printf("
Heatsink Design:
");
    printf("  Rth: %.1f K/W, Fins: %d
", hs.rth_heatsink, hs.n_fins);
    printf("  Volume estimate: %.1f cm^3
", hs.volume_m3 * 1e6);

    double T_cold = -40.0, T_hot = 85.0;
    TemperatureCoefficients tc = {0};
    tc.tcvbe = -2.0e-3; tc.tcbeta = 7.0e-3;
    BJTModelParams bjt_cold = bjt_model_update_for_temperature(&bjt, T_cold, &tc);
    BJTModelParams bjt_hot = bjt_model_update_for_temperature(&bjt, T_hot, &tc);
    printf("
Temperature Effects (SpaceX LEO thermal range):
");
    printf("  At %+.0f C: Vbe=%.3fV, beta=%.0f
", T_cold, bjt_cold.vbe_on, bjt_cold.beta_f);
    printf("  At %+.0f C: Vbe=%.3fV, beta=%.0f
", T_hot, bjt_hot.vbe_on, bjt_hot.beta_f);

    BJTBiasNetwork net = {0};
    net.topo = BJT_BIAS_VOLTAGE_DIVIDER;
    net.r1 = 10000.0; net.r2 = 2200.0; net.rc = 27.0; net.re = 2.2;
    TemperatureCompensation comp = design_temp_compensation(&net, &bjt, T_cold, T_hot, 10.0);
    printf("
Compensation: %d diode(s), accuracy %.1f%%
",
           comp.n_diodes, comp.compensation_accuracy);

    printf("
=== Thermal Design Complete ===
");
    return 0;
}
