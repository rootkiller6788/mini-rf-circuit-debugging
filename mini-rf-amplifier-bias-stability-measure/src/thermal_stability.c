#include "thermal_analysis.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>


ThermalModel thermal_model_init(double rth_ja, double tambient, double tj_max) {
    ThermalModel tm;
    memset(&tm, 0, sizeof(tm));
    tm.rth_ja = rth_ja;
    tm.rth_jc = rth_ja * 0.4;
    tm.rth_ca = rth_ja - tm.rth_jc;
    tm.tambient = tambient;
    tm.tjunction = tambient;
    tm.tcase = tambient;
    tm.power_diss = 0.0;
    tm.tj_max = tj_max;
    return tm;
}

ThermalModel thermal_model_from_package(PackageType pkg, double heatsink_rth,
                                         double tambient, double tj_max) {
    ThermalModel tm;
    memset(&tm, 0, sizeof(tm));
    double rth_jc_default[] = {200.0, 350.0, 100.0, 60.0, 2.0, 1.0, 15.0};
    tm.rth_jc = rth_jc_default[pkg];
    tm.rth_ca = heatsink_rth;
    tm.rth_ja = tm.rth_jc + tm.rth_ca;
    tm.tambient = tambient;
    tm.tjunction = tambient;
    tm.tcase = tambient;
    tm.power_diss = 0.0;
    tm.tj_max = tj_max;
    return tm;
}

double compute_junction_temperature(const ThermalModel *tm, double p_diss) {
    if (!tm) return 0.0;
    return tm->tambient + p_diss * tm->rth_ja;
}

double compute_max_power_dissipation(const ThermalModel *tm) {
    if (!tm || tm->rth_ja <= 0.0) return 0.0;
    return (tm->tj_max - tm->tambient) / tm->rth_ja;
}

double compute_required_heatsink_rth(double tj_max, double tambient,
                                      double p_diss, double rth_jc) {
    if (p_diss <= 0.0) return 1e6;
    double rth_total = (tj_max - tambient) / p_diss;
    double rth_heatsink = rth_total - rth_jc;
    return rth_heatsink > 0.0 ? rth_heatsink : 0.0;
}

void thermal_model_update_dissipation(ThermalModel *tm, double p_diss) {
    if (!tm) return;
    tm->power_diss = p_diss;
    tm->tjunction = compute_junction_temperature(tm, p_diss);
    tm->tcase = tm->tjunction - p_diss * tm->rth_jc;
}

ThermalRunaway analyze_thermal_runaway(const BiasingPoint *bp,
                                        const BJTModelParams *bjt,
                                        double rth_ja,
                                        double initial_temp) {
    ThermalRunaway tr;
    memset(&tr, 0, sizeof(tr));
    if (!bp || !bjt) return tr;

    double Vt = 1.380649e-23 * (initial_temp + 273.15) / 1.602176e-19;
    double tcvbe = -2.0e-3;
    double tcbeta_norm = 7.0e-3;

    /* Thermal runaway condition: dP/dT > 1/Rth_ja
       where P = Vce * Ic and Ic increases with T */
    double ic0 = bp->ic;
    double vce = bp->vce;
    double dIc_dT = ic0 * (tcbeta_norm - tcvbe / Vt);
    double dP_dT = vce * dIc_dT;

    if (dP_dT > 1.0 / rth_ja) {
        tr.runaway_possible = true;
        tr.critical_current = (1.0 / (rth_ja * vce * tcbeta_norm)) + ic0;
        tr.critical_temperature = initial_temp +
            (tr.critical_current - ic0) / dIc_dT;
        tr.safety_margin = bjt->tnom_nominal + 150.0 - tr.critical_temperature;
        tr.required_rth = 1.0 / (vce * dIc_dT);
    } else {
        tr.runaway_possible = false;
        tr.critical_current = 0.0;
        tr.critical_temperature = 0.0;
        tr.safety_margin = 200.0;
        tr.required_rth = rth_ja;
    }
    return tr;
}

HeatsinkSpec design_heatsink(double required_rth, double airflow_m_s) {
    HeatsinkSpec hs;
    memset(&hs, 0, sizeof(hs));
    hs.rth_heatsink = required_rth;
    hs.airflow_m_s = airflow_m_s;
    /* Simple plate-fin heatsink model */
    double vol_factor = 1.0 / (required_rth * (1.0 + airflow_m_s * 5.0));
    hs.volume_m3 = vol_factor * 1e-4;
    hs.fin_height_m = 0.02;
    hs.fin_spacing_m = 0.002;
    hs.n_fins = (int)(0.05 / hs.fin_spacing_m);
    hs.estimated_rth = required_rth;
    return hs;
}

double compute_vbe_at_temperature(double vbe_nom, double t_nom,
                                   double t_actual, double tcvbe) {
    return vbe_nom + tcvbe * (t_actual - t_nom);
}

double compute_beta_at_temperature(double beta_nom, double t_nom,
                                    double t_actual, double tcbeta) {
    return beta_nom * (1.0 + tcbeta * (t_actual - t_nom));
}

/* ============================================================================
 * L2: Extended thermal analysis functions
 * ============================================================================ */

/**
 * @brief Compute transient junction temperature rise
 *
 * L3: Thermal impedance Zth(t) = Rth * (1 - exp(-t/tau))
 * where tau = Rth * Cth (thermal time constant).
 *
 * For pulsed operation, peak Tj can significantly exceed
 * average due to thermal transients.
 */
double compute_transient_junction_temp(const ThermalModel *tm,
                                        double p_diss,
                                        double time_s,
                                        double cth_thermal_cap) {
    if (!tm || cth_thermal_cap <= 0.0) return tm->tambient;
    double tau = tm->rth_ja * cth_thermal_cap;
    double zth = tm->rth_ja * (1.0 - exp(-time_s / tau));
    return tm->tambient + p_diss * zth;
}

/**
 * @brief Compute thermal capacitance from material properties
 *
 * L3: Cth = mass * specific_heat_capacity
 * For silicon: cp ~ 700 J/(kg*K), density ~ 2330 kg/m^3
 */
double compute_thermal_capacitance(double mass_kg,
                                    double specific_heat_j_per_kgK) {
    return mass_kg * specific_heat_j_per_kgK;
}

/**
 * @brief Compute required airflow for forced convection cooling
 *
 * L7: For heatsink with known Rth vs airflow curve:
 * Rth(airflow) = Rth_natural * (1 - efficiency * sqrt(airflow))
 *
 * Application: Detroit automotive under-hood electronics
 * require forced air cooling with Rth_ja < 20 K/W.
 */
double compute_required_airflow(double rth_target, double rth_natural,
                                 double efficiency_factor) {
    if (rth_target >= rth_natural) return 0.0;
    double ratio = 1.0 - rth_target / rth_natural;
    if (ratio <= 0.0) return 0.0;
    double airflow = ratio / efficiency_factor;
    return airflow * airflow;
}

/**
 * @brief Compute temperature rise due to self-heating
 *
 * L2: Delta_T = P_diss * Rth_ja
 * For a typical SOT-89 packaged RF transistor:
 * Rth_ja ~ 100 K/W, P_diss = 0.5W -> Delta_T = 50 K
 */
double compute_self_heating_rise(double p_diss, double rth_ja) {
    return p_diss * rth_ja;
}

/**
 * @brief Check if heatsink is adequate for given power
 *
 * L6: Verifies Tj < Tj_max under worst-case conditions
 * (max power, max ambient temperature).
 *
 * Safety margin of 25% recommended for production designs.
 */
bool is_heatsink_adequate(const ThermalModel *tm, double p_diss,
                           double safety_margin_percent) {
    if (!tm) return false;
    double tj = compute_junction_temperature(tm, p_diss);
    double tj_allowed = tm->tj_max * (1.0 - safety_margin_percent / 100.0);
    return tj <= tj_allowed;
}

/**
 * @brief Compute parallel thermal resistance
 *
 * L3: For multiple heat paths in parallel:
 * 1/Rth_total = 1/Rth1 + 1/Rth2 + ...
 *
 * Example: device can dissipate heat through PCB and heatsink.
 */
double compute_parallel_thermal_resistance(const double *rth_values,
                                            int n_paths) {
    if (n_paths <= 0) return 1e30;
    double inv_sum = 0.0;
    for (int i = 0; i < n_paths; i++) {
        if (rth_values[i] > 0.0) inv_sum += 1.0 / rth_values[i];
    }
    if (inv_sum <= 0.0) return 1e30;
    return 1.0 / inv_sum;
}

/**
 * @brief Compute temperature-dependent thermal conductivity
 *
 * L3: For silicon: k(T) = k_300K * (300/T)^1.3
 * For copper: k ~ 400 W/(m*K) nearly constant
 *
 * Reference: NASA thermal design handbook for spacecraft.
 */
double compute_temperature_dependent_conductivity(double k_300K,
                                                   double temperature_K,
                                                   double exponent) {
    if (temperature_K <= 0.0) return k_300K;
    return k_300K * pow(300.0 / temperature_K, exponent);
}

/**
 * @brief Compute maximum safe power for pulsed operation
 *
 * L7: For pulsed radar/communication (e.g., F-35 AESA radar):
 * P_max_pulsed = P_max_CW / sqrt(duty_cycle)
 *
 * Thermal averaging allows higher peak power when duty cycle < 1.
 */
double compute_pulsed_power_max(double p_max_cw, double duty_cycle) {
    if (duty_cycle <= 0.0 || duty_cycle > 1.0) return p_max_cw;
    return p_max_cw / sqrt(duty_cycle);
}

/**
 * @brief Estimate junction temperature from case temperature
 *
 * L2: Tj = Tc + P_diss * Rth_jc
 * Case temperature is measurable (thermocouple on package).
 */
double compute_tj_from_tcase(double tcase, double p_diss, double rth_jc) {
    return tcase + p_diss * rth_jc;
}

/**
 * @brief Compute package thermal resistance from geometry
 *
 * L2: Rth_jc = thickness / (conductivity * area)
 * For TO-220: Cu tab ~ 1mm thick, ~1 cm^2 area -> Rth_jc ~ 2 K/W
 */
double compute_package_rth_jc(double thickness_m,
                               double conductivity_W_per_mK,
                               double area_m2) {
    if (conductivity_W_per_mK <= 0.0 || area_m2 <= 0.0) return 100.0;
    return thickness_m / (conductivity_W_per_mK * area_m2);
}

/**
 * @brief Compute ambient temperature de-rating factor
 *
 * L6: Maximum power dissipation must be de-rated for
 * high ambient temperature:
 * P_max(Ta) = P_max_25C * (Tj_max - Ta) / (Tj_max - 25)
 *
 * Critical for automotive (up to 125 degC ambient) and
 * downhole oil exploration (up to 200 degC).
 */
double compute_derating_factor(double tambient, double tj_max,
                                double p_max_25C) {
    if (tj_max <= 25.0) return 1.0;
    if (tambient >= tj_max) return 0.0;
    return p_max_25C * (tj_max - tambient) / (tj_max - 25.0);
}

/**
 * @brief Compute thermal time constant
 *
 * L3: tau_th = Rth * Cth
 * Typical values: 1-100 ms for small packages, seconds for large heatsinks.
 */
double compute_thermal_time_constant(double rth, double cth) {
    if (cth <= 0.0) return 0.0;
    return rth * cth;
}

/**
 * @brief Estimate maximum die temperature for reliability
 *
 * L7: MIL-STD-883 specifies max junction temp for various
 * reliability grades. Commercial: 85C, Industrial: 100C,
 * Automotive: 125C, Military: 150C, Space: 125C (derated).
 */
double max_die_temp_for_grade(int reliability_grade) {
    switch (reliability_grade) {
        case 0: return 85.0;   /* Commercial */
        case 1: return 100.0;  /* Industrial */
        case 2: return 125.0;  /* Automotive */
        case 3: return 150.0;  /* Military */
        case 4: return 125.0;  /* Space (derated for radiation) */
        default: return 85.0;
    }
}
