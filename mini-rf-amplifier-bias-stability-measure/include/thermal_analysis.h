/**
 * @file thermal_analysis.h
 * @brief Thermal stability analysis for RF power amplifiers
 *
 * L1-L4: Thermal resistance models, junction temperature,
 * thermal runaway prediction, and heatsink design.
 *
 * @section L4 Fundamental Laws
 * - Fourier heat conduction: P = (Tj - Ta) / Rth_ja
 * - Thermal-electrical analogy: V <-> T, I <-> P, R <-> Rth
 *
 * @section course_mapping
 * - Michigan EECS 411: Microwave circuits - thermal design
 * - TU Munich: High-frequency engineering - PA thermal
 */
#ifndef THERMAL_ANALYSIS_H
#define THERMAL_ANALYSIS_H

#include "bias_types.h"
#include <stdbool.h>

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief Thermal equivalent circuit model
 *
 * L1: Thermal resistance Rth [K/W] or [degC/W].
 * Rth_ja = junction-to-ambient (total)
 * Rth_jc = junction-to-case
 * Rth_ca = case-to-ambient (depends on heatsink)
 * Rth_ja = Rth_jc + Rth_ca
 */
typedef struct {
    double rth_ja;        /**< Junction-to-ambient thermal resistance [K/W] */
    double rth_jc;        /**< Junction-to-case [K/W] */
    double rth_ca;        /**< Case-to-ambient (heatsink) [K/W] */
    double tjunction;     /**< Junction temperature [degC] */
    double tambient;      /**< Ambient temperature [degC] */
    double tcase;         /**< Case temperature [degC] */
    double power_diss;    /**< Power dissipation [W] */
    double tj_max;        /**< Maximum rated junction temp [degC] */
} ThermalModel;

/**
 * @brief Thermal runaway analysis result
 *
 * L2: Thermal runaway occurs when dPdiss/dTj > 1/Rth_ja
 * (positive feedback: more heat -> more current -> more heat).
 */
typedef struct {
    bool runaway_possible;       /**< True if thermal runaway can occur */
    double critical_current;     /**< Ic at which runaway begins [A] */
    double critical_temperature; /**< Tj at onset of runaway [degC] */
    double safety_margin;        /**< Safety margin: Tj_max - Tj_crit [degC] */
    double required_rth;         /**< Rth_ja needed to prevent runaway [K/W] */
} ThermalRunaway;

/**
 * @brief Heatsink specification
 *
 * L6: Heatsink selection based on required Rth_ca,
 * ambient temperature, and power dissipation.
 */
typedef struct {
    double rth_heatsink;    /**< Heatsink thermal resistance [K/W] */
    double airflow_m_s;     /**< Airflow for forced convection [m/s] */
    double fin_height_m;    /**< Fin height [m] */
    double fin_spacing_m;   /**< Fin spacing [m] */
    int n_fins;             /**< Number of fins */
    double volume_m3;       /**< Heatsink volume [m^3] */
    double estimated_rth;   /**< Estimated Rth from geometry [K/W] */
} HeatsinkSpec;

/** Thermal parameters for common package types */
typedef enum {
    PACKAGE_TO92 = 0,       /**< TO-92, Rth_ja ~ 200 K/W */
    PACKAGE_SOT23 = 1,      /**< SOT-23, Rth_ja ~ 350 K/W */
    PACKAGE_SOT89 = 2,      /**< SOT-89, Rth_ja ~ 100 K/W */
    PACKAGE_SOT223 = 3,     /**< SOT-223, Rth_ja ~ 60 K/W */
    PACKAGE_TO220 = 4,      /**< TO-220, Rth_jc ~ 2 K/W */
    PACKAGE_TO247 = 5,      /**< TO-247, Rth_jc ~ 1 K/W */
    PACKAGE_QFNW = 6,       /**< QFN with exposed pad */
    PACKAGE_COUNT = 7
} PackageType;

/* API */
ThermalModel thermal_model_init(double rth_ja, double tambient, double tj_max);
ThermalModel thermal_model_from_package(PackageType pkg, double heatsink_rth,
                                         double tambient, double tj_max);
double compute_junction_temperature(const ThermalModel *tm, double p_diss);
double compute_max_power_dissipation(const ThermalModel *tm);
double compute_required_heatsink_rth(double tj_max, double tambient,
                                      double p_diss, double rth_jc);
ThermalRunaway analyze_thermal_runaway(const BiasingPoint *bp,
                                        const BJTModelParams *bjt,
                                        double rth_ja,
                                        double initial_temp);
void thermal_model_update_dissipation(ThermalModel *tm, double p_diss);
HeatsinkSpec design_heatsink(double required_rth, double airflow_m_s);

/**
 * @brief Compute temperature-dependent Vbe
 * L2: Vbe(T) = Vbe(T0) + tcvbe * (T - T0)
 * For Si BJT: tcvbe ~ -2 mV/degC
 * @param vbe_nominal Vbe at nominal temperature [V]
 * @param t_nominal Nominal temperature [degC]
 * @param t_actual Actual temperature [degC]
 * @param tcvbe Temperature coefficient [V/degC]
 * @return Vbe at actual temperature [V]
 */
double compute_vbe_at_temperature(double vbe_nominal, double t_nominal,
                                   double t_actual, double tcvbe);

/**
 * @brief Compute temperature-dependent beta
 * L2: beta(T) = beta(T0) * (1 + tcbeta * (T - T0))
 * @param beta_nominal Beta at nominal temperature
 * @param t_nominal Nominal temperature [degC]
 * @param t_actual Actual temperature [degC]
 * @param tcbeta Normalized TC of beta [1/degC]
 * @return Beta at actual temperature
 */
double compute_beta_at_temperature(double beta_nominal, double t_nominal,
                                    double t_actual, double tcbeta);

#ifdef __cplusplus
}
#endif

#endif /* THERMAL_ANALYSIS_H */
