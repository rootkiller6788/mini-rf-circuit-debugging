#include "transmission_line.h"
#include "antenna_vswr.h"
#include "impedance.h"
#include <math.h>
#include <stdlib.h>
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

double coax_characteristic_impedance(const tl_coax_geometry_t *geo) {
    if (geo->inner_radius_m <= 0.0 || geo->outer_radius_m <= geo->inner_radius_m)
        return -1.0;
    return (60.0 / sqrt(geo->relative_permittivity))
           * log(geo->outer_radius_m / geo->inner_radius_m);
}

double microstrip_effective_permittivity(double er, double w, double h) {
    if (h <= 0.0) return er;
    double ratio __attribute__((unused)) = w / h;
    double ee = (er + 1.0) / 2.0 + (er - 1.0) / 2.0 * 1.0 / sqrt(1.0 + 12.0 * h / w);
    return ee;
}

double microstrip_characteristic_impedance(const tl_microstrip_geometry_t *geo) {
    double w = geo->width_m, h = geo->height_m;
    if (h <= 0.0 || w <= 0.0) return -1.0;
    double er_eff = microstrip_effective_permittivity(
        geo->relative_permittivity, w, h);
    double ratio __attribute__((unused)) = w / h;
    if (ratio <= 1.0) {
        return (60.0 / sqrt(er_eff)) * log(8.0 * h / w + w / (4.0 * h));
    } else {
        return (120.0 * M_PI / sqrt(er_eff))
               / (ratio + 1.393 + 0.667 * log(ratio + 1.444));
    }
}

void tl_compute_propagation_constant(const tl_distributed_params_t *params,
                                      double f, double *alpha, double *beta) {
    double w = 2.0 * M_PI * f;
    double R = params->r_per_m, L = params->l_per_m;
    double G = params->g_per_m, C = params->c_per_m;
    double real_part = R * G - w * w * L * C;
    double imag_part = w * (R * C + G * L);
    double mag = sqrt(real_part * real_part + imag_part * imag_part);
    *alpha = sqrt((mag + real_part) / 2.0);
    *beta = sqrt((mag - real_part) / 2.0);
    if (R < 1e-6 && G < 1e-6) {
        *alpha = R / (2.0 * sqrt(L / C)) + G * sqrt(L / C) / 2.0;
        *beta = w * sqrt(L * C);
    }
}

transmission_line_t tl_init_from_params(const tl_distributed_params_t *p, double f) {
    transmission_line_t tl;
    tl.type = TL_COAXIAL;
    tl.params = *p;
    tl.reference_frequency_hz = f;
    double alpha, beta;
    tl_compute_propagation_constant(p, f, &alpha, &beta);
    tl.propagation_constant_real = alpha;
    tl.propagation_constant_imag = beta;
    double w = 2.0 * M_PI * f;
    double R = p->r_per_m, L = p->l_per_m, G = p->g_per_m, C = p->c_per_m;
    double z0_real __attribute__((unused)) = sqrt((R * R + w * w * L * L) / (G * G + w * w * C * C));
    tl.characteristic_impedance = sqrt(L / C);
    tl.phase_velocity_ms = w / beta;
    tl.wavelength_m = tl.phase_velocity_ms / f;
    return tl;
}

transmission_line_t tl_init_coax(const tl_coax_geometry_t *geo, double f) {
    transmission_line_t tl;
    tl.type = TL_COAXIAL;
    tl.reference_frequency_hz = f;
    double z0 = coax_characteristic_impedance(geo);
    tl.characteristic_impedance = z0;
    tl.params.r_per_m = 0.0;
    tl.params.g_per_m = 0.0;
    double er = geo->relative_permittivity;
    double mu0 = 4.0 * M_PI * 1e-7;
    double eps0 = 8.854187817e-12;
    tl.params.l_per_m = mu0 * log(geo->outer_radius_m / geo->inner_radius_m) / (2.0 * M_PI);
    tl.params.c_per_m = 2.0 * M_PI * eps0 * er / log(geo->outer_radius_m / geo->inner_radius_m);
    double vp = 1.0 / sqrt(tl.params.l_per_m * tl.params.c_per_m);
    tl.phase_velocity_ms = vp;
    tl.propagation_constant_imag = 2.0 * M_PI * f / vp;
    tl.propagation_constant_real = 0.0;
    tl.wavelength_m = vp / f;
    return tl;
}

transmission_line_t tl_init_microstrip(const tl_microstrip_geometry_t *geo, double f) {
    transmission_line_t tl;
    tl.type = TL_MICROSTRIP;
    tl.reference_frequency_hz = f;
    double z0 = microstrip_characteristic_impedance(geo);
    tl.characteristic_impedance = z0;
    double er = geo->relative_permittivity;
    double er_eff = microstrip_effective_permittivity(er, geo->width_m, geo->height_m);
    double c = 299792458.0;
    double vp = c / sqrt(er_eff);
    tl.phase_velocity_ms = vp;
    tl.propagation_constant_imag = 2.0 * M_PI * f / vp;
    tl.propagation_constant_real = 0.0;
    tl.wavelength_m = vp / f;
    tl.params.r_per_m = 0.0;
    tl.params.g_per_m = 0.0;
    tl.params.l_per_m = z0 / vp;
    tl.params.c_per_m = 1.0 / (z0 * vp);
    return tl;
}

impedance_t tl_input_impedance(const transmission_line_t *tl,
                                impedance_t z_load, double distance_m) {
    double beta = tl->propagation_constant_imag;
    double z0 = tl->characteristic_impedance;
    double rl = z_load.resistance, xl = z_load.reactance;
    double tan_bl = tan(beta * distance_m);
    double num_r = rl * (1.0 - xl / z0 * tan_bl + rl * tan_bl * tan_bl / z0);
    double num_i = (xl + z0 * tan_bl) * (1.0 - xl / z0 * tan_bl)
                   - rl * rl * tan_bl / z0;
    double den_r = (1.0 - xl / z0 * tan_bl) * (1.0 - xl / z0 * tan_bl)
                   + (rl * tan_bl / z0) * (rl * tan_bl / z0);
    double den = den_r;
    impedance_t z_in;
    z_in.resistance = z0 * num_r / den;
    z_in.reactance = z0 * num_i / den;
    return z_in;
}

complex_t tl_reflection_at_distance(const transmission_line_t *tl,
                                     complex_t gamma_load, double distance_m) {
    double beta = tl->propagation_constant_imag;
    double alpha = tl->propagation_constant_real;
    double angle = -2.0 * beta * distance_m;
    double attenuation = exp(-2.0 * alpha * distance_m);
    complex_t result;
    result.real = attenuation * (gamma_load.real * cos(angle) - gamma_load.imag * sin(angle));
    result.imag = attenuation * (gamma_load.real * sin(angle) + gamma_load.imag * cos(angle));
    return result;
}

double tl_vswr(const transmission_line_t *tl, complex_t gamma_load) { (void)tl;
    double gm = complex_magnitude(gamma_load);
    return vswr_from_reflection_coefficient(gm);
}

tl_analysis_result_t tl_analyze(const transmission_line_t *tl,
                                 impedance_t z_load, double line_length_m) {
    tl_analysis_result_t result;
    complex_t z_lc = {z_load.resistance, z_load.reactance};
    result.reflection_at_load = reflection_coefficient_from_impedance(
        z_lc, tl->characteristic_impedance);
    result.vswr = tl_vswr(tl, result.reflection_at_load);
    result.z_in = tl_input_impedance(tl, z_load, line_length_m);
    result.reflection_at_input = tl_reflection_at_distance(
        tl, result.reflection_at_load, line_length_m);
    result.power_loss_db = tl_loss_db(tl, line_length_m);
    return result;
}

double tl_quarter_wave_z0(double z_in, double z_out) {
    return sqrt(z_in * z_out);
}

double tl_impedance_transformation_ratio(double z_load_norm, double beta_l) {
    double tan_bl = tan(beta_l);
    double num = z_load_norm * z_load_norm + tan_bl * tan_bl;
    double den = 1.0 + z_load_norm * z_load_norm * tan_bl * tan_bl;
    return num / den;
}

double tl_impedance_period_m(const transmission_line_t *tl) {
    return tl->wavelength_m / 2.0;
}

double tl_loss_db(const transmission_line_t *tl, double length_m) {
    return 8.685889638 * tl->propagation_constant_real * length_m;
}

double tl_wavelength(const transmission_line_t *tl) {
    return tl->wavelength_m;
}

double tl_phase_velocity(const transmission_line_t *tl) {
    return tl->phase_velocity_ms;
}


/* Transmission line additional utilities */

double tl_velocity_factor(const transmission_line_t *tl) {
    return tl->phase_velocity_ms / 299792458.0;
}

double tl_electrical_length_deg(const transmission_line_t *tl, double physical_length_m) {
    return 360.0 * physical_length_m / tl->wavelength_m;
}

double tl_physical_length_from_electrical(const transmission_line_t *tl, double electrical_deg) {
    return electrical_deg / 360.0 * tl->wavelength_m;
}

int tl_is_low_loss(const transmission_line_t *tl) {
    double alpha = tl->propagation_constant_real;
    double beta = tl->propagation_constant_imag;
    return (alpha < beta * 0.01) ? 1 : 0;
}

double tl_alpha_db_per_meter(const transmission_line_t *tl) {
    return 8.685889638 * tl->propagation_constant_real;
}

double tl_effective_dielectric_constant(const transmission_line_t *tl) {
    double vp = tl->phase_velocity_ms;
    double c = 299792458.0;
    return (c * c) / (vp * vp);
}

impedance_t tl_short_circuit_impedance(const transmission_line_t *tl, double distance_m) {
    impedance_t z_short = {0.0, 0.0};
    return tl_input_impedance(tl, z_short, distance_m);
}

impedance_t tl_open_circuit_impedance(const transmission_line_t *tl, double distance_m) {
    impedance_t z_open = {1e15, 0.0};
    return tl_input_impedance(tl, z_open, distance_m);
}

double tl_quarter_wave_length(const transmission_line_t *tl) {
    return tl->wavelength_m / 4.0;
}

double tl_resonant_frequency(const transmission_line_t *tl, double physical_length_m, int mode) {
    double vp = tl->phase_velocity_ms;
    return vp * (mode + 1) / (2.0 * physical_length_m);
}

double tl_impedance_at_frequency(const transmission_line_t *tl, impedance_t z_load,
                                  double distance_m, double freq_hz) {
    transmission_line_t tl_at_f = *tl;
    tl_at_f.reference_frequency_hz = freq_hz;
    double vp = tl->phase_velocity_ms;
    tl_at_f.propagation_constant_imag = 2.0 * M_PI * freq_hz / vp;
    tl_at_f.wavelength_m = vp / freq_hz;
    impedance_t z_in = tl_input_impedance(&tl_at_f, z_load, distance_m);
    return impedance_magnitude(z_in);
}

double coax_cutoff_frequency(const tl_coax_geometry_t *geo) {
    double a = geo->inner_radius_m;
    double b = geo->outer_radius_m;
    double er = geo->relative_permittivity;
    double c = 299792458.0;
    return 1.8412 * c / (M_PI * (a + b) * sqrt(er));
}

int tl_validate_geometry(const tl_coax_geometry_t *geo) {
    if (!geo) return 0;
    if (geo->inner_radius_m <= 0.0) return 0;
    if (geo->outer_radius_m <= geo->inner_radius_m) return 0;
    if (geo->relative_permittivity < 1.0) return 0;
    return 1;
}

int tl_validate_microstrip(const tl_microstrip_geometry_t *geo) {
    if (!geo) return 0;
    if (geo->width_m <= 0.0 || geo->height_m <= 0.0) return 0;
    if (geo->relative_permittivity < 1.0) return 0;
    return 1;
}
