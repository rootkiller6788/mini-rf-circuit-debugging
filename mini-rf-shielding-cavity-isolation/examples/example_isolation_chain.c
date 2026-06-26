/**
 * @example example_isolation_chain.c
 * @brief RF isolation chain analysis example (L6/L7)
 *
 * Analyzes a receiver front-end isolation chain:
 * Antenna → Isolator → LNA → Bandpass Filter → Mixer
 * Computes cascaded noise figure, gain, and isolation.
 */

#include <stdio.h>
#include <math.h>
#include <string.h>
#include "rf_isolation.h"

int main(void)
{
    printf("=== RF Receiver Isolation Chain Analysis ===\n");
    printf("Chain: Antenna -> Isolator -> LNA -> BPF -> Mixer\n\n");

    double freq = 2.45e9;  /* WiFi band */

    /* Step 1: Characterize each stage */
    printf("Step 1 - Component Specifications:\n\n");

    /* Isolator: protects LNA from reflected power */
    isol_device_spec_t isolator;
    memset(&isolator, 0, sizeof(isolator));
    isolator.device_type = ISOL_DEVICE_ISOLATOR;
    isolator.technology = ISOL_TECH_FERRITE;
    isolator.freq_center_hz = 2.45e9;
    isolator.bandwidth_hz = 100e6;
    isolator.insertion_loss_db = 0.5;
    isolator.isolation_db = 20.0;
    isolator.return_loss_db = 18.0;
    isolator.impedance_ohm = 50.0;

    printf("  Isolator:\n");
    printf("    Insertion loss: %.1f dB\n", isolator.insertion_loss_db);
    printf("    Isolation: %.0f dB\n", isolator.isolation_db);
    printf("    Return loss: %.0f dB\n", isolator.return_loss_db);
    printf("\n");

    /* LNA */
    double lna_gain_db = 15.0;
    double lna_nf_db = 1.5;
    double lna_iip3_dbm = 5.0;
    double lna_rl_db = 15.0;

    printf("  LNA:\n");
    printf("    Gain: %.0f dB\n", lna_gain_db);
    printf("    Noise figure: %.1f dB\n", lna_nf_db);
    printf("    IIP3: %.0f dBm\n", lna_iip3_dbm);
    printf("    Return loss: %.0f dB\n", lna_rl_db);
    printf("\n");

    /* BPF: assume 2 dB insertion loss */
    double bpf_il_db = 2.0;
    double bpf_rl_db = 15.0;

    printf("  Bandpass Filter:\n");
    printf("    Insertion loss: %.1f dB\n", bpf_il_db);
    printf("    Return loss: %.0f dB\n", bpf_rl_db);
    printf("\n");

    /* Step 2: System noise figure */
    printf("Step 2 - System Noise Figure (Friis Formula):\n");

    /* F_total = F1 + (F2-1)/G1 + (F3-1)/(G1*G2) + ... */
    double f_iso = pow(10.0, 0.5 / 10.0);  /* 0.5 dB IL = NF */
    double f_lna = pow(10.0, 1.5 / 10.0);
    double f_bpf = pow(10.0, 2.0 / 10.0);

    double g_iso = 1.0 / f_iso;  /* Passive: G = 1/IL */
    double g_lna = pow(10.0, 15.0 / 10.0);

    double f_total = f_iso + (f_lna - 1.0) / g_iso +
                     (f_bpf - 1.0) / (g_iso * g_lna);

    double nf_total_db = 10.0 * log10(f_total);
    printf("  Cascaded NF: %.2f dB\n", nf_total_db);
    printf("  (LNA alone: %.1f dB, added by isolator: %.2f dB)\n",
           lna_nf_db, nf_total_db - lna_nf_db);
    printf("\n");

    /* Step 3: Isolation analysis */
    printf("Step 3 - Reverse Isolation:\n");

    /* Total reverse isolation from isolator + LNA reverse isolation */
    double isol_total = isolator.isolation_db + 25.0;  /* LNA typical reverse iso */
    printf("  Total reverse isolation: %.0f dB\n", isol_total);

    /* LO leakage to antenna */
    double lo_leakage = -10.0;  /* LO power at mixer = -10 dBm */
    double lo_at_antenna = lo_leakage - isol_total - lna_gain_db;
    printf("  LO leakage at antenna: %.0f dBm (from %.0f dBm at mixer)\n",
           lo_at_antenna, lo_leakage);
    printf("\n");

    /* Step 4: Intermodulation analysis */
    printf("Step 4 - Intermodulation Analysis:\n");

    /* Two interferers at -30 dBm each, spaced 10 MHz apart */
    double p_interferer = -30.0;
    double p_interferer_at_lna = p_interferer - 0.5;  /* After isolator loss */

    /* IM3 power: P_IM3 = 3*P_in - 2*IIP3 */
    double p_im3 = 3.0 * p_interferer_at_lna - 2.0 * lna_iip3_dbm;
    printf("  Interferer at LNA input: %.1f dBm\n", p_interferer_at_lna);
    printf("  IM3 product: %.0f dBm\n", p_im3);

    /* Check: is IM3 above noise floor? */
    double kT = -174.0;  /* dBm/Hz at 290K */
    double bw_noise = 10.0 * log10(20e6);  /* 20 MHz WiFi channel */
    double noise_floor = kT + bw_noise + nf_total_db;
    printf("  Noise floor (20 MHz BW): %.0f dBm\n", noise_floor);

    if (p_im3 > noise_floor) {
        printf("  ** IM3 above noise floor: potential desense **\n");
    } else {
        printf("  IM3 below noise floor: OK\n");
    }
    printf("\n");

    /* Step 5: Cascade VSWR */
    printf("Step 5 - Cascade VSWR Analysis:\n");

    isol_performance_t perf_iso;
    isol_performance_compute(&isolator, freq, &perf_iso);

    printf("  Isolator VSWR: %.2f:1 (port1), %.2f:1 (port2)\n",
           perf_iso.vswr_port1, perf_iso.vswr_port2);

    double gamma_iso = vswr_to_reflection_coeff(perf_iso.vswr_port2);
    double gamma_lna = vswr_to_reflection_coeff(
        return_loss_to_vswr(lna_rl_db));

    /* Interaction: the reflection between isolator and LNA */
    double interactive_vswr = reflection_coeff_to_vswr(
        gamma_iso * gamma_lna);
    printf("  Isolator-LNA interface interaction VSWR: %.2f:1\n",
           interactive_vswr);
    printf("\n");

    /* Step 6: PCB isolation */
    printf("Step 6 - PCB Trace Isolation:\n");

    double next_db, fext_db;
    isol_crosstalk_estimate(1.5, 25.0, freq, 4.3, &next_db, &fext_db);
    printf("  Trace spacing 1.5mm, length 25mm:\n");
    printf("    Near-end crosstalk: %.1f dB\n", next_db);
    printf("    Far-end crosstalk: %.1f dB\n", fext_db);

    /* Guard trace spacing */
    double guard_next, guard_fext;
    isol_crosstalk_estimate(3.0, 25.0, freq, 4.3, &guard_next, &guard_fext);
    printf("  With 3mm spacing (guard trace):\n");
    printf("    Near-end crosstalk: %.1f dB\n", guard_next);
    printf("    Far-end crosstalk: %.1f dB\n", guard_fext);
    printf("    Improvement: %.1f dB\n", guard_next - next_db);
    printf("\n");

    /* Summary */
    printf("=== System Performance Summary ===\n");
    printf("  Frequency: %.2f GHz (WiFi)\n", freq / 1e9);
    printf("  System NF: %.2f dB\n", nf_total_db);
    printf("  System gain: %.1f dB\n",
           lna_gain_db - 0.5 - 2.0);  /* G_lna - IL_iso - IL_bpf */
    printf("  Reverse isolation: %.0f dB\n", isol_total);
    printf("  Interferer tolerance: IM3 below noise floor\n");

    return 0;
}
