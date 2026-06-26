/**
 * @file    sdr_sync.c
 * @brief   SDR Synchronization Algorithms (L5/L6)
 *
 * Implements preamble detection, Schmidl-Cox frame synchronization,
 * frequency offset estimation (CP-based, pilot-based), channel
 * equalization (Zero-Forcing, MMSE), and pilot-based phase tracking.
 *
 * These are the fundamental synchronization blocks for OFDM and
 * single-carrier SDR receivers.
 *
 * Reference:
 * - Schmidl & Cox "Robust Frequency and Timing Synchronization for OFDM"
 *   IEEE Trans. Communications (1997)
 * - Proakis & Salehi (2008) Ch. 6 - Synchronization
 * - van de Beek et al. "ML Estimation of Time and Frequency Offset in OFDM"
 *   IEEE Trans. SP (1997)
 */
#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <math.h>
#include "sdr_defs.h"

/*============================================================================
 * L6: Preamble Correlation (Matched Filter Detector)
 *
 * Cross-correlates the received signal with a known preamble sequence
 * to detect the start of a burst/packet.
 *
 * The correlation peak indicates the preamble position.
 * Threshold-based detection with normalized correlation metric.
 *
 * M = max_n | sum_k r[n+k] * conj(p[k]) |^2 / (sum_k |r[n+k]|^2)
 *
 * Reference: Proakis & Salehi (2008) Section 6.1
 * Complexity: O(N * len) for N samples and preamble length len
 *============================================================================*/
int preamble_correlate(const iq_sample_t *signal, size_t sig_len,
                       const iq_sample_t *preamble, size_t pre_len,
                       double threshold, size_t *peak_pos, double *peak_val) {
    if (!signal || !preamble || sig_len < pre_len) return -1;

    /* Compute preamble energy (constant, compute once) */
    double pre_energy = 0.0;
    for (size_t k = 0; k < pre_len; k++)
        pre_energy += preamble[k].i * preamble[k].i +
                      preamble[k].q * preamble[k].q;

    double max_corr = 0.0;
    size_t max_pos = 0;

    for (size_t n = 0; n <= sig_len - pre_len; n++) {
        /* Cross-correlation at lag n */
        double corr_i = 0.0, corr_q = 0.0;
        double sig_energy = 0.0;

        for (size_t k = 0; k < pre_len; k++) {
            corr_i += signal[n + k].i * preamble[k].i +
                      signal[n + k].q * preamble[k].q;
            corr_q += signal[n + k].q * preamble[k].i -
                      signal[n + k].i * preamble[k].q;
            sig_energy += signal[n + k].i * signal[n + k].i +
                          signal[n + k].q * signal[n + k].q;
        }

        /* Normalized correlation magnitude */
        double corr_mag_sq = corr_i * corr_i + corr_q * corr_q;
        double normalized = corr_mag_sq / (sig_energy * pre_energy + 1e-15);

        if (normalized > max_corr) {
            max_corr = normalized;
            max_pos = n;
        }
    }

    if (peak_pos) *peak_pos = max_pos;
    if (peak_val) *peak_val = max_corr;

    return (max_corr >= threshold) ? 0 : -2;
}

/*============================================================================
 * L6: Schmidl-Cox Frame Detection (Coarse Timing)
 *
 * Uses a training symbol with two identical halves in the time domain.
 * The autocorrelation of the first half with the second half gives
 * a timing metric that is robust to frequency offset.
 *
 * Metric: M[n] = |P[n]|^2 / (R[n])^2
 *   where P[n] = sum_{k=0}^{L-1} r[n+k] * conj(r[n+k+L])
 *         R[n] = sum_{k=0}^{L-1} |r[n+k+L]|^2
 *
 * L = half the training symbol length (typically FFT size / 2).
 *
 * Reference: Schmidl & Cox, IEEE TCOM (1997)
 * Complexity: O(N * L)
 *============================================================================*/
int schmidl_cox_detect(const iq_sample_t *signal, size_t sig_len,
                       int half_len, double threshold,
                       size_t *frame_start, double *metric_out) {
    if (!signal || sig_len < (size_t)(2 * half_len)) return -1;

    double max_metric = 0.0;
    size_t max_pos = 0;
    double *metrics = (double *)malloc(sig_len * sizeof(double));
    if (!metrics) return -1;

    for (size_t n = 0; n <= sig_len - 2 * half_len; n++) {
        /* P[n]: cross-correlation between halves */
        double P_i = 0.0, P_q = 0.0;
        double R = 0.0;

        for (int k = 0; k < half_len; k++) {
            /* r[n+k] * conj(r[n+k+L]) */
            P_i += signal[n + k].i * signal[n + k + half_len].i +
                   signal[n + k].q * signal[n + k + half_len].q;
            P_q += signal[n + k].q * signal[n + k + half_len].i -
                   signal[n + k].i * signal[n + k + half_len].q;
            /* Energy of second half */
            R += signal[n + k + half_len].i * signal[n + k + half_len].i +
                 signal[n + k + half_len].q * signal[n + k + half_len].q;
        }

        double P_mag_sq = P_i * P_i + P_q * P_q;
        double metric = P_mag_sq / (R * R + 1e-15);
        metrics[n] = metric;

        if (metric > max_metric) {
            max_metric = metric;
            max_pos = n;
        }
    }

    /* Find plateau: the metric stays high for the CP length */
    if (frame_start) *frame_start = max_pos;
    if (metric_out) *metric_out = max_metric;
    free(metrics);

    return (max_metric >= threshold) ? 0 : -2;
}

/*============================================================================
 * L6: Schmidl-Cox Fine Frequency Offset Estimation
 *
 * The phase difference between the two halves of the training symbol
 * gives the fractional frequency offset:
 *
 *   delta_f = (1/(pi * T)) * angle(P[peak])
 *
 * where T = half_len / fs is the time between the two halves.
 *
 * Estimate range: +/- fs / (2 * half_len)
 *
 * Reference: Schmidl & Cox (1997) Section III
 *============================================================================*/
double schmidl_cox_freq_offset(const iq_sample_t *signal, size_t frame_start,
                               int half_len, double fs) {
    if (!signal) return 0.0;

    /* Compute P at the frame start */
    double P_i = 0.0, P_q = 0.0;
    for (int k = 0; k < half_len; k++) {
        P_i += signal[frame_start + k].i * signal[frame_start + k + half_len].i +
               signal[frame_start + k].q * signal[frame_start + k + half_len].q;
        P_q += signal[frame_start + k].q * signal[frame_start + k + half_len].i -
               signal[frame_start + k].i * signal[frame_start + k + half_len].q;
    }

    double phase = atan2(P_q, P_i);
    return phase * fs / (2.0 * M_PI * half_len);
}

/*============================================================================
 * L6: CP-Based Frequency Offset Estimation
 *
 * For OFDM, the cyclic prefix (CP) is a copy of the last NCP samples.
 * The correlation between CP and its source gives the frequency offset:
 *
 *   delta_f = (1/(2*pi*T_FFT)) * angle( sum_k r[k] * conj(r[k+N_FFT]) )
 *
 * Reference: van de Beek et al., IEEE Trans. SP (1997)
 * Complexity: O(NCP)
 *============================================================================*/
double freq_offset_estimate_cp(const iq_sample_t *ofdm_symbol,
                               int nfft, int cp_len, double fs) {
    if (!ofdm_symbol || cp_len <= 0 || nfft <= 0) return 0.0;

    double sum_i = 0.0, sum_q = 0.0;
    for (int k = 0; k < cp_len; k++) {
        /* r[k] * conj(r[k+NFFT]) */
        sum_i += ofdm_symbol[k].i * ofdm_symbol[k + nfft].i +
                 ofdm_symbol[k].q * ofdm_symbol[k + nfft].q;
        sum_q += ofdm_symbol[k].q * ofdm_symbol[k + nfft].i -
                 ofdm_symbol[k].i * ofdm_symbol[k + nfft].q;
    }
    double phase = atan2(sum_q, sum_i);
    double T_fft = (double)nfft / fs;
    return phase / (2.0 * M_PI * T_fft);
}

/*============================================================================
 * L6: Pilot-Based Frequency Offset Estimation
 *
 * Uses known pilot symbols at positions k1, k2 to estimate
 * frequency offset from phase rotation:
 *
 *   delta_f = (fs/(2*pi*(k2-k1))) * angle( Y[k2]/P[k2] * conj(Y[k1]/P[k1]) )
 *
 * where Y[k] is received pilot, P[k] is known pilot value.
 *
 * Complexity: O(num_pilots)
 *============================================================================*/
double freq_offset_estimate_pilot(const iq_sample_t *rx_pilots,
                                  const iq_sample_t *tx_pilots,
                                  const int *pilot_indices,
                                  int num_pilots, double fs, int nfft) {
    if (!rx_pilots || !tx_pilots || !pilot_indices || num_pilots < 2)
        return 0.0;

    double sum_phase_diff = 0.0;
    int num_pairs = 0;

    for (int i = 0; i < num_pilots - 1; i++) {
        /* Channel estimate at pilot position */
        double ch_i_i = rx_pilots[i].i * tx_pilots[i].i +
                        rx_pilots[i].q * tx_pilots[i].q;
        double ch_i_q = rx_pilots[i].q * tx_pilots[i].i -
                        rx_pilots[i].i * tx_pilots[i].q;

        double ch_j_i = rx_pilots[i + 1].i * tx_pilots[i + 1].i +
                        rx_pilots[i + 1].q * tx_pilots[i + 1].q;
        double ch_j_q = rx_pilots[i + 1].q * tx_pilots[i + 1].i -
                        rx_pilots[i + 1].i * tx_pilots[i + 1].q;

        /* Phase difference: angle(CH[j] * conj(CH[i])) */
        double prod_i = ch_j_i * ch_i_i + ch_j_q * ch_i_q;
        double prod_q = ch_j_q * ch_i_i - ch_j_i * ch_i_q;

        double phase_diff = atan2(prod_q, prod_i);
        int idx_diff = pilot_indices[i + 1] - pilot_indices[i];

        if (idx_diff > 0) {
            sum_phase_diff += phase_diff / idx_diff;
            num_pairs++;
        }
    }

    if (num_pairs == 0) return 0.0;
    double avg_phase_per_bin = sum_phase_diff / num_pairs;
    return avg_phase_per_bin * fs / (2.0 * M_PI);
}

/*============================================================================
 * L6: Zero-Forcing Channel Equalizer
 *
 * Estimates channel response from pilot subcarriers and applies
 * zero-forcing equalization: H_est[k] = Y[k] / X[k].
 * Equalized signal: X_hat[k] = Y[k] / H_est[k].
 *
 * ZF equalization inverts the channel but amplifies noise at
 * frequencies where the channel has deep fades (|H| small).
 *
 * Complexity: O(N_subcarriers)
 *============================================================================*/
void channel_equalize_zf(const iq_sample_t *rx, const iq_sample_t *channel_est,
                         iq_sample_t *eq_out, size_t n) {
    if (!rx || !channel_est || !eq_out) return;
    for (size_t k = 0; k < n; k++) {
        /* Compute 1/H = conj(H) / |H|^2 */
        double mag_sq = channel_est[k].i * channel_est[k].i +
                        channel_est[k].q * channel_est[k].q;
        if (mag_sq < 1e-15) {
            eq_out[k].i = rx[k].i;
            eq_out[k].q = rx[k].q;
            continue;
        }
        /* X_hat = Y * conj(H) / |H|^2 */
        double inv_mag = 1.0 / mag_sq;
        eq_out[k].i = (rx[k].i * channel_est[k].i + rx[k].q * channel_est[k].q) * inv_mag;
        eq_out[k].q = (rx[k].q * channel_est[k].i - rx[k].i * channel_est[k].q) * inv_mag;
    }
}

/*============================================================================
 * L6: MMSE Channel Equalizer
 *
 * MMSE equalization: X_hat = Y * conj(H) / (|H|^2 + SNR^{-1})
 *
 * Unlike ZF, MMSE balances channel inversion with noise amplification.
 * At low SNR, it converges to matched filter; at high SNR, to ZF.
 *
 * Reference: Proakis & Salehi (2008) Section 14.3
 * Complexity: O(N_subcarriers)
 *============================================================================*/
void channel_equalize_mmse(const iq_sample_t *rx, const iq_sample_t *channel_est,
                           iq_sample_t *eq_out, size_t n, double snr_linear) {
    if (!rx || !channel_est || !eq_out) return;
    double noise_var = 1.0 / (snr_linear + 1e-15);

    for (size_t k = 0; k < n; k++) {
        double mag_sq = channel_est[k].i * channel_est[k].i +
                        channel_est[k].q * channel_est[k].q;
        double denom = mag_sq + noise_var;
        if (denom < 1e-15) {
            eq_out[k] = rx[k];
            continue;
        }
        double inv_denom = 1.0 / denom;
        eq_out[k].i = (rx[k].i * channel_est[k].i + rx[k].q * channel_est[k].q) * inv_denom;
        eq_out[k].q = (rx[k].q * channel_est[k].i - rx[k].i * channel_est[k].q) * inv_denom;
    }
}

/*============================================================================
 * L6: Pilot-Based Phase Tracking
 *
 * Tracks residual phase rotation using scattered pilots.
 * Phase error = angle( received_pilot * conj(expected_pilot * channel_est) )
 *
 * Correction: rotate all subcarriers by the estimated phase.
 *
 * Complexity: O(N_subcarriers + num_pilots)
 *============================================================================*/
double pilot_phase_tracking(const iq_sample_t *rx_pilots,
                            const iq_sample_t *tx_pilots,
                            const iq_sample_t *channel_est,
                            int num_pilots) {
    if (!rx_pilots || !tx_pilots || !channel_est || num_pilots < 1)
        return 0.0;

    double sum_phase = 0.0;
    int count = 0;

    for (int i = 0; i < num_pilots; i++) {
        /* Expected pilot after channel */
        iq_sample_t expected;
        expected.i = tx_pilots[i].i * channel_est[i].i -
                     tx_pilots[i].q * channel_est[i].q;
        expected.q = tx_pilots[i].i * channel_est[i].q +
                     tx_pilots[i].q * channel_est[i].i;

        /* Phase difference: angle(rx * conj(expected)) */
        double prod_i = rx_pilots[i].i * expected.i +
                        rx_pilots[i].q * expected.q;
        double prod_q = rx_pilots[i].q * expected.i -
                        rx_pilots[i].i * expected.q;

        sum_phase += atan2(prod_q, prod_i);
        count++;
    }

    return (count > 0) ? sum_phase / count : 0.0;
}

/*============================================================================
 * L6: Apply Phase Correction to Subcarriers
 *
 * Rotates each subcarrier by a common phase offset.
 * X_corrected[k] = X[k] * e^{-j*phase}
 *============================================================================*/
void apply_phase_correction(iq_sample_t *subcarriers, size_t n, double phase) {
    if (!subcarriers) return;
    double c = cos(-phase);
    double s = sin(-phase);
    for (size_t k = 0; k < n; k++) {
        double i_new = subcarriers[k].i * c - subcarriers[k].q * s;
        double q_new = subcarriers[k].i * s + subcarriers[k].q * c;
        subcarriers[k].i = i_new;
        subcarriers[k].q = q_new;
    }
}
