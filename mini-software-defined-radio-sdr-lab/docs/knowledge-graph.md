# Knowledge Graph ? Software Defined Radio (SDR) Lab

## L1: Definitions

| Entry | Type | Implementation |
|-------|------|----------------|
| IQ Sample (complex: I + jQ) | struct | `iq_sample_t` in `sdr_defs.h` |
| SDR Receiver Parameters | struct | `sdr_rx_params_t` in `sdr_defs.h` |
| ADC Specification (ENOB, SNR, SFDR) | struct | `adc_spec_t` in `sdr_defs.h` |
| SDR Architecture Types | enum | `sdr_arch_t` in `sdr_defs.h` |
| IQ Imbalance (gain/phase error) | struct | `iq_imbalance_t` in `sdr_defs.h` |
| Frequency Planning (LO, Nyquist zones) | struct | `freq_plan_t` in `sdr_defs.h` |
| SDR Capture Metadata | struct | `sdr_capture_meta_t` in `sdr_defs.h` |
| NCO (Numerically Controlled Oscillator) | struct | `nco_t` in `sdr_nco.h` |
| CORDIC State | struct | `cordic_state_t` in `sdr_nco.h` |
| FIR Filter State | struct | `fir_filter_t` in `sdr_filter.h` |
| CIC Filter State | struct | `cic_filter_t` in `sdr_filter.h` |
| Half-Band Filter | struct | `halfband_filter_t` in `sdr_filter.h` |
| Polyphase FIR | struct | `polyphase_fir_t` in `sdr_filter.h` |
| Rational Resampler | struct | `resampler_t` in `sdr_filter.h` |
| DDC Stage/Chain | struct | `ddc_stage_t`/`ddc_chain_t` in `sdr_ddc.h` |
| AM/FM/BPSK/QPSK Demod State | struct | in `sdr_demod.h` |
| Costas Loop (BPSK/QPSK) | struct | in `sdr_demod.h` |
| Gardner / Mueller-Muller TED | struct | in `sdr_demod.h` |
| AGC State | struct | in `sdr_demod.h` |
| PLL Loop Filter | struct | in `sdr_demod.h` |

## L2: Core Concepts

| Concept | Implementation |
|---------|----------------|
| IQ addition, multiplication, magnitude, phase | Inline in `sdr_defs.h` |
| IQ rotation (frequency translation) | `iq_rotate()` in `sdr_core.c` |
| Complex sinusoid generation | `iq_generate_tone()` in `sdr_core.c` |
| Signal power computation | `iq_power()` in `sdr_core.c` |
| IQ normalization | `iq_normalize()` in `sdr_core.c` |
| Moving average filter | `moving_average()` in `sdr_core.c` |
| IQ interleave/deinterleave | `iq_interleave()`/`iq_deinterleave()` |
| Analytic signal (Hilbert) | `analytic_signal()` in `sdr_core.c` |
| Envelope detection | `envelope_hilbert()` in `sdr_core.c` |
| Zero-padding | `iq_zero_buffer()` in `sdr_core.c` |
| Cross-correlation | `iq_xcorr()` in `sdr_core.c` |
| Complex dot product | `iq_dot_product()` in `sdr_core.c` |
| Peak detection in spectrum | `detect_peak()` in `sdr_core.c` |

## L3: Mathematical Structures

| Structure | Implementation |
|-----------|----------------|
| Complex numbers (IQ) | `iq_sample_t`, all operations |
| Polar coordinates | `iq_polar_t`, `iq_to_polar()`, `polar_to_iq()` |
| Fourier Transform (FFT) | `fft_radix2()` in `sdr_core.c` |
| Hilbert Transform | `hilbert_fir_design()` in `sdr_core.c` |
| Power Spectral Density | `compute_psd()` in `sdr_core.c` |
| Welch PSD Estimation | `welch_psd()` in `sdr_channelizer.c` |
| Window Functions (Hann, Hamming, Blackman, Kaiser) | `compute_window()` in `sdr_filter.c` |
| Bessel Function I0(x) | `bessel_i0()` in `sdr_filter.c` |
| CIC Transfer Function | `cic_magnitude_response()` in `sdr_filter.c` |
| RRC Pulse Shape | `rrc_design()` in `sdr_filter.c` |

## L4: Fundamental Laws

| Law/Theorem | Statement | Implementation |
|-------------|-----------|----------------|
| Friis Noise Figure | F_total = F1 + (F2-1)/G1 + ... | `friis_cascade_nf_linear()` in `sdr_core.c` |
| Nyquist Sampling Theorem | fs > 2*B_max | `sdr_formal.lean`, inline in all design functions |
| Shannon-Hartley Theorem | C = B*log2(1+S/N) | `shannon_capacity()` in `sdr_core.c` |
| ADC SNR Formula | SNR = 6.02*N + 1.76 dB | `adc_ideal_snr()` in `sdr_defs.h` |
| Friis Transmission Equation | Pr/Pt = Gt*Gr*(?/4?d)? | `free_space_path_loss()` in `sdr_core.c` |
| Nyquist-Johnson Noise | P = kTB | `thermal_noise_watts()` in `sdr_defs.h` |

## L5: Algorithms / Methods

| Algorithm | Implementation |
|-----------|----------------|
| LUT-based NCO (phase accumulator) | `nco_init()`, `nco_step()` in `sdr_nco.c` |
| Phase dithering for SFDR | `nco_phase_dither()` in `sdr_nco.c` |
| CORDIC rotation mode | `cordic_init()`, `cordic_iterate()` in `sdr_nco.c` |
| CORDIC vectoring mode | `cordic_vectoring()` in `sdr_nco.c` |
| CORDIC-based NCO | `cordic_nco_step()` in `sdr_nco.c` |
| Taylor series LUT correction | `nco_taylor_correct()` in `sdr_nco.c` |
| FIR filter by window method | `fir_design_lpf/bpf/hpf/bsf()` in `sdr_filter.c` |
| FIR filter application | `fir_apply()` in `sdr_filter.c` |
| CIC decimation filter (Hogenauer) | `cic_init()`, `cic_decimate()` in `sdr_filter.c` |
| Half-band filter decimation | `halfband_design()`, `halfband_decimate()` in `sdr_filter.c` |
| Polyphase FIR decomposition | `polyphase_from_fir()`, `polyphase_decimate()` in `sdr_filter.c` |
| Rational resampling (L/M) | `resampler_init()`, `resampler_process()` in `sdr_filter.c` |
| Kaiser window design (Bessel I0) | `kaiser_beta_for_attenuation()`, `bessel_i0()` in `sdr_filter.c` |
| CIC compensation FIR | `cic_compensation_design()` in `sdr_filter.c` |
| RRC pulse shaping | `rrc_design()` in `sdr_filter.c` |
| DC blocking filter | `dc_blocking_fir()` in `sdr_filter.c` |
| FFT channelizer | `fft_channelizer_*()` in `sdr_channelizer.c` |
| Polyphase channelizer | `polyphase_channelizer_*()` in `sdr_channelizer.c` |
| AGC (automatic gain control) | `agc_init()`, `agc_process()` in `sdr_demod.c` |
| IQ imbalance correction (Gram-Schmidt) | `iq_imbalance_estimate/apply()` in `sdr_demod.c` |
| DC offset removal | `dc_block_init/process()` in `sdr_demod.c` |
| FLL (frequency-locked loop) | `fll_init/update()` in `sdr_demod.c` |
| PLL loop filter (2nd-order PI) | `pll_loop_init/update()` in `sdr_demod.c` |
| Energy detection | `energy_detect()` in `sdr_channelizer.c` |
| Preamble correlation | `preamble_correlate()` in `sdr_sync.c` |

## L6: Canonical Problems

| Problem | Implementation |
|---------|----------------|
| AM envelope detection | `am_envelope_detect()` in `sdr_demod.c` |
| AM coherent demodulation | `am_coherent_demod()` in `sdr_demod.c` |
| FM arctan discriminator | `fm_demodulate()` in `sdr_demod.c` |
| FM approximate discriminator | `fm_demodulate_approx()` in `sdr_demod.c` |
| PM demodulation | `pm_demodulate()` in `sdr_demod.c` |
| BPSK Costas loop (carrier recovery) | `costas_bpsk_*()` in `sdr_demod.c` |
| QPSK Costas loop | `costas_qpsk_*()` in `sdr_demod.c` |
| Gardner timing recovery | `gardner_ted_*()` in `sdr_demod.c` |
| Mueller-Muller timing recovery | `mm_ted_*()` in `sdr_demod.c` |
| BPSK squaring loop | `squaring_loop_*()` in `sdr_demod.c` |
| BPSK/QPSK symbol decision | `bpsk_decide()`, `qpsk_decide()` in `sdr_demod.c` |
| EVM computation | `compute_evm()` in `sdr_demod.c` |
| Chirp generation | `nco_chirp()` in `sdr_nco.c` |
| Schmidl-Cox frame sync | `schmidl_cox_detect()` in `sdr_sync.c` |
| CP-based frequency offset | `freq_offset_estimate_cp()` in `sdr_sync.c` |
| Pilot-based frequency offset | `freq_offset_estimate_pilot()` in `sdr_sync.c` |
| ZF/MMSE channel equalization | `channel_equalize_zf/mmse()` in `sdr_sync.c` |
| Pilot phase tracking | `pilot_phase_tracking()` in `sdr_sync.c` |
| FM radio receiver (example) | `examples/fm_demod.c` |
| BPSK receiver (example) | `examples/bpsk_demod.c` |
| Spectrum scanner (example) | `examples/spectrum_scan.c` |

## L7: Applications

| Application | Status | File |
|-------------|--------|------|
| FM broadcast radio reception | Partial+ | `examples/fm_demod.c` |
| BPSK data link (e.g., satellite telemetry) | Partial+ | `examples/bpsk_demod.c` |
| Spectrum monitoring / SIGINT | Partial+ | `examples/spectrum_scan.c`, `src/sdr_channelizer.c` |
| ADS-B (aircraft tracking, 1090 MHz) | Documented | uses preamble correlation + PPM demod |
| NOAA weather satellite (137 MHz) | Documented | uses FM demod + image processing |
| GPS L1 receiver (1575.42 MHz) | Documented | uses BPSK Costas + PRN correlation |

## L8: Advanced Topics

| Topic | Status |
|-------|--------|
| Polyphase channelizer (filter bank) | Partial+ ? implemented in `sdr_channelizer.c` |
| CORDIC multiplier-free DSP | Partial+ ? implemented in `sdr_nco.c` |
| Adaptive equalization (LMS) | Documented ? extendable from current MMSE implementation |
| Compressive spectrum sensing | Documented |
| GPU-accelerated SDR (CUDA) | Documented |

## L9: Research Frontiers

| Topic | Status |
|-------|--------|
| AI-based signal classification (deep learning) | Documented |
| Quantum SDR (quantum-limited receivers) | Documented |
| Terahertz SDR (6G) | Documented |
| RIS (Reconfigurable Intelligent Surfaces) | Documented |
