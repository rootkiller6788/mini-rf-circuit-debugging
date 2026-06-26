# Knowledge Graph — Phase Noise & Oscillator Measurement

## L1: Definitions — COMPLETE

| # | Concept | Implementation | Location |
|---|---------|---------------|----------|
| 1 | Phase Noise L(f) [dBc/Hz] | `phase_noise_point_t` | phase_noise_defs.h |
| 2 | SSB Phase Noise | `ssb_dbc_hz` field | phase_noise_defs.h |
| 3 | AM Noise Component | `am_noise_dbc_hz` field | phase_noise_defs.h |
| 4 | Phase Noise Spectrum | `phase_noise_spectrum_t` | phase_noise_defs.h |
| 5 | Power-Law Noise Model | `phase_noise_powerlaw_t` | phase_noise_defs.h |
| 6 | Allan Variance/Deviation | `allan_variance_t` | allan_variance.h |
| 7 | Oscillator Parameters (Q, NF, Pout) | `oscillator_params_t` | oscillator_model.h |
| 8 | Jitter Types (Period, C2C, TIE, Phase) | `jitter_type_t` enum | phase_noise_defs.h |
| 9 | Jitter Result (RMS, PP, UI) | `jitter_result_t` | phase_noise_defs.h |
| 10 | Oscillator Stability Statistics | `oscillator_stability_t` | phase_noise_defs.h |
| 11 | PLL Noise Sources | `pll_noise_source_t` enum | phase_noise_defs.h |
| 12 | Cross-Correlation Config | `cross_corr_config_t` | phase_noise_defs.h |
| 13 | Impulse Sensitivity Function | `isf_waveform_t` | oscillator_model.h |
| 14 | Hajimiri-Lee Parameters | `hajimiri_lee_params_t` | oscillator_model.h |
| 15 | Jitter Budget Components | `jitter_budget_t` | jitter_analysis.h |
| 16 | PLL Configuration | `pll_config_t` | pll_noise.h |
| 17 | PLL Noise Transfer Functions | `pll_transfer_functions_t` | pll_noise.h |
| 18 | Measurement System Config | `measure_system_t` | phase_noise_measure.h |
| 19 | Five Noise Types (IEEE 1139) | `allan_noise_type_t` | allan_variance.h |

## L2: Core Concepts — COMPLETE

| # | Concept | Implementation | Location |
|---|---------|---------------|----------|
| 1 | dBc/Hz ↔ S_phi(f) conversion | `phase_noise_dbc_to_sphi` / `_sphi_to_dbc` | phase_noise_defs.c |
| 2 | AM-to-PM conversion | `phase_noise_am_pm_conversion` | phase_noise_defs.c |
| 3 | Amplifier noise floor | `phase_noise_amplifier_noise_floor` | phase_noise_defs.c |
| 4 | Phase noise frequency scaling | `phase_noise_freq_scaling` | phase_noise_defs.c |
| 5 | Frequency multiplier noise | `phase_noise_multiplier_effect` | phase_noise_defs.c |
| 6 | Measurement validation | `phase_noise_validate_measurement` | phase_noise_defs.c |
| 7 | Resonator bandwidth | `leeson_resonator_bandwidth` | oscillator_model.c |
| 8 | Flicker corner frequency | `leeson_flicker_corner` | oscillator_model.c |
| 9 | Noise type identification | `allan_identify_noise_type` | allan_variance.c |
| 10 | Eye diagram closure | `jitter_eye_closure_ui` | jitter_analysis.c |

## L3: Mathematical Structures — COMPLETE

| # | Structure | Implementation | Location |
|---|-----------|---------------|----------|
| 1 | Power-law model S_phi(f) = Σh_i * f^i | `phase_noise_powerlaw_t` + `modified_leeson_pn` | phase_noise_defs.h, oscillator_model.c |
| 2 | Log-log interpolation/integration | `phase_noise_integrate_rms_phase` | phase_noise_defs.c |
| 3 | ISF waveform (sampled over period) | `isf_waveform_t` + compute functions | oscillator_model.h, oscillator_model.c |
| 4 | PLL transfer functions (Laplace domain) | `pll_transfer_functions_t` + compute | pll_noise.h, pll_noise.c |
| 5 | Fractional frequency deviation y(t) | `allan_compute_fractional_freq` | allan_variance.c |
| 6 | Q-scale (inverse normal CDF) | `jitter_bathtub_q_scale` | jitter_analysis.c |
| 7 | Jitter transfer functions | `jitter_transfer_pll_peaking` | jitter_analysis.c |
| 8 | DSM noise shaping | `pll_fracn_noise_shaping` | pll_noise.c |

## L4: Fundamental Laws — COMPLETE

| # | Theorem/Law | Implementation | Location |
|---|------------|---------------|----------|
| 1 | Leeson's Equation (1966) | `leeson_phase_noise` | oscillator_model.c |
| 2 | Hajimiri-Lee Phase Noise Theory (1998) | `hajimiri_lee_phase_noise` | oscillator_model.c |
| 3 | Modified Leeson (power-law) | `modified_leeson_pn` | oscillator_model.c |
| 4 | Friis Cascaded Noise Factor (1944) | `phase_noise_friis_cascade` | phase_noise_defs.c |
| 5 | Thermal Noise (k_B*T) | `phase_noise_amplifier_noise_floor` | phase_noise_defs.c |
| 6 | Leeson Thermal Floor | `leeson_thermal_floor` | oscillator_model.c |
| 7 | Flicker noise corner (Leeson) | `leeson_flicker_corner` | oscillator_model.c |
| 8 | 1/f^3 corner (Hajimiri-Lee) | `hajimiri_lee_f3_corner` | oscillator_model.c |
| 9 | Phase noise frequency scaling law | `phase_noise_freq_scaling` | phase_noise_defs.c |
| 10 | Multiplier phase noise law (20*log10(N)) | `phase_noise_multiplier_effect` | phase_noise_defs.c |

## L5: Algorithms/Methods — COMPLETE

| # | Algorithm | Implementation | Location |
|---|-----------|---------------|----------|
| 1 | Phase noise integration (trapezoidal log-log) | `phase_noise_integrate_rms_phase` | phase_noise_defs.c |
| 2 | Overlapping Allan variance | `allan_compute_overlapping` | allan_variance.c |
| 3 | Non-overlapping Allan variance | `allan_compute_nonoverlapping` | allan_variance.c |
| 4 | Modified Allan variance | `allan_compute_modified` | allan_variance.c |
| 5 | Hadamard variance (drift rejection) | `allan_compute_hadamard` | allan_variance.c |
| 6 | Total variance | `allan_compute_total_variance` | allan_variance.c |
| 7 | Power-law coefficient fitting | `leeson_fit_powerlaw` | oscillator_model.c |
| 8 | Phase noise → Allan conversion | `phase_noise_to_allan_deviation` | allan_variance.c |
| 9 | Allan → power-law conversion | `allan_to_powerlaw` | allan_variance.c |
| 10 | RMS jitter from phase noise | `jitter_from_phase_noise` | jitter_analysis.c |
| 11 | Period jitter from PN | `jitter_period_rms_from_pn` | jitter_analysis.c |
| 12 | Cycle-to-cycle jitter from PN | `jitter_c2c_from_pn` | jitter_analysis.c |
| 13 | TIE from phase noise | `jitter_tie_rms_from_pn` | jitter_analysis.c |
| 14 | N-period jitter scaling | `jitter_n_period_from_pn` | jitter_analysis.c |
| 15 | Peak-to-peak from RMS (BER-based) | `jitter_rms_to_peak_peak` | jitter_analysis.c |
| 16 | Direct spectrum measurement correction | `measure_direct_spectrum_correct` | phase_noise_measure.c |
| 17 | PLL measurement method | `measure_pll_configure` + `_peaking_correction` | phase_noise_measure.c |
| 18 | Delay line discriminator | `measure_delay_line_sensitivity` | phase_noise_measure.c |
| 19 | Cross-correlation measurement | `measure_crosscorr_noise_reduction` | phase_noise_measure.c |
| 20 | PLL noise synthesis | `pll_synthesize_output_noise` | pll_noise.c |
| 21 | PLL transfer functions | `pll_compute_all_transfers` | pll_noise.c |
| 22 | PLL loop BW optimization | `pll_opt_loop_bw_for_min_jitter` | pll_noise.c |
| 23 | Fractional-N quantization noise | `pll_fracn_quantization_noise` | pll_noise.c |
| 24 | Reference spur estimation | `pll_reference_spur_level` | pll_noise.c |
| 25 | Drift rate estimation (least squares) | `allan_drift_rate_linear` | allan_variance.c |
| 26 | Jitter budget totalization | `jitter_budget_totalize` | jitter_analysis.c |

## L6: Canonical Problems — COMPLETE

| # | Problem | Implementation | Location |
|---|---------|---------------|----------|
| 1 | Oscillator phase noise characterization | `example_oscillator_characterization.c` | examples/ |
| 2 | PLL phase noise budgeting (5G NR LO) | `example_pll_noise_budget.c` | examples/ |
| 3 | GPS OCXO frequency stability analysis | `example_gps_oscillator_stability.c` | examples/ |
| 4 | PLL output noise synthesis | `pll_synthesize_output_noise` | pll_noise.c |
| 5 | Jitter budget analysis | `jitter_budget_totalize` | jitter_analysis.c |
| 6 | Cross-correlation measurement | `measure_crosscorr_combine` | phase_noise_measure.c |
| 7 | Pulsed carrier measurement | `measure_pulsed_duty_cycle_correction` | phase_noise_measure.c |

## L7: Applications — PARTIAL (3 applications)

| # | Application | Implementation | Location |
|---|------------|---------------|----------|
| 1 | GPS OCXO characterization | `example_gps_oscillator_stability.c` | examples/ |
| 2 | 5G NR FR2 LO design (28 GHz) | `example_pll_noise_budget.c` | examples/ |
| 3 | LC VCO lab characterization workflow | `example_oscillator_characterization.c` | examples/ |
| 4 | Phase noise measurement validation | `phase_noise_validate_measurement` | phase_noise_defs.c |
| 5 | PLL lock detection | `pll_lock_detect_threshold` | pll_noise.c |

## L8: Advanced Topics — PARTIAL (4 topics)

| # | Topic | Implementation | Location |
|---|-------|---------------|----------|
| 1 | Cross-correlation measurement technique | `measure_crosscorr_*` | phase_noise_measure.c |
| 2 | Cyclostationary ISF correction | `isf_cyclostationary_correction` | oscillator_model.c |
| 3 | Fractional-N DSM noise shaping | `pll_fracn_*` | pll_noise.c |
| 4 | Pulsed carrier phase noise | `measure_pulsed_*` | phase_noise_measure.c |

## L9: Research Frontiers — PARTIAL (documented)

| # | Topic | Notes |
|---|-------|-------|
| 1 | Cryogenic oscillator phase noise | Referenced in docs; SAW/BAW at mK temperatures |
| 2 | Optoelectronic oscillator (OEO) | Documented; ultralow phase noise for radar |
| 3 | MEMS oscillator phase noise | Emerging topic; nonlinear noise mechanisms |
