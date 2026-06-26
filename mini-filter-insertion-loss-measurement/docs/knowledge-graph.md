# Knowledge Graph — Filter Insertion Loss Measurement

## L1: Definitions (COMPLETE)

| Entry | Definition | Implementation |
|-------|------------|---------------|
| Insertion Loss (IL) | IL = -20*log10(|S21|) dB | `s21_to_il_db()` in filter_il_defs.c |
| Return Loss (RL) | RL = -20*log10(|S11|) dB | `s11_to_rl_db()` in filter_il_defs.c |
| S-Parameters | Scattering matrix for 2-port network | `s_params_2port_t` in filter_il_defs.h |
| S-Parameter Sweep | Frequency-dependent S-parameters | `s_params_sweep_t` in filter_il_defs.h |
| 3-dB Bandwidth | BW where IL increases by 3 dB from min | `bw_3db_hz` in measurement_result_t |
| Shape Factor | SF = BW_60dB / BW_3dB | `shape_factor_60_3` in measurement_result_t |
| Quality Factor Q | Q = f_center / BW_3dB | `compute_loaded_q()` in filter_il_measure.c |
| Passband Ripple | Max IL variation in passband | `measure_passband_ripple()` in filter_il_measure.c |
| Stopband Attenuation | Min IL in stopband | `measure_stopband_attn()` in filter_il_measure.c |
| Group Delay | tau_g = -d(phi)/d(omega) | `compute_group_delay()` in filter_il_theory.c |
| VSWR | (1+|Gamma|)/(1-|Gamma|) | `gamma_to_vswr()` in filter_il_defs.c |
| Calibration Standard | OPEN/SHORT/LOAD/THRU model | `cal_standard_t` in filter_il_defs.h |
| Error Box Model | 12-term (SOLT) / 8-term (TRL) | `error_box_12term_t`, `error_box_8term_t` |
| Type A Uncertainty | Statistical evaluation | `type_a_uncertainty()` in filter_il_uncertainty.c |
| Type B Uncertainty | Non-statistical evaluation | `type_b_rectangular()` etc. |
| De-embedding | Fixture effect removal | `deembed_fixture_t` in filter_il_defs.h |

## L2: Core Concepts (COMPLETE)

| Entry | Description | Implementation |
|-------|-------------|---------------|
| Two-Port Network | S/ABCD/T parameter representations | filter_il_theory.c |
| S-Parameter Concept | Forward/reverse wave description | s_params_2port_t usage throughout |
| Impedance Matching | Effect on IL and RL | `input_impedance()`, `output_impedance()` |
| Vector Network Analyzer | S-parameter measurement instrument | measurement_setup_t |
| Scalar vs Vector | Magnitude-only vs complex measurement | Response vs SOLT calibration |
| Calibration Concept | Remove systematic errors | filter_il_calibrate.c |
| Error Correction | Apply calibration to raw data | `apply_12term_correction()` |
| Filter Response Types | Butterworth, Chebyshev, Bessel, Elliptic | filter_type_t enum |

## L3: Mathematical Structures (COMPLETE)

| Entry | Implementation |
|-------|---------------|
| Complex Number Algebra | `complex_t` with full arithmetic in filter_il_defs.c |
| S↔ABCD Conversion | `s_to_abcd()`, `abcd_to_s()` in filter_il_theory.c |
| S↔T Conversion | `s_to_t()`, `t_to_s()` in filter_il_theory.c |
| S↔Y Conversion | `s_to_y()`, `y_to_s()` in filter_il_deembed.c |
| 2-Port Cascade | `cascade_s_params()`, `cascade_abcd()` |
| Phase Unwrapping | `unwrap_phase_rad()` in filter_il_theory.c |
| Linear Regression (Phase) | `phase_linearity_rms()` |
| Error Matrix Algebra | Matrix operations in calibrate/TRL |
| Eigenvalue Computation | TRL calibration `calibrate_trl()` |
| Chebyshev Polynomials | `chebyshev_polynomial()` |
| Filter Transfer Functions | butterworth_lpf_mag, chebyshev1_lpf_mag, etc. |

## L4: Fundamental Laws (COMPLETE)

| Theorem/Law | Statement | Verification |
|-------------|-----------|-------------|
| Reciprocity Theorem | S21 = S12 for passive reciprocal networks | `check_reciprocity()` in filter_il_theory.c |
| Passivity Condition | S^H*S eigenvalues ≤ 1 | `check_passivity()` |
| Losslessness Condition | S^H*S = I (unitary) | `check_losslessness()` |
| Kramers-Kronig Relations | Minimum-phase constraint | `check_causality_phase_deviation()` |
| Maximum Power Transfer | Conjugate match maximizes power | `input_impedance()`, `output_impedance()` |
| Friis Noise Formula | F_total = F1 + (F2-1)/G1 + ... | `friis_cascaded_noise_factor()` |
| Rollett Stability | K > 1 for unconditional stability | `rollett_stability_k()` |
| Butterworth Response | |H|^2 = 1/(1+w^(2N)) | `butterworth_lpf_mag()` |
| Chebyshev Response | |H|^2 = 1/(1+eps^2*T_N(w)^2) | `chebyshev1_lpf_mag()` |

## L5: Algorithms/Methods (COMPLETE)

| Algorithm | Implementation |
|-----------|---------------|
| 3-dB Bandwidth Extraction | `find_bandwidth_crossing()` in filter_il_measure.c |
| Passband Ripple Detection | `measure_passband_ripple()` |
| Stopband Attenuation | `measure_stopband_attn()` |
| Center Frequency Estimation | `measure_center_frequency()` |
| Q Factor Computation | `compute_loaded_q()`, `estimate_unloaded_q()` |
| Filter Order Estimation | `estimate_filter_order_from_slope()` |
| Trace Averaging (Moving Avg) | `moving_average_s21()` |
| Noise Floor Estimation | `estimate_noise_floor_db()` |
| Full Measurement Pipeline | `measure_filter_full()` |
| Specification Comparison | `compare_to_spec()` |
| SOLT Calibration (12-term) | `calibrate_solt_full()` in filter_il_calibrate.c |
| TRL Calibration (8-term) | `calibrate_trl()` (Engen & Hoer algorithm) |
| One-Port Calibration (3-term) | `calibrate_one_port()` |
| Response Calibration | `calibrate_response()` |
| 12-Term Correction | `apply_12term_correction()` |
| 8-Term Correction | `apply_8term_correction()` |
| Error Term Interpolation | `interpolate_12term_errors()` |
| Calibration Quality Score | `calibration_quality_score()` |
| Type A Uncertainty | `type_a_uncertainty()` in filter_il_uncertainty.c |
| Type B Uncertainty | `type_b_rectangular()` etc. |
| Combined Uncertainty (GUM) | `compute_combined_uncertainty()` |
| Expanded Uncertainty | `compute_expanded_uncertainty()` |
| Welch-Satterthwaite DOF | In `compute_combined_uncertainty()` |
| Port Extension | `port_extension_sweep()` in filter_il_deembed.c |
| Open-Short De-embedding | `open_short_deembed()` |
| ABCD De-embedding | `abcd_deembed()` |
| T-Parameter De-embedding | `t_deembed()` |
| AFR (Automatic Fixture Removal) | `afr_estimate_fixture_from_2x_thru()` |

## L6: Canonical Problems (COMPLETE)

| Problem | Example |
|---------|---------|
| Measuring Butterworth BPF IL | `example_simple_il.c` |
| VNA SOLT Calibration | `example_vna_calibration.c` |
| Full Filter Characterization with Uncertainty | `example_filter_characterize.c` |
| Estimating filter order from S21 slope | In measure_filter_full pipeline |
| De-embedding a DUT from test fixture | deembed functions tested in test_filter_il.c |
| Uncertainty budget for IL measurement | `build_filter_il_uncertainty_budget()` |

## L7: Applications (PARTIAL+)

| Application | Status |
|-------------|--------|
| 5G NR n78 band filter (3.3-3.8 GHz) measurement | example_filter_characterize.c |
| WiFi 2.45 GHz bandpass filter measurement | example_simple_il.c |
| VNA calibration with 3.5mm cal kit (Keysight 85052B) | example_vna_calibration.c |

## L8: Advanced Topics (PARTIAL+)

| Topic | Implementation |
|-------|---------------|
| Monte Carlo uncertainty propagation | `monte_carlo_il_uncertainty()` in filter_il_uncertainty.c |
| AFR (Automatic Fixture Removal) | `afr_deembed_sweep()` in filter_il_deembed.c |
| TRL calibration (Engen & Hoer algorithm) | `calibrate_trl()` in filter_il_calibrate.c |

## L9: Research Frontiers (PARTIAL)

| Topic | Status |
|-------|--------|
| On-wafer probe-tip calibration | Documented, not implemented |
| Over-the-air filter measurement for mmWave | Documented |
| AI-assisted calibration error prediction | Documented |
| Quantum-limited VNA measurements | Documented |
