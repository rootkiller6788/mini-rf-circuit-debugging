# Course Tree — Filter Insertion Loss Measurement

## Prerequisites

This module depends on the following prior knowledge:

```
mini-filter-insertion-loss-measurement
├── Complex Numbers (high school/undergraduate math)
│   └── Used throughout: S-parameters, transfer functions
├── Frequency Domain Analysis (L3: Fourier/Laplace)
│   └── Filter transfer function evaluation
├── Two-Port Network Theory (L2: Core Concepts)
│   └── S/ABCD/T parameter formalisms
├── S-Parameter Fundamentals (L1: Definitions)
│   └── Reflection and transmission coefficients
├── dB/deciBel Concepts (L1: Definitions)
│   └── Insertion loss, return loss, gain
├── Filter Theory Basics (L2: Core Concepts)
│   └── Butterworth, Chebyshev, Bessel approximations
├── Vector Network Analyzer Operation (L5: Methods)
│   └── Measurement setup, IF bandwidth, averaging
├── Basic Statistics (L5: Methods)
│   └── Standard deviation, Type A uncertainty
└── Linear Algebra (L3: Math Structures)
    └── Matrix inversion, eigenvalues (TRL cal)
```

## Downstream Dependencies

Modules that depend on this knowledge:

```
mini-filter-insertion-loss-measurement
├── mini-rf-amplifier-bias-stability-measure
│   └── S-parameter measurement methodology
├── mini-antenna-vswr-return-loss-test
│   └── Reflection measurement, VNA calibration
├── mini-matching-network-lc-stub-tuning
│   └── Impedance from S-parameters
├── mini-phase-noise-oscillator-measure
│   └── Measurement uncertainty analysis
├── mini-signal-integrity-measurement
│   └── S-parameter post-processing
└── mini-emc-emi-test-practice
    └── Filter attenuation measurement
```

## Knowledge Dependency Tree (Internal)

```
measure_filter_full
├── s21_mag_db_at_freq → s21_to_il_db → complex_mag → sqrt
├── find_bandwidth_crossing → s21_to_il_db, find_freq_index
├── compute_all_bandwidths → find_bandwidth_crossing (x4)
├── measure_passband_ripple → s21_to_il_db
├── measure_stopband_attn → s21_to_il_db
├── compute_loaded_q → f_center/BW
├── compute_group_delay → complex_phase_rad, unwrap_phase_rad
├── phase_linearity_rms → linear regression
├── gamma_to_vswr → complex_mag
└── compare_to_spec → bitmask evaluation

calibrate_solt_full
├── compute_cal_standard_gamma
│   └── complex arithmetic, C(f)/L(f) polynomial expansion
├── calibrate_one_port
│   └── solve_3term_system → Cramer's rule
├── complex_sub, complex_mul, complex_div, complex_add
└── apply_12term_correction
    └── Error correction of S-parameters

calibrate_trl (Engen & Hoer 1979)
├── s_to_t → T-parameter conversion
├── matrix inverse (2x2)
├── complex_sqrt, complex_sub, complex_add
├── eigenvalue decomposition (2x2)
└── t_to_s → back to S-parameters

build_filter_il_uncertainty_budget
├── uncertainty_mismatch_db → S-parameter magnitudes
├── uncertainty_noise_db → IF bandwidth scaling
├── uncertainty_cable_drift_db → time/temperature
├── uncertainty_connector_repeatability_db → sqrt(N)
├── compute_combined_uncertainty → RSS sum + Welch-Satterthwaite
└── compute_expanded_uncertainty → t-distribution coverage factor
```
